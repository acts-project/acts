// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/detail/GbtsNodeStorage.hpp"

#include "Acts/SpacePointFormation/detail/StripSpacePointCalibrationImpl.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <span>
#include <tuple>
#include <utility>

#include "detail/SortByKey.hpp"

namespace Acts::Experimental::detail {

namespace {

/// Bin of a space point that is dropped.
constexpr std::uint32_t kNoBin = std::numeric_limits<std::uint32_t>::max();

/// Narrow a node's tau window using the tau lookup table.
/// @param config The cluster width cuts
/// @param layer The layer of the space point
/// @param sp The space point of the node
/// @param params The node parameters to narrow
void applyTauCuts(const GbtsClusterWidthConfig& config,
                  const GbtsLayerDescription& layer, const GbtsSpacePoint& sp,
                  GbtsNodeParams& params) {
  // the table is trained on pixel barrel clusters
  if (layer.technology != GbtsLayerTechnology::Pixel ||
      layer.type != GbtsLayerType::Barrel) {
    return;
  }

  // by the reciprocal, not the division: 1/0.05f is exactly 20, the division
  // is not, and the difference lands on the bin edges
  const auto lutBinIdx =
      static_cast<std::int32_t>(
          std::floor(sp.clusterWidth * (1.0f / config.tauLutBinWidth))) -
      1;

  if (lutBinIdx < 0 ||
      lutBinIdx >= static_cast<std::int32_t>(config.tauLookupTable.size())) {
    return;
  }

  const GbtsTauBounds& bounds =
      config.tauLookupTable[static_cast<std::size_t>(lutBinIdx)];

  // close to the edge the cluster may be shortened, which the lookup table
  // covers with a separate pair of bounds
  const float dist2border =
      layer.moduleHalfLengthEta - std::abs(sp.localPositionEta);
  const bool nearEdge = dist2border <= config.moduleEdgeTolerance;

  params.minTau = nearEdge ? bounds.minTauNearEdge : bounds.minTau;
  params.maxTau = nearEdge ? bounds.maxTauNearEdge : bounds.maxTau;

  if (params.maxTau < 0) {
    // insufficient training data, do not cut on tau
    params.maxTau = std::numeric_limits<float>::infinity();
  }
}

}  // namespace

GbtsNodeStorage::GbtsNodeStorage(
    const GbtsClusterWidthConfig& config, const GbtsGeometry& geometry,
    const std::span<const GbtsSpacePoint> spacePoints)
    : m_etaBins(geometry.numBins()) {
  // the eta bin of every space point and where the nodes of each bin begin
  std::vector<std::uint32_t> binOf(spacePoints.size(), kNoBin);
  std::vector<std::uint32_t> binBegin(m_etaBins.size() + 1, 0);
  std::size_t nStrips = 0;
  for (std::size_t i = 0; i < spacePoints.size(); ++i) {
    const GbtsSpacePoint& sp = spacePoints[i];
    const GbtsLayerDescription& layer = geometry.layerDescription(sp.layer);

    // wide pixel endcap clusters are dropped when the width cuts are on
    if (config.enabled && layer.type == GbtsLayerType::Endcap &&
        layer.technology == GbtsLayerTechnology::Pixel &&
        sp.clusterWidth > config.maxEndcapClusterWidth) {
      continue;
    }

    binOf[i] = geometry.layerBinning(sp.layer).firstBin +
               geometry.etaBin(sp.layer, sp.z, sp.r);
    ++binBegin.at(binOf[i] + 1);
    nStrips += static_cast<std::size_t>(
        sp.strip != nullptr && layer.technology == GbtsLayerTechnology::Strip);
  }
  std::partial_sum(binBegin.begin(), binBegin.end(), binBegin.begin());
  const std::uint32_t nNodes = binBegin.back();

  // (phi, index into the space points) by bin, in the order of the input
  using Item = std::pair<float, std::uint32_t>;
  std::vector<Item> order(nNodes);
  {
    std::vector<std::uint32_t> next(binBegin.begin(), binBegin.end() - 1);
    for (std::uint32_t i = 0; i < spacePoints.size(); ++i) {
      if (binOf[i] != kNoBin) {
        order[next[binOf[i]]++] = {spacePoints[i].phi, i};
      }
    }
  }

  m_positions.reserve(nNodes);
  m_spacePointIndex.reserve(nNodes);
  m_layers.reserve(nNodes);
  m_params.reserve(nNodes);
  if (nStrips > 0) {
    m_stripIndex.assign(nNodes, kNoStrip);
    m_strips.reserve(nStrips);
  }

  std::vector<Item> scratch;
  std::vector<std::uint32_t> buckets;
  for (std::uint32_t bin = 0; bin < m_etaBins.size(); ++bin) {
    GbtsEtaBinInfo& binInfo = m_etaBins[bin];
    binInfo.nodes = {binBegin[bin], binBegin[bin + 1]};
    if (binInfo.empty()) {
      continue;
    }

    const std::span<Item> binOrder = std::span(order).subspan(
        binBegin[bin], binBegin[bin + 1] - binBegin[bin]);

    // Sort by phi, then z and r. Identical positions keep the input order.
    const auto keyOf = [](const Item& item) { return item.first; };
    const auto byPosition = [&spacePoints](const Item& a, const Item& b) {
      const GbtsSpacePoint& spA = spacePoints[a.second];
      const GbtsSpacePoint& spB = spacePoints[b.second];
      return std::tie(spA.z, spA.r) < std::tie(spB.z, spB.r);
    };
    Acts::detail::ensureSortByKeyBuffers(binOrder, scratch, buckets);
    Acts::detail::sortByKey(binOrder, std::span(scratch), std::span(buckets),
                            keyOf, byPosition);

    // every node in a bin is on the same layer, so any of them will do
    const GbtsLayerDescription& layer =
        geometry.layerDescription(spacePoints[binOrder.front().second].layer);
    binInfo.barrelOrder = layer.barrelOrder;
    binInfo.type = layer.type;
    binInfo.technology = layer.technology;

    for (const auto& [phi, i] : binOrder) {
      const GbtsSpacePoint& sp = spacePoints[i];

      // A strip pair on a pixel layer is never read: the graph builder takes
      // the strip path per bin.
      if (sp.strip != nullptr &&
          layer.technology == GbtsLayerTechnology::Strip) {
        m_stripIndex[numberOfNodes()] =
            static_cast<std::uint32_t>(m_strips.size());
        // Derived once here rather than once per pair in the graph: it is six
        // cross products and a node takes part in many pairs.
        m_strips.push_back(
            Acts::detail::deriveOuterStripSpacePointCalibrationDetails(
                *sp.strip));
      }

      m_positions.push_back({sp.x, sp.y, sp.z, sp.r});
      m_spacePointIndex.push_back(sp.index);
      m_layers.push_back(sp.layer);

      // minTau and maxTau keep their "do not cut" defaults unless the lookup
      // table narrows them
      GbtsNodeParams params{.phi = phi, .r = sp.r, .z = sp.z};
      if (config.enabled) {
        applyTauCuts(config, layer, sp, params);
      }
      m_params.push_back(params);

      binInfo.minRadius = std::min(binInfo.minRadius, sp.r);
      binInfo.maxRadius = std::max(binInfo.maxRadius, sp.r);
      binInfo.minZ = std::min(binInfo.minZ, sp.z);
      binInfo.maxZ = std::max(binInfo.maxZ, sp.z);
    }
  }
}

}  // namespace Acts::Experimental::detail
