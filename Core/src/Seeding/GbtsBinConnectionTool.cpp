// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsBinConnectionTool.hpp"

#include "Acts/Definitions/Units.hpp"

#include <cmath>
#include <set>
#include <stdexcept>
#include <utility>

namespace Acts::Experimental {

GbtsBinConnectionTool::GbtsBinConnectionTool(
    const Config& config, std::shared_ptr<const GbtsGeometry> geometry,
    std::unique_ptr<const Logger> logger)
    : m_cfg(config),
      m_geometry(std::move(geometry)),
      m_logger(std::move(logger)) {
  if (m_geometry == nullptr) {
    throw std::invalid_argument("Missing GBTS geometry of the bins");
  }
}

void GbtsBinConnectionTool::addTrack(std::span<const GbtsLayerBin> track) {
  if (track.size() < 2) {
    ACTS_WARNING("Track only has one measurement, skipping");
    return;
  }

  // update map with track bin transitions
  for (std::uint32_t id = 0; id + 1 < track.size(); id++) {
    const GbtsLayerBin& bin1 = track[id];
    const GbtsLayerBin& bin2 = track[id + 1];

    if (bin1.layer == bin2.layer) {
      ACTS_WARNING("Track transitions between same layer, skipping");

      continue;
    }

    m_binPairs[{bin1, bin2}] += 1;
  }

  m_totalTracks++;
}

std::vector<GbtsBinConnection> GbtsBinConnectionTool::createConnectionTable()
    const {
  if (m_totalTracks == 0) {
    throw std::runtime_error(
        "Warning: no tracks were added when creating connection table");
  }

  // obtain total transitions out of each inner bin (used as denominator of
  // probability)
  std::map<GbtsLayerBin, std::uint32_t> binTotals;
  for (const auto& [binPair, nTransitions] : m_binPairs) {
    binTotals[binPair.first] += nTransitions;
  }

  // find transitions that pass probability cut and add to temp container
  std::set<std::pair<GbtsLayerBin, GbtsLayerBin>> tempPairs;
  for (const auto& [binPair, nTransitions] : m_binPairs) {
    const float probability = static_cast<float>(nTransitions) /
                              static_cast<float>(binTotals.at(binPair.first));

    const bool passCut = probability >= m_cfg.probThreshold;

    if (passCut) {
      tempPairs.emplace(binPair);
    }
  }

  // if symmetrizing connection table, add transitions that mirror found ones
  if (m_cfg.doSymmetrization) {
    const auto trainedPairs = tempPairs;
    for (const auto& [bin1, bin2] : trainedPairs) {
      // find the z-mirrored bins
      const auto mirroredBin1 = mirroredBin(bin1);
      const auto mirroredBin2 = mirroredBin(bin2);

      if (!mirroredBin1 || !mirroredBin2) {
        ACTS_WARNING("Cannot find z-mirrored bin, skipping");
        continue;
      }

      // the set keeps a mirrored pair only once
      tempPairs.emplace(mirroredBin1.value(), mirroredBin2.value());
    }
  }

  // the transitions are inward -> outward, the connections outward -> inward
  std::vector<GbtsBinConnection> connections;
  connections.reserve(tempPairs.size());
  for (const auto& [inner, outer] : tempPairs) {
    connections.push_back({.outer = outer, .inner = inner});
  }
  return connections;
}

std::optional<GbtsLayerIndex> GbtsBinConnectionTool::mirroredLayer(
    const GbtsLayerIndex layer) const {
  // above the rounding of the mean module position of a layer
  constexpr float tolerance = 1.f * UnitConstants::mm;
  const auto isClose = [](const float a, const float b) {
    return std::abs(a - b) < tolerance;
  };

  const GbtsLayerDescription& d = m_geometry->layerDescription(layer);

  for (std::uint32_t i = 0; i < m_geometry->numLayers(); ++i) {
    const auto index = static_cast<GbtsLayerIndex>(i);
    const GbtsLayerDescription& m = m_geometry->layerDescription(index);
    if (m.type != d.type || m.technology != d.technology) {
      continue;
    }

    // a barrel layer runs along z at a radius, an endcap layer along r at a z
    const bool isMirrored = d.type == GbtsLayerType::Barrel
                                ? isClose(m.refCoord, d.refCoord) &&
                                      isClose(m.minBound, -d.maxBound) &&
                                      isClose(m.maxBound, -d.minBound)
                                : isClose(m.refCoord, -d.refCoord) &&
                                      isClose(m.minBound, d.minBound) &&
                                      isClose(m.maxBound, d.maxBound);
    if (isMirrored) {
      return index;
    }
  }

  return std::nullopt;
}

std::optional<GbtsLayerBin> GbtsBinConnectionTool::mirroredBin(
    const GbtsLayerBin& bin) const {
  const auto layerIndex = m_geometry->layerIndex(bin.layer);
  if (!layerIndex.has_value()) {
    return std::nullopt;
  }
  const auto mirrorIndex = mirroredLayer(*layerIndex);
  if (!mirrorIndex.has_value()) {
    return std::nullopt;
  }

  // a mirrored layer has its bins in the opposite eta order
  const std::uint32_t numBins = m_geometry->layerBinning(*layerIndex).numBins;
  if (m_geometry->layerBinning(*mirrorIndex).numBins != numBins ||
      bin.bin.value() >= numBins) {
    return std::nullopt;
  }

  return GbtsLayerBin{.layer = m_geometry->layerDescription(*mirrorIndex).id,
                      .bin = numBins - 1 - bin.bin.value()};
}

}  // namespace Acts::Experimental
