// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsGeometry.hpp"

#include "Acts/Utilities/MathHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <iterator>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Acts::Experimental::detail {

float GbtsLayer::LayerPoint::eta() const {
  const float t = z / r;
  return -std::log(fastHypot(1, t) - t);
}

GbtsLayer::LayerPoint GbtsLayer::pointAt(const float bound) const {
  const GbtsLayerDescription& d = m_layerDescription;
  const float ref =
      d.refCoord + d.slope * (bound - 0.5f * (d.minBound + d.maxBound));
  if (d.type == GbtsLayerType::Barrel) {
    return {ref, bound};
  }
  return {bound, ref};
}

float GbtsLayer::boundAt(const float eta) const {
  const GbtsLayerDescription& d = m_layerDescription;
  const float sh = std::sinh(eta);
  // reference coordinate the line would have at boundary coordinate zero
  const float ref0 = d.refCoord - d.slope * 0.5f * (d.minBound + d.maxBound);
  if (d.type == GbtsLayerType::Barrel) {
    // r = ref0 + slope * z and z = r * sinh(eta)
    return ref0 * sh / (1.f - d.slope * sh);
  }
  // z = ref0 + slope * r and z = r * sinh(eta)
  return ref0 / (sh - d.slope);
}

GbtsLayer::GbtsLayer(const GbtsLayerDescription& layerDescription,
                     const float etaBinWidth, const std::uint32_t bin0)
    : m_layerDescription(layerDescription) {
  if (m_layerDescription.type != GbtsLayerType::Barrel &&
      m_layerDescription.type != GbtsLayerType::Endcap) {
    throw std::runtime_error("invalid layer type");
  }

  const float eta1 = pointAt(m_layerDescription.minBound).eta();
  const float eta2 = pointAt(m_layerDescription.maxBound).eta();

  // increasing them slightly to avoid range_check exceptions
  const auto minEta = static_cast<float>(std::min(eta1, eta2) - 1e-6);
  const auto maxEta = static_cast<float>(std::max(eta1, eta2) + 1e-6);

  const float deltaEta = maxEta - minEta;

  // a layer thinner than one bin width keeps a single bin spanning it
  std::uint32_t numBins = 1;
  if (deltaEta >= etaBinWidth) {
    numBins = static_cast<std::uint32_t>(deltaEta / etaBinWidth);
    if (deltaEta - etaBinWidth * numBins > 0.5f * etaBinWidth) {
      ++numBins;
    }
  }

  m_binning = {bin0, numBins, minEta, deltaEta / static_cast<float>(numBins)};

  if (numBins == 1) {
    // the single bin spans the layer, so it takes the layer's own bounds
    m_minBinCoord.push_back(m_layerDescription.minBound);
    m_maxBinCoord.push_back(m_layerDescription.maxBound);
    return;
  }

  float eta = minEta + 0.5f * m_binning.etaBinWidth;

  for (std::uint32_t i = 0; i < numBins; ++i) {
    // for the positive endcap larger eta corresponds to smaller radius
    const float c1 = boundAt(eta - 0.5f * m_binning.etaBinWidth);
    const float c2 = boundAt(eta + 0.5f * m_binning.etaBinWidth);
    m_minBinCoord.push_back(std::min(c1, c2));
    m_maxBinCoord.push_back(std::max(c1, c2));

    eta += m_binning.etaBinWidth;
  }
}

std::array<float, 2> GbtsLayer::binPoint(const std::uint32_t localBin,
                                         const float fraction) const {
  const float minCoord = m_minBinCoord.at(localBin);
  const LayerPoint point =
      pointAt(minCoord + fraction * (m_maxBinCoord.at(localBin) - minCoord));
  return {point.r, point.z};
}

bool GbtsLayer::checkCompatibility(const GbtsLayer& otherLayer,
                                   const std::uint32_t b1,
                                   const std::uint32_t b2, const float minZ0,
                                   const float maxZ0) const {
  const std::array<LayerPoint, 2> ends1 = {pointAt(m_minBinCoord.at(b1)),
                                           pointAt(m_maxBinCoord.at(b1))};
  std::array<LayerPoint, 2> ends2 = {
      otherLayer.pointAt(otherLayer.m_minBinCoord.at(b2)),
      otherLayer.pointAt(otherLayer.m_maxBinCoord.at(b2))};

  if (this == &otherLayer) {
    // same layer link: the outer point is a layer thickness further out
    for (LayerPoint& p : ends2) {
      if (m_layerDescription.type == GbtsLayerType::Barrel) {
        p.r += m_layerDescription.layerThickness;
      } else {
        p.z += std::copysign(m_layerDescription.layerThickness, p.z);
      }
    }
  }

  constexpr float inf = std::numeric_limits<float>::infinity();
  float z0Min = inf;
  float z0Max = -inf;
  bool outwards = false;

  for (const LayerPoint& p1 : ends1) {
    for (const LayerPoint& p2 : ends2) {
      const float dr = p2.r - p1.r;
      const float dz = p2.z - p1.z;
      if (dr <= 0) {
        // pole in between: z0 diverges with the sign of z1 - z2
        if (dz >= 0) {
          z0Min = -inf;
        }
        if (dz <= 0) {
          z0Max = inf;
        }
        continue;
      }
      outwards = true;
      const float z0 = p1.z - p1.r * dz / dr;
      z0Min = std::min(z0Min, z0);
      z0Max = std::max(z0Max, z0);
    }
  }

  if (!outwards) {
    return false;
  }

  return !(z0Max < minZ0 || z0Min > maxZ0);
}

std::uint32_t GbtsLayer::getEtaBin(const float zh, const float rh) const {
  if (m_binning.numBins == 1) {
    return m_binning.firstBin;
  }

  const float t1 = zh / rh;
  const float eta = -std::log(fastHypot(1, t1) - t1);

  // signed: eta below the layer's range truncates negative, before the clamp
  const auto rawIdx = static_cast<std::int32_t>((eta - m_binning.minEta) /
                                                m_binning.etaBinWidth);
  const auto idx = static_cast<std::uint32_t>(std::clamp<std::int32_t>(
      rawIdx, 0, static_cast<std::int32_t>(m_binning.numBins) - 1));

  // index in the global storage
  return m_binning.firstBin + idx;
}

}  // namespace Acts::Experimental::detail

namespace Acts::Experimental {

namespace {
// key: bin. value: (outgoing, incoming) bins it connects to.
using BinConnections =
    std::unordered_map<std::uint32_t, std::pair<std::vector<std::uint32_t>,
                                                std::vector<GbtsBinLink>>>;

// Fill in the inside-out pixel barrel order where the layers leave it unset.
std::vector<GbtsLayerDescription> orderPixelBarrel(
    std::span<const GbtsLayerDescription> layerDescriptions) {
  std::vector<GbtsLayerDescription> layers(layerDescriptions.begin(),
                                           layerDescriptions.end());

  std::vector<GbtsLayerDescription*> pixelBarrel;
  for (GbtsLayerDescription& layer : layers) {
    if (layer.type == GbtsLayerType::Barrel &&
        layer.technology == GbtsLayerTechnology::Pixel) {
      pixelBarrel.push_back(&layer);
    }
  }

  const auto numOrdered = std::ranges::count_if(
      pixelBarrel,
      [](const GbtsLayerDescription* l) { return l->barrelOrder >= 0; });
  if (numOrdered == 0) {
    // ties broken by id so the result does not depend on the input order
    std::ranges::sort(pixelBarrel, {}, [](const GbtsLayerDescription* l) {
      return std::pair{l->refCoord, l->id};
    });
    for (std::size_t i = 0; i < pixelBarrel.size(); ++i) {
      pixelBarrel[i]->barrelOrder = static_cast<std::int32_t>(i);
    }
  } else if (numOrdered != std::ssize(pixelBarrel)) {
    throw std::invalid_argument(
        "GbtsGeometry: barrelOrder must be set on every pixel barrel layer or "
        "on none of them");
  }

  return layers;
}
}  // namespace

void assignAdaptiveTauRatioCuts(std::span<GbtsBinConnection> connections,
                                std::span<const GbtsLayerDescription> layers,
                                const GbtsAdaptiveTauRatioCuts& cuts) {
  std::unordered_map<GbtsExperimentLayerId, const GbtsLayerDescription*> byId;
  const std::vector<GbtsLayerDescription> ordered = orderPixelBarrel(layers);
  for (const GbtsLayerDescription& layer : ordered) {
    byId.emplace(layer.id, &layer);
  }
  const auto find = [&](GbtsExperimentLayerId id) {
    const auto it = byId.find(id);
    if (it == byId.end()) {
      throw std::invalid_argument(
          "assignAdaptiveTauRatioCuts: connection to an unknown layer");
    }
    return it->second;
  };

  for (GbtsBinConnection& connection : connections) {
    const GbtsLayerDescription* outer = find(connection.outer.layer);
    const GbtsLayerDescription* inner = find(connection.inner.layer);

    const bool outerInBarrel = outer->barrelOrder >= 0;
    const bool innerInBarrel = inner->barrelOrder >= 0;
    const bool skipsLayer = outerInBarrel && innerInBarrel &&
                            outer->barrelOrder - inner->barrelOrder != 1;
    const bool leavesBarrel = innerInBarrel && !outerInBarrel;
    const float strip = (outer->technology == GbtsLayerTechnology::Strip ||
                         inner->technology == GbtsLayerTechnology::Strip)
                            ? cuts.tauRatioCorrStrip
                            : 0.f;

    // leaving the barrel widens only the triplet that leaves after its middle
    connection.tauRatioCutInner =
        cuts.tauRatioCut + (skipsLayer ? cuts.tauRatioCorr : 0.f) + strip;
    connection.tauRatioCutOuter =
        cuts.tauRatioCut +
        (skipsLayer || leavesBarrel ? cuts.tauRatioCorr : 0.f) + strip;
  }
}

GbtsGeometry::GbtsGeometry(
    std::span<const GbtsLayerDescription> layerDescriptions,
    std::span<const GbtsBinConnection> binConnections, const float etaBinWidth,
    const GbtsZ0Range& z0Range, const Logger& logger)
    : m_etaBinWidth(etaBinWidth), m_z0Range(z0Range) {
  const float minZ0 = z0Range.min;
  const float maxZ0 = z0Range.max;

  // the innermost-layer cuts key on where a pixel barrel layer sits radially
  const std::vector<GbtsLayerDescription> layers =
      orderPixelBarrel(layerDescriptions);

  for (const GbtsLayerDescription& layer : layers) {
    const detail::GbtsLayer& pL = createLayer(layer, m_nEtaBins);
    m_nEtaBins += pL.binning().numBins;
  }

  // calculate bin pairs for graph edge building

  std::vector<const detail::GbtsLayer*> binLayerMap;
  binLayerMap.resize(m_nEtaBins);
  std::optional<std::uint32_t> lastBin1;

  for (const GbtsBinConnection& connection : binConnections) {
    if (connection.tauRatioCutInner < 0.f ||
        connection.tauRatioCutOuter < 0.f) {
      throw std::invalid_argument(
          "GbtsGeometry: bin connection with a negative tau ratio cut");
    }
    if (connection.minEdges < GbtsBinConnection::kSmallestMinEdges) {
      throw std::invalid_argument(
          "GbtsGeometry: bin connection with minEdges below " +
          std::to_string(GbtsBinConnection::kSmallestMinEdges));
    }

    const detail::GbtsLayer* pL1 = layerById(connection.inner.layer);  // n1
    const detail::GbtsLayer* pL2 = layerById(connection.outer.layer);  // n2
    if (pL1 == nullptr) {
      ACTS_WARNING("Skipping invalid inner layer " << connection.inner.layer);
      continue;
    }
    if (pL2 == nullptr) {
      ACTS_WARNING("Skipping invalid outer layer " << connection.outer.layer);
      continue;
    }

    // the bins of a side, all bins of its layer if it names none
    const auto binRange = [](const std::optional<std::uint32_t>& bin,
                             const detail::GbtsLayer& layer)
        -> std::pair<std::uint32_t, std::uint32_t> {
      if (bin.has_value()) {
        return {bin.value(), bin.value() + 1};
      }
      return {0, layer.binning().numBins};
    };
    const auto [firstB1, endB1] = binRange(connection.inner.bin, *pL1);
    const auto [firstB2, endB2] = binRange(connection.outer.bin, *pL2);
    if (endB1 > pL1->binning().numBins || endB2 > pL2->binning().numBins) {
      ACTS_WARNING("Skipping connection of bin "
                   << firstB2 << " of layer " << connection.outer.layer
                   << " to bin " << firstB1 << " of layer "
                   << connection.inner.layer
                   << ", which the layers do not have");
      continue;
    }

    for (std::uint32_t b1 = firstB1; b1 < endB1; ++b1) {
      for (std::uint32_t b2 = firstB2; b2 < endB2; ++b2) {
        if (!pL1->checkCompatibility(*pL2, b1, b2, minZ0, maxZ0)) {
          continue;
        }

        const std::uint32_t bin1Idx = pL1->binning().firstBin + b1;
        const std::uint32_t bin2Idx = pL2->binning().firstBin + b2;

        binLayerMap[bin1Idx] = pL1;
        binLayerMap[bin2Idx] = pL2;

        const GbtsBinLink link{.bin = bin2Idx,
                               .tauRatioCutInner = connection.tauRatioCutInner,
                               .tauRatioCutOuter = connection.tauRatioCutOuter,
                               .minEdges = connection.minEdges,
                               .magneticField = connection.magneticField,
                               .radLen = connection.radLen};

        if (bin1Idx != lastBin1) {
          // adding a new group
          m_binGroups.push_back({bin1Idx, {link}});
          lastBin1 = bin1Idx;
        } else {
          // extend the last group
          m_binGroups.back().links.push_back(link);
        }
      }
    }
  }
  // Order the bins in stages from the inside out: a stage takes the bins that
  // are the outer end of no pair left, and their pairs go with them.

  BinConnections binMap;

  // 1. create a map of bin-to-bin connections

  // initialize with empty links

  for (const GbtsBinGroup& group : m_binGroups) {
    const std::uint32_t bin1 = group.bin;
    // add to the map

    auto& bin1Links = binMap[bin1];

    for (const auto& bin2 : group.links) {
      auto& bin2Links = binMap[bin2.bin];

      bin1Links.second.push_back(bin2);  // incoming link bin1 <- bin2
      bin2Links.first.push_back(bin1);   // outgoing link bin2 -> bin1
    }
  }

  // copy bin map as original is still needed
  const BinConnections originalBinMap = binMap;

  // 2. find stages starting from the last one (i.e. bin1 with no outgoing
  // connections)

  // data for all stages
  std::vector<std::uint32_t> stageData;
  // defines the start and end of stage contents
  std::vector<std::size_t> stageOffsets;

  stageOffsets.push_back(0);

  std::vector<std::uint32_t> exitBins;
  while (!binMap.empty()) {
    exitBins.clear();

    // 2a. find all bins with zero outgoing links if
    // remaining links form an intra-layer link circle

    for (const auto& bl : binMap) {
      auto& binLinks = bl.second;
      auto& outLinks = binLinks.first;

      if (!outLinks.empty()) {
        const detail::GbtsLayer* layer1 = binLayerMap[bl.first];
        const bool isBarrel =
            layer1->layerDescription().type == GbtsLayerType::Barrel;
        // A bin will never have empty outLinks if it links back to itself.
        // The barrel can link its bins both ways. 1->2->1 will survive as a
        // pair, exit both together after all other outgoing links.
        // The endcap separates its bins in radius. Only a self link will
        // survive, exit it after all other outgoing links.
        const bool linkCircle =
            std::ranges::all_of(outLinks, [&](const std::uint32_t bin2) {
              return binLayerMap[bin2] == layer1 &&
                     (bin2 == bl.first || isBarrel);
            });
        if (!linkCircle) {
          continue;
        }
      }

      exitBins.push_back(bl.first);
    }

    // every bin left waits for another one: the connections have a cycle
    if (exitBins.empty()) {
      std::set<GbtsExperimentLayerId> cycleLayers;
      for (const auto& [bin, links] : binMap) {
        cycleLayers.insert(binLayerMap[bin]->layerDescription().id);
      }
      std::string message =
          "GbtsGeometry: the bin connections have a cycle, among layers";
      for (const GbtsExperimentLayerId id : cycleLayers) {
        message += " " + std::to_string(id);
      }
      throw std::invalid_argument(message);
    }

    // order exit bins (important for graph building)
    std::sort(exitBins.begin(), exitBins.end());

    // 2b. add a new stage: vector of bin1

    stageData.insert(stageData.end(), exitBins.begin(), exitBins.end());
    stageOffsets.push_back(stageData.size());

    // 2c. remove the links of the exit bins

    for (const std::uint32_t& bin1Key : exitBins) {
      auto p1 = binMap.find(bin1Key);
      if (p1 == binMap.end()) {
        continue;
      }
      auto& bin1Links = p1->second;

      for (const GbtsBinLink& bin2Link : bin1Links.second) {
        const auto p2 = binMap.find(bin2Link.bin);
        if (p2 == binMap.end()) {
          continue;
        }

        auto& binLinks = p2->second;
        std::vector<std::uint32_t>& links = binLinks.first;

        std::erase(links, bin1Key);
      }
    }

    // 2d. finally, remove all exit bin1s from the map

    for (auto bin1Key : exitBins) {
      binMap.erase(bin1Key);
    }
  }

  // 3. Refill binGroups with staged bin pair collections.

  m_binGroups.clear();

  // number of stages:
  const std::size_t nStages = stageOffsets.size() - 1;

  // reverse order filling
  for (std::size_t stageIndex = nStages; stageIndex-- > 0;) {
    const std::size_t begin = stageOffsets[stageIndex];
    const std::size_t end = stageOffsets[stageIndex + 1];

    for (std::size_t k = begin; k < end; ++k) {
      const std::uint32_t bin1Idx = stageData[k];

      const auto p = originalBinMap.find(bin1Idx);
      if (p == originalBinMap.end()) {
        continue;
      }

      const auto& binLists = p->second;

      // store the group
      m_binGroups.push_back({bin1Idx, binLists.second});
    }
  }

  // number the links
  for (GbtsBinGroup& group : m_binGroups) {
    group.firstLink = static_cast<std::uint32_t>(m_links.size());
    for (const GbtsBinLink& link : group.links) {
      m_links.push_back(&link);
    }
  }
}

std::uint32_t GbtsGeometry::etaBin(const GbtsLayerIndex idx, const float z,
                                   const float r) const {
  const detail::GbtsLayer& layer = layerByIndex(idx);
  return layer.getEtaBin(z, r) - layer.binning().firstBin;
}

std::optional<GbtsLayerIndex> GbtsGeometry::layerIndex(
    GbtsExperimentLayerId id) const {
  if (const auto it = m_layerFromUserIdMap.find(id);
      it != m_layerFromUserIdMap.end()) {
    return it->second;
  }
  return std::nullopt;
}

const detail::GbtsLayer* GbtsGeometry::layerById(
    GbtsExperimentLayerId id) const {
  if (const auto it = m_layerFromUserIdMap.find(id);
      it != m_layerFromUserIdMap.end()) {
    return &m_layers.at(it->second);
  }
  return nullptr;
}

const detail::GbtsLayer& GbtsGeometry::layerByIndex(GbtsLayerIndex idx) const {
  return m_layers.at(idx);
}

const detail::GbtsLayer& GbtsGeometry::layerByBin(
    const std::uint32_t bin) const {
  const auto layer = std::ranges::find_if(m_layers, [bin](const auto& l) {
    return bin >= l.binning().firstBin &&
           bin < l.binning().firstBin + l.binning().numBins;
  });
  if (layer == m_layers.end()) {
    throw std::out_of_range("GbtsGeometry: no layer has bin " +
                            std::to_string(bin));
  }
  return *layer;
}

std::vector<GbtsBinConnection> GbtsGeometry::binConnections() const {
  std::vector<GbtsBinConnection> connections;
  for (const GbtsBinGroup& group : m_binGroups) {
    const detail::GbtsLayer& inner = layerByBin(group.bin);
    for (const GbtsBinLink& link : group.links) {
      const detail::GbtsLayer& outer = layerByBin(link.bin);
      connections.push_back(
          {.outer = {.layer = outer.layerDescription().id,
                     .bin = link.bin - outer.binning().firstBin},
           .inner = {.layer = inner.layerDescription().id,
                     .bin = group.bin - inner.binning().firstBin},
           .tauRatioCutInner = link.tauRatioCutInner,
           .tauRatioCutOuter = link.tauRatioCutOuter,
           .minEdges = link.minEdges,
           .magneticField = link.magneticField,
           .radLen = link.radLen});
    }
  }
  return connections;
}

const detail::GbtsLayer& GbtsGeometry::createLayer(
    const GbtsLayerDescription& layerDescription, std::uint32_t bin0) {
  const auto layerIndex = static_cast<GbtsLayerIndex>(m_layers.size());
  detail::GbtsLayer& ref =
      m_layers.emplace_back(layerDescription, m_etaBinWidth, bin0);
  m_layerFromUserIdMap.try_emplace(layerDescription.id, layerIndex);
  return ref;
}

}  // namespace Acts::Experimental
