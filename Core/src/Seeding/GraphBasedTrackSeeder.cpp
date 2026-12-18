// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GraphBasedTrackSeeder.hpp"

#include "Acts/Seeding/GbtsChainQuality.hpp"
#include "Acts/Seeding/GbtsGraphBuilder.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace Acts::Experimental {

GraphBasedTrackSeeder::DerivedConfig::DerivedConfig(const Config& config)
    : Config(config) {
  phiSliceWidth = 2 * std::numbers::pi_v<float> / config.nMaxPhiSlice;
}

GraphBasedTrackSeeder::GraphBasedTrackSeeder(
    const DerivedConfig& config, std::shared_ptr<GbtsGeometry> geometry,
    std::unique_ptr<const Acts::Logger> logger)
    : GraphBasedTrackSeeder(config, std::move(geometry),
                            std::make_shared<const GbtsScoreQuality>(),
                            std::move(logger)) {}

GraphBasedTrackSeeder::GraphBasedTrackSeeder(
    const DerivedConfig& config, std::shared_ptr<GbtsGeometry> geometry,
    std::shared_ptr<const void> chainQuality,
    ExtractBestPathPerEdge extractBestPathPerEdge,
    std::unique_ptr<const Acts::Logger> logger)
    : m_cfg(config),
      m_chainQuality(std::move(chainQuality)),
      m_geometry(std::move(geometry)),
      m_logger(std::move(logger)),
      m_extractBestPathPerEdge(extractBestPathPerEdge) {
  if (m_chainQuality == nullptr) {
    throw std::invalid_argument("GraphBasedTrackSeeder: no chain quality");
  }
  if (m_cfg.useClusterWidthCuts && m_cfg.tauLookupTable.empty()) {
    throw std::invalid_argument(
        "GraphBasedTrackSeeder: the cluster width cuts need a tau lookup "
        "table");
  }

  if (m_geometry->binGroups().empty()) {
    return;
  }
  m_smallestMinSeedLevel = std::numeric_limits<std::uint8_t>::max();
  for (const GbtsBinGroup& group : m_geometry->binGroups()) {
    for (const GbtsBinLink& link : group.links) {
      if (link.minSeedLevel > m_cfg.maxChainLength) {
        throw std::invalid_argument(
            "GraphBasedTrackSeeder: bin connection with a minimum seed level "
            "above maxChainLength " +
            std::to_string(m_cfg.maxChainLength));
      }
      m_smallestMinSeedLevel =
          std::min(m_smallestMinSeedLevel, link.minSeedLevel);
    }
  }
}

GbtsNodeStorage GraphBasedTrackSeeder::makeNodeStorage() const {
  GbtsNodeStorage::Config config;
  config.useClusterWidthCuts = m_cfg.useClusterWidthCuts;
  config.maxEndcapClusterWidth = m_cfg.maxEndcapClusterWidth;
  config.moduleHalfLengthY = m_cfg.moduleHalfLengthY;
  config.moduleEdgeTolerance = m_cfg.moduleEdgeTolerance;
  config.phiSliceWidth = m_cfg.phiSliceWidth;
  config.phiIndexMargin = m_cfg.phiIndexMargin;
  config.tauLutBinWidth = m_cfg.tauLutBinWidth;

  return GbtsNodeStorage(config, m_geometry, m_cfg.tauLookupTable);
}

void GraphBasedTrackSeeder::createSeeds(
    const SpacePointContainer& spacePoints,
    const GbtsGraphBuilder& graphBuilder, const GbtsTrackingFilter& filter,
    const Options& options, SeedContainer& outputSeeds,
    detail::GbtsProfiler::Record* const profile) const {
  GbtsNodeStorage nodeStorage = makeNodeStorage();

  const auto layerColumn = spacePoints.column<GbtsLayerIndex>("gbtsLayerIndex");
  const auto clusterWidthColumn = spacePoints.column<float>("clusterWidth");
  const auto localPositionColumn = spacePoints.column<float>("localPositionY");

  nodeStorage.extend(spacePoints, layerColumn, clusterWidthColumn,
                     localPositionColumn);

  nodeStorage.finalize();

  createSeeds(nodeStorage, graphBuilder, filter, options, outputSeeds, nullptr,
              profile);
}

void GraphBasedTrackSeeder::createSeeds(
    GbtsNodeStorage& nodeStorage, const GbtsGraphBuilder& graphBuilder,
    const GbtsTrackingFilter& filter, const Options& options,
    SeedContainer& outputSeeds,
    std::vector<std::optional<GbtsSeedFit>>* outputFits,
    detail::GbtsProfiler::Record* const profile) const {
  ACTS_DEBUG("Loaded " << nodeStorage.numberOfNodes() << " graph nodes");

  // the records refer to each other by index, so a reused record starts empty
  if (profile != nullptr) {
    *profile = {};
  }

  GbtsGraph graph =
      graphBuilder.buildTheGraph(nodeStorage, options.bFieldInZ, profile);

  ACTS_DEBUG("Created graph with " << graph.edgeStorage.size() << " edges and "
                                   << graph.neighbours.size() << " edge links");

  if (graph.edgeStorage.empty() || graph.neighbours.empty()) {
    ACTS_WARNING("Missing edges or edge connections");
  }

  std::vector<OutputSeedProperties> vOutputSeeds;
  extractSeedsFromTheGraph(nodeStorage, graph, vOutputSeeds, filter,
                           outputFits != nullptr, profile);

  ACTS_DEBUG("GBTS created " << vOutputSeeds.size() << " seeds");
  if (vOutputSeeds.empty()) {
    ACTS_WARNING("No Seed Candidates");
  }

  // add to output seed container
  for (const auto& seed : vOutputSeeds) {
    auto newSeed = outputSeeds.createSeed();
    newSeed.assignSpacePointIndices(seed.spacePoints);
    newSeed.quality() = seed.seedQuality;
    if (outputFits != nullptr) {
      outputFits->push_back(seed.fit);
    }
  }
}

void GraphBasedTrackSeeder::extractSeedsFromTheGraph(
    const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
    std::vector<OutputSeedProperties>& vOutputSeeds,
    const GbtsTrackingFilter& filter, const bool withFits,
    detail::GbtsProfiler::Record* const profile) const {
  std::vector<SeedCandidateProperties> vSeedCandidates;

  std::vector<std::pair<float, std::uint32_t>> vArgSort;

  std::uint32_t seedCounter = 0;

  // profiling: a seed candidate and what became of it
  const auto recordCandidate =
      [&](const std::vector<SpacePointIndex>& nodes, const float quality,
          const detail::GbtsCandidateFate fate, const std::uint32_t nShared,
          const std::uint32_t nOuterHits, const std::int32_t sharedWith) {
        auto& candidate = profile->candidates.emplace_back();
        std::ranges::transform(nodes, std::back_inserter(candidate.spacePoints),
                               [&](const SpacePointIndex node) {
                                 return nodeStorage.spacePointIndex(node);
                               });
        candidate.quality = quality;
        candidate.fate = fate;
        candidate.nShared = nShared;
        candidate.nOuterHits = nOuterHits;
        candidate.shareThreshold = m_cfg.hitShareThreshold;
        candidate.sharedWith = sharedWith;
      };

  // the outer node of each edge too far out to head a path, by node index
  std::vector<std::uint8_t> outerHits(nodeStorage.numberOfNodes(), 0);

  // Turn the fitted path of every head edge into a seed candidate.
  for (const auto& [rs, edges, origSeedQuality] :
       (this->*m_extractBestPathPerEdge)(nodeStorage, graph, filter, outerHits,
                                         profile)) {
    std::vector<SpacePointIndex> vN;
    vN.reserve(edges.size() + 1);
    vN.push_back(graph.edgeStorage[edges.back()].n1);
    for (const std::uint32_t e : edges | std::views::reverse) {
      vN.push_back(graph.edgeStorage[e].n2);
    }

    vSeedCandidates.emplace_back(origSeedQuality, false, vN);

    if (withFits) {
      // filter state at the innermost node
      const SpacePointKalmanFilterParameters par =
          filter.m_filter.parameters(rs.filter);
      vSeedCandidates.back().fit =
          GbtsSeedFit{.position = par.position.cast<double>(),
                      // outwards: against the direction of the fit
                      .phi = std::atan2(-par.direction.y(), -par.direction.x()),
                      .cotTheta = par.cotTheta,
                      .qOverPt = par.qOverPt};
    }

    vArgSort.emplace_back(origSeedQuality, seedCounter);

    ++seedCounter;
  }

  // clone removal code goes below ...

  std::ranges::sort(vArgSort);

  // hit to track associations, indexed by graph node index
  std::vector<std::uint32_t> h2t(nodeStorage.numberOfNodes() + 1, 0);

  std::uint32_t trackId = 0;

  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second];
    ++trackId;

    // loop over space points indices
    for (const SpacePointIndex node : seed.nodes) {
      const std::uint32_t hitId = node + 1;

      const std::uint32_t tid = h2t[hitId];

      // unused hit or used by a lesser track
      if (tid == 0 || tid > trackId) {
        // overwrite
        h2t[hitId] = trackId;
      }
    }
  }

  std::uint32_t trackIdx = 0;

  // profiling: per candidate, the space points better ones own, its outer
  // hits, and the track id of the candidate owning most of the former, zero
  // for none
  struct Sharing {
    std::uint32_t nShared = 0;
    std::uint32_t nOuterHits = 0;
    std::uint32_t owner = 0;
  };
  std::vector<Sharing> sharing;
  using IdCount = std::pair<std::uint32_t, std::uint32_t>;
  std::vector<IdCount> owners;
  if (profile != nullptr) {
    sharing.resize(vSeedCandidates.size());
  }

  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second].nodes;

    const auto nTotal = static_cast<std::uint32_t>(seed.size());

    std::uint32_t nOther = 0;
    [[maybe_unused]] std::uint32_t nOuterHits = 0;

    trackId = trackIdx + 1;

    ++trackIdx;

    if (profile != nullptr) {
      owners.clear();
    }

    for (const SpacePointIndex node : seed) {
      const std::uint32_t hitId = node + 1;

      const std::uint32_t tid = h2t[hitId];

      // a hit further out than any path's head counts twice; others count
      // once where a better candidate took them
      if (outerHits[node] != 0) {
        nOther += 2;
        if (profile != nullptr) {
          ++nOuterHits;
        }
      } else if (tid != trackId) {
        nOther++;
        if (profile != nullptr) {
          auto it = std::ranges::find(owners, tid, &IdCount::first);
          if (it == owners.end()) {
            owners.emplace_back(tid, 1);
          } else {
            ++it->second;
          }
        }
      }
    }

    if (profile != nullptr) {
      std::uint32_t owner = 0;
      std::uint32_t nOwned = 0;
      for (const auto& [tid, n] : owners) {
        if (n > nOwned || (n == nOwned && tid < owner)) {
          owner = tid;
          nOwned = n;
        }
      }
      sharing[args.second] = {.nShared = nOther - 2 * nOuterHits,
                              .nOuterHits = nOuterHits,
                              .owner = owner};
    }

    if (nOther > m_cfg.hitShareThreshold * nTotal) {
      // reject
      vSeedCandidates[args.second].isClone = true;  // reject
    }
  }
  vOutputSeeds.reserve(vSeedCandidates.size());

  if (profile != nullptr) {
    // the candidates go in in the order of vSeedCandidates; a track id is one
    // past the position in vArgSort
    for (std::size_t k = 0; k < vSeedCandidates.size(); ++k) {
      const SeedCandidateProperties& seed = vSeedCandidates[k];
      const auto [nShared, nOuterHits, owner] = sharing[k];
      const std::int32_t sharedWith =
          owner == 0 ? -1
                     : static_cast<std::int32_t>(vArgSort[owner - 1].second);
      using Fate = detail::GbtsCandidateFate;
      recordCandidate(seed.nodes, seed.seedQuality,
                      seed.isClone ? Fate::Clone : Fate::Seed, nShared,
                      nOuterHits, sharedWith);
    }
  }

  // drop the clones
  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second];

    if (seed.isClone) {
      continue;  // identified as a clone of a better candidate
    }

    std::vector<std::uint32_t> vSpIdx;
    vSpIdx.reserve(seed.nodes.size());
    for (const SpacePointIndex node : seed.nodes) {
      vSpIdx.push_back(nodeStorage.spacePointIndex(node));
    }

    vOutputSeeds.emplace_back(seed.seedQuality, vSpIdx);
    vOutputSeeds.back().fit = seed.fit;
  }
}

}  // namespace Acts::Experimental
