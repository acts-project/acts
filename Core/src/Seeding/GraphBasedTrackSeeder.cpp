// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GraphBasedTrackSeeder.hpp"

#include "Acts/Seeding/GbtsGraphBuilder.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <numbers>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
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
    : m_cfg(config),
      m_geometry(std::move(geometry)),
      m_logger(std::move(logger)) {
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

void GraphBasedTrackSeeder::createSeeds(const SpacePointContainer& spacePoints,
                                        const GbtsRoiDescriptor& roi,
                                        const GbtsGraphBuilder& graphBuilder,
                                        const GbtsTrackingFilter& filter,
                                        const Options& options,
                                        SeedContainer& outputSeeds) const {
  GbtsNodeStorage nodeStorage = makeNodeStorage();

  const auto layerColumn = spacePoints.column<GbtsLayerIndex>("gbtsLayerIndex");
  const auto clusterWidthColumn = spacePoints.column<float>("clusterWidth");
  const auto localPositionColumn = spacePoints.column<float>("localPositionY");

  nodeStorage.extend(spacePoints, layerColumn, clusterWidthColumn,
                     localPositionColumn);

  nodeStorage.finalize();

  createSeeds(nodeStorage, roi, graphBuilder, filter, options, outputSeeds);
}

void GraphBasedTrackSeeder::createSeeds(
    GbtsNodeStorage& nodeStorage, const GbtsRoiDescriptor& roi,
    const GbtsGraphBuilder& graphBuilder, const GbtsTrackingFilter& filter,
    const Options& options, SeedContainer& outputSeeds,
    std::vector<std::optional<GbtsSeedFit>>* outputFits) const {
  ACTS_DEBUG("Loaded " << nodeStorage.numberOfNodes() << " graph nodes");

  GbtsGraph graph =
      graphBuilder.buildTheGraph(roi, nodeStorage, options.bFieldInZ);

  ACTS_DEBUG("Created graph with " << graph.edgeStorage.size() << " edges and "
                                   << graph.neighbours.size() << " edge links");

  if (graph.edgeStorage.empty() || graph.neighbours.empty()) {
    ACTS_WARNING("Missing edges or edge connections");
  }

  std::vector<OutputSeedProperties> vOutputSeeds;
  extractSeedsFromTheGraph(nodeStorage, graph, vOutputSeeds, filter,
                           outputFits != nullptr);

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
    const GbtsTrackingFilter& filter, const bool withFits) const {
  const detail::GbtsNodeView nodeView = nodeStorage.nodeView();

  std::vector<SeedCandidateProperties> vSeedCandidates;

  std::vector<std::pair<float, std::uint32_t>> vArgSort;

  std::uint32_t seedCounter = 0;

  // the outer node of each edge too far out to head a path, by node index
  std::vector<std::uint8_t> outerHits(nodeStorage.numberOfNodes(), 0);

  // Turn the fitted path of every head edge into a seed candidate.
  for (const auto& [rs, edges] :
       extractBestPathPerEdge(nodeView, graph, filter, outerHits)) {
    std::vector<SpacePointIndex> vN;
    vN.reserve(edges.size() + 1);
    vN.push_back(graph.edgeStorage[edges.back()].n1);
    for (const std::uint32_t e : edges | std::views::reverse) {
      vN.push_back(graph.edgeStorage[e].n2);
    }

    const auto origSeedSize = static_cast<std::uint32_t>(vN.size());

    const float origSeedQuality = -rs.score / origSeedSize;

    vSeedCandidates.emplace_back(origSeedQuality, false, vN);

    if (withFits) {
      // filter state at the innermost node, in the frame of the head edge
      const auto [x, y] =
          rs.edgeFrame.transformToGlobal(rs.edgeFrameX, rs.transverse[0]);
      // (cos(phi), sin(phi))
      const auto [directionX, directionY] = rs.edgeFrame.transformToGlobal(
          std::sqrt(1 - rs.transverse[1] * rs.transverse[1]), rs.transverse[1]);
      vSeedCandidates.back().fit =
          GbtsSeedFit{.position = Vector3(x, y, rs.longitudinal[0]),
                      // outwards: against the direction of the state
                      .phi = std::atan2(-directionY, -directionX),
                      .cotTheta = rs.longitudinal[1],
                      .qOverPt = rs.transverse[2]};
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

  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second].nodes;

    const auto nTotal = static_cast<std::uint32_t>(seed.size());

    std::uint32_t nOther = 0;

    trackId = trackIdx + 1;

    ++trackIdx;

    for (const SpacePointIndex node : seed) {
      const std::uint32_t hitId = node + 1;

      const std::uint32_t tid = h2t[hitId];

      // a hit further out than any path's head counts twice; others count
      // once where a better candidate took them
      if (outerHits[node] != 0) {
        nOther += 2;
      } else if (tid != trackId) {
        nOther++;
      }
    }

    if (nOther > m_cfg.hitShareThreshold * nTotal) {
      // reject
      vSeedCandidates[args.second].isClone = true;  // reject
    }
  }
  vOutputSeeds.reserve(vSeedCandidates.size());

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

std::vector<GraphBasedTrackSeeder::FittedPath>
GraphBasedTrackSeeder::extractBestPathPerEdge(
    const detail::GbtsNodeView& nodeView, const GbtsGraph& graph,
    const GbtsTrackingFilter& filter,
    std::vector<std::uint8_t>& outerHits) const {
  const std::vector<GbtsEdge>& edgeStorage = graph.edgeStorage;
  const auto nEdges = static_cast<std::uint32_t>(edgeStorage.size());
  const auto maxLength = static_cast<std::uint32_t>(m_cfg.maxChainLength);

  // The edges that hold a neighbour, in order. Any other edge ends every chain
  // it is in, so it settles nothing below and heads no path of more than one
  // edge, which makes no seed.
  std::vector<std::uint32_t> linkedEdges;
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    if (!graph.innerNeighbours(e).empty()) {
      linkedEdges.push_back(e);
    }
  }

  // The level of an edge is the length of the longest chain of edges going
  // outwards from it. The inner neighbours of an edge are created after it, so
  // one pass in edge order settles it. Edges in chains longer than `maxLength`
  // stay above it and are left out.
  std::vector<std::uint32_t> level(nEdges, 1);
  for (const std::uint32_t e : linkedEdges) {
    const std::uint32_t next = std::min(level[e] + 1, maxLength + 1);
    for (const std::uint32_t inner : graph.innerNeighbours(e)) {
      std::uint32_t& innerLevel = level[inner];
      innerLevel = std::max(innerLevel, next);
    }
  }

  // The most edges on a chain from an edge inwards to a root, the edge
  // included, stepping one level up at a time; zero for an edge left out.
  // The edges further in come later, so one pass backwards settles it.
  std::vector<std::uint32_t> edgesToRoot(nEdges);
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    edgesToRoot[e] = level[e] <= maxLength ? 1 : 0;
  }
  for (const std::uint32_t e : linkedEdges | std::views::reverse) {
    if (level[e] > maxLength) {
      continue;
    }
    // A root has no settled edge further in exactly one level up: an edge
    // further in with a longer chain outwards elsewhere does not end the chain
    const std::uint32_t nextLevel = level[e] + 1;
    std::uint32_t length = 1;
    if (nextLevel <= maxLength) {
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (level[inner] == nextLevel) {
          length = std::max(length, edgesToRoot[inner] + 1);
        }
      }
    }
    edgesToRoot[e] = length;
  }

  // From every edge, search all paths inwards to a root, fitting on the way.
  // The complete path with the best score per space point is the candidate
  // of the edge.
  std::vector<FittedPath> candidates;
  // the shortest chain any root completes, which bounds the search
  const std::uint32_t minLength = m_smallestMinSeedLevel;
  std::vector<std::uint32_t> path;
  std::vector<std::uint32_t> bestPath;
  float bestQuality = 0;
  detail::GbtsEdgeState bestState;

  const auto search = [&](const auto& self, const std::uint32_t e,
                          const detail::GbtsEdgeState& state) -> void {
    path.push_back(e);
    // every step goes one level up, so the depth is bounded by `maxLength`
    assert(path.size() <= maxLength);

    if (edgesToRoot[e] == 1) {
      // a root completes the chain
      const float quality = -state.score / static_cast<float>(path.size() + 1);
      // |q/pT| * postFitQOverPtFactor > maxQOverPt
      const bool postFitQOverPtCut =
          m_cfg.postFitQOverPtFactor > 0 &&
          std::abs(state.transverse[2]) * m_cfg.postFitQOverPtFactor >
              filter.m_maxQOverPt;
      if (!postFitQOverPtCut && path.size() >= edgeStorage[e].minSeedLevel &&
          quality < bestQuality) {
        bestQuality = quality;
        bestState = state;
        bestPath = path;
      }
    } else {
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (level[inner] != level[e] + 1 ||
            path.size() + edgesToRoot[inner] < minLength) {
          continue;
        }
        // A hit adds at most `addHit` to the score and at most
        // `edgesToRoot[inner]` hits are left, so no path through this edge can
        // beat the best one found if even the longest cannot. A shorter one
        // scores no better per point, as the best scores under `addHit` each.
        if (!bestPath.empty()) {
          const float maxScore =
              state.score +
              static_cast<float>(edgesToRoot[inner]) * filter.m_cfg.addHit;
          const float bestScore =
              -bestQuality *
              static_cast<float>(path.size() + edgesToRoot[inner] + 1);
          if (maxScore <= bestScore) {
            continue;
          }
        }
        detail::GbtsEdgeState innerState = state;
        if (filter.update(nodeView, edgeStorage[inner], innerState)) {
          self(self, inner, innerState);
        }
      }
    }

    path.pop_back();
  };

  // Every edge of a chain heading a path would fit the chain once per edge, so
  // only `maxHeadsPerChain` edges from either of its ends do.
  for (const std::uint32_t head : linkedEdges) {
    const GbtsEdge& headEdge = edgeStorage[head];

    if (edgesToRoot[head] < minLength) {
      continue;
    }

    if (m_cfg.headsFromOutside) {
      if (level[head] > m_cfg.maxHeadsPerChain) {
        continue;
      }
    } else if (edgesToRoot[head] - minLength >= m_cfg.maxHeadsPerChain) {
      // The hits further out belong to the seed made from that chain's inner
      // hits: a shorter chain through them is its clone, as if it had taken
      // them, and counted twice, as the chain itself would have taken its
      // neighbours.
      outerHits[headEdge.n2] = 1;
      continue;
    }

    detail::GbtsEdgeState state;
    state.initialize(headEdge, nodeView, filter.m_cfg.initialVarianceTransverse,
                     filter.m_cfg.initialVarianceLongitudinal);
    if (!filter.update(nodeView, headEdge, state)) {
      continue;
    }

    bestQuality = std::numeric_limits<float>::max();
    bestPath.clear();
    search(search, head, state);
    if (bestPath.empty()) {
      continue;
    }

    candidates.emplace_back(bestState, bestPath);
  }

  return candidates;
}

}  // namespace Acts::Experimental
