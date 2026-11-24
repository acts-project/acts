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
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iterator>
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
    std::unique_ptr<const Acts::Logger> logger,
    std::shared_ptr<GbtsProfiler> profiler)
    : m_cfg(config),
      m_geometry(std::move(geometry)),
      m_logger(std::move(logger)),
      m_profiler(std::move(profiler)) {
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
            "GraphBasedTrackSeeder: layer connection with a minimum seed level "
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
  config.recordRejected = m_profiler != nullptr;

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

  // filled locally and handed over at the end, so that concurrent calls do not
  // share it
  std::optional<GbtsProfiler::Event> profileEvent;
  GbtsProfiler::Event* profile = nullptr;
  if (m_profiler != nullptr) {
    profile = &profileEvent.emplace();
    profile->rejectedNodes = std::move(nodeStorage.m_rejectedNodes);
  }

  GbtsGraph graph =
      graphBuilder.buildTheGraph(roi, nodeStorage, options.bFieldInZ, profile);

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

  if (profile != nullptr) {
    m_profiler->add(std::move(*profile));
  }
}

void GraphBasedTrackSeeder::extractSeedsFromTheGraph(
    const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
    std::vector<OutputSeedProperties>& vOutputSeeds,
    const GbtsTrackingFilter& filter, const bool withFits,
    GbtsProfiler::Event* const profile) const {
  const detail::GbtsNodeView nodeView = nodeStorage.nodeView();

  std::vector<SeedCandidateProperties> vSeedCandidates;

  std::vector<std::pair<float, std::uint32_t>> vArgSort;

  std::uint32_t seedCounter = 0;

  // profiling: a seed candidate and what became of it
  const auto recordCandidate =
      [&](const std::vector<SpacePointIndex>& nodes, const float quality,
          const detail::GbtsCandidateFate fate, const std::uint32_t nShared = 0,
          const float shareThreshold = 0.f,
          const std::int32_t sharedWith = -1) {
        auto& candidate = profile->candidates.emplace_back();
        std::ranges::transform(nodes, std::back_inserter(candidate.spacePoints),
                               [&](const SpacePointIndex node) {
                                 return nodeStorage.spacePointIndex(node);
                               });
        candidate.quality = quality;
        candidate.fate = fate;
        candidate.nShared = nShared;
        candidate.shareThreshold = shareThreshold;
        candidate.sharedWith = sharedWith;
      };

  // Turn the fitted path of every head edge into a seed candidate.
  for (const auto& [rs, edges] :
       extractBestPathPerEdge(nodeStorage, graph, filter, profile)) {
    const detail::GbtsEdge& head = graph.edgeStorage[edges.front()];
    const float seedAbsEta = std::abs(-std::log(head.p[0]));

    std::vector<SpacePointIndex> vN;
    vN.reserve(edges.size() + 1);
    vN.push_back(graph.edgeStorage[edges.back()].n1);
    for (const std::uint32_t e : edges | std::views::reverse) {
      vN.push_back(graph.edgeStorage[e].n2);
    }

    const auto origSeedSize = static_cast<std::uint32_t>(vN.size());

    const float origSeedQuality = -rs.j / origSeedSize;

    bool seedSplitFlag = (seedAbsEta < m_cfg.maxSeedSplitEta) &&
                         (origSeedSize >= m_cfg.minSplitSeedSize) &&
                         (origSeedSize <= m_cfg.maxSplitSeedSize);

    // split the seed by dropping spacepoints
    if (seedSplitFlag) {
      // 2. "drop-outs" and the original seed candidate
      std::array<std::array<SpacePointIndex, 3>, 3> triplets{};

      // triplet parameter estimate
      std::array<float, 3> invRads{};

      triplets[0] = {vN[0], vN[origSeedSize / 2], vN[origSeedSize - 1]};

      // all but the first one
      const std::vector<SpacePointIndex> dropOut1(vN.begin() + 1, vN.end());

      triplets[1] = {dropOut1[0], dropOut1[(origSeedSize - 1) / 2],
                     dropOut1[origSeedSize - 2]};

      std::vector<SpacePointIndex> dopOut2;

      dopOut2.reserve(origSeedSize - 1);

      for (std::uint32_t k = 0; k < origSeedSize; k++) {
        if (k == origSeedSize / 2) {
          continue;  // drop the middle SP in the original seed
        }

        dopOut2.emplace_back(vN[k]);
      }

      triplets[2] = {dopOut2[0], dopOut2[(origSeedSize - 1) / 2],
                     dopOut2[origSeedSize - 2]};

      for (std::uint32_t k = 0; k < invRads.size(); k++) {
        invRads[k] = estimateCurvature(nodeView, triplets[k]);
      }

      const std::array<float, 3> diffs = {std::abs(invRads[1] - invRads[0]),
                                          std::abs(invRads[2] - invRads[0]),
                                          std::abs(invRads[2] - invRads[1])};

      const bool confirmed = diffs[0] < m_cfg.maxInvRadDiff &&
                             diffs[1] < m_cfg.maxInvRadDiff &&
                             diffs[2] < m_cfg.maxInvRadDiff;

      if (confirmed) {
        seedSplitFlag = false;  // reset the flag
      }
    }

    vSeedCandidates.emplace_back(origSeedQuality, false, vN, seedSplitFlag);

    if (withFits) {
      // filter state at the innermost node, x' along the first edge (inwards)
      const double slope2 = 1. + static_cast<double>(rs.x[1]) * rs.x[1];
      vSeedCandidates.back().fit = GbtsSeedFit{
          .position = Vector3(rs.refX * rs.c - rs.x[0] * rs.s,
                              rs.refX * rs.s + rs.x[0] * rs.c, rs.y[0]),
          // outwards: along -x', with the slope of the state
          .phi = std::atan2(-rs.s - rs.c * rs.x[1], -rs.c + rs.s * rs.x[1]),
          .cotTheta = rs.y[1],
          .curvature = rs.x[2] / (slope2 * std::sqrt(slope2))};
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

  // profiling: per candidate, the space points better ones own and the track
  // id of the one owning most of them, zero for none
  using IdCount = std::pair<std::uint32_t, std::uint32_t>;
  std::vector<IdCount> shared;
  std::vector<IdCount> owners;
  if (profile != nullptr) {
    shared.assign(vSeedCandidates.size(), {0, 0});
  }

  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second].nodes;

    const auto nTotal = static_cast<std::uint32_t>(seed.size());

    std::uint32_t nOther = 0;

    trackId = trackIdx + 1;

    ++trackIdx;

    if (profile != nullptr) {
      owners.clear();
    }

    for (const SpacePointIndex node : seed) {
      const std::uint32_t hitId = node + 1;

      const std::uint32_t tid = h2t[hitId];

      // taken by a better candidate
      if (tid != trackId) {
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
      shared[args.second] = {nOther, owner};
    }

    if (nOther > m_cfg.hitShareThreshold * nTotal) {
      // reject
      vSeedCandidates[args.second].isClone = true;  // reject
    }
  }
  vOutputSeeds.reserve(vSeedCandidates.size());

  if (profile != nullptr) {
    // the candidates go in in the order of vSeedCandidates, after the ones
    // with too few space points; a track id is one past the position in
    // vArgSort
    const auto first = static_cast<std::int32_t>(profile->candidates.size());
    for (std::size_t k = 0; k < vSeedCandidates.size(); ++k) {
      const SeedCandidateProperties& seed = vSeedCandidates[k];
      const auto [nShared, owner] = shared[k];
      const std::int32_t sharedWith =
          owner == 0
              ? -1
              : first + static_cast<std::int32_t>(vArgSort[owner - 1].second);
      using enum detail::GbtsCandidateFate;
      recordCandidate(seed.nodes, seed.seedQuality,
                      seed.isClone            ? Clone
                      : seed.forSeedSplitting ? Split
                                              : Seed,
                      nShared, m_cfg.hitShareThreshold, sharedWith);
    }
  }

  // drop the clones and split seeds if need be

  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second];

    if (seed.isClone) {
      continue;  // identified as a clone of a better candidate
    }

    const auto& vN = seed.nodes;

    if (!seed.forSeedSplitting) {
      // add seed to output

      std::vector<std::uint32_t> vSpIdx;

      vSpIdx.resize(vN.size());

      for (std::uint32_t k = 0; k < vSpIdx.size(); k++) {
        vSpIdx[k] = nodeStorage.spacePointIndex(vN[k]);
      }

      vOutputSeeds.emplace_back(seed.seedQuality, vSpIdx);
      vOutputSeeds.back().fit = seed.fit;

      continue;
    }

    // seed split into "drop-out" seeds

    const auto seedSize = static_cast<std::uint32_t>(vN.size());

    const std::array<std::size_t, 2> indices2drop = {
        0, seedSize / 2ul};  // the first and the middle

    for (const auto& skipIdx : indices2drop) {
      std::vector<std::uint32_t> newSeed;

      newSeed.reserve(seedSize - 1);

      for (std::uint32_t k = 0; k < seedSize; k++) {
        if (k == skipIdx) {
          continue;
        }

        newSeed.emplace_back(nodeStorage.spacePointIndex(vN[k]));
      }

      vOutputSeeds.emplace_back(seed.seedQuality, newSeed);
    }
  }
}

std::vector<GraphBasedTrackSeeder::FittedPath>
GraphBasedTrackSeeder::extractBestPathPerEdge(
    const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
    const GbtsTrackingFilter& filter,
    GbtsProfiler::Event* const profile) const {
  return profile != nullptr ? extractBestPathPerEdgeImpl<true>(
                                  nodeStorage, graph, filter, profile)
                            : extractBestPathPerEdgeImpl<false>(
                                  nodeStorage, graph, filter, nullptr);
}

template <bool kProfile>
std::vector<GraphBasedTrackSeeder::FittedPath>
GraphBasedTrackSeeder::extractBestPathPerEdgeImpl(
    const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
    const GbtsTrackingFilter& filter,
    GbtsProfiler::Event* const profile) const {
  const detail::GbtsNodeView nodeView = nodeStorage.nodeView();
  const std::vector<detail::GbtsEdge>& edgeStorage = graph.edgeStorage;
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

  // profiling: the head being searched from, and why the filter rejected an
  // edge
  std::uint32_t currentHead = 0;
  detail::GbtsFilterFailure failure;
  // the filter without the failure argument where nothing is profiled
  const auto update = [&](const detail::GbtsEdge& edge,
                          detail::GbtsEdgeState& state) {
    if constexpr (kProfile) {
      return filter.update(nodeView, edge, state, failure);
    } else {
      return filter.update(nodeView, edge, state);
    }
  };
  [[maybe_unused]] const auto rejectEdge = [&](const std::uint32_t e,
                                               const std::uint32_t pathLength) {
    const detail::GbtsEdge& head = edgeStorage[currentHead];
    const detail::GbtsEdge& edge = edgeStorage[e];
    GbtsProfiler::FilterRejection& rejection =
        profile->filterRejections.emplace_back(GbtsProfiler::FilterRejection{
            .headInner = nodeStorage.spacePointIndex(head.n1),
            .headOuter = nodeStorage.spacePointIndex(head.n2),
            .inner = nodeStorage.spacePointIndex(edge.n1),
            .outer = nodeStorage.spacePointIndex(edge.n2),
            .cut = failure.cut,
            .pathLength = pathLength,
            .value = failure.value,
            .threshold = failure.threshold,
            .spacePoints = {}});
    // the failed edge, then the outer ends of the path's edges from the
    // innermost out: each edge's inner end is the outer end of the next one in
    rejection.spacePoints.reserve(path.size() + 2);
    rejection.spacePoints.push_back(rejection.inner);
    rejection.spacePoints.push_back(rejection.outer);
    for (auto it = path.rbegin(); it != path.rend(); ++it) {
      rejection.spacePoints.push_back(
          nodeStorage.spacePointIndex(edgeStorage[*it].n2));
    }
  };
  [[maybe_unused]] const auto recordHead =
      [&](const std::uint32_t e, const detail::GbtsHeadOutcome outcome) {
        const detail::GbtsEdge& edge = edgeStorage[e];
        profile->heads.push_back({.inner = nodeStorage.spacePointIndex(edge.n1),
                                  .outer = nodeStorage.spacePointIndex(edge.n2),
                                  .outcome = outcome,
                                  .maxPathLength = edgesToRoot[e]});
      };
  // profiling: an edge without an inner neighbour heads no path of three
  // space points, so the search below leaves it out; a profiler still records
  // it, in the order of the edges
  [[maybe_unused]] std::uint32_t nextUnheaded = 0;
  [[maybe_unused]] const auto recordUnlinkedHeads =
      [&](const std::uint32_t end) {
        for (; nextUnheaded < end; ++nextUnheaded) {
          recordHead(nextUnheaded,
                     edgesToRoot[nextUnheaded] == 0
                         ? detail::GbtsHeadOutcome::ChainTooLong
                         : detail::GbtsHeadOutcome::ChainTooShort);
        }
      };

  const auto search = [&](const auto& self, const std::uint32_t e,
                          const detail::GbtsEdgeState& state) -> void {
    path.push_back(e);
    // every step goes one level up, so the depth is bounded by `maxLength`
    assert(path.size() <= maxLength);

    if (edgesToRoot[e] == 1) {
      // a root completes the chain
      const float quality = -state.j / static_cast<float>(path.size() + 1);
      const bool maxCurvatureCut =
          m_cfg.postFitCurvatureFactor > 0 &&
          std::abs(state.x[2]) * m_cfg.postFitCurvatureFactor >
              filter.m_cfg.maxCurvature;
      // the root sets how long its chain must be
      const bool longEnough = path.size() >= edgeStorage[e].minSeedLevel;
      if (maxCurvatureCut) {
        if constexpr (kProfile) {
          // recorded like an edge that failed to extend the path, which does
          // not hold that edge yet
          if (longEnough) {
            failure = {detail::GbtsFilterCut::PostFitCurvature,
                       std::abs(state.x[2]) * m_cfg.postFitCurvatureFactor,
                       filter.m_cfg.maxCurvature};
            path.pop_back();
            rejectEdge(e, static_cast<std::uint32_t>(path.size()));
            path.push_back(e);
          }
        }
      } else if (longEnough && quality < bestQuality) {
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
              state.j +
              static_cast<float>(edgesToRoot[inner]) * filter.m_cfg.addHit;
          const float bestScore =
              -bestQuality *
              static_cast<float>(path.size() + edgesToRoot[inner] + 1);
          if (maxScore <= bestScore) {
            continue;
          }
        }
        detail::GbtsEdgeState innerState = state;
        if (update(edgeStorage[inner], innerState)) {
          self(self, inner, innerState);
        } else if constexpr (kProfile) {
          rejectEdge(inner, static_cast<std::uint32_t>(path.size()));
        }
      }
    }

    path.pop_back();
  };

  for (const std::uint32_t head : linkedEdges) {
    const detail::GbtsEdge& headEdge = edgeStorage[head];

    if constexpr (kProfile) {
      recordUnlinkedHeads(head);
      nextUnheaded = head + 1;
    }

    if (edgesToRoot[head] < minLength) {
      if constexpr (kProfile) {
        recordHead(head, edgesToRoot[head] == 0
                             ? detail::GbtsHeadOutcome::ChainTooLong
                             : detail::GbtsHeadOutcome::ChainTooShort);
      }
      continue;
    }

    currentHead = head;

    detail::GbtsEdgeState state;
    state.initialize(headEdge, nodeView, filter.m_cfg.initialVarianceX,
                     filter.m_cfg.initialVarianceY);
    if (!update(headEdge, state)) {
      if constexpr (kProfile) {
        rejectEdge(head, 0);
        recordHead(head, detail::GbtsHeadOutcome::FilterRejected);
      }
      continue;
    }

    bestQuality = std::numeric_limits<float>::max();
    bestPath.clear();
    search(search, head, state);
    if (bestPath.empty()) {
      if constexpr (kProfile) {
        recordHead(head, detail::GbtsHeadOutcome::NoPathSurvived);
      }
      continue;
    }

    if constexpr (kProfile) {
      recordHead(head, detail::GbtsHeadOutcome::Candidate);
    }

    candidates.emplace_back(bestState, bestPath);
  }

  if constexpr (kProfile) {
    recordUnlinkedHeads(nEdges);
  }

  return candidates;
}

float GraphBasedTrackSeeder::estimateCurvature(
    const detail::GbtsNodeView& nodeView,
    const std::array<SpacePointIndex, 3>& nodes) const {
  // conformal mapping with the center at the last spacepoint

  std::array<float, 2> u{};
  std::array<float, 2> v{};

  const detail::GbtsNodeProxy n0 = nodeView[nodes[2]];

  const float x0 = n0.x();
  const float y0 = n0.y();

  const float r0 = n0.r();

  const float cosA = x0 / r0;

  const float sinA = y0 / r0;

  for (std::uint32_t k = 0; k < 2; k++) {
    const detail::GbtsNodeProxy nk = nodeView[nodes[k]];

    const float dx = nk.x() - x0;

    const float dy = nk.y() - y0;

    const float r2Inv = 1.0 / (dx * dx + dy * dy);

    const float xn = dx * cosA + dy * sinA;

    const float yn = -dx * sinA + dy * cosA;

    u[k] = xn * r2Inv;
    v[k] = yn * r2Inv;
  }

  const float du = u[0] - u[1];

  if (du == 0.0) {
    return 0.0;
  }

  const float A = (v[0] - v[1]) / du;

  const float B = v[1] - A * u[1];

  // curavture in units of 1/mm
  return B / std::sqrt(1 + A * A);
}

}  // namespace Acts::Experimental
