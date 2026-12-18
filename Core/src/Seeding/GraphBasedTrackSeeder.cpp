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
#include "Acts/Seeding/detail/GbtsProfiler.hpp"

#include <algorithm>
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
  extractSeedsFromTheGraph(
      nodeStorage, graph, vOutputSeeds, filter, outputFits != nullptr,
      graphBuilder.config().maxStripLengthFraction, profile);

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
    const float maxStripLengthFraction,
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

  // the nodes of a chain in its refit, reused for every chain
  std::vector<SpacePointKalmanFilterInput> refitNodes;
  if (m_cfg.refitChains) {
    refitNodes.reserve(m_cfg.maxChainLength + 1);
  }

  // Turn the fitted path of every head edge into a seed candidate.
  for (const auto& [rs, edges] :
       extractBestPathPerEdge(nodeStorage, graph, filter, outerHits, profile)) {
    std::vector<SpacePointIndex> vN;
    vN.reserve(edges.size() + 1);
    vN.push_back(graph.edgeStorage[edges.back()].n1);
    for (const std::uint32_t e : edges | std::views::reverse) {
      vN.push_back(graph.edgeStorage[e].n2);
    }

    const auto origSeedSize = static_cast<std::uint32_t>(vN.size());

    const float origSeedQuality = -rs.score / origSeedSize;

    const std::optional<SpacePointKalmanFilter::State> refit =
        m_cfg.refitChains
            ? filter.refitChain(nodeStorage.nodeView(), graph.edgeStorage,
                                edges, refitNodes, rs.filter,
                                m_cfg.calibrateStripsInRefit,
                                maxStripLengthFraction)
            : std::nullopt;
    // a refit that fails a cut drops the seed
    if (m_cfg.refitChains && !refit.has_value()) {
      continue;
    }
    const SpacePointKalmanFilter::State fit = refit.value_or(rs.filter);

    vSeedCandidates.emplace_back(origSeedQuality, false, vN);

    if (withFits) {
      // filter state at the innermost node
      const SpacePointKalmanFilterParameters par =
          filter.m_filter.parameters(fit);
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

std::vector<GraphBasedTrackSeeder::FittedPath>
GraphBasedTrackSeeder::extractBestPathPerEdge(
    const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
    const GbtsTrackingFilter& filter, std::vector<std::uint8_t>& outerHits,
    detail::GbtsProfiler::Record* const profile) const {
  return profile != nullptr
             ? extractBestPathPerEdgeImpl<true>(nodeStorage, graph, filter,
                                                outerHits, profile)
             : extractBestPathPerEdgeImpl<false>(nodeStorage, graph, filter,
                                                 outerHits, nullptr);
}

template <bool doProfile>
std::vector<GraphBasedTrackSeeder::FittedPath>
GraphBasedTrackSeeder::extractBestPathPerEdgeImpl(
    const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
    const GbtsTrackingFilter& filter, std::vector<std::uint8_t>& outerHits,
    detail::GbtsProfiler::Record* const profile) const {
  const detail::GbtsNodeView nodeView = nodeStorage.nodeView();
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

  // profiling: the links the search below follows from no head
  if constexpr (doProfile) {
    for (const std::uint32_t e : linkedEdges) {
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (level[inner] != level[e] + 1 || level[inner] > maxLength) {
          profile->skippedLinks.push_back(
              {.inner = nodeStorage.spacePointIndex(edgeStorage[inner].n1),
               .middle = nodeStorage.spacePointIndex(edgeStorage[e].n1),
               .outer = nodeStorage.spacePointIndex(edgeStorage[e].n2)});
        }
      }
    }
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
  const float maxQOverPt = filter.m_filter.config().maxQOverPt;

  // profiling: the head being searched from, and why an edge was rejected
  std::uint32_t currentHead = 0;
  detail::GbtsCutFailure failure;
  // the filter without the failure argument where nothing is profiled
  const auto update = [&](const GbtsEdge& edge, detail::GbtsEdgeState& state) {
    if constexpr (doProfile) {
      return filter.update(nodeView, edge, state, failure);
    } else {
      return filter.update(nodeView, edge, state);
    }
  };
  // an edge that does not extend the path of edges before it
  [[maybe_unused]] const auto rejectEdge =
      [&](const std::uint32_t e, const std::span<const std::uint32_t> before) {
        const GbtsEdge& head = edgeStorage[currentHead];
        const GbtsEdge& edge = edgeStorage[e];
        detail::GbtsProfiler::FilterRejection& rejection =
            profile->filterRejections.emplace_back(
                detail::GbtsProfiler::FilterRejection{
                    .headInner = nodeStorage.spacePointIndex(head.n1),
                    .headOuter = nodeStorage.spacePointIndex(head.n2),
                    .inner = nodeStorage.spacePointIndex(edge.n1),
                    .outer = nodeStorage.spacePointIndex(edge.n2),
                    .cut = failure.cut,
                    .pathLength = static_cast<std::uint32_t>(before.size()),
                    .value = failure.value,
                    .threshold = failure.threshold,
                    .spacePoints = {}});
        // the failed edge, then the outer ends of the path's edges from the
        // innermost out: each edge's inner end is the outer end of the next one
        // in
        rejection.spacePoints.reserve(before.size() + 2);
        rejection.spacePoints.push_back(rejection.inner);
        rejection.spacePoints.push_back(rejection.outer);
        for (const std::uint32_t outer : before | std::views::reverse) {
          rejection.spacePoints.push_back(
              nodeStorage.spacePointIndex(edgeStorage[outer].n2));
        }
      };
  // a complete path, recorded like an edge that failed to extend the path up to
  // its last one
  [[maybe_unused]] const auto rejectComplete =
      [&](const std::vector<std::uint32_t>& complete) {
        rejectEdge(complete.back(),
                   std::span(complete).first(complete.size() - 1));
      };
  [[maybe_unused]] const auto recordHead =
      [&](const std::uint32_t e, const detail::GbtsHeadOutcome outcome) {
        const GbtsEdge& edge = edgeStorage[e];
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
      const float quality = -state.score / static_cast<float>(path.size() + 1);
      // |q/pT| * postFitQOverPtFactor > maxQOverPt
      const bool postFitQOverPtCut =
          m_cfg.postFitQOverPtFactor > 0 &&
          std::abs(state.filter.transverse[2]) * m_cfg.postFitQOverPtFactor >
              maxQOverPt;
      // the root sets how long its chain must be
      const bool longEnough = path.size() >= edgeStorage[e].minSeedLevel;
      if (!longEnough) {
        if constexpr (doProfile) {
          failure = {detail::GbtsCut::Filter::ShortChain,
                     static_cast<float>(path.size()),
                     static_cast<float>(edgeStorage[e].minSeedLevel)};
          rejectComplete(path);
        }
      } else if (postFitQOverPtCut) {
        if constexpr (doProfile) {
          failure = {
              detail::GbtsCut::Filter::PostFitQOverPt,
              std::abs(state.filter.transverse[2]) * m_cfg.postFitQOverPtFactor,
              maxQOverPt};
          rejectComplete(path);
        }
      } else if (quality < bestQuality) {
        if constexpr (doProfile) {
          // the best path so far is not the candidate after all
          if (!bestPath.empty()) {
            failure = {detail::GbtsCut::Filter::WorseScore, bestQuality,
                       quality};
            rejectComplete(bestPath);
          }
        }
        bestQuality = quality;
        bestState = state;
        bestPath = path;
      } else if constexpr (doProfile) {
        failure = {detail::GbtsCut::Filter::WorseScore, quality, bestQuality};
        rejectComplete(path);
      }
    } else {
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (level[inner] != level[e] + 1) {
          continue;
        }
        if (path.size() + edgesToRoot[inner] < minLength) {
          if constexpr (doProfile) {
            failure = {detail::GbtsCut::Filter::ShortChain,
                       static_cast<float>(path.size() + edgesToRoot[inner]),
                       static_cast<float>(minLength)};
            rejectEdge(inner, path);
          }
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
            if constexpr (doProfile) {
              failure = {detail::GbtsCut::Filter::WorseScore,
                         -maxScore / static_cast<float>(path.size() +
                                                        edgesToRoot[inner] + 1),
                         bestQuality};
              rejectEdge(inner, path);
            }
            continue;
          }
        }
        detail::GbtsEdgeState innerState = state;
        if (update(edgeStorage[inner], innerState)) {
          self(self, inner, innerState);
        } else if constexpr (doProfile) {
          rejectEdge(inner, path);
        }
      }
    }

    path.pop_back();
  };

  // Every edge of a chain heading a path would fit the chain once per edge, so
  // only `maxHeadsPerChain` edges from either of its ends do.
  for (const std::uint32_t head : linkedEdges) {
    const GbtsEdge& headEdge = edgeStorage[head];

    if constexpr (doProfile) {
      recordUnlinkedHeads(head);
      nextUnheaded = head + 1;
    }

    if (edgesToRoot[head] < minLength) {
      if constexpr (doProfile) {
        recordHead(head, edgesToRoot[head] == 0
                             ? detail::GbtsHeadOutcome::ChainTooLong
                             : detail::GbtsHeadOutcome::ChainTooShort);
      }
      continue;
    }

    if (m_cfg.headsFromOutside) {
      if (level[head] > m_cfg.maxHeadsPerChain) {
        if constexpr (doProfile) {
          recordHead(head, detail::GbtsHeadOutcome::BeyondMaxHeads);
        }
        continue;
      }
    } else if (edgesToRoot[head] - minLength >= m_cfg.maxHeadsPerChain) {
      // The hits further out belong to the seed made from that chain's inner
      // hits: a shorter chain through them is its clone, as if it had taken
      // them, and counted twice, as the chain itself would have taken its
      // neighbours.
      outerHits[headEdge.n2] = 1;
      if constexpr (doProfile) {
        recordHead(head, detail::GbtsHeadOutcome::BeyondMaxHeads);
      }
      continue;
    }

    currentHead = head;

    detail::GbtsEdgeState state = filter.initialize(nodeView, headEdge);
    if (!update(headEdge, state)) {
      if constexpr (doProfile) {
        rejectEdge(head, {});
        recordHead(head, detail::GbtsHeadOutcome::FilterRejected);
      }
      continue;
    }

    bestQuality = std::numeric_limits<float>::max();
    bestPath.clear();
    search(search, head, state);
    if (bestPath.empty()) {
      if constexpr (doProfile) {
        recordHead(head, detail::GbtsHeadOutcome::NoPathSurvived);
      }
      continue;
    }

    if constexpr (doProfile) {
      recordHead(head, detail::GbtsHeadOutcome::Candidate);
    }

    candidates.emplace_back(bestState, bestPath);
  }

  if constexpr (doProfile) {
    recordUnlinkedHeads(nEdges);
  }

  return candidates;
}

}  // namespace Acts::Experimental
