// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/GraphBasedTrackSeeder.hpp"

#include <type_traits>

namespace Acts::Experimental {

template <GbtsChainQualityConcept quality_t>
GraphBasedTrackSeeder::GraphBasedTrackSeeder(
    const DerivedConfig& config, std::shared_ptr<GbtsGeometry> geometry,
    std::shared_ptr<quality_t> chainQuality,
    std::unique_ptr<const Acts::Logger> logger)
    : GraphBasedTrackSeeder(config, std::move(geometry),
                            std::move(chainQuality),
                            &GraphBasedTrackSeeder::extractBestPathPerEdge<
                                std::remove_const_t<quality_t>>,
                            std::move(logger)) {}

template <GbtsChainQualityConcept quality_t>
std::vector<GraphBasedTrackSeeder::FittedPath>
GraphBasedTrackSeeder::extractBestPathPerEdge(
    const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
    const GbtsTrackingFilter& filter, std::vector<std::uint8_t>& outerHits,
    detail::GbtsProfiler::Record* const profile) const {
  const auto& chainQuality =
      *static_cast<const quality_t*>(m_chainQuality.get());
  return profile != nullptr
             ? extractBestPathPerEdgeImpl<true>(
                   nodeStorage, graph, filter, outerHits, profile, chainQuality)
             : extractBestPathPerEdgeImpl<false>(nodeStorage, graph, filter,
                                                 outerHits, nullptr,
                                                 chainQuality);
}

template <bool doProfile, GbtsChainQualityConcept quality_t>
std::vector<GraphBasedTrackSeeder::FittedPath>
GraphBasedTrackSeeder::extractBestPathPerEdgeImpl(
    const GbtsNodeStorage& nodeStorage, const GbtsGraph& graph,
    const GbtsTrackingFilter& filter, std::vector<std::uint8_t>& outerHits,
    detail::GbtsProfiler::Record* const profile,
    const quality_t& chainQuality) const {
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
  // The complete path with the best quality is the candidate of the edge.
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
      } else {
        // only a chain that may be a seed is scored: a shorter one can lack the
        // degrees of freedom of a fit
        const float quality =
            chainQuality.quality(GbtsTrackingFilter::summary(state));
        if (quality < bestQuality) {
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
        // At most `edgesToRoot[inner]` hits are left, so no path through this
        // edge can beat the best one found if the quality bound cannot.
        if constexpr (GbtsBoundedChainQualityConcept<quality_t>) {
          if (!bestPath.empty()) {
            const float bound = chainQuality.bound(
                GbtsTrackingFilter::summary(state), edgesToRoot[inner]);
            if (bound >= bestQuality) {
              if constexpr (doProfile) {
                failure = {detail::GbtsCut::Filter::WorseScore, bound,
                           bestQuality};
                rejectEdge(inner, path);
              }
              continue;
            }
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

    candidates.emplace_back(bestState, bestPath, bestQuality);
  }

  if constexpr (doProfile) {
    recordUnlinkedHeads(nEdges);
  }

  return candidates;
}

}  // namespace Acts::Experimental
