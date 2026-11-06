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

  // Turn the fitted path of every head edge into a seed candidate.
  for (const auto& [rs, edges] :
       extractBestPathPerEdge(nodeView, graph, filter)) {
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

    // pixelsInwardStripsOutward leaves the state at the innermost pixel with
    // the strips outside it, which is not what the fit below describes
    if (withFits && !filter.m_cfg.pixelsInwardStripsOutward) {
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

  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second].nodes;

    const auto nTotal = static_cast<std::uint32_t>(seed.size());

    std::uint32_t nOther = 0;

    trackId = trackIdx + 1;

    ++trackIdx;

    for (const SpacePointIndex node : seed) {
      const std::uint32_t hitId = node + 1;

      const std::uint32_t tid = h2t[hitId];

      // taken by a better candidate
      if (tid != trackId) {
        nOther++;
      }
    }

    if (nOther > m_cfg.hitShareThreshold * nTotal) {
      // reject
      vSeedCandidates[args.second].isClone = true;  // reject
    }
  }
  vOutputSeeds.reserve(vSeedCandidates.size());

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
    const detail::GbtsNodeView& nodeView, const GbtsGraph& graph,
    const GbtsTrackingFilter& filter) const {
  const std::vector<detail::GbtsEdge>& edgeStorage = graph.edgeStorage;
  const auto nEdges = static_cast<std::uint32_t>(edgeStorage.size());
  const auto maxLength = static_cast<std::uint32_t>(m_cfg.maxChainLength);

  // Per edge, whether its inner (bit 0) and its outer (bit 1) node is a strip
  // node: looked up once here instead of on every pass below.
  constexpr std::uint8_t kInnerStrip = 1;
  constexpr std::uint8_t kOuterStrip = 2;
  const bool anyStrips = !nodeView.stripIndex.empty();
  std::vector<std::uint8_t> stripEnds(anyStrips ? nEdges : 0, 0);
  if (anyStrips) {
    for (std::uint32_t e = 0; e < nEdges; ++e) {
      const detail::GbtsEdge& edge = edgeStorage[e];
      stripEnds[e] = static_cast<std::uint8_t>(
          (nodeView.strip(edge.n1) != nullptr ? kInnerStrip : 0) |
          (nodeView.strip(edge.n2) != nullptr ? kOuterStrip : 0));
    }
  }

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

  // The same over chains of strips alone, which the strip-only search of
  // `pixelsInwardStripsOutward` follows: it does not step into an edge ending
  // on a pixel, so such an edge further in, of the particle or not, must not
  // keep a strip chain from ending at its innermost strip edge.
  constexpr std::uint8_t kStripStrip = kInnerStrip | kOuterStrip;
  std::vector<std::uint32_t> stripEdgesToRoot(
      filter.m_cfg.pixelsInwardStripsOutward && anyStrips ? nEdges : 0, 0);
  if (!stripEdgesToRoot.empty()) {
    for (std::uint32_t e = nEdges; e-- > 0;) {
      if (level[e] > maxLength || stripEnds[e] != kStripStrip) {
        continue;
      }
      const std::uint32_t nextLevel = level[e] + 1;
      std::uint32_t length = 1;
      if (nextLevel <= maxLength) {
        for (const std::uint32_t inner : graph.innerNeighbours(e)) {
          if (level[inner] == nextLevel && stripEnds[inner] == kStripStrip) {
            length = std::max(length, stripEdgesToRoot[inner] + 1);
          }
        }
      }
      stripEdgesToRoot[e] = length;
    }
  }

  // A mixed path on few pixels with too few strips: see `mixedMinStrips`
  const auto tooFewStrips = [&](const std::uint32_t nPixels,
                                const std::uint32_t nStrips) {
    return m_cfg.mixedMinStrips > 0 && nPixels > 0 && nStrips > 0 &&
           nPixels < m_cfg.mixedFewPixels && nStrips < m_cfg.mixedMinStrips;
  };

  // From every edge, search all paths inwards to a root, fitting on the way.
  // The complete path with the best score per space point is the candidate
  // of the edge.
  std::vector<FittedPath> candidates;
  // the shortest chain any root completes, which bounds the search
  std::uint32_t minLength = m_smallestMinSeedLevel;
  // take a path of any length, not only one long enough for its root: a pixel
  // path that strips may still extend
  bool anyLength = false;
  std::vector<std::uint32_t> path;
  std::vector<std::uint32_t> bestPath;
  float bestQuality = 0;
  detail::GbtsEdgeState bestState;
  // with `pixelsInwardStripsOutward`, the strip chains do not enter the pixels
  bool stripsOnlyInward = false;

  // the path from the head inwards, `path`, against `mixedMinStrips`
  const auto pathTooFewStrips = [&]() {
    if (m_cfg.mixedMinStrips == 0 || !anyStrips) {
      return false;
    }
    std::uint32_t nStrips = 0;
    for (const std::uint32_t e : path) {
      nStrips += (stripEnds[e] & kOuterStrip) != 0 ? 1 : 0;
    }
    nStrips += (stripEnds[path.back()] & kInnerStrip) != 0 ? 1 : 0;
    const auto nPixels = static_cast<std::uint32_t>(path.size()) + 1 - nStrips;
    return tooFewStrips(nPixels, nStrips);
  };

  const auto search = [&](const auto& self, const std::uint32_t e,
                          const detail::GbtsEdgeState& state) -> void {
    path.push_back(e);
    // every step goes one level up, so the depth is bounded by `maxLength`
    assert(path.size() <= maxLength);

    // a strip-only chain ends at its innermost strip edge
    const std::vector<std::uint32_t>& toRoot =
        stripsOnlyInward ? stripEdgesToRoot : edgesToRoot;
    if (toRoot[e] == 1) {
      // a root completes the chain
      const float quality = -state.j / static_cast<float>(path.size() + 1);
      const bool maxCurvatureCut =
          m_cfg.postFitCurvatureFactor > 0 &&
          std::abs(state.x[2]) * m_cfg.postFitCurvatureFactor >
              filter.m_cfg.maxCurvature;
      if (!maxCurvatureCut &&
          (anyLength || path.size() >= edgeStorage[e].minSeedLevel) &&
          quality < bestQuality && !pathTooFewStrips()) {
        bestQuality = quality;
        bestState = state;
        bestPath = path;
      }
    } else {
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (level[inner] != level[e] + 1 ||
            path.size() + toRoot[inner] < minLength ||
            (stripsOnlyInward && (stripEnds[inner] & kInnerStrip) == 0)) {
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
        if (filter.update(nodeView, edgeStorage[inner], innerState)) {
          self(self, inner, innerState);
        }
      }
    }

    path.pop_back();
  };

  // a head's state, from the head edge alone
  const auto startState = [&](const detail::GbtsEdge& head,
                              detail::GbtsEdgeState& state) {
    state.initialize(head, nodeView, filter.m_cfg.initialVarianceX,
                     filter.m_cfg.initialVarianceY,
                     filter.m_cfg.calibrateStrips,
                     filter.m_cfg.maxStripLengthFraction);
    return filter.update(nodeView, head, state);
  };

  if (filter.m_cfg.pixelsInwardStripsOutward && anyStrips) {
    // The links from an edge to the edges further out that end on a strip,
    // the ones the strip pickup follows: the same links as the inward search,
    // the other way, with the inner neighbours inverted.
    std::vector<std::uint32_t> outOffset(nEdges + 1, 0);
    const auto isLink = [&](const std::uint32_t e, const std::uint32_t inner) {
      return level[inner] <= maxLength && level[inner] == level[e] + 1;
    };
    for (std::uint32_t e = 0; e < nEdges; ++e) {
      if ((stripEnds[e] & kOuterStrip) == 0) {
        continue;
      }
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (isLink(e, inner)) {
          ++outOffset[inner + 1];
        }
      }
    }
    for (std::uint32_t e = 0; e < nEdges; ++e) {
      outOffset[e + 1] += outOffset[e];
    }
    std::vector<std::uint32_t> outLinks(outOffset[nEdges]);
    std::vector<std::uint32_t> outFill(outOffset.begin(), outOffset.end() - 1);
    for (std::uint32_t e = 0; e < nEdges; ++e) {
      if ((stripEnds[e] & kOuterStrip) == 0) {
        continue;
      }
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (isLink(e, inner)) {
          outLinks[outFill[inner]++] = e;
        }
      }
    }

    // the best candidate per head edge so far
    constexpr auto kNoCandidate = std::numeric_limits<std::uint32_t>::max();
    std::vector<std::uint32_t> candidateOfHead(nEdges, kNoCandidate);
    std::vector<float> qualityOfHead(nEdges,
                                     std::numeric_limits<float>::max());
    std::vector<FittedPath> headCandidates;
    // `edges` from the head inwards
    const auto store = [&](const std::uint32_t head,
                           const detail::GbtsEdgeState& state,
                           const float quality,
                           const std::vector<std::uint32_t>& edges) {
      qualityOfHead[head] = quality;
      if (candidateOfHead[head] == kNoCandidate) {
        candidateOfHead[head] =
            static_cast<std::uint32_t>(headCandidates.size());
        headCandidates.emplace_back(state, edges);
      } else {
        headCandidates[candidateOfHead[head]] = FittedPath{state, edges};
      }
    };

    // The strips picked up outwards from a pixel path, `pixelPath` from its
    // head inwards: each strip edge reached ends a candidate path of its own.
    std::vector<std::uint32_t> pixelPath;
    std::vector<std::uint32_t> stripPath;
    std::vector<std::uint32_t> fullPath;
    const auto extend = [&](const auto& self, const std::uint32_t e,
                            const detail::GbtsEdgeState& state) -> void {
      stripPath.push_back(e);
      const auto total =
          static_cast<std::uint32_t>(pixelPath.size() + stripPath.size());
      const auto nPixels = static_cast<std::uint32_t>(pixelPath.size()) + 1;
      const auto nStrips = static_cast<std::uint32_t>(stripPath.size());
      const bool tooFew = tooFewStrips(nPixels, nStrips);
      const bool maxCurvatureCut =
          m_cfg.postFitCurvatureFactor > 0 &&
          std::abs(state.x[2]) * m_cfg.postFitCurvatureFactor >
              filter.m_cfg.maxCurvature;
      const float quality = -state.j / static_cast<float>(total + 1);
      if (!tooFew && !maxCurvatureCut &&
          total >= edgeStorage[pixelPath.back()].minSeedLevel &&
          quality < qualityOfHead[e]) {
        fullPath.assign(stripPath.rbegin(), stripPath.rend());
        fullPath.insert(fullPath.end(), pixelPath.begin(), pixelPath.end());
        store(e, state, quality, fullPath);
      }
      // at most `level[e] - 1` strips are still to come, one per edge
      if (!tooFew || nStrips + level[e] - 1 >= m_cfg.mixedMinStrips) {
        for (std::uint32_t k = outOffset[e]; k < outOffset[e + 1]; ++k) {
          const std::uint32_t outer = outLinks[k];
          detail::GbtsEdgeState outerState = state;
          if (filter.updateOutward(nodeView, edgeStorage[outer], outerState)) {
            self(self, outer, outerState);
          }
        }
      }
      stripPath.pop_back();
    };

    // Each pixel head's best path, kept as a seed if long enough, then
    // extended with strips from the head's outer node.
    for (std::uint32_t head = 0; head < nEdges; ++head) {
      const detail::GbtsEdge& headEdge = edgeStorage[head];
      if ((stripEnds[head] & kOuterStrip) != 0 || edgesToRoot[head] == 0) {
        continue;
      }
      // A head with no strip to extend to only needs a path long enough to be
      // a seed of its own; one that can extend needs any path.
      anyLength = outOffset[head] != outOffset[head + 1];
      minLength = anyLength ? 1 : m_smallestMinSeedLevel;
      if (edgesToRoot[head] < minLength) {
        continue;
      }
      detail::GbtsEdgeState state;
      if (!startState(headEdge, state)) {
        continue;
      }
      bestQuality = std::numeric_limits<float>::max();
      bestPath.clear();
      search(search, head, state);
      if (bestPath.empty()) {
        continue;
      }
      if (bestPath.size() >= edgeStorage[bestPath.back()].minSeedLevel) {
        store(head, bestState, bestQuality, bestPath);
      }
      // too few pixels for a path that cannot reach enough strips
      const auto nChainPixels = static_cast<std::uint32_t>(bestPath.size()) + 1;
      if (m_cfg.mixedMinStrips > 0 && nChainPixels < m_cfg.mixedFewPixels &&
          level[head] - 1 < m_cfg.mixedMinStrips) {
        continue;
      }
      pixelPath = bestPath;
      for (std::uint32_t k = outOffset[head]; k < outOffset[head + 1]; ++k) {
        const std::uint32_t outer = outLinks[k];
        detail::GbtsEdgeState outerState = bestState;
        if (filter.updateOutward(nodeView, edgeStorage[outer], outerState)) {
          extend(extend, outer, outerState);
        }
      }
    }

    // Chains of strips alone, inwards as usual.
    anyLength = false;
    minLength = m_smallestMinSeedLevel;
    stripsOnlyInward = true;
    for (std::uint32_t head = 0; head < nEdges; ++head) {
      const detail::GbtsEdge& headEdge = edgeStorage[head];
      if ((stripEnds[head] & (kInnerStrip | kOuterStrip)) !=
          (kInnerStrip | kOuterStrip)) {
        continue;
      }
      if (stripEdgesToRoot[head] < minLength) {
        continue;
      }
      detail::GbtsEdgeState state;
      if (!startState(headEdge, state)) {
        continue;
      }
      bestQuality = std::numeric_limits<float>::max();
      bestPath.clear();
      search(search, head, state);
      if (!bestPath.empty() && bestQuality < qualityOfHead[head]) {
        store(head, bestState, bestQuality, bestPath);
      }
    }
    stripsOnlyInward = false;

    // in the order of the heads, as the inward search gives them
    candidates.reserve(headCandidates.size());
    for (std::uint32_t head = 0; head < nEdges; ++head) {
      if (candidateOfHead[head] != kNoCandidate) {
        candidates.push_back(std::move(headCandidates[candidateOfHead[head]]));
      }
    }
    return candidates;
  }

  for (const std::uint32_t head : linkedEdges) {
    const detail::GbtsEdge& headEdge = edgeStorage[head];

    if (edgesToRoot[head] < minLength) {
      continue;
    }

    detail::GbtsEdgeState state;
    if (!startState(headEdge, state)) {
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
