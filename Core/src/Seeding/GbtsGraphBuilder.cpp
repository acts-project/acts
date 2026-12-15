// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsGraphBuilder.hpp"

#include "Acts/Definitions/Units.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"
#include "Acts/SpacePointFormation/detail/StripSpacePointCalibrationImpl.hpp"
#include "Acts/Utilities/MathHelpers.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

namespace Acts::Experimental {

namespace {

/// Sliding window in phi used to define range used for edge creation.
///
/// Covers one non-empty source eta bin, whose phi-ordered node list it holds
/// directly so that the innermost loop does not reach through the bin.
struct SlidingWindow {
  /// phi-ordered nodes of the bin (only its connected ones where the z0
  /// histogram applies), including the wrap-around duplicates
  const std::pair<float, SpacePointIndex>* phiNodes{};
  /// number of entries in @c phiNodes
  std::uint32_t numPhiNodes{};
  /// sliding window position
  std::uint32_t firstIt{};
  /// window half-width;
  float deltaPhi{};
  /// Inside-out pixel barrel ordinal of the bin's layer, -1 for the rest.
  std::int32_t barrelOrder{-1};
  /// Tau ratio cuts of the bin's layer pair, as inner and as outer pair
  float tauRatioCutInner{};
  float tauRatioCutOuter{};
  /// Minimum seed level of the bin's layer pair.
  std::uint8_t minSeedLevel{};
  /// Index of the window's bin link, for the field and material of its edges.
  std::uint32_t linkIndex{};
  /// Type of the bin's layer.
  GbtsLayerType type{};
  /// Technology of the bin's layer.
  GbtsLayerTechnology technology{};
  /// Smallest radius of the bin's nodes.
  float minRadius{};
  /// Largest radius of the bin's nodes.
  float maxRadius{};
  /// Smallest z of the bin's nodes.
  float minZ{};
  /// Largest z of the bin's nodes.
  float maxZ{};
};

/// (phi, node index) pairs in phi order
using PhiNodes = std::vector<std::pair<float, SpacePointIndex>>;

/// The nodes of a bin in phi order, those within `margin` of the wrap-around
/// repeated shifted by 2pi, so that a window up to that wide never wraps.
/// @param nodes Range of the nodes of the bin, which are in phi order
/// @param params Per-node parameters
/// @param margin Half-width of the widest window
/// @return The phi index of the bin
PhiNodes makePhiNodes(const SpacePointIndexRange& nodes,
                      const std::span<const detail::GbtsNodeParams> params,
                      const float margin) {
  constexpr float pi = std::numbers::pi_v<float>;
  constexpr float twoPi = 2 * pi;

  // nodes [first, head) lie within the margin above -pi, nodes [tail, last)
  // within the margin below pi
  const auto [first, last] = nodes;
  SpacePointIndex head = first;
  while (head < last && params[head].phi < -pi + margin) {
    ++head;
  }
  SpacePointIndex tail = last;
  while (tail > first && params[tail - 1].phi > pi - margin) {
    --tail;
  }

  PhiNodes phiNodes;
  phiNodes.reserve((last - first) + (head - first) + (last - tail));
  for (SpacePointIndex node = tail; node < last; ++node) {
    phiNodes.emplace_back(params[node].phi - twoPi, node);
  }
  for (SpacePointIndex node = first; node < last; ++node) {
    phiNodes.emplace_back(params[node].phi, node);
  }
  for (SpacePointIndex node = first; node < head; ++node) {
    phiNodes.emplace_back(params[node].phi + twoPi, node);
  }
  return phiNodes;
}

/// Half-width of the phi window of a pair of eta bins, at most half a turn.
/// @param cfg Graph builder configuration
/// @param ptScale `tuningPt / minPt`, which scales the slopes
/// @param absDr Largest radial separation of the nodes of the bins
/// @return The half-width
float phiWindow(const GbtsGraphBuilder::Config& cfg, const float ptScale,
                const float absDr) {
  const bool isNear = absDr < cfg.phiWindowSplitDeltaRadius;
  const float offset =
      isNear ? cfg.phiWindowNearOffset : cfg.phiWindowFarOffset;
  const float slope = isNear ? cfg.phiWindowNearSlope : cfg.phiWindowFarSlope;
  return std::min(offset + slope * ptScale * absDr, std::numbers::pi_v<float>);
}

/// Check a triplet against the pT and d0 cuts.
/// @tparam doProfile Whether the failed cut is reported
/// @param cfg Graph builder configuration
/// @param nodeView View of the node positions and layers
/// @param candidateTriplet The three graph nodes
/// @param tripletMinPt Minimum transverse momentum
/// @param tauRatio Tau ratio of the triplet
/// @param tauRatioCut Tau ratio cut threshold
/// @param bFieldInZ Magnetic field in z, in GeV/(e*mm)
/// @param failure Set to the failed cut on a rejection, with doProfile
/// @return Whether the triplet is accepted
template <bool doProfile>
bool validateTriplet(const GbtsGraphBuilder::Config& cfg,
                     const detail::GbtsNodeView& nodeView,
                     const std::array<SpacePointIndex, 3>& candidateTriplet,
                     const float tripletMinPt, const float tauRatio,
                     const float tauRatioCut, const float bFieldInZ,
                     detail::GbtsCutFailure& failure) {
  // conformal mapping with the center at the middle spacepoint

  std::array<float, 2> u{};
  std::array<float, 2> v{};

  const detail::GbtsNodeProxy n0 = nodeView[candidateTriplet[1]];

  const float x0 = n0.x();
  const float y0 = n0.y();

  const float r0 = n0.r();

  const float cosA = x0 / r0;

  const float sinA = y0 / r0;

  for (std::uint32_t k = 0; k < 2; k++) {
    const std::uint32_t spIdx = (k == 1) ? 2 : k;

    const detail::GbtsNodeProxy nk = nodeView[candidateTriplet[spIdx]];

    const float dx = nk.x() - x0;

    const float dy = nk.y() - y0;

    const float r2Inv = 1.0f / (dx * dx + dy * dy);

    const float xn = dx * cosA + dy * sinA;

    const float yn = -dx * sinA + dy * cosA;

    u[k] = xn * r2Inv;
    v[k] = yn * r2Inv;
  }

  const float du = u[0] - u[1];

  if (du == 0.0) {
    if constexpr (doProfile) {
      failure = {detail::GbtsCut::Triplet::ValidationDegenerate, 0.f, 0.f};
    }
    return false;
  }

  const float conformalSlope = (v[0] - v[1]) / du;

  const float conformalIntercept = v[1] - conformalSlope * u[1];

  const float d0 = r0 * (conformalIntercept * r0 - conformalSlope);

  if (std::abs(d0) > cfg.d0Max) {
    if constexpr (doProfile) {
      failure = {detail::GbtsCut::Triplet::ValidationD0, std::abs(d0),
                 cfg.d0Max};
    }
    return false;
  }

  if (conformalIntercept != 0.0) {  // straight-line track is OK

    const float inverseCurvature =
        std::sqrt(1 + conformalSlope * conformalSlope) /
        (2 * conformalIntercept);

    const float pT = std::abs(bFieldInZ * inverseCurvature);

    if (pT < tripletMinPt) {
      if constexpr (doProfile) {
        failure = {detail::GbtsCut::Triplet::ValidationPt, pT, tripletMinPt};
      }
      return false;
    }

    if (pT > 5 * tripletMinPt) {  // relatively high-pT track

      if (tauRatio > 0.9f * tauRatioCut) {
        if constexpr (doProfile) {
          failure = {detail::GbtsCut::Triplet::ValidationHighPtTauRatio,
                     tauRatio, 0.9f * tauRatioCut};
        }
        return false;
      }
    }
  }

  return true;
}

/// Check to see if z0 of segment is within the expected z range of the
/// beamspot
///
/// Computed without a branch, so that the caller can fold it into one branch
/// with its other doublet cuts.
/// @param cfg Graph builder configuration
/// @param minZ0 Lower end of the z0 window the histogram spans
/// @param z0BitMask Sets allowed bins of allowed z value; an isolated node's
///                  is empty and fails
/// @param z0 Estimated z0 of segments z value at beamspot
/// @param z0HistoCoeff Scale factor that converts z coordinate into bin index
/// @return Whether segment is within beamspot range
bool checkZ0BitMask(const GbtsGraphBuilder::Config& cfg, const float minZ0,
                    const std::uint16_t z0BitMask, const float z0,
                    const float z0HistoCoeff) {
  // z0 is not range checked before this (doubletFilterRZ is optional and
  // evaluated beside it), so a bin outside the histogram is reachable: it
  // counts as unset. The shift is clamped so it stays in range; the range
  // test decides.
  const auto isSet = [z0BitMask](const std::int32_t bin) {
    const std::int32_t shift =
        std::clamp<std::int32_t>(bin, 0, detail::kGbtsZ0HistogramBins - 1);
    return ((static_cast<int>(bin >= 0) &
             static_cast<int>(bin < detail::kGbtsZ0HistogramBins) &
             (z0BitMask >> shift)) &
            1) != 0;
  };

  // the bin of z0 and either neighbour
  const float dz = z0 - minZ0;
  const auto bin = static_cast<std::int32_t>(z0HistoCoeff * dz);
  const auto binDown =
      static_cast<std::int32_t>(z0HistoCoeff * (dz - cfg.z0Resolution));
  const auto binUp =
      static_cast<std::int32_t>(z0HistoCoeff * (dz + cfg.z0Resolution));

  return (static_cast<int>(isSet(bin)) | static_cast<int>(isSet(binDown)) |
          static_cast<int>(isSet(binUp))) != 0;
}

/// A window's pairs that pass the doublet cuts: their positions in the
/// window, the ends the cuts were made on, and the tau and dphi/dr they gave.
/// The scan writes every pair and keeps it by advancing its count, so the
/// buffers hold a slot for each pair of the window.
struct KeptContainer {
  /// Make room for a window of @p size pairs; the buffers never shrink.
  void ensureSize(const std::size_t size) {
    if (phiIdx.size() >= size) {
      return;
    }
    phiIdx.resize(size);
    r1.resize(size);
    z1.resize(size);
    r2.resize(size);
    tau.resize(size);
    dPhiDr.resize(size);
  }

  std::vector<std::uint32_t> phiIdx;
  std::vector<float> r1;
  std::vector<float> z1;
  std::vector<float> r2;
  std::vector<float> tau;
  std::vector<float> dPhiDr;
};

}  // namespace

GbtsGraphBuilder::GbtsGraphBuilder(const Config& config,
                                   std::shared_ptr<const GbtsGeometry> geometry,
                                   std::unique_ptr<const Acts::Logger> logger)
    : m_cfg(config),
      m_geometry(std::move(geometry)),
      m_logger(std::move(logger)) {
  // An edge whose inner node is in a bin is the root of its chain at the
  // lowest level of the connections leaving the bin outwards.
  std::vector<std::uint32_t> rootLevel(
      m_geometry->numBins(), std::numeric_limits<std::uint8_t>::max());
  for (const GbtsBinGroup& bg : m_geometry->binGroups()) {
    for (const GbtsBinLink& link : bg.links) {
      rootLevel[bg.bin] =
          std::min<std::uint32_t>(rootLevel[bg.bin], link.minSeedLevel);
    }
  }

  // Cap at one more than the root level of each outer bin, so dropping an
  // edge never turns an outer edge into a new root. A chain can still grow
  // inwards, so each connection step further in lowers the level by one.
  m_binMinEdgeLevel = rootLevel;
  for (const GbtsBinGroup& bg : m_geometry->binGroups()) {
    for (const GbtsBinLink& link : bg.links) {
      m_binMinEdgeLevel[bg.bin] =
          std::min(m_binMinEdgeLevel[bg.bin], rootLevel[link.bin] + 1);
    }
  }
  // the groups come outside-in, so going through them inside-out settles a
  // bin graph without loops in one sweep
  for (bool changed = true; changed;) {
    changed = false;
    for (const GbtsBinGroup& bg :
         m_geometry->binGroups() | std::views::reverse) {
      // one edge less one step outwards, minimum of 1 (a single edge)
      const std::uint32_t outer = std::max(m_binMinEdgeLevel[bg.bin] - 1, 1u);
      for (const GbtsBinLink& link : bg.links) {
        if (outer < m_binMinEdgeLevel[link.bin]) {
          m_binMinEdgeLevel[link.bin] = outer;
          changed = true;
        }
      }
    }
  }
}

GbtsGraph GbtsGraphBuilder::buildTheGraph(
    const GbtsNodeStorage& nodeStorage, const float bFieldInZ,
    detail::GbtsProfiler::Record* const profile) const {
  return profile != nullptr
             ? buildTheGraphImpl<true>(nodeStorage, bFieldInZ, profile)
             : buildTheGraphImpl<false>(nodeStorage, bFieldInZ, nullptr);
}

template <bool doProfile>
GbtsGraph GbtsGraphBuilder::buildTheGraphImpl(
    const GbtsNodeStorage& nodeStorage, const float bFieldInZ,
    detail::GbtsProfiler::Record* const profile) const {
  GbtsGraph graph;
  std::vector<GbtsEdge>& edgeStorage = graph.edgeStorage;

  // the one z0 window of the seeding, held by the geometry
  const float minZ0 = m_geometry->z0Range().min;
  const float maxZ0 = m_geometry->z0Range().max;

  const float tripletPtMin = m_cfg.tripletPtFraction * m_cfg.minPt;

  const float ptScale = m_cfg.tuningPt / m_cfg.minPt;

  // the curvature cuts are made on dphi/dr, which is half the curvature
  const float dPhiDrCutHighEta = 0.5f * m_cfg.maxCurvatureHighEta * ptScale;
  const float dPhiDrCutLowEta = 0.5f * m_cfg.maxCurvatureLowEta * ptScale;
  const float deltaDPhiDrCut = 0.5f * m_cfg.maxDeltaCurvature;

  // (outer edge, inner edge) of every link, in the order they are made
  std::vector<std::pair<std::uint32_t, std::uint32_t>> links;

  // Scales the maximum number of edges by the number of space points using the
  // factor maxEdgesPerSP
  const auto maxEdges = static_cast<std::size_t>(
      m_cfg.maxEdgesPerSP * static_cast<float>(nodeStorage.numberOfNodes()));

  edgeStorage.reserve(maxEdges);

  // scale factor to get indexes of binned beamspot
  const float z0HistoCoeff =
      detail::kGbtsZ0HistogramBins / (maxZ0 - minZ0 + 1e-6f);

  const detail::GbtsNodeView nodeView = nodeStorage.nodeView();
  const std::span<const detail::GbtsNodeParams> params =
      nodeStorage.nodeParams();
  std::vector<detail::GbtsNodeEdgeInfo> edgeInfo(nodeStorage.numberOfNodes());

  // the widest window slid over each bin, which is how far its phi index has to
  // reach past the wrap-around
  std::vector<float> maxPhiWindow(m_geometry->numBins(), 0.f);
  for (const GbtsBinGroup& bg : m_geometry->binGroups()) {
    const detail::GbtsEtaBinInfo& innerBin = nodeStorage.etaBin(bg.bin);
    if (innerBin.empty()) {
      continue;
    }
    for (const GbtsBinLink& link : bg.links) {
      const detail::GbtsEtaBinInfo& outerBin = nodeStorage.etaBin(link.bin);
      if (!outerBin.empty()) {
        maxPhiWindow[link.bin] = std::max(
            maxPhiWindow[link.bin],
            phiWindow(m_cfg, ptScale,
                      std::fabs(outerBin.maxRadius - innerBin.minRadius)));
      }
    }
  }

  // the phi index of every bin a window slides over
  std::vector<PhiNodes> phiNodes(m_geometry->numBins());
  for (std::uint32_t bin = 0; bin < m_geometry->numBins(); ++bin) {
    if (maxPhiWindow[bin] > 0) {
      // the shift by 2pi rounds, so a little more than the window
      phiNodes[bin] = makePhiNodes(nodeStorage.etaBin(bin).nodes, params,
                                   maxPhiWindow[bin] + 1e-4f);
    }
  }

  // reused across bin groups so that the windows are allocated once
  std::vector<SlidingWindow> phiSlidingWindow;

  KeptContainer kept;

  // per window: the nodes of its bin that the z0 histogram or the chain pruning
  // keeps; reused across bin groups as the windows are
  std::vector<PhiNodes> connectedPhiNodes;

  // per edge its level, the longest chain outwards, saturated; per node the
  // highest level of its edges
  std::vector<std::uint8_t> edgeLevel;
  std::vector<std::uint8_t> nodeLevel(nodeStorage.numberOfNodes(), 0);

  const bool calibrate = m_cfg.calibrateStrips && nodeStorage.hasStrips();

  // Put a strip node back where a direction says it crossed. Both ends, since
  // the nominal position sits on the inner strip and the calibrated one on the
  // outer. A direction that misses either strip is no crossing at all.
  const auto calibrateNode = [&](const SpacePointIndex node,
                                 const std::array<float, 3>& direction,
                                 float& r, float& z) {
    std::array<float, 3> point{};
    if (!Acts::detail::calibrateOuterStripSpacePoint(
            direction, nodeStorage.strip(node), point,
            m_cfg.maxStripLengthFraction)) {
      return false;
    }
    r = fastHypot(point[0], point[1]);
    z = point[2];
    return true;
  };

  // profiling: a doublet or triplet some cut rejected, by the caller's indices
  using DoubletCut = detail::GbtsCut::Doublet;
  using TripletCut = detail::GbtsCut::Triplet;
  [[maybe_unused]] const auto rejectDoublet =
      [&](const SpacePointIndex inner, const SpacePointIndex outer,
          const detail::GbtsCut cut, const float value = 0.f,
          const float threshold = 0.f) {
        profile->rejectedDoublets.push_back(
            {.inner = nodeStorage.spacePointIndex(inner),
             .outer = nodeStorage.spacePointIndex(outer),
             .cut = cut,
             .value = value,
             .threshold = threshold});
      };
  [[maybe_unused]] const auto rejectTriplet =
      [&](const SpacePointIndex inner, const SpacePointIndex middle,
          const SpacePointIndex outer, const detail::GbtsCut cut,
          const float value, const float threshold) {
        profile->rejectedTriplets.push_back(
            {.inner = nodeStorage.spacePointIndex(inner),
             .middle = nodeStorage.spacePointIndex(middle),
             .outer = nodeStorage.spacePointIndex(outer),
             .cut = cut,
             .value = value,
             .threshold = threshold});
      };

  // profiling: per window, whether its nodes would have been filtered below,
  // which a profiler does not do, so that it records those pairs
  [[maybe_unused]] std::vector<bool> windowFiltersNodes;

  // loop over bin groups
  for (const auto& bg : m_geometry->binGroups()) {
    const detail::GbtsEtaBinInfo& innerBin = nodeStorage.etaBin(bg.bin);

    if (innerBin.empty()) {
      continue;
    }

    const float rb1 = innerBin.minRadius;

    const std::int32_t barrelOrder1 = innerBin.barrelOrder;

    const bool isPixel1 = innerBin.technology == GbtsLayerTechnology::Pixel;
    const bool isPixelBarrel1 = barrelOrder1 >= 0;

    const bool useZ0Histogram =
        barrelOrder1 >= 0 && barrelOrder1 <= m_cfg.z0HistogramMaxBarrelOrder;
    const bool useMatchBeforeCreate =
        m_cfg.matchBeforeCreate && barrelOrder1 >= 0 &&
        barrelOrder1 <= m_cfg.matchBeforeCreateMaxBarrelOrder;

    // An edge of this bin below this level is on no chain long enough for a
    // seed. Its level is final once it is linked, as the outer bins are built
    // first. Every edge has level 1, so 1 prunes nothing.
    const std::uint32_t minLevel1 = m_binMinEdgeLevel[bg.bin];
    const bool pruneGroup = minLevel1 > 1;

    // prepare a sliding window for each non-empty bin2 in the group

    phiSlidingWindow.clear();
    if constexpr (doProfile) {
      windowFiltersNodes.clear();
    }

    // loop over n2 eta-bins in L2 layers
    for (const GbtsBinLink& link : bg.links) {
      const detail::GbtsEtaBinInfo& outerBin = nodeStorage.etaBin(link.bin);

      if (outerBin.empty()) {
        continue;
      }

      const float rb2 = outerBin.maxRadius;

      const float deltaPhi = phiWindow(m_cfg, ptScale, std::fabs(rb2 - rb1));

      const PhiNodes& binPhiNodes = phiNodes[link.bin];

      kept.ensureSize(binPhiNodes.size());

      SlidingWindow& window = phiSlidingWindow.emplace_back();
      window.phiNodes = binPhiNodes.data();
      window.numPhiNodes = static_cast<std::uint32_t>(binPhiNodes.size());
      window.deltaPhi = deltaPhi;
      window.barrelOrder = outerBin.barrelOrder;
      window.tauRatioCutInner = link.tauRatioCutInner;
      window.tauRatioCutOuter = link.tauRatioCutOuter;
      window.minSeedLevel = link.minSeedLevel;
      window.linkIndex =
          bg.firstLink + static_cast<std::uint32_t>(&link - bg.links.data());
      window.type = outerBin.type;
      window.technology = outerBin.technology;
      window.minRadius = outerBin.minRadius;
      window.maxRadius = outerBin.maxRadius;
      window.minZ = outerBin.minZ;
      window.maxZ = outerBin.maxZ;

      // Isolated n2 nodes are skipped below for every n1 of this group, and
      // the branch is unpredictable. Filter them out of the window once
      // instead, and with the chain pruning the n2 nodes whose chains are too
      // short. Not for the group's own bin: its nodes gain connections as n1
      // is processed. Not with a profiler either, which records those pairs.
      const bool filterNodes =
          (useZ0Histogram || pruneGroup) && link.bin != bg.bin;
      if constexpr (doProfile) {
        windowFiltersNodes.push_back(filterNodes);
      }
      if (!doProfile && filterNodes) {
        const std::size_t windowIdx = phiSlidingWindow.size() - 1;
        // growing the outer vector moves the inner ones, which keeps their
        // buffers, so earlier windows' pointers stay valid
        if (connectedPhiNodes.size() <= windowIdx) {
          connectedPhiNodes.resize(windowIdx + 1);
        }
        PhiNodes& connected = connectedPhiNodes[windowIdx];
        connected.clear();
        for (const auto& phiNode : binPhiNodes) {
          const detail::GbtsNodeEdgeInfo& n2Info = edgeInfo[phiNode.second];
          const bool keep =
              (!useZ0Histogram || n2Info.isConnected != 0) &&
              (!pruneGroup || nodeLevel[phiNode.second] + 1u >= minLevel1);
          if (keep) {
            connected.push_back(phiNode);
          }
        }
        window.phiNodes = connected.data();
        window.numPhiNodes = static_cast<std::uint32_t>(connected.size());
      }
    }

    // in GBTSv3 the outer loop goes over n1 nodes in the Layer 1 bin
    for (SpacePointIndex n1Idx = innerBin.nodes.first;
         n1Idx < innerBin.nodes.second; ++n1Idx) {
      // initialization using the top watermark of the edge storage
      edgeInfo[n1Idx].firstEdge =
          static_cast<std::uint32_t>(edgeStorage.size());

      // the counter for the incoming graph edges created for n1
      std::uint16_t numCreatedEdges = 0;

      std::uint8_t maxLevel1 = 0;

      bool isConnected = false;

      std::array<std::uint8_t, detail::kGbtsZ0HistogramBins> z0Histo = {};

      const detail::GbtsNodeParams& n1pars = params[n1Idx];

      const float phi1 = n1pars.phi;
      const float r1 = n1pars.r;
      const float z1 = n1pars.z;

      // n1's side of the tau window, the same for every n2
      const float maxTau1 = std::min(m_cfg.maxAbsTau, n1pars.maxTau);

      // Forced inline: it runs for every pair of a window, and since the graph
      // building became a template for the profiler the compiler no longer
      // inlines it on its own, which cost ~5% of the seeding.
      const auto passesDoubletCuts =
          [&](const detail::GbtsNodeParams& n2pars,
              const std::uint16_t nodeInfo, const float r1c, const float z1c,
              const float tau,
              const float dPhiDr) __attribute__((always_inline)) {
            const float ftau = std::abs(tau);
            // The doublet cuts as one test rather than a branch each: which cut
            // a pair fails depends on the data, so separate branches
            // mispredict. Equivalent to the separate cuts for finite values
            // (dr >= minDeltaRadius > 0 by default). First maxAbsTau and both
            // nodes' tau windows; z0 is bounded only by the detector's size,
            // which keeps the casts below in range,
            const float minTau = std::max(n1pars.minTau, n2pars.minTau);
            const float maxTau = std::min(maxTau1, n2pars.maxTau);
            const bool inTauWindow = (static_cast<int>(ftau >= minTau) &
                                      static_cast<int>(ftau <= maxTau)) != 0;

            const float z0 = z1c - r1c * tau;

            // then the z0 histogram, the z0 range and the curvature cut. The
            // two flags are fixed per bin group, so their branches are
            // predicted.
            const bool inZ0Histogram =
                !useZ0Histogram ||
                checkZ0BitMask(m_cfg, minZ0, nodeInfo, z0, z0HistoCoeff);

            const bool inZ0Range =
                !m_cfg.doubletFilterRZ || (static_cast<int>(z0 >= minZ0) &
                                           static_cast<int>(z0 <= maxZ0)) != 0;

            const float dPhiDrCut = ftau < m_cfg.curvatureSplitAbsTau
                                        ? dPhiDrCutLowEta
                                        : dPhiDrCutHighEta;

            const bool inCurvature = std::abs(dPhiDr) <= dPhiDrCut;

            return (static_cast<int>(inTauWindow) &
                    static_cast<int>(inZ0Histogram) &
                    static_cast<int>(inZ0Range) &
                    static_cast<int>(inCurvature)) != 0;
          };

      // profiling: the folded cuts do not say which one a pair failed, so they
      // are gone through again, one at a time in the order they are listed
      // above, and the first that fails is recorded
      [[maybe_unused]] const auto rejectFoldedCut =
          [&](const SpacePointIndex n2Idx, const detail::GbtsNodeParams& n2pars,
              const std::uint16_t nodeInfo, const float r1c, const float z1c,
              const float tau, const float dPhiDr) {
            const float ftau = std::abs(tau);
            if (ftau > m_cfg.maxAbsTau) {
              rejectDoublet(n1Idx, n2Idx, DoubletCut::MaxAbsTau, ftau,
                            m_cfg.maxAbsTau);
              return;
            }
            if (ftau < n1pars.minTau || ftau > n1pars.maxTau) {
              rejectDoublet(
                  n1Idx, n2Idx, DoubletCut::InnerTauWindow, ftau,
                  ftau < n1pars.minTau ? n1pars.minTau : n1pars.maxTau);
              return;
            }
            if (ftau < n2pars.minTau || ftau > n2pars.maxTau) {
              rejectDoublet(
                  n1Idx, n2Idx, DoubletCut::OuterTauWindow, ftau,
                  ftau < n2pars.minTau ? n2pars.minTau : n2pars.maxTau);
              return;
            }
            const float z0 = z1c - r1c * tau;
            // an empty mask fails the histogram whatever z0 is
            if (useZ0Histogram && nodeInfo == 0) {
              rejectDoublet(n1Idx, n2Idx, DoubletCut::IsolatedOuterNode);
              return;
            }
            if (useZ0Histogram &&
                !checkZ0BitMask(m_cfg, minZ0, nodeInfo, z0, z0HistoCoeff)) {
              rejectDoublet(n1Idx, n2Idx, DoubletCut::Z0Histogram, z0);
              return;
            }
            if (m_cfg.doubletFilterRZ && (z0 < minZ0 || z0 > maxZ0)) {
              rejectDoublet(n1Idx, n2Idx, DoubletCut::Z0Range, z0,
                            z0 < minZ0 ? minZ0 : maxZ0);
              return;
            }
            const float dPhiDrCut = ftau < m_cfg.curvatureSplitAbsTau
                                        ? dPhiDrCutLowEta
                                        : dPhiDrCutHighEta;
            // the last cut left: a cut added to passesDoubletCuts alone would
            // end up here under the wrong name
            assert(!(std::abs(dPhiDr) <= dPhiDrCut));
            rejectDoublet(n1Idx, n2Idx, DoubletCut::Curvature,
                          2 * std::abs(dPhiDr), 2 * dPhiDrCut);
          };

      // The tau range a doublet from n1 can pass the cuts below with: n1's own
      // |tau| window, narrowed by the z0 range when doubletFilterRZ
      // is on. A window whose bin it cannot reach is skipped whole below.
      float minReachTau = -maxTau1;
      float maxReachTau = maxTau1;
      if (m_cfg.doubletFilterRZ && r1 > 0) {
        minReachTau = std::max(minReachTau, (z1 - maxZ0) / r1);
        maxReachTau = std::min(maxReachTau, (z1 - minZ0) / r1);
      }

      // Whether a pair with n2 in a window with tau in [tauLo, tauHi] could
      // land in the window's bin, z2 - z1 being tau * dr. The float rounding
      // of the bounds is far below the margin, which only keeps the test from
      // skipping a pair the exact cuts below would keep.
      constexpr float kReachMargin = 1 * UnitConstants::mm;
      const auto binInReach = [&](const SlidingWindow& window,
                                  const float tauLo, const float tauHi) {
        // dr >= minDeltaRadius > 0 here (a window whose bin lies wholly within
        // minDeltaRadius of n1 is skipped before this is called), so tau * dr
        // grows with tau and the corners below bound it
        assert(m_cfg.minDeltaRadius > 0);
        const float drLo =
            std::max(window.minRadius - r1, m_cfg.minDeltaRadius);
        const float drHi = window.maxRadius - r1;
        if (tauLo > tauHi) {
          return false;
        }
        const float zLo =
            z1 + std::min(tauLo * drLo, tauLo * drHi) - kReachMargin;
        const float zHi =
            z1 + std::max(tauHi * drLo, tauHi * drHi) + kReachMargin;
        return zHi >= window.minZ && zLo <= window.maxZ;
      };

      // the chord of a pair, which only the strip path below reads
      float x1 = 0.f;
      float y1 = 0.f;
      if (calibrate) {
        const detail::GbtsNodePosition& position = nodeView.positions[n1Idx];
        x1 = position.x;
        y1 = position.y;
      }

      // the intermediate loop over sliding windows
      for (auto& slw : phiSlidingWindow) {
        const std::int32_t barrelOrder2 = slw.barrelOrder;

        const bool isPixel2 = slw.technology == GbtsLayerTechnology::Pixel;
        const bool isPixelBarrel2 = barrelOrder2 >= 0;

        const bool stripPair = calibrate && (!isPixel1 || !isPixel2);

        // No pair of the window is in reach: every one would fail the radius,
        // |tau| or z0 cuts below. A strip pair's ends move, so it is
        // not judged here. Skipping leaves firstIt behind; the next visit
        // catches up. A profiler records the cut each of those pairs fails, so
        // it sees them all.
        if (!doProfile && !stripPair) {
          if (slw.maxRadius - r1 < m_cfg.minDeltaRadius) {
            continue;
          }
          // n1's |tau| window leaves out (-minTau, minTau): test each sign on
          // its own, or the gap would count as reachable
          const bool inReach =
              n1pars.minTau > 0
                  ? binInReach(slw, std::max(minReachTau, n1pars.minTau),
                               maxReachTau) ||
                        binInReach(slw, minReachTau,
                                   std::min(maxReachTau, -n1pars.minTau))
                  : binInReach(slw, minReachTau, maxReachTau);
          if (!inReach) {
            continue;
          }
        }

        const float deltaPhi = slw.deltaPhi;

        // sliding window phi1 +/- deltaPhi

        const float minPhi = phi1 - deltaPhi;
        const float maxPhi = phi1 + deltaPhi;

        // the inner loop over n2 nodes using sliding window: first scanned
        // with no branch on the doublet cuts, keeping the pairs that pass them
        // in order. An isolated n2's empty z0 mask fails them, so it is
        // dropped here too.
        std::uint32_t numKept = 0;
        for (std::uint32_t n2PhiIdx = slw.firstIt; n2PhiIdx < slw.numPhiNodes;
             ++n2PhiIdx) {
          const float phi2 = slw.phiNodes[n2PhiIdx].first;

          if (phi2 < minPhi) {
            // update the window position
            slw.firstIt = n2PhiIdx;
            continue;
          }
          if (phi2 > maxPhi) {
            // break and go to the next window
            break;
          }

          const SpacePointIndex n2Idx = slw.phiNodes[n2PhiIdx].second;

          const std::uint16_t nodeInfo = edgeInfo[n2Idx].isConnected;

          // profiling: the n2 nodes the window would have left out, in the
          // order of the filter's conditions
          if constexpr (doProfile) {
            if (windowFiltersNodes[static_cast<std::size_t>(
                    &slw - phiSlidingWindow.data())]) {
              if (useZ0Histogram && nodeInfo == 0) {
                rejectDoublet(n1Idx, n2Idx, DoubletCut::IsolatedOuterNode);
                continue;
              }
              if (pruneGroup && nodeLevel[n2Idx] + 1u < minLevel1) {
                rejectDoublet(n1Idx, n2Idx, DoubletCut::ShortChainOuterNode,
                              static_cast<float>(nodeLevel[n2Idx] + 1u),
                              static_cast<float>(minLevel1));
                continue;
              }
            }
          }

          const detail::GbtsNodeParams& n2pars = params[n2Idx];

          const float r2 = n2pars.r;

          float dr = r2 - r1;

          // On the nominal radii, so an endcap pair the slide would have
          // opened up is lost here. The cheap reject is worth more.
          if (dr < m_cfg.minDeltaRadius) {
            if constexpr (doProfile) {
              rejectDoublet(n1Idx, n2Idx, DoubletCut::MinDeltaRadius, dr,
                            m_cfg.minDeltaRadius);
            }
            continue;
          }

          const float z2 = n2pars.z;

          // the ends as the pair puts them: nominal, or slid along the strip
          // when resolved. Azimuth is kept as it was -- exactly right in the
          // barrel, and to the stereo angle in the endcap, where the strip
          // slid along is a hair off radial.
          float r1c = r1;
          float z1c = z1;
          float r2c = r2;
          float z2c = z2;

          if (stripPair) {
            // skip isolated nodes as their incoming edges lead to nowhere; only
            // the group's own bin can still hold them here
            if (useZ0Histogram && (nodeInfo == 0)) {
              if constexpr (doProfile) {
                rejectDoublet(n1Idx, n2Idx, DoubletCut::IsolatedOuterNode);
              }
              continue;
            }

            // A circle's chord bisects the tangent directions, so turning the
            // chord by the pair's own azimuth difference gives each tangent.
            const detail::GbtsNodePosition& position =
                nodeView.positions[n2Idx];
            const float dx = position.x - x1;
            const float dy = position.y - y1;
            const float dzc = z2 - z1;
            const float turn = phi2 - phi1;

            bool resolved = true;
            if (!isPixel1) {
              resolved = calibrateNode(
                  n1Idx, {dx + dy * turn, dy - dx * turn, dzc}, r1c, z1c);
            }
            if (resolved && !isPixel2) {
              resolved = calibrateNode(
                  n2Idx, {dx - dy * turn, dy + dx * turn, dzc}, r2c, z2c);
            }
            if (!resolved) {
              if constexpr (doProfile) {
                rejectDoublet(n1Idx, n2Idx, DoubletCut::StripCrossing);
              }
              continue;
            }

            dr = r2c - r1c;
            if (dr < m_cfg.minDeltaRadius) {
              if constexpr (doProfile) {
                rejectDoublet(n1Idx, n2Idx, DoubletCut::MinDeltaRadius, dr,
                              m_cfg.minDeltaRadius);
              }
              continue;
            }
          }

          const float tau = (z2c - z1c) / dr;
          // about 1 / (2 R) for a track from the beam line, half the curvature
          const float dPhiDr = (phi2 - phi1) / dr;

          // written for every pair, kept by advancing numKept
          kept.phiIdx[numKept] = n2PhiIdx;
          kept.r1[numKept] = r1c;
          kept.z1[numKept] = z1c;
          kept.r2[numKept] = r2c;
          kept.tau[numKept] = tau;
          kept.dPhiDr[numKept] = dPhiDr;
          const bool passes =
              passesDoubletCuts(n2pars, nodeInfo, r1c, z1c, tau, dPhiDr);
          numKept += static_cast<std::uint32_t>(passes);
          if constexpr (doProfile) {
            if (!passes) {
              rejectFoldedCut(n2Idx, n2pars, nodeInfo, r1c, z1c, tau, dPhiDr);
            }
          }
        }

        // the inner loop over the n2 nodes kept
        for (std::uint32_t i = 0; i < numKept; ++i) {
          const std::uint32_t n2PhiIdx = kept.phiIdx[i];
          const float phi2 = slw.phiNodes[n2PhiIdx].first;

          const SpacePointIndex n2Idx = slw.phiNodes[n2PhiIdx].second;

          const detail::GbtsNodeEdgeInfo& n2Info = edgeInfo[n2Idx];

          const std::uint32_t n2FirstEdge = n2Info.firstEdge;
          const std::uint16_t n2NumEdges = n2Info.numEdges;
          const std::uint32_t n2LastEdge = n2FirstEdge + n2NumEdges;

          // the ends, tau and dphi/dr as the scan made them
          const float r1c = kept.r1[i];
          const float z1c = kept.z1[i];
          const float r2c = kept.r2[i];
          const float tau = kept.tau[i];
          const float dPhiDr = kept.dPhiDr[i];

          const float z0 = z1c - r1c * tau;

          const float hypotTau = fastHypot(1, tau);
          const float expEta = hypotTau - tau;
          // 1 / expEta, since (hypotTau - tau) * (hypotTau + tau) == 1. The
          // sum is also the better conditioned form for large tau.
          const float invExpEta = hypotTau + tau;

          // match edge candidate against edges incoming to n2
          if (useMatchBeforeCreate) {
            // we must have enough incoming edges to decide
            bool isGood = n2NumEdges <= m_cfg.matchBeforeCreateMaxEdges;

            if (!isGood) {
              const float uat1 = invExpEta;

              for (std::uint32_t n2InIdx = n2FirstEdge; n2InIdx < n2LastEdge;
                   ++n2InIdx) {
                const float tau2 = edgeStorage[n2InIdx].p[0];
                const float tauRatio = tau2 * uat1 - 1.0f;

                if (std::abs(tauRatio) > m_cfg.tauRatioPrecut) {  // bad match
                  continue;
                }
                isGood = true;  // good match found
                break;
              }
            }

            if (!isGood) {  // no match found, skip creating [n1 <- n2] edge
              if constexpr (doProfile) {
                // the closest match there was
                float bestTauRatio = std::numeric_limits<float>::max();
                for (std::uint32_t n2InIdx = n2FirstEdge; n2InIdx < n2LastEdge;
                     ++n2InIdx) {
                  bestTauRatio = std::min(
                      bestTauRatio,
                      std::abs(edgeStorage[n2InIdx].p[0] * invExpEta - 1.0f));
                }
                rejectDoublet(n1Idx, n2Idx, DoubletCut::MatchBeforeCreate,
                              bestTauRatio, m_cfg.tauRatioPrecut);
              }
              continue;
            }
          }

          const float dPhi2 = dPhiDr * r2c;
          const float dPhi1 = dPhiDr * r1c;

          if (edgeStorage.size() < maxEdges) {
            const auto newEdgeIdx =
                static_cast<std::uint32_t>(edgeStorage.size());

            edgeStorage.emplace_back(n1Idx, n2Idx, slw.tauRatioCutOuter,
                                     isPixelBarrel2, slw.minSeedLevel, expEta,
                                     dPhiDr, phi1 + dPhi1);
            edgeStorage.back().linkIndex = slw.linkIndex;

            ++numCreatedEdges;

            const float uat2 = invExpEta;
            const float phi2u = phi2 + dPhi2;
            const float dPhiDr2 = dPhiDr;

            const std::size_t numLinks = links.size();
            std::uint8_t level = 1;

            // looking for neighbours of the new edge
            for (std::uint32_t outerEdgeIdx = n2FirstEdge;
                 outerEdgeIdx < n2LastEdge; ++outerEdgeIdx) {
              GbtsEdge* pS = &edgeStorage[outerEdgeIdx];

              const float absTauRatio = std::abs(pS->p[0] * uat2 - 1.0f);

              // the looser of the cuts the two layer pairs carry
              const float tauRatioCut =
                  std::max(slw.tauRatioCutInner, pS->tauRatioCut);

              if (absTauRatio > tauRatioCut) {
                if constexpr (doProfile) {
                  rejectTriplet(n1Idx, n2Idx, pS->n2, TripletCut::TauRatio,
                                absTauRatio, tauRatioCut);
                }
                continue;  // bad match
              }

              const bool isPixelBarrel3 = pS->n2PixelBarrel;

              float dPhi = phi2u - pS->p[2];

              if (dPhi < -std::numbers::pi_v<float>) {
                dPhi += 2 * std::numbers::pi_v<float>;
              } else if (dPhi > std::numbers::pi_v<float>) {
                dPhi -= 2 * std::numbers::pi_v<float>;
              }

              if (std::abs(dPhi) > m_cfg.cutDPhiMax) {
                if constexpr (doProfile) {
                  rejectTriplet(n1Idx, n2Idx, pS->n2, TripletCut::DeltaPhi,
                                std::abs(dPhi), m_cfg.cutDPhiMax);
                }
                continue;
              }

              const float deltaDPhiDr = dPhiDr2 - pS->p[1];

              if (deltaDPhiDr < -deltaDPhiDrCut ||
                  deltaDPhiDr > deltaDPhiDrCut) {
                if constexpr (doProfile) {
                  rejectTriplet(
                      n1Idx, n2Idx, pS->n2, TripletCut::DeltaCurvature,
                      2 * std::abs(deltaDPhiDr), m_cfg.maxDeltaCurvature);
                }
                continue;
              }

              // marginal in all three at once
              if (m_cfg.useSumRatioCut) {
                const float sumRatio = absTauRatio / tauRatioCut +
                                       std::abs(dPhi) / m_cfg.cutDPhiMax +
                                       std::abs(deltaDPhiDr) / deltaDPhiDrCut;
                if (sumRatio > m_cfg.sumRatioCutMax) {
                  if constexpr (doProfile) {
                    rejectTriplet(n1Idx, n2Idx, pS->n2, TripletCut::SumRatio,
                                  sumRatio, m_cfg.sumRatioCutMax);
                  }
                  continue;
                }
              }

              // final check: cuts on pT and d0
              if (m_cfg.validateTriplets && isPixelBarrel1 && isPixelBarrel2 &&
                  isPixelBarrel3) {
                const std::array<SpacePointIndex, 3> candidateTriplet = {
                    n1Idx, n2Idx, pS->n2};

                detail::GbtsCutFailure failure;
                if (!validateTriplet<doProfile>(
                        m_cfg, nodeView, candidateTriplet, tripletPtMin,
                        absTauRatio, m_cfg.tauRatioCut, bFieldInZ, failure)) {
                  if constexpr (doProfile) {
                    rejectTriplet(n1Idx, n2Idx, pS->n2, failure.cut,
                                  failure.value, failure.threshold);
                  }
                  continue;
                }
              }

              links.emplace_back(outerEdgeIdx, newEdgeIdx);

              if (edgeLevel[outerEdgeIdx] >= level) {
                const std::uint8_t outerLevel = edgeLevel[outerEdgeIdx];
                level = outerLevel == std::numeric_limits<std::uint8_t>::max()
                            ? outerLevel
                            : static_cast<std::uint8_t>(outerLevel + 1);
              }

              isConnected = true;  // there is at least one good match

              // edge confirmed - update z0 histogram. Only doubletFilterRZ
              // holds z0 to the histogram range, and it is optional.
              if (const auto z0BinIndex =
                      static_cast<std::int32_t>(z0HistoCoeff * (z0 - minZ0));
                  z0BinIndex >= 0 &&
                  z0BinIndex < detail::kGbtsZ0HistogramBins) {
                ++z0Histo[static_cast<std::size_t>(z0BinIndex)];
              }
            }

            if (pruneGroup && level < minLevel1) {
              if constexpr (doProfile) {
                rejectDoublet(n1Idx, n2Idx, DoubletCut::ShortChain,
                              static_cast<float>(level),
                              static_cast<float>(minLevel1));
              }
              // A pruned edge's z0 stays in the histogram, so that the z0 cut
              // further in is the same as without the pruning.
              links.resize(numLinks);
              edgeStorage.pop_back();
              --numCreatedEdges;
            } else {
              edgeLevel.push_back(level);
              maxLevel1 = std::max(maxLevel1, level);
              // profiling: the edge and its links, now that it is kept
              if constexpr (doProfile) {
                profile->edges.push_back(
                    {.inner = nodeStorage.spacePointIndex(n1Idx),
                     .outer = nodeStorage.spacePointIndex(n2Idx)});
                for (std::size_t k = numLinks; k < links.size(); ++k) {
                  profile->links.push_back(
                      {.inner = nodeStorage.spacePointIndex(n1Idx),
                       .middle = nodeStorage.spacePointIndex(n2Idx),
                       .outer = nodeStorage.spacePointIndex(
                           edgeStorage[links[k].first].n2)});
                }
              }
            }
          } else if constexpr (doProfile) {
            rejectDoublet(n1Idx, n2Idx, DoubletCut::EdgeLimit,
                          static_cast<float>(edgeStorage.size()),
                          static_cast<float>(maxEdges));
          }
        }  // loop over n2 (outer) nodes inside a sliding window on n2 bin
      }  // loop over sliding windows associated with n2 bins

      // updating the n1 node attributes

      edgeInfo[n1Idx].numEdges = numCreatedEdges;
      nodeLevel[n1Idx] = maxLevel1;
      if (isConnected) {
        std::uint16_t z0BitMask = 0x0;

        for (std::int32_t bIdx = 0; bIdx < detail::kGbtsZ0HistogramBins;
             ++bIdx) {
          if (z0Histo[static_cast<std::size_t>(bIdx)] == 0) {
            continue;
          }

          z0BitMask |= (1 << bIdx);
        }

        // non-zero mask indicates that there is at least one connected edge
        edgeInfo[n1Idx].isConnected = z0BitMask;
      }

    }  // loop over n1 (inner) nodes
  }  // loop over bin groups: a single n1 bin and multiple n2 bins

  if (edgeStorage.size() >= maxEdges) {
    ACTS_WARNING(
        "Maximum number of graph edges exceeded - possible efficiency loss "
        << edgeStorage.size());
  }

  // the inner neighbours of each edge in one list, in the order of the links
  const auto nEdges = static_cast<std::uint32_t>(edgeStorage.size());

  // count the inner neighbours of each edge
  graph.neighbourOffsets.assign(nEdges + 1, 0);
  for (const auto& [outer, inner] : links) {
    graph.neighbourOffsets[outer + 1]++;
  }

  // turn the counts into the position of each edge's first neighbour
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    graph.neighbourOffsets[e + 1] += graph.neighbourOffsets[e];
  }

  // put each inner neighbour at the next free position of its edge
  graph.neighbours.resize(links.size());
  std::vector<std::uint32_t> nextSlot(graph.neighbourOffsets.begin(),
                                      graph.neighbourOffsets.end() - 1);
  for (const auto& [outer, inner] : links) {
    graph.neighbours[nextSlot[outer]] = inner;
    nextSlot[outer]++;
  }

  return graph;
}

}  // namespace Acts::Experimental
