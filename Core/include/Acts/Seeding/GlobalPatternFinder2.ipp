// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/GlobalPatternFinder2.hpp"

#include "Acts/Definitions/Units.hpp"
#include "Acts/Seeding/detail/CompSpacePointAuxiliaries.hpp"
#include "Acts/Surfaces/detail/PlanarHelper.hpp"
#include "Acts/Utilities/AxisDefinitions.hpp"
#include "Acts/Utilities/Helpers.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/UnitVectors.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"
#include "Acts/Utilities/detail/periodic.hpp"
#include <algorithm>

namespace Acts::Experimental::detail::v2 {
using namespace UnitLiterals;

inline GlobalPatternFinder::GlobalPatternFinder(
    Config&& config, std::unique_ptr<const Logger> outputLogger)
    : m_cfg{std::move(config)}, m_logger{std::move(outputLogger)} {
  if (m_cfg.minSeedLineLayers < 2u) {
    throw std::invalid_argument("minSeedLineLayers must be at least 2");
  }
  if (m_cfg.beamSpotNSigma <= 0.) {
    throw std::invalid_argument("beamSpotNSigma must be positive");
  }
  if (m_cfg.seedLineMaxSharedFraction < 0. || m_cfg.seedLineMaxSharedFraction > 1.) {
    throw std::invalid_argument("seedLineMaxSharedFraction must be in [0, 1]");
  }
  if (m_cfg.bucketMargin.x() < 0. || m_cfg.bucketMargin.y() < 0. || m_cfg.bucketMargin.z() < 0.) {
    throw std::invalid_argument("bucketMargin must not be negative");
  }
}

template <PatternTopology Topology_t>
std::vector<GlobalPatternFinder::OutputPattern<Topology_t>>
GlobalPatternFinder::findPatterns(
    const GeometryContext& gctx, const Topology_t& topology,
    BucketSpan_t<Topology_t> buckets,
    const BeamspotOpt_t& beamSpot) const
{
  /// 1. Per-bucket information: group, seed flag, transform, local box
  using BucketInfo_t = BucketInfo<Topology_t>;
  const std::vector<BucketInfo_t> bucketInfos{
      prepareEvent(gctx, topology, buckets)};
  if (bucketInfos.empty()) {
    ACTS_DEBUG(__func__ << "() no buckets");
    return {};
  }
 
  /// 2. Seeding: the seed buckets in the input order
  for (const BucketInfo_t& info : bucketInfos) {
    if (!topology.isSeedBucket(*info.bucket)) {
      continue;
    }
    /// 3. Seed lines in the local frame of the bucket
    for (const auto& seedLine : findSeedLines(info, topology, beamSpot)) {
      /*
      /// 4. A seed line whose hits are already in a pattern is not tried again
      if (usedHits.isUsed(seedLine)) {
        continue;
      }
      */

      /// 5. Compatible buckets: the seed line through their boxes
      const std::vector<BucketInfo_t> targetBuckets{
          compatibleBuckets(info, seedLine, topology, bucketInfos, beamSpot)};
      if (targetBuckets.empty()) {
        continue;
      }
      /*
      /// 6. Pattern building on the hits of the seed and compatible buckets
      ///    (chain enumeration with the residual math); the best chain of the seed
      if (std::optional<Candidate> best{buildPattern(seedLine, targetBuckets, bucketInfos, beamSpot)}) {
        usedHits.mark(*best);
        candidates.push_back(std::move(*best));
      }
      */
    }
  }
  /*
  /// 7. Global resolution of the overlapping candidates, by quality
  resolveOverlaps(candidates);
  /// 8. Phi-only hits and conversion to the user's space points
  std::vector<OutputPattern> patterns{};
  patterns.reserve(candidates.size());
  for (const Candidate& candidate : candidates) {
    patterns.push_back(toOutputPattern(candidate, infos, beamSpot));
  }
  ACTS_DEBUG(__func__ << "() " << infos.size() << " buckets, " << patterns.size()
                      << " patterns");
  
  return patterns;
  */
  return{};
}

template <PatternTopology Topology_t>
std::vector<GlobalPatternFinder::BucketInfo<Topology_t>>
  GlobalPatternFinder::prepareEvent(
    const GeometryContext& gctx, const Topology_t& topology,
    BucketSpan_t<Topology_t> buckets) const
{
  using Info_t = BucketInfo<Topology_t>;
  std::vector<Info_t> infos{};
  infos.reserve(buckets.size());
  for (const auto* bucket : buckets) {
    if (bucket->empty()) {
      continue;
    }
    Info_t& info{infos.emplace_back()};
    info.bucket = bucket;
    info.group = topology.group(*bucket);
    info.localToGlobal = topology.localToGlobal(gctx, *bucket);
    /// Extent of the bucket in its local frame (x: non-bending, y: bending,
    /// z: depth). Phi-only hits do not enter the bending extent: their
    /// bending variance is the strip length
    using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
    Vector3 lo{Vector3::Constant(std::numeric_limits<double>::max())};
    Vector3 hi{Vector3::Constant(std::numeric_limits<double>::lowest())};
    for (const auto& sp : *bucket) {
      const Vector3& pos{sp->localPosition()};
      if (sp->measuresLoc1()) {
        lo.y() = std::min(lo.y(), pos.y());
        hi.y() = std::max(hi.y(), pos.y());
      }
      const double sigma{std::sqrt(sp->covariance()[toUnderlying(ResIdx::nonBending)])};
      lo.x() = std::min(lo.x(), pos.x() - sigma);
      hi.x() = std::max(hi.x(), pos.x() + sigma);
      lo.z() = std::min(lo.z(), pos.z());
      hi.z() = std::max(hi.z(), pos.z());
    }
    /// A bucket of phi-only hits has no bending extent: use the hit positions
    if (lo.y() > hi.y()) {
      for (const auto& sp : *bucket) {
        const double sigma{std::sqrt(sp->covariance()[toUnderlying(ResIdx::bending)])};
        lo.y() = std::min(lo.y(), sp->localPosition().y() - sigma);
        hi.y() = std::max(hi.y(), sp->localPosition().y() + sigma);
      }
    }
    /// Phi range: centre and half-width from the two ends in x (periodic)
    info.centre =  0.5 * (lo + hi);
    info.halfSize = 0.5 * (hi - lo);
    /// Phi of the centre and half-width from the two ends in x
    info.phi = VectorHelpers::phi(info.localToGlobal * info.centre);
    for (const double x : {lo.x(), hi.x()}) {
        const double phiAtEnd{VectorHelpers::phi(
            info.localToGlobal * Vector3{x, info.centre.y(), info.centre.z()})};
        info.phiHalf = std::max(info.phiHalf, 
                                std::abs(Acts::detail::difference_periodic(
                                    phiAtEnd, info.phi, 360._degree)));
    }
  }
  ACTS_DEBUG(__func__ << "() " << infos.size() << " buckets");
  return infos;
}
template <PatternTopology Topology_t>
std::vector<GlobalPatternFinder::SeedLine<Topology_t>>
  GlobalPatternFinder::findSeedLines(
    const BucketInfo<Topology_t>& bucketInfo, 
    const Topology_t& topology,
    const BeamspotOpt_t& bs) const
{
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  using Hit_t = LocalHit_t<Topology_t>;
  const auto& bucket{*bucketInfo.bucket};
  const Transform3& localToGlobal{bucketInfo.localToGlobal};
  /// Uncertainty in the bending coordinate: straws as discs (drift radius and its error)
  auto sigmaY = [](const Hit_t* sp) {
    const double sy2{sp->covariance()[toUnderlying(ResIdx::bending)]};
    return sp->isStraw() ? std::sqrt(sy2 + square(sp->driftRadius())) 
                         : std::sqrt(sy2);
  };
  auto y = [](const Hit_t* sp) { return sp->localPosition().y(); };
  auto z = [](const Hit_t* sp) { return sp->localPosition().z(); };
  /// The hits measuring the bending coordinate, grouped by layer (the bucket is
  /// ordered by layer, then by y)
  std::vector<std::vector<const Hit_t*>> layers{};
  double maxSigma{0.};
  std::uint8_t lastLayer{0u};
  for (const auto& sp : bucket) {
    if (!sp->measuresLoc1()) {
      continue;
    }
    const std::uint8_t layer{topology.layer(*sp)};
    if (layers.empty() || layer != lastLayer) {
      layers.emplace_back();
      lastLayer = layer;
    }
    const Hit_t* hit{std::addressof(*sp)};
    layers.back().push_back(hit);
    maxSigma = std::max(maxSigma, sigmaY(hit));
  }
  if (layers.size() < m_cfg.minSeedLineLayers) {
    return {};
  }
  const unsigned nLayers = layers.size();
  /// Collision mode: the beam spot in the local frame of the bucket and its
  /// variance along the bending axis (radius in the transverse plane, length along z)
  const Transform3 globalToLocal{localToGlobal.inverse()};
  std::optional<Vector3> bsLocal{};
  Vector2 bsVar{Vector2::Zero()};
  if (bs) {
    bsLocal = globalToLocal * bs->position;
    bsVar.x() = bs->varianceAlong(localToGlobal.linear().col(0));
    bsVar.y() = bs->varianceAlong(localToGlobal.linear().col(1));
  }
  /// 2D line in the bending plane
  struct LocalLine : LinearFit {
    std::vector<const Hit_t*> hits{};
  };
  std::vector<LocalLine> lines{};
  /// Lines through a hit of the first two and one of the last two layers
  for (std::uint8_t la = 0; la < std::min(2u, nLayers); ++la) {
    for (std::uint8_t lb = std::max(nLayers - 2u, la + 2u); lb < nLayers; ++lb) {
      for (const Hit_t* a : layers[la]) {
        for (const Hit_t* b : layers[lb]) {
          LineMoments pair{};
          pair.add(Vector2{z(a), y(a)}, 1. / square(sigmaY(a)));
          pair.add(Vector2{z(b), y(b)}, 1. / square(sigmaY(b)));
          LocalLine line{};
          /// a and b are at least two layers apart: always a line
          static_cast<LinearFit&>(line) = *pair.fitLinear();
          /// Collision mode: the beam spot as a measurement of the pair line
          if (bsLocal && std::abs(line(bsLocal->z()) - bsLocal->y()) >
                m_cfg.beamSpotNSigma * std::sqrt(line.variance(bsLocal->z()) + bsVar.y())) {
            continue;
          }
          /// Hits attached per layer: the closest within seedLineNSigma
          const double cosInv{std::sqrt(1. + square(line.slope))};
          const double window{m_cfg.seedLineNSigma * maxSigma * cosInv};
          /// Pull of a hit: perpendicular distance from the line over its sigma
          auto pull = [&](const Hit_t* sp) {
            return std::abs(y(sp) - line(z(sp))) / (cosInv * sigmaY(sp));
          };
          for (const auto& layerHits : layers) {
            const double yPred{line(z(layerHits.front()))};
            const auto first{std::ranges::lower_bound(layerHits, yPred - window, {}, y)};
            const auto last{std::ranges::upper_bound(first, layerHits.end(), yPred + window, {}, y)};
            const auto best{std::ranges::min_element(first, last, {}, pull)};
            if (best != last && pull(*best) < m_cfg.seedLineNSigma) {
              line.hits.push_back(*best);
            }
          }
          if (line.hits.size() >= m_cfg.minSeedLineLayers) {
            lines.push_back(std::move(line));
          }
        }
      }
    }
  }
  /// Deduplication: more layers first (stable); a line sharing at least half of
  /// its hits with a kept line is dropped (hit lists sorted: layer order)
  std::ranges::stable_sort(lines, std::greater{},
                           [](const LocalLine& l) { return l.hits.size(); });
  std::vector<LocalLine> kept{};
  for (LocalLine& line : lines) {
    const bool duplicate{std::ranges::any_of(kept, [&](const LocalLine& k) {
      const auto common{std::ranges::count_if(line.hits, [&](const Hit_t* hit) {
        return rangeContainsValue(k.hits, hit);
      })};
      return common > m_cfg.seedLineMaxSharedFraction * line.hits.size();
    })};
    if (!duplicate) {
      kept.push_back(std::move(line));
    }
  }
  /// Seed lines: bending part refitted on the attached hits, x from the hits
  /// measuring phi (if available), position and direction in the global frame
  using Line_t = SeedLine<Topology_t>;
  std::vector<Line_t> seeds{};
  seeds.reserve(kept.size());
  for (LocalLine& line : kept) {
    LineMoments etaMoments{line.hits,
        [&](const Hit_t* hit) { return Vector2{z(hit), y(hit)}; },
        [&](const Hit_t* hit) { return 1. / square(sigmaY(hit)); }};
    if (bsLocal) {
      etaMoments.add(Vector2{bsLocal->z(), bsLocal->y()}, 1. / bsVar.y());
    }
    if (const auto etaFit = etaMoments.fitLinear()) {
      static_cast<LinearFit&>(line) = *etaFit;
    }
    LineMoments phiMoments{line.hits | std::views::filter([](const Hit_t* hit) { return hit->measuresLoc0(); }),
        [&](const Hit_t* hit) { return Vector2{z(hit), hit->localPosition().x()}; },
        [&](const Hit_t* hit) { return 1. / hit->covariance()[toUnderlying(ResIdx::nonBending)]; }};
    if (bsLocal) {
      phiMoments.add(Vector2{bsLocal->z(), bsLocal->x()}, 1. / bsVar.x());
    }
    std::optional<LinearFit> phiFit = phiMoments.fitLinear();
    Line_t& seed{seeds.emplace_back()};
    seed.hasPhi = phiFit.has_value();
    seed.position = Vector3{seed.hasPhi ? (*phiFit)(0) : bucketInfo.centre.x(),
                            line(0), 0.};
    seed.direction = Acts::makeDirectionFromAxisTangents(
      seed.hasPhi ? phiFit->slope : 0., line.slope);
    seed.hits = std::move(line.hits);
  }
  ACTS_VERBOSE(__func__ << "() " << layers.size() << " layers, " << lines.size()
                        << " lines, " << seeds.size() << " seed lines");
  return seeds;
}
template <PatternTopology Topology_t>
std::vector<const GlobalPatternFinder::BucketInfo<Topology_t>*> 
  GlobalPatternFinder::compatibleBuckets(
    const BucketInfo<Topology_t>& seed, 
    const SeedLine<Topology_t>& seedLine,
    const Topology_t& topology,
    const std::vector<BucketInfo<Topology_t>>& targets,
    const BeamspotOpt_t& bs) const
{
  const Transform3& toGlobal{seed.localToGlobal};
  using Line_t = std::pair<Vector3, Vector3>;
  std::array<Line_t, 2> lineStore{};
  if (seedLine.hasPhi) {
    lineStore[0] = {toGlobal * seedLine.position, 
                    toGlobal.linear() * seedLine.direction};
  } else {
    /// The lines through the x edges of the sensors; in collision mode their x slope
    /// points to the beam spot
    const double tanBeta{seedLine.direction.y() / seedLine.direction.z()};
    const SquareMatrix3 rotT{toGlobal.linear().transpose()};
    for (const auto [iLine, x] : 
            Acts::enumerate(std::array{seed.centre.x() - seed.halfSize.x(), 
                                       seed.centre.x() + seed.halfSize.x()})) {
      const Vector3 edge{toGlobal * Vector3{x, seedLine.position.y(), seedLine.position.z()}};
      double tanAlpha{0.};
      if (bs) {
        const Vector3 bsToEdge{rotT * (edge - bs->position)};
        tanAlpha = bsToEdge.x() / bsToEdge.z();
      }
      lineStore[iLine] = {edge, toGlobal.linear() * Acts::makeDirectionFromAxisTangents(tanAlpha, tanBeta)};
    }
  }
  std::span<Line_t> lines{lineStore.data(), seedLine.hasPhi ? 1u : 2u};
  /// Displaced mode, no phi: the x of the muon is unknown, only the phi overlap is used
  const bool testNonBend{seedLine.hasPhi || bs.has_value()};
  
  std::vector<const BucketInfo<Topology_t>*> compatible{};
  for (const BucketInfo<Topology_t>& target : targets) {
    /// not a bucket of the seed's chamber, overlapping in phi
    if (topology.sameChamber(*target.bucket, *seed.bucket) || (testNonBend &&
          std::abs(Acts::detail::difference_periodic(target.phi, seed.phi, 360._degree)) >
            target.phiHalf + seed.phiHalf)) {
      continue;
    }
    /// The box of the target: centre and half-sizes with the margins, in its local frame
    const Transform3 globalToTarget{target.localToGlobal.inverse(Eigen::Isometry)};
    const Vector3 boxHalfSize{target.halfSize + m_cfg.bucketMargin};
    /// Where the seed lines cross the two faces of the box (local z = -+ boxHalfSize.z
    /// around the centre): the range of the crossings in x and y, and the longest path
    Vector2 minCrossing{Vector2::Constant(std::numeric_limits<double>::infinity())};
    Vector2 maxCrossing{-minCrossing};
    double maxPath{0.};
    bool reachesFaces{true};
    for (const auto& [linePoint, lineDir] : lines) {
      /// The line in the target frame, relative to the box centre
      const Vector3 point{globalToTarget * linePoint - target.centre};
      const Vector3 dir{globalToTarget.linear() * lineDir};
      for (const double faceZ : {-boxHalfSize.z(), boxHalfSize.z()}) {
        /// Crossing with the face z = faceZ (normal: the local z axis); invalid if parallel
        const Intersection3D crossing{PlanarHelper::intersectPlane(point, dir, Vector3::UnitZ(), faceZ)};
        reachesFaces = reachesFaces && crossing.isValid();
        minCrossing = minCrossing.cwiseMin(crossing.position().head<2>());
        maxCrossing = maxCrossing.cwiseMax(crossing.position().head<2>());
        maxPath = std::max(maxPath, std::abs(crossing.pathLength()));
      }
    }
    /// The crossings must overlap the box, enlarged by tolerances growing with the path
    const double halfWidthX{testNonBend ? boxHalfSize.x() + m_cfg.nonBendingTolerance * maxPath
                                        : std::numeric_limits<double>::infinity()};
    const double halfWidthY{boxHalfSize.y() + m_cfg.bendingTolerance * maxPath};
    const bool overlapsX{maxCrossing.x() >= -halfWidthX && minCrossing.x() <= halfWidthX};
    const bool overlapsY{maxCrossing.y() >= -halfWidthY && minCrossing.y() <= halfWidthY};
    if (reachesFaces && overlapsX && overlapsY) {
      compatible.push_back(std::addressof(target));
    }
  }


}
}  // namespace Acts::Experimental::detail::v2
