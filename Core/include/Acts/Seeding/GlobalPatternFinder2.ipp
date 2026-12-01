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

template <CompositeSpacePointContainer Bucket_t>
GlobalPatternFinder<Bucket_t>::GlobalPatternFinder(
    Config&& config, std::unique_ptr<const Logger> outputLogger)
    : m_cfg{std::move(config)}, m_logger{std::move(outputLogger)} {
  if (m_cfg.minSeedLineLayers < 3u) {
    throw std::invalid_argument("minSeedLineLayers must be at least 3");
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
  if (m_cfg.seedLinePairLayers == 0u) {
    throw std::invalid_argument("seedLinePairLayers must be positive");
  }
  if (m_cfg.nSigma <= 0.) {
    throw std::invalid_argument("nSigma must be positive");
  }
  if (m_cfg.pathTolerance.x() < 0. || m_cfg.pathTolerance.y() < 0. || m_cfg.curvatureTolerance < 0.) {
    throw std::invalid_argument("pathTolerance and curvatureTolerance must not be negative");
  }
  if (m_cfg.minPatternBucketLayers == 0u || m_cfg.maxLayerHits == 0u || m_cfg.maxBucketBranches == 0u) {
    throw std::invalid_argument("minPatternBucketLayers, maxLayerHits and maxBucketBranches must be positive");
  }
  if (m_cfg.patternBeamWidth == 0u) {
    throw std::invalid_argument("patternBeamWidth must be positive");
  }
  if (!m_cfg.localToGlobal.connected() || !m_cfg.group.connected() ||
      !m_cfg.isSeedBucket.connected() || !m_cfg.sameChamber.connected() ||
      !m_cfg.layer.connected() || !m_cfg.beamSpotDeviation.connected()) {
    throw std::invalid_argument("All the delegates describing the buckets must be connected");
  }
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::findPatterns(
    const GeometryContext& gctx,
    std::span<const Bucket_t* const> buckets,
    const BeamspotOpt_t& beamSpot) const -> std::vector<OutputPattern>
{
  /// 1. Per-bucket information: group, seed flag, transform, local box
  const std::vector<BucketInfo> bucketInfos{prepareEvent(gctx, buckets)};
  if (bucketInfos.empty()) {
    ACTS_DEBUG(__func__ << "() no buckets");
    return {};
  }
  std::vector<Pattern> candidates{};

  /// 2. Seeding: the seed buckets in the input order
  for (const BucketInfo& seedBkt : bucketInfos) {
    if (!m_cfg.isSeedBucket(*seedBkt.bucket)) {
      continue;
    }
    /// 3. Seed lines in the local frame of the bucket
    for (auto& seedLine : findSeedLines(seedBkt, beamSpot)) {
      /*
      /// 4. A seed line whose hits are already in a pattern is not tried again
      if (usedHits.isUsed(seedLine)) {
        continue;
      }
      */
      /// 5. Compatible buckets: the seed line through their boxes
      const std::vector<const BucketInfo*> targetBkts{
          compatibleBuckets(seedLine, bucketInfos, beamSpot)};
      if (targetBkts.empty()) {
        continue;
      }
      /// 6. Early exit if there are not enough groups/layers in the compatible buckets
      std::array<std::size_t, s_maxGroups> groupLayers{};
      groupLayers[seedBkt.group] += seedBkt.nLayers();
      for (const BucketInfo* target : targetBkts) {
        groupLayers[target->group] += target->nLayers();
      }
      if (std::ranges::count_if(groupLayers, 
            [&](const std::size_t n) { return n >= m_cfg.minGroupLayers; }) <
              m_cfg.minGroups) {
        continue;
      }
      /// 7. Pattern building through the seed and compatible buckets
      std::ranges::move(buildPatterns(std::move(seedLine), targetBkts, beamSpot),
                        std::back_inserter(candidates));

      /// ... Phi-only hits... somewhere it should happen
    }
  }
  /// 8. (to do) Global resolution of the overlapping candidates; for now
  /// the candidates with hits in at least two groups
  std::vector<OutputPattern> patterns{};
  patterns.reserve(candidates.size());
  for (const Pattern& candidate : candidates) {
    if (!passesQuality(candidate)) {
      continue;
    }
    patterns.push_back(toOutputPattern(candidate));
  }
  ACTS_DEBUG(__func__ << "() " << bucketInfos.size() << " buckets, " << patterns.size()
                      << " patterns");
  return patterns;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::prepareEvent(
    const GeometryContext& gctx,
    std::span<const Bucket_t* const> buckets) const -> std::vector<BucketInfo>
{
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  
  std::vector<BucketInfo> infos{};
  infos.reserve(buckets.size());
  for (const auto* bucket : buckets) {
    if (bucket->empty()) {
      continue;
    }
    BucketInfo& info{infos.emplace_back()};
    info.bucket = bucket;
    info.group = m_cfg.group(*bucket);
    info.localToGlobal = m_cfg.localToGlobal(gctx, *bucket);
    /// Extent of the bucket in its local frame (x: non-bending, y: bending,
    /// z: depth). Phi-only hits do not enter the bending extent: their
    /// bending variance is the strip length
    Vector3 lo{Vector3::Constant(std::numeric_limits<double>::max())};
    Vector3 hi{Vector3::Constant(std::numeric_limits<double>::lowest())};
    info.hits.reserve(bucket->size());
    std::optional<std::uint8_t> lastLayer{};
    for (const auto& sp : *bucket) {
      const Vector3& pos{sp->localPosition()};
      const double sigmaX{std::sqrt(sp->covariance()[toUnderlying(ResIdx::nonBending)])};
      lo.x() = std::min(lo.x(), pos.x() - sigmaX);
      hi.x() = std::max(hi.x(), pos.x() + sigmaX);
      lo.z() = std::min(lo.z(), pos.z());
      hi.z() = std::max(hi.z(), pos.z());
      if (!sp->measuresLoc1()) {
        continue;
      }
      const double sigmaYSq{sp->isStraw() 
        ? sp->covariance()[toUnderlying(ResIdx::bending)] + square(sp->driftRadius())
        : sp->covariance()[toUnderlying(ResIdx::bending)]};
      const double sigmaY{std::sqrt(sigmaYSq)};
      lo.y() = std::min(lo.y(), pos.y() - sigmaY);
      hi.y() = std::max(hi.y(), pos.y() + sigmaY);
      info.maxSigma = std::max(info.maxSigma, sigmaY);
      /// The hits measuring the bending coordinate, grouped by layer (the 
      /// bucket is ordered by layer, then by y)
      const std::uint8_t layer{m_cfg.layer(*sp)};
      assert(info.hits.empty() || layer > *lastLayer ||
             (layer == *lastLayer && pos.y() >= info.hits.back().y));
      if (layer != lastLayer) {
        info.layerBegin.push_back(info.hits.size());
        lastLayer = layer;
      }
      info.hits.emplace_back(std::addressof(*sp), 
          pos.y(), pos.z(), sigmaYSq, sp->isStraw(), info.group);
    }
    info.layerBegin.push_back(info.hits.size());
    /// A bucket of phi-only hits has no bending extent: use the hit positions
    if (lo.y() > hi.y()) {
      for (const auto& sp : *bucket) {
        const double sigma{std::sqrt(sp->covariance()[toUnderlying(ResIdx::bending)])};
        lo.y() = std::min(lo.y(), sp->localPosition().y() - sigma);
        hi.y() = std::max(hi.y(), sp->localPosition().y() + sigma);
      }
    }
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
template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::findSeedLines(
    const BucketInfo& bucketInfo,
    const BeamspotOpt_t& bs) const -> std::vector<SeedLine>
{
  const auto& bucket{*bucketInfo.bucket};
  const Transform3& toGlobal{bucketInfo.localToGlobal};
  const unsigned nLayers = bucketInfo.nLayers();
  if (nLayers < m_cfg.minSeedLineLayers) {
    return {};
  }
  /// The hits of a layer
  auto layerHits = [&](const unsigned l) { return bucketInfo.layerHits(l); };
  /// Collision mode: the beam spot in the local frame of the bucket and its
  /// variance along the three axes
  std::optional<Vector3> bsLocal{};
  Vector3 bsVar{Vector3::Zero()};
  if (bs) {
    bsLocal = toGlobal.inverse(Eigen::Isometry) * bs->position;
    bsVar.x() = bs->varianceAlong(toGlobal.linear().col(0));
    bsVar.y() = bs->varianceAlong(toGlobal.linear().col(1)) + 
                square(m_cfg.beamSpotDeviation(bucket));
    bsVar.z() = bs->varianceAlong(toGlobal.linear().col(2));
  }
  /// Variance of the beam spot along a coordinate of a line with the given slope: the
  /// uncertainty on its depth moves the line by slope * dz
  auto bsVarAlong = [&](const AxisDirection dir, const double slope) {
    assert(dir == AxisDirection::AxisX || dir == AxisDirection::AxisY);
    return bsVar[toUnderlying(dir)] + square(slope) * bsVar.z();
  };
  struct Candidate {
    LinearFit bendLine{};
    std::vector<const BucketHit*> hits{};
  };
  std::vector<Candidate> lines{};
  const double nSigmaSq{square(m_cfg.nSigma)};
  const double bsNSigmaSq{square(m_cfg.beamSpotNSigma)};
  /// Lines through a hit of the first and one of the last seedLinePairLayers layers,
  /// at least two layers apart
  const unsigned pairLayers{std::min<unsigned>(m_cfg.seedLinePairLayers, nLayers)};
  for (unsigned la = 0; la < pairLayers; ++la) {
    for (unsigned lb = std::max(nLayers - pairLayers, la + 2u); lb < nLayers; ++lb) {
      for (const BucketHit& a : layerHits(la)) {
        for (const BucketHit& b : layerHits(lb)) {
          LineMoments pair{};
          pair.add(Vector2{a.z, a.y}, 1. / a.sigmaSq);
          pair.add(Vector2{b.z, b.y}, 1. / b.sigmaSq);
          /// a and b are at least two layers apart: always a line
          LinearFit pairLine{*pair.fitLinear()};
          /// Collision mode: the beam spot as a measurement of the pair line
          if (bsLocal && square(pairLine(bsLocal->z()) - bsLocal->y()) >
                bsNSigmaSq * (pairLine.variance(bsLocal->z()) + bsVarAlong(AxisDirection::AxisY, pairLine.slope))) {
            continue;
          }
          Candidate line{};
          line.bendLine = std::move(pairLine);
          line.hits.reserve(nLayers);
          /// Hits attached per layer: the closest within nSigma
          const double cosInvSq{1. + square(line.bendLine.slope)};
          const double window{m_cfg.nSigma * bucketInfo.maxSigma * std::sqrt(cosInvSq)};
          /// Pull squared of a hit: distance from the line over its sigma
          auto pullSq = [&](const BucketHit& h) {
            return square(h.y - line.bendLine(h.z)) / 
                      h.varianceY(line.bendLine.slope);
          };
          for (unsigned l = 0; l < nLayers; ++l) {
            const auto inLayer{layerHits(l)};
            const double yPred{line.bendLine(inLayer.front().z)};
            const auto inWindow{hitsInWindow(inLayer, yPred, window)};
            const auto best{std::ranges::min_element(inWindow, {}, pullSq)};
            if (best != inWindow.end() && pullSq(*best) < nSigmaSq) {
              line.hits.push_back(std::addressof(*best));
            }
          }
          if (line.hits.size() >= m_cfg.minSeedLineLayers) {
            lines.push_back(std::move(line));
          }
        }
      }
    }
  }
  /// Deduplication: more layers first (stable); a line sharing more than
  /// seedLineMaxSharedFraction of its hits with a kept line is dropped.
  std::ranges::stable_sort(lines, std::greater{},
                           [](const Candidate& l) { return l.hits.size(); });
  std::vector<Candidate> kept{};
  for (Candidate& line : lines) {
    const bool duplicate{std::ranges::any_of(kept, [&](const Candidate& k) {
      const auto common{std::ranges::count_if(line.hits, [&](const BucketHit* hit) {
        return rangeContainsValue(k.hits, hit);
      })};
      return common > m_cfg.seedLineMaxSharedFraction * line.hits.size();
    })};
    if (!duplicate) {
      kept.push_back(std::move(line));
    }
  }
  /// For the surviving lines, the eta part refitted on the attached hits, 
  /// along with the fit of the phi line with phi hits (if available). 
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  std::vector<SeedLine> seeds{};
  seeds.reserve(kept.size());
  for (Candidate& line : kept) {
    SeedLine& seed{seeds.emplace_back()};
    seed.bucketInfo = std::addressof(bucketInfo);
    LineMoments bendMoments{line.hits,
        [&](const BucketHit* h) { return Vector2{h->z, h->y}; },
        [&](const BucketHit* h) { return 1. / h->varianceY(line.bendLine.slope); }};
    if (bsLocal) {
      bendMoments.add(Vector2{bsLocal->z(), bsLocal->y()}, 
          1. / bsVarAlong(AxisDirection::AxisY, line.bendLine.slope));
    }
    seed.bendLine = bendMoments.fitLinear().value_or(line.bendLine);
    LineMoments nonBendMoments{line.hits | 
            std::views::filter([](const BucketHit* h) { return h->sp->measuresLoc0(); }),
        [&](const BucketHit* h) { return Vector2{h->z, h->sp->localPosition().x()}; },
        [&](const BucketHit* h) { return 1. / h->sp->covariance()[toUnderlying(ResIdx::nonBending)]; }};
    if (bsLocal) {
      const double tanAlpha{(bucketInfo.centre.x() - bsLocal->x()) /
                            (bucketInfo.centre.z() - bsLocal->z())};
      nonBendMoments.add(Vector2{bsLocal->z(), bsLocal->x()}, 
          1. / bsVarAlong(AxisDirection::AxisX, tanAlpha));
    }
    seed.nonBendMoments = std::move(nonBendMoments);
    seed.hits = std::move(line.hits);
  }
  ACTS_VERBOSE(__func__ << "() " << nLayers << " layers, " << lines.size()
                        << " lines, " << seeds.size() << " seed lines");
  return seeds;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::compatibleBuckets(
    const SeedLine& seedLine,
    std::span<const BucketInfo> targets,
    const BeamspotOpt_t& bs) const -> std::vector<const BucketInfo*> 
{
  const BucketInfo& seedBkt{*seedLine.bucketInfo};
  const Transform3& seedToGlobal{seedBkt.localToGlobal};
  using Line_t = std::pair<Vector3, Vector3>;
  std::array<Line_t, 2> lineStore{};
  const double tanBeta{seedLine.bendLine.slope};
  /// The non-bending line, if the seed line has hits measuring phi
  const std::optional<LinearFit> nonBendLine{seedLine.nonBendMoments.fitLinear()};
  const bool hasPhi{nonBendLine.has_value()};
  if (hasPhi) {
    /// The seed line at local z = 0, from its two fits
    lineStore[0] = {
        seedToGlobal * Vector3{(*nonBendLine)(0.), seedLine.bendLine(0.), 0.},
        seedToGlobal.linear() * makeDirectionFromAxisTangents(nonBendLine->slope, tanBeta)};
  } else {
    /// The lines through the x edges of the sensors; in collision mode their x slope
    /// points to the beam spot
    const Vector3 bsLocal{bs ? seedToGlobal.inverse(Eigen::Isometry) * bs->position : Vector3::Zero()};
    for (const auto [iLine, x] :
            Acts::enumerate(std::array{seedBkt.centre.x() - seedBkt.halfSize.x(), 
                                       seedBkt.centre.x() + seedBkt.halfSize.x()})) {
      const Vector3 edgeLocal{x, seedLine.bendLine(0.), 0.};
      double tanAlpha{0.};
      if (bs) {
        const Vector3 bsToEdge{edgeLocal - bsLocal};
        tanAlpha = bsToEdge.x() / bsToEdge.z();
      }
      lineStore[iLine] = {seedToGlobal * edgeLocal, 
        seedToGlobal.linear() * makeDirectionFromAxisTangents(tanAlpha, tanBeta)};
    }
  }
  std::span<Line_t> lines{lineStore.data(), hasPhi ? 1u : 2u};
  /// Displaced mode, no phi: the x of the muon is unknown
  const bool testNonBend{hasPhi || bs.has_value()};
  
  std::vector<const BucketInfo*> compatible{};
  for (const BucketInfo& target : targets) {
    /// Not a bucket of the seed's chamber
    if (m_cfg.sameChamber(*target.bucket, *seedBkt.bucket)) {
      continue;
    }
    double deltaPhi{std::abs(target.phi - seedBkt.phi)};
    if (deltaPhi > 180._degree) {
      deltaPhi = 360._degree - deltaPhi;
    }
    if (testNonBend && deltaPhi > target.phiHalf + seedBkt.phiHalf) {
      continue;
    }
    const SquareMatrix3 targetRotT{target.localToGlobal.linear().transpose()};
    /// The box of the target: centre and half-sizes with the margins, in its local frame
    const Vector3 boxHalfSize{target.halfSize + m_cfg.bucketMargin};
    /// Where the seed lines cross the middle plane of the box (local z = 0 around the centre),
    /// widened by their drift over half its depth: the range of the lines through the box
    /// in x and y, and the longest path
    Vector2 minCrossing{Vector2::Constant(std::numeric_limits<double>::infinity())};
    Vector2 maxCrossing{-minCrossing};
    double maxPath{0.};
    /// Maximum variance of the line at the crossings, in x and y (local frame of the target)
    Vector2 maxLineVar{Vector2::Zero()};
    bool reachesBox{true};
    for (const auto& [linePoint, lineDir] : lines) {
      /// The line in the target frame, relative to the box centre
      const Vector3 pos{targetRotT * (linePoint - target.localToGlobal.translation()) - target.centre};
      const Vector3 dir{targetRotT * lineDir};
      const Intersection3D crossing{PlanarHelper::intersectPlane(pos, dir, Vector3::UnitZ(), 0.)};
      if (!crossing.isValid()) {
        reachesBox = false;
        break;
      }
      /// Sideways drift of the line over half the depth of the box
      const Vector2 drift{(dir.head<2>() / dir.z()).cwiseAbs() * boxHalfSize.z()};
      minCrossing = minCrossing.cwiseMin(crossing.position().head<2>() - drift);
      maxCrossing = maxCrossing.cwiseMax(crossing.position().head<2>() + drift);
      maxPath = std::max(maxPath, std::abs(crossing.pathLength()));
      /// The crossing in the global frame (the same path along the global line), and its
      /// depth in the frame of the seed, where the fits are defined
      const Vector3 crossingGlobal{linePoint + crossing.pathLength() * lineDir};
      const double zSeed{(crossingGlobal - seedToGlobal.translation()).dot(seedToGlobal.linear().col(2))};
      maxLineVar = maxLineVar.cwiseMax(Vector2{hasPhi ? nonBendLine->variance(zSeed) : 0.,
                                               seedLine.bendLine.variance(zSeed)});
    }
    /// The crossings must overlap the box, enlarged by tolerances growing with the path
    const Vector2 deviation{maxPath * m_cfg.pathTolerance};
    Vector2 halfWidth{boxHalfSize.head<2>() +
                      m_cfg.nSigma * (maxLineVar + deviation.cwiseAbs2()).cwiseSqrt()};
    if (!testNonBend) {
      halfWidth.x() = std::numeric_limits<double>::infinity();
    }
    const bool overlapsX{maxCrossing.x() >= -halfWidth.x() && minCrossing.x() <= halfWidth.x()};
    const bool overlapsY{maxCrossing.y() >= -halfWidth.y() && minCrossing.y() <= halfWidth.y()};
    if (reachesBox && overlapsX && overlapsY) {
      compatible.push_back(std::addressof(target));
    }
  }
  ACTS_VERBOSE(__func__ << "() " << compatible.size() << " compatible buckets");
  return compatible;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::buildPatterns(
    SeedLine&& seedLine,
    std::span<const BucketInfo* const> targets, 
    const BeamspotOpt_t& bs) const -> std::vector<Pattern>
{
  const BucketInfo& seedBkt{*seedLine.bucketInfo};
  const Transform3& seedToGlobal{seedBkt.localToGlobal};
  const LinearFit bendLine{std::move(seedLine.bendLine)};
  /// The start: the seed line at the centre depth of the seed bucket. Without phi: 
  /// the centre in x, pointing to the beam spot in collision mode
  const std::optional<LinearFit> nonBendLine{
      seedLine.nonBendMoments.fitLinear()};
  /// The start: the seed line at the centroid of its bending fit, where the intercept
  /// and the slope are uncorrelated (exact propagation of varBend and varSlope)
  const double zStart{bendLine.point.x()};
  double x0{0.};
  double tanAlpha{0.};
  if (nonBendLine) {
    x0 = (*nonBendLine)(zStart);
    tanAlpha = nonBendLine->slope;
  } else if (bs) {
    x0 = seedBkt.centre.x();
    const Vector3 bsLocal{
        seedToGlobal.inverse(Eigen::Isometry) * bs->position};
    tanAlpha = (seedBkt.centre.x() - bsLocal.x()) / (zStart - bsLocal.z());
  }
  Pattern start{};
  start.point = seedToGlobal * Vector3{x0, bendLine(zStart), zStart};
  start.direction = seedToGlobal.linear() *
                    makeDirectionFromAxisTangents(tanAlpha, bendLine.slope);
  /// Collision mode: outwards is away from the beam spot
  if (bs && start.direction.dot(start.point - bs->position) < 0.) {
    start.direction = -start.direction;
  }
  start.varBend = bendLine.variance(zStart);
  start.varSlope = bendLine.varSlope;
  start.hits = std::move(seedLine.hits);
  start.groups.set(seedBkt.group);
  /// Recompute the non bending moments of the seed hits in the global frame
  for (const BucketHit* hit : start.hits) {
    const Vector3 posGlobal{seedToGlobal * hit->sp->localPosition()};
    start.planeMoments.add(Vector2{posGlobal.x(), posGlobal.y()}, 1. / hit->sp->covariance()[toUnderlying(CompSpacePointAuxiliaries::ResidualIdx::nonBending)]);
  }





  start.planeMoments = std::move(seedLine.nonBendMoments);
  
  /// The compatible buckets on each side of the seed, with their path along the line
  std::array<std::vector<std::pair<double, const BucketInfo*>>, 2> sides{};
  for (const BucketInfo* target : targets) {
    const double path{(target->localToGlobal * target->centre - start.point).dot(start.direction)};
    sides[path < 0. ? 1 : 0].emplace_back(std::abs(path), target);
  }
  /// More hits first, then the smaller chi2
  auto isBetter = [](const Pattern& a, const Pattern& b) {
    return a.hits.size() != b.hits.size() ? a.hits.size() > b.hits.size() : a.chi2 < b.chi2;
  };
  /// Walk through the buckets of one side in order of their path, keeping the best
  /// patternBeamWidth distinct patterns at each bucket
  auto walk = [&](Pattern pattern, auto& side) {
    std::ranges::sort(side, {}, [](const auto& entry) { return entry.first; });
    std::vector<Pattern> beam{std::move(pattern)};
    std::vector<Pattern> extended{};
    for (const auto& [path, target] : side) {
      extended.clear();
      for (Pattern& p : beam) {
        extendInBucket(p, *target, extended);
        /// The pattern itself: the candidate skipping the bucket
        extended.push_back(std::move(p));
      }
      std::ranges::stable_sort(extended, isBetter);
      beam.clear();
      for (Pattern& p : extended) {
        if (beam.size() == m_cfg.patternBeamWidth) {
          break;
        }
        /// Patterns skipping the same buckets are identical: kept once
        if (std::ranges::none_of(beam, [&](const Pattern& b) { return b.hits == p.hits; })) {
          beam.push_back(std::move(p));
        }
      }
    }
    return beam;
  };
  std::vector<Pattern> patterns{walk(start, sides[0])};
  start.direction = -start.direction;
  const Pattern inwards{std::move(walk(std::move(start), sides[1]).front())};
  /// Each outward pattern completed with the best inward one (the seed hits once)
  for (Pattern& pattern : patterns) {
    pattern.hits.insert(pattern.hits.end(),
                        std::next(inwards.hits.begin(), static_cast<long>(seedLine.hits.size())),
                        inwards.hits.end());
    pattern.chi2 += inwards.chi2;
    pattern.groups |= inwards.groups;
  }
  ACTS_VERBOSE(__func__ << "() " << patterns.size() << " patterns");
  return patterns;
}

template <CompositeSpacePointContainer Bucket_t>
bool GlobalPatternFinder<Bucket_t>::passesQuality(
    const Pattern& pattern) const 
{
  std::array<std::size_t, s_maxGroups> groupLayers{};
  std::size_t nPhiLayers{0};
  for (const BucketHit* hit : pattern.hits) {
    ++groupLayers[hit->group];
    if (hit->sp->measuresLoc0()) {
      ++nPhiLayers;
    }
  }
  if (std::ranges::count_if(groupLayers, 
        [&](const std::size_t n) { return n >= m_cfg.minGroupLayers; }) <
          m_cfg.minGroups) {
    ACTS_DEBUG(__func__ << "() pattern fails group/layer quality cut");
    return false;
  }
  if (nPhiLayers < m_cfg.minPhiLayers) {
    ACTS_DEBUG(__func__ << "() pattern fails phi layer quality cut");
    return false;
  }
  return true;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::toOutputPattern(
    const Pattern& pattern) const -> OutputPattern
{
  OutputPattern output{};
  output.hits.reserve(pattern.hits.size());
  std::ranges::transform(pattern.hits, std::back_inserter(output.hits),
                         [](const BucketHit* hit) { return hit->sp; });
  return output;
}

}  // namespace Acts::Experimental::detail::v2
