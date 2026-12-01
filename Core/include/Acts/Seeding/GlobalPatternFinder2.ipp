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
          compatibleBuckets(seedLine, bucketInfos, beamSpot.has_value())};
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
  /// The surviving lines: the 3D line of their hits, each measurement across its strip or
  /// wire, the bucket for the 1D sensors, and the beam spot in collision mode
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  std::vector<SeedLine> seeds{};
  seeds.reserve(kept.size());
  for (Candidate& line : kept) {
    /// The straws' variance along y depends on the slope: the one of the pair line
    const double tanBeta{line.bendLine.slope};
    LineMoments3D moments{};
    for (const BucketHit* hit : line.hits) {
      const SpacePoint_t& sp{*hit->sp};
      /// The bending measurement, across sensorDirection (straws: discs)
      moments.add(sp.localPosition(), Vector3::UnitZ().cross(sp.sensorDirection()),
                  hit->varianceY(tanBeta));
      /// The second measurement of a combined hit (phi), across toNextSensor
      if (sp.measuresLoc0()) {
        moments.add(sp.localPosition(), Vector3::UnitZ().cross(sp.toNextSensor()),
                    sp.covariance()[toUnderlying(ResIdx::nonBending)]);
      }
    }
    /// The 1D sensors only say that the muon crossed the bucket:
    /// its x extent, uniform, at its centre
    moments.add(bucketInfo.centre, Vector3::UnitX(), square(bucketInfo.halfSize.x()) / 3.);
    if (bsLocal) {
      /// The x slope of a line from the beam spot to the bucket centre
      const double tanAlpha{(bucketInfo.centre.x() - bsLocal->x()) /
                            (bucketInfo.centre.z() - bsLocal->z())};
      moments.add(*bsLocal, Vector3::UnitX(), bsVarAlong(AxisDirection::AxisX, tanAlpha));
      moments.add(*bsLocal, Vector3::UnitY(), bsVarAlong(AxisDirection::AxisY, tanBeta));
    }
    std::optional<LinearFit3D> fit{moments.fit()};
    if (!fit) {
      continue;
    }
    SeedLine& seed{seeds.emplace_back()};
    seed.line = std::move(*fit);
    seed.bucketInfo = std::addressof(bucketInfo);
    seed.hits = std::move(line.hits);
    ACTS_VERBOSE(__func__ << "() seed line with " << seed.hits.size() 
                          << " hits: "<< seed.line);
  }
  ACTS_VERBOSE(__func__ << "() " << nLayers << " layers, " << lines.size()
                        << " lines, " << seeds.size() << " seed lines");
  return seeds;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::compatibleBuckets(
    const SeedLine& seedLine,
    std::span<const BucketInfo> targets,
    const bool collisionMode) const -> std::vector<const BucketInfo*> 
{
  const BucketInfo& seedBkt{*seedLine.bucketInfo};
  const Transform3& seedToGlobal{seedBkt.localToGlobal};
  /// The seed line in the global frame, and the covariance of its intercepts 
  /// and slopes for its uncertainty at the targets
  const Vector3 linePoint{seedToGlobal * seedLine.line.position(0.)};
  const Vector3 lineDir{seedToGlobal.linear() * seedLine.line.direction()};
  using ParIndex = LinearFit3D::ParIndex;
  const LinearFit3D::Cov_t covSlopes{seedLine.line.slopesCovariance()};
  /// Variance of the line's coordinate value + slope * z at depth z of the seed frame
  auto lineVariance = [&covSlopes](const ParIndex value, const ParIndex slope,
                                   const double z) -> double {
    const auto v{toUnderlying(value)};
    const auto s{toUnderlying(slope)};
    return covSlopes(v, v) + 2. * z * covSlopes(v, s) + 
           square(z) * covSlopes(s, s);
  };
  std::vector<const BucketInfo*> compatible{};
  for (const BucketInfo& target : targets) {
    /// Not a bucket of the seed's chamber
    if (m_cfg.sameChamber(*target.bucket, *seedBkt.bucket)) {
      continue;
    }
    /// Collision mode: a muon from the beam spot keeps its phi: the target must
    /// overlap the phi range of the seed bucket
    if (collisionMode) {
      double deltaPhi{std::abs(target.phi - seedBkt.phi)};
      if (deltaPhi > 180._degree) {
        deltaPhi = 360._degree - deltaPhi;
      }
      if (deltaPhi > target.phiHalf + seedBkt.phiHalf) {
        continue;
      }
    }
    /// The box of the target: centre and half-sizes with the margins, in its local frame
    const Vector3 boxHalfSize{target.halfSize + m_cfg.bucketMargin};
    /// The line in the target frame, relative to the box centre
    const SquareMatrix3 rotT{target.localToGlobal.linear().transpose()};
    const Vector3 pos{rotT * (linePoint - target.localToGlobal.translation()) - target.centre};
    const Vector3 dir{rotT * lineDir};
    /// Where the line crosses the middle plane of the box (local z = 0 around the centre)
    const Intersection3D isec{PlanarHelper::intersectPlane(pos, dir, 
                                                           Vector3::UnitZ(), 0.)};
    if (!isec.isValid()) {
      continue;
    }
    /// Sideways drift of the line over half the depth of the box
    const Vector2 drift{(dir.head<2>() / dir.z()).cwiseAbs() * boxHalfSize.z()};
    /// The variance of the line at the crossing, in x and y: at the crossing depth in the
    /// frame of the seed, where the line is defined
    const Vector3 globIsec{linePoint + isec.pathLength() * lineDir};
    const double zSeed{(globIsec - seedToGlobal.translation()).dot(seedToGlobal.linear().col(2))};
    const Vector2 lineVar{lineVariance(ParIndex::x0, ParIndex::phi, zSeed),
                          lineVariance(ParIndex::y0, ParIndex::theta, zSeed)};
    /// The crossing must be inside the box, enlarged by the drift, the line uncertainty
    /// and tolerances growing with the path
    const Vector2 deviation{std::abs(isec.pathLength()) * m_cfg.pathTolerance};
    const Vector2 halfWidth{boxHalfSize.head<2>() + drift +
                            m_cfg.nSigma * (lineVar + deviation.cwiseAbs2()).cwiseSqrt()};
    const bool insideX{std::abs(isec.position().x()) <= halfWidth.x()};
    const bool insideY{std::abs(isec.position().y()) <= halfWidth.y()};
    if (insideX && insideY) {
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
