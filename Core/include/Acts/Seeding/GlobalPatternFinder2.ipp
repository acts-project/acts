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
      /// 7. Pattern building through the seed and compatible buckets. Only candidates
      /// passing the quality cuts are returned.
      std::ranges::move(buildPatterns(std::move(seedLine), targetBkts),
                        std::back_inserter(candidates));

      /// ... (to do) Phi-only hits... somewhere it should happen
    }
  }
  /// 8. (to do) Global resolution of the overlapping candidates.
  std::vector<OutputPattern> patterns{};
  patterns.reserve(candidates.size());
  std::ranges::transform(candidates, std::back_inserter(patterns),
                         [&](const Pattern& candidate) { return toOutputPattern(candidate); });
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
      const double sigmaYSq{bendingVariance(*sp)};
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
  const LinearFit3D& seedFit{seedLine.line};
  /// The seed line in the global frame, and the covariance of its intercepts 
  /// and slopes for its uncertainty at the targets
  const Vector3 linePoint{seedToGlobal * seedFit.position(0.)};
  const Vector3 lineDir{seedToGlobal.linear() * seedFit.direction()};
  using ParIndex = LinearFit3D::ParIndex;
  const LinearFit3D::Cov_t& covSlopes{seedFit.covariance};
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
    const double zSeed{(globIsec - seedToGlobal.translation())
                       .dot(seedToGlobal.linear().col(2))};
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
    std::span<const BucketInfo* const> targets) const -> std::vector<Pattern>
{
  const BucketInfo& seedBkt{*seedLine.bucketInfo};
  const Transform3& seedToGlobal{seedBkt.localToGlobal};
  /// Make a direction point outwards
  auto outwards = [](const Vector3& dir, const Vector3& point) -> Vector3 {
    return dir.dot(point) < 0. ? -dir : dir;
  };
  /// The start line in 3D: the seed line at the centre depth of the seed bucket
  const Vector3 seedPoint = seedToGlobal * seedLine.line.position(seedBkt.centre.z());
  const Vector3 seedDir = outwards(seedToGlobal.linear() * seedLine.line.direction(), seedPoint);
  const std::size_t nSeedHits{seedLine.hits.size()};

  /// The start: the seed line in the frame of its bucket, and the seed hits
  Pattern start{};
  start.line = std::move(seedLine.line);
  start.frame = std::addressof(seedBkt);
  start.hits = std::move(seedLine.hits);
  start.groups.set(seedBkt.group);

  /// The compatible buckets on each side of the seed, with their path along the line
  using BucketPath = std::pair<double, const BucketInfo*>;
  std::array<std::vector<BucketPath>, 2> sides{};
  for (const BucketInfo* target : targets) {
    const double path{(target->localToGlobal * target->centre - seedPoint)
                      .dot(seedDir)};
    sides[path < 0. ? 1u : 0u].emplace_back(std::abs(path), target);
  }
  /// Walk through the buckets of one side in order of their path: every pattern is extended
  /// in the bucket and also kept as the candidate skipping it, so that a pattern with fewer
  /// hits in one bucket can still collect more in the next ones
  auto walk = [&](Pattern pattern, std::span<BucketPath> side) {
    std::ranges::sort(side, {}, [](const auto& entry) { return entry.first; });
    std::vector<Pattern> patterns{std::move(pattern)};
    std::vector<Pattern> extended{};
    for (const auto& [_, target] : side) {
      extended.clear();
      for (const Pattern& p : patterns) {
        extendInBucket(p, *target, extended);
      }
      std::ranges::move(extended, std::back_inserter(patterns));
    }
    return patterns;
  };
  const std::vector<Pattern> outward{walk(start, sides[0])};
  const std::vector<Pattern> inward{walk(std::move(start), sides[1])};
  /// Every outward pattern with every inward one (the seed hits once): 
  /// every combination of the compatible buckets
  std::vector<Pattern> patterns{};
  patterns.reserve(outward.size() * inward.size());
  for (const Pattern& out : outward) {
    for (const Pattern& in : inward) {
      Pattern& pattern{patterns.emplace_back(out)};
      pattern.hits.insert(pattern.hits.end(),
                          std::next(in.hits.begin(), static_cast<long>(nSeedHits)),
                          in.hits.end());
      pattern.chi2 += in.chi2;
      pattern.groups |= in.groups;
      /// The quality cuts of a single pattern, as early as possible
      if (!passesQuality(pattern)) {
        patterns.pop_back();
      }
    }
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
