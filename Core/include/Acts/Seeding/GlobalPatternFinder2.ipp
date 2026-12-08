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
#include "Acts/Seeding/CompositeSpacePointLineSeeder.hpp"
#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.hpp"
#include "Acts/Surfaces/detail/PlanarHelper.hpp"
#include "Acts/Utilities/AxisDefinitions.hpp"
#include "Acts/Utilities/Helpers.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"
#include "Acts/Utilities/detail/periodic.hpp"

#include <algorithm>
#include <array>
#include <functional>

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
  if (m_cfg.maxSeedAttempts == 0u) {
    throw std::invalid_argument("maxSeedAttempts must be positive");
  }
  if (m_cfg.bucketMargin.x() < 0. || m_cfg.bucketMargin.y() < 0. || m_cfg.bucketMargin.z() < 0.) {
    throw std::invalid_argument("bucketMargin must not be negative");
  }
  if (m_cfg.maxRequiredSeedLineLayers < m_cfg.minSeedLineLayers) {
    throw std::invalid_argument("maxRequiredSeedLineLayers must be at least minSeedLineLayers");
  }
  if (m_cfg.seedMinPairSeparation <= 0. || m_cfg.maxSeedLineChi2 <= 0.) {
    throw std::invalid_argument("seedMinPairSeparation and maxSeedLineChi2 must be positive");
  }
  if (m_cfg.nSigma <= 0.) {
    throw std::invalid_argument("nSigma must be positive");
  }
  if (m_cfg.pathTolerance.x() < 0. || m_cfg.pathTolerance.y() < 0. || m_cfg.curvatureTolerance < 0.) {
    throw std::invalid_argument("pathTolerance and curvatureTolerance must not be negative");
  }
  if (m_cfg.minPatternBucketLayers == 0u || m_cfg.maxBucketBranches == 0u || m_cfg.nExitBranches == 0u) {
    throw std::invalid_argument("minPatternBucketLayers, maxBucketBranches and nExitBranches must be positive");
  }
  if (m_cfg.patternMaxSharedFraction < 0. || m_cfg.patternMaxSharedFraction > 1.) {
    throw std::invalid_argument("patternMaxSharedFraction must be in [0, 1]");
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
  const auto [bucketInfos, nEventHits] = prepareEvent(gctx, buckets);
  if (bucketInfos.empty()) {
    ACTS_DEBUG(__func__ << "() no buckets");
    return {};
  }
  std::vector<std::uint8_t> hitUsage(nEventHits, 0u);

  std::vector<Pattern> candidates{};
  /// 2. Seeding: the seed buckets in the input order
  for (const BucketInfo& seedBkt : bucketInfos) {
    if (!m_cfg.isSeedBucket(*seedBkt.bucket)) {
      continue;
    }
    /// 3. Seed lines in the local frame of the bucket
    for (auto& seedLine : findSeedLines(seedBkt, beamSpot)) {
      /// 4. A seed line sharing too many hits with the candidates is a 
      /// duplicate of a muon already found: it is not tried again
      const auto nUsed{std::ranges::count_if(seedLine.hits, [&](const BucketHit* hit) {
        return hitUsage[hit->index] >= m_cfg.maxSeedAttempts;
      })};
      if (nUsed > m_cfg.seedLineMaxSharedFraction * seedLine.hits.size()) {
        continue;
      }
      /// 5. Compatible buckets: the seed line through their boxes
      const bool collisionMode{beamSpot.has_value()};
      const std::vector<const BucketInfo*> targetBkts{
          compatibleBuckets(seedLine, bucketInfos, collisionMode)};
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
      for (Pattern& candidate : buildPatterns(std::move(seedLine), targetBkts)) {
        for (const BucketHit* hit : candidate.hits) {
          if (hitUsage[hit->index] < m_cfg.maxSeedAttempts) {
            ++hitUsage[hit->index];   /// Overflow protection
          }
        }
        candidates.push_back(std::move(candidate));
      }
    }
  }
  /// ... (to do) Phi-only hits... somewhere it should happen
  /// 8. Resolution of the overlapping candidates
  const std::vector<const Pattern*> kept{
    resolveOverlaps(candidates, nEventHits)};
  /// 9. Convert the kept candidates to the output format
  std::vector<OutputPattern> patterns{};
  patterns.reserve(kept.size());
  std::ranges::transform(kept, std::back_inserter(patterns),
    [&](const Pattern* candidate) { 
      return toOutputPattern(*candidate); });
  ACTS_DEBUG(__func__ << "() " << bucketInfos.size() << " buckets, "
                      << patterns.size() << " patterns");
  return patterns;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::prepareEvent(
    const GeometryContext& gctx,
    std::span<const Bucket_t* const> buckets) const 
                            -> std::pair<std::vector<BucketInfo>, std::uint32_t>
{
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  
  std::vector<BucketInfo> infos{};
  /// Reserved: the hits point to their BucketInfo, which must not move
  infos.reserve(buckets.size());
  std::uint32_t nEventHits{0u};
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
      const double sigmaY{std::sqrt(bendingSpreadBound(*sp))};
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
      info.hits.emplace_back(std::addressof(*sp), std::addressof(info), nEventHits++);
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
  ACTS_DEBUG(__func__ << "() " << infos.size() << " buckets, " 
                      << nEventHits << " hits");
  return {std::move(infos), nEventHits};
}
template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::findSeedLines(
    const BucketInfo& bucketInfo,
    const BeamspotOpt_t& bs) const -> std::vector<SeedLine>
{
  const unsigned nLayers = bucketInfo.nLayers();
  /// The layers required on a seed line: all the layers of the bucket but
  /// maxSeedLineMissedLayers, at most maxRequiredSeedLineLayers,
  /// at least minSeedLineLayers
  const unsigned nNotMissed{
    nLayers > m_cfg.maxSeedLineMissedLayers ?
    nLayers - m_cfg.maxSeedLineMissedLayers : 0u};
  const unsigned minLayers{
    std::max<unsigned>(m_cfg.minSeedLineLayers,
    std::min<unsigned>(m_cfg.maxRequiredSeedLineLayers, nNotMissed))};
  if (nLayers < minLayers) {
    return {};
  }
  const bool seedFromStraws{std::ranges::any_of(bucketInfo.hits, 
      [](const BucketHit& hit) { return hit.sp->isStraw(); })};
  /// In a bucket with straw and strip layers, a seed line may need a strip hit
  const bool needsStrip{m_cfg.seedLineRequiresStrip && 
      seedFromStraws && std::ranges::any_of(bucketInfo.hits, 
          [](const BucketHit& hit) { return !hit.sp->isStraw(); })};
  /// A hit on an accepted line is not paired again
  std::vector<std::uint8_t> onLine(bucketInfo.hits.size(), 0u);
  auto positionOf = [&](const BucketHit& hit) { 
    return std::distance(bucketInfo.hits.data(), &hit); 
  };
  /// Collision mode: the beam spot in the bucket's frame, as a straw for the line
  /// from it to the bucket centre (the pairs are tested against it), with the
  /// transform and the bending deviation that build it for the seed lines
  struct LocalBeamspot {
    Transform3 toLocal{};
    double bendingDeviation{0.};
    BeamspotStraw straw;
  };
  std::optional<LocalBeamspot> bsLocal{};
  if (bs) {
    const Transform3 toLocal{
      bucketInfo.localToGlobal.inverse(Eigen::Isometry)};
    const double bendingDeviation{
      m_cfg.beamSpotDeviation(*bucketInfo.bucket)};
    const Vector3 toCentre{bucketInfo.centre - toLocal * bs->position};
    bsLocal.emplace(toLocal, bendingDeviation, 
        BeamspotStraw{*bs, toLocal, bendingDeviation,
                      Vector2{toCentre.head<2>() / toCentre.z()}, 
                      m_cfg.beamSpotNSigma});
  }
  /// Candidate seed line: its bending line and hits, in the local frame
  struct Candidate {
    LinearFit2D bendLine{};
    std::vector<const BucketHit*> hits{};
    double chi2{0.};
  };
  std::vector<Candidate> lines{};
  /// A seed line misses at most nLayers - minLayers layers: it has a hit in
  /// one of the first and one of the last nLayers - minLayers + 1 seeding
  /// layers, the only ones paired
  const unsigned nPairLayers{nLayers - minLayers + 1u};
  unsigned nLower{0u};
  /// Loop over the seeding layers, from which the pair lines are built
  for (unsigned la = 0; la < nLayers; ++la) {
    const auto lowerHits{bucketInfo.layerHits(la)};
    if (seedFromStraws && !lowerHits.front().sp->isStraw()) {
      continue;
    }
    if (++nLower > nPairLayers) {
      break;
    }
    const double lowerZ{lowerHits.front().sp->localPosition().z()};
    unsigned nUpper{0u};
    for (unsigned lb = nLayers - 1u; lb > la; --lb) {
      const auto upperHits{bucketInfo.layerHits(lb)};
      if (seedFromStraws && !upperHits.front().sp->isStraw()) {
        continue;
      }
      const double upperZ{upperHits.front().sp->localPosition().z()};
      if (++nUpper > nPairLayers ||
            upperZ - lowerZ < m_cfg.seedMinPairSeparation) {
        break;
      }
      for (const BucketHit& a : lowerHits) {
        if (onLine[positionOf(a)]) {
          continue;
        }
        std::span<const BucketHit> partners{upperHits};
        /// Collision mode: only pairs making a line through the beam spot
        if (bsLocal) {
          const auto [centre, halfWidth]{bsLocal->straw.pairWindow(*a.sp,
              upperZ, bucketInfo.maxSigma, m_cfg.nSigma)};
          partners = hitsInWindow(partners, centre, halfWidth);
        }
        for (const BucketHit& b : partners) {
          if (onLine[positionOf(b)]) {
            continue;
          }
          /// The lines of the pair: the four tangents to the two drift 
          /// circles, or the line through the two strips
          std::array<LinearFit2D, 4> pairLines{};
          unsigned nLines{0u};
          if (seedFromStraws) {
            using LineSeeder = CompositeSpacePointLineSeeder;
            using enum LineSeeder::TangentAmbi;
            for (const auto ambi : {RR, RL, LR, LL}) {
              pairLines[nLines++] = makeLine2D(
                  LineSeeder::constructTangentSeed(*b.sp, *a.sp, ambi));
            }
          } else {
            pairLines[nLines++] = makeStripLine2D(*a.sp, *b.sp);
          }
          /// Each line takes the closest hit of every layer within nSigma; the line of
          /// the pair with the most hits, then the smallest chi2, is kept
          std::optional<Candidate> best{};
          for (LinearFit2D& pairLine : std::span{pairLines.data(), nLines}) {
            if (bsLocal && 
                  !bsLocal->straw.isCrossedBy(pairLine,  m_cfg.nSigma)) {
              continue;
            }
            Candidate line{};
            line.bendLine = std::move(pairLine);
            line.hits.reserve(nLayers);
            const std::size_t needed{best ? best->hits.size() : minLayers};
            for (unsigned l = 0; l < nLayers; ++l) {
              /// Not enough layers left to reach them
              if (line.hits.size() + (nLayers - l) < needed) {
                break;
              }
              const auto inLayer{bucketInfo.layerHits(l)};
              const double layZ{inLayer.front().sp->localPosition().z()};
              /// Window: an upper bound in local y for all the hits of the layer
              const double halfWidth{m_cfg.nSigma * std::sqrt(
                square(bucketInfo.maxSigma) * (1. + square(line.bendLine.slope)) + 
                line.bendLine.variance(layZ))};
              /// The centre of the window: the intersection of the line with the sensor
              const double centre{sensorCrossing2D(*inLayer.front().sp, 
                                                   Vector2{0., line.bendLine(layZ)},
                                                   Vector2{0., line.bendLine.slope})};
              /// The closest hit of the layer: chosen by the pull in the bending plane
              const BucketHit* closest{nullptr};
              double pull{std::numeric_limits<double>::max()};
              for(const BucketHit& h : hitsInWindow(inLayer, centre, halfWidth)) {
                const double p{pullSq2D(line.bendLine, *h.sp)};
                if (p < pull) {
                  closest = std::addressof(h);
                  pull = p;
                }
              }
              if (closest == nullptr || pull >= square(m_cfg.nSigma)) {
                continue;
              }
              line.hits.push_back(closest);
              line.chi2 += pull;
            }
            if (line.hits.size() < minLayers || (needsStrip &&
                std::ranges::all_of(line.hits, 
                  [](const BucketHit* hit) { return hit->sp->isStraw(); }))) {
              continue;
            }
            if (!best || (line.hits.size() > best->hits.size() || 
                (line.hits.size() == best->hits.size() && line.chi2 < best->chi2))) {
              best = std::move(line);
            }
          }
          if (best) {
            for (const BucketHit* hit : best->hits) {
              onLine[positionOf(*hit)] = 1u;
            }
            lines.push_back(std::move(*best));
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
  std::vector<SeedLine> seeds{};
  seeds.reserve(kept.size());
  for (Candidate& line : kept) {
    /// The straws' variance along y depends on the slope: the one of the pair line
    const double tanBeta{line.bendLine.slope};
    LineMoments3D moments{};
    for (const BucketHit* hit : line.hits) {
      addHitToFit(moments, *hit->sp, Vector2{0., tanBeta});
    }
    /// The 1D sensors only say that the muon crossed the bucket:
    /// its x extent, uniform, at its centre
    moments.add(bucketInfo.centre, Vector3::UnitX(), 
                square(bucketInfo.halfSize.x()) / 3.);
    if (bsLocal) {
      /// The beam spot, as a straw for the seed line's slopes
      const Vector2 slopes{bsLocal->straw.slopes().x(), tanBeta};  
      const BeamspotStraw bsStraw{*bs, bsLocal->toLocal, 
                                  bsLocal->bendingDeviation,
                                  slopes, m_cfg.beamSpotNSigma};
      addHitToFit(moments, bsStraw, slopes);
    }
    std::optional<LinearFit3D> fit{moments.fit()};
    if (!fit) {
      continue;
    }
    /// The quality of the line in the bending plane: chi2 / nDof of the bending measurements
    /// of its hits (the phi measurements of the trigger chambers are left out)
    double bendChi2{0.};
    using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
    constexpr std::size_t bendIdx{toUnderlying(ResIdx::bending)};
    for (const BucketHit* hit : line.hits) {
      const HitResidual res{residual(*fit, *hit->sp)};
      bendChi2 += square(res.residual[bendIdx]) / res.covariance(bendIdx, bendIdx);
    }
    if (bendChi2 > m_cfg.maxSeedLineChi2 * line.hits.size()) {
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

  std::vector<const BucketInfo*> compatible{};
  for (const BucketInfo& target : targets) {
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
    /// Not a bucket of the seed's chamber
    if (m_cfg.sameChamber(*target.bucket, *seedBkt.bucket)) {
      continue;
    }
    /// The box of the target: centre and half-sizes with the margins, in its local frame
    const Vector3 boxHalfSize{target.halfSize + m_cfg.bucketMargin};
    /// The line in the target frame, relative to the box centre
    const SquareMatrix3 rotT{target.localToGlobal.linear().transpose()};
    const Vector3 pos{rotT * (linePoint - target.localToGlobal.translation()) - target.centre};
    const Vector3 dir{rotT * lineDir};
    /// Where the line crosses the middle plane of the box (local z = 0 around the centre)
    const Intersection3D isec{Acts::detail::PlanarHelper::intersectPlane(pos, dir, 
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
    const Vector2 lineVar{seedFit.covariance(AxisDirection::AxisX, zSeed),
                          seedFit.covariance(AxisDirection::AxisY, zSeed)};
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
      pattern.nDof += in.nDof;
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
void GlobalPatternFinder<Bucket_t>::extendInBucket(
    const Pattern& pattern,
    const BucketInfo& target,
    std::vector<Pattern>& extended) const
{
  const std::size_t nLayers{target.nLayers()};
  if (nLayers < m_cfg.minPatternBucketLayers) {
    return;
  }
  /// The incoming line in the frame of the bucket
  const Transform3 toTarget{target.localToGlobal.inverse(Eigen::Isometry) *
                            pattern.frame->localToGlobal};
  std::optional<LinearFit3D> prior{pattern.line.transformed(toTarget)};
  if (!prior) {
    return;
  }
  /// Over the path from the bucket of its last fit the line may bend: its position by
  /// kappa L^2 / 2 and its slope by kappa L, together
  const Vector3 from{toTarget * pattern.frame->centre};
  const double path{(target.centre - from).norm()};
  prior->addDeviation(AxisDirection::AxisY, 
                      0.5 * m_cfg.curvatureTolerance * square(path),
                      m_cfg.curvatureTolerance * path, 
                      target.centre.z());
  /// The layers in the direction of motion: from the side the line comes from
  const bool upwards{from.z() < target.centre.z()};
  /// A branch inside the bucket
  struct Branch {
    /// The line being updated with new hits
    LinearFit3D line{};
    /// The hits of the branch, in order of the layers
    std::vector<const BucketHit*> hits{};
    /// The chi2 and nDof of the branch
    double chi2{0.};
    std::uint32_t nDof{0u};
    /// The number of layers the branch missed
    std::size_t missedLayers{0u};
  };
  Branch start{};
  start.line = std::move(*prior);

  std::vector<Branch> branches{std::move(start)};
  std::vector<Branch> next{};
  /// The better branch: more layers, then the smaller chi2 / nDof
  auto isBetter = [](const Branch& a, const Branch& b) {
    if (a.hits.size() != b.hits.size()) {
      return a.hits.size() > b.hits.size();
    }
    return a.chi2 * std::max(1u, b.nDof) < b.chi2 * std::max(1u, a.nDof);
  };
  /// Candidate hit compatible with one branch
  struct Candidate {
    double chi2{0.};
    std::uint32_t nDof{0u};
    const BucketHit* hit{nullptr};
  };
  std::vector<Candidate> compatible{};

  for (std::size_t k = 0; k < nLayers; ++k) {
    const auto layer{target.layerHits(upwards ? k : nLayers - 1 - k)};
    const double zLayer{layer.front().sp->localPosition().z()};
    next.clear();
    for (Branch& branch : branches) {
      const LinearFit3D& line{branch.line};
      const Vector2 slopes{line.parameters()[toUnderlying(LinearFit3D::ParIndex::phi)],
                           line.parameters()[toUnderlying(LinearFit3D::ParIndex::theta)]};
      /// Window in y: an upper bound for all the hits of the layer
      const double halfWidth{m_cfg.nSigma *
                             std::sqrt(line.covariance(AxisDirection::AxisY, zLayer) +
                                       square(target.maxSigma) * (1. + square(slopes.y())))};
      const Vector3 linePos{line.position(zLayer)};
      /// The centre of the window: the intersection of the line with the sensor
      const double centre{sensorCrossing2D(*layer.front().sp, linePos.head<2>(), slopes)};
      compatible.clear();
      for (const BucketHit& hit : hitsInWindow(layer, centre, halfWidth)) {
        const HitResidual res{residual(line, *hit.sp)};
        const double chi2{res.chi2()};
        /// A 1D hit: the line must also cross its sensor within the length
        if (chi2 >= m_chi2Cut[res.nDof] ||
            (res.nDof == 1u && !crossesSensor(line, *hit.sp, m_cfg.nSigma))) {
          continue;
        }
        compatible.push_back(Candidate{chi2, res.nDof, std::addressof(hit)});
      }
      if (compatible.empty()) {
        ++branch.missedLayers;
        next.push_back(std::move(branch));
        continue;
      }
      /// A branch per compatible hit
      for (const Candidate& candidate : compatible) {
        Branch& child{next.emplace_back(branch)};
        addHitToFit(child.line, *candidate.hit->sp, slopes);
        child.hits.push_back(candidate.hit);
        child.chi2 += candidate.chi2;
        child.nDof += candidate.nDof;
      }
    }
    /// The branches that missed too many layers compared with the best one
    if (!next.empty()) {
      const std::size_t fewestMissed{
          std::ranges::min(next, {}, &Branch::missedLayers).missedLayers};
      std::erase_if(next, [&](const Branch& b) {
        return b.missedLayers > fewestMissed + m_cfg.nMissedLayers;
      });
    }
    /// Keep only the best branches, to limit the combinatorics
    if (next.size() > m_cfg.maxBucketBranches) {
      std::ranges::stable_sort(next, isBetter);
      next.resize(m_cfg.maxBucketBranches);
    }
    std::swap(branches, next);
  }
  /// The best nExitBranches branches with enough layers extend the pattern
  std::erase_if(branches, [&](const Branch& b) {
    return b.hits.size() < m_cfg.minPatternBucketLayers;
  });
  if (branches.size() > m_cfg.nExitBranches) {
    std::ranges::stable_sort(branches, isBetter);
    branches.resize(m_cfg.nExitBranches);
  }
  for (Branch& branch : branches) {
    branch.line.add(target.centre, Vector3::UnitX(), 
                    square(target.halfSize.x()) / 3.);
    Pattern& ext{extended.emplace_back(pattern)};
    ext.line = std::move(branch.line);
    ext.frame = std::addressof(target);
    ext.hits.insert(ext.hits.end(), branch.hits.begin(), branch.hits.end());
    ext.chi2 += branch.chi2;
    ext.nDof += branch.nDof;
  }
}

template <CompositeSpacePointContainer Bucket_t>
bool GlobalPatternFinder<Bucket_t>::passesQuality(
    const Pattern& pattern) const 
{
  std::array<std::size_t, s_maxGroups> groupLayers{};
  std::size_t nPhiLayers{0};
  for (const BucketHit* hit : pattern.hits) {
    ++groupLayers[hit->bucketInfo->group];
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
auto GlobalPatternFinder<Bucket_t>::resolveOverlaps(
    std::span<Pattern> candidates,
    const std::uint32_t nEventHits) const -> std::vector<const Pattern*>
{
  std::ranges::stable_sort(candidates, 
    [](const Pattern& a, const Pattern& b) {
      if (a.hits.size() != b.hits.size()) {
        return a.hits.size() > b.hits.size();
      }
      return a.chi2 * std::max(1u, b.nDof) < 
             b.chi2 * std::max(1u, a.nDof);
  });
  /// The hits of the candidate being tested, marked by their index in the event
  std::vector<std::uint8_t> inCandidate(nEventHits, 0u);
  std::vector<const Pattern*> kept{};
  for (const Pattern& candidate : candidates) {
    for (const BucketHit* hit : candidate.hits) {
      inCandidate[hit->index] = 1u;
    }
    const bool overlaps{std::ranges::any_of(kept, 
      [&](const Pattern* other) {
        const auto shared{std::ranges::count_if(other->hits, 
          [&](const BucketHit* hit) {
            return inCandidate[hit->index] != 0u;
        })};
        return shared > m_cfg.patternMaxSharedFraction *
                        std::min(candidate.hits.size(), other->hits.size());
    })};
    for (const BucketHit* hit : candidate.hits) {
      inCandidate[hit->index] = 0u;
    }
    if (!overlaps) {
      kept.push_back(std::addressof(candidate));
    }
  }
  ACTS_VERBOSE(__func__ << "() " << kept.size() << " of " << candidates.size()
                        << " candidates kept");
  return kept;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::toOutputPattern(
    const Pattern& pattern) const -> OutputPattern
{
  OutputPattern output{};
  output.hits.reserve(pattern.hits.size());
  for (const BucketHit* hit : pattern.hits) {
    output.hits[hit->bucketInfo->bucket].push_back(hit->sp);
  }
  output.chi2 = pattern.chi2;
  output.nDof = pattern.nDof;
  return output;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::hitsInWindow(
  std::span<const BucketHit> layer,
  const double yPred,
  const double halfWidth) -> std::span<const BucketHit>
{
  auto yOf = [](const BucketHit& hit) { return hit.sp->localPosition().y(); };
  const auto first{std::ranges::lower_bound(layer, yPred - halfWidth, {}, yOf)};
  const auto last{std::ranges::upper_bound(first, layer.end(), yPred + halfWidth,
                                           {}, yOf)};
  return {first, last};
}


}  // namespace Acts::Experimental::detail::v2
