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
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"
#include "Acts/Utilities/UnitVectors.hpp"

#include <algorithm>
#include <array>
#include <bitset>
#include <functional>
#include <memory>
#include <ranges>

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
  if (m_cfg.pathTolerance.x() < 0. || m_cfg.pathTolerance.y() < 0. || m_cfg.minCurvature < 0.) {
    throw std::invalid_argument("pathTolerance and minCurvature must not be negative");
  }
  if (!m_cfg.bField) {
    throw std::invalid_argument("The magnetic field must be set");
  }
  if (m_cfg.minPt <= 0. || m_cfg.nFieldSteps == 0u) {
    throw std::invalid_argument("minPt and nFieldSteps must be positive");
  }
  if (m_cfg.minPatternBucketLayers < 2u) {
    throw std::invalid_argument("minPatternBucketLayers must be at least 2 (a bucket of a pattern "
                                "determines its own bending line).");
  }
  if (m_cfg.maxBucketBranches == 0u || m_cfg.nExitBranches == 0u) {
    throw std::invalid_argument("maxBucketBranches and nExitBranches must be positive");
  }
  if (m_cfg.patternMaxSharedFraction < 0. || m_cfg.patternMaxSharedFraction > 1.) {
    throw std::invalid_argument("patternMaxSharedFraction must be in [0, 1]");
  }
  if (!m_cfg.localToGlobal.connected() || !m_cfg.group.connected() ||
      !m_cfg.isSeedBucket.connected() || !m_cfg.sameChamber.connected() ||
      !m_cfg.layer.connected() || !m_cfg.isTrigger.connected()) {
    throw std::invalid_argument("All the delegates describing the buckets must be connected");
  }
  if (m_cfg.maxPatternChi2 <= 0.) {
    throw std::invalid_argument("maxPatternChi2 must be positive");
  }
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::findPatterns(
    const GeometryContext& gctx,
    const MagneticFieldContext& mctx,
    std::span<const Bucket_t* const> buckets,
    const BeamspotOpt_t& beamSpot) const -> std::vector<OutputPattern>
{
  MagneticFieldProvider::Cache bCache{m_cfg.bField->makeCache(mctx)};
  /// 1. Per-bucket information: group, seed flag, transform, local box
  const auto [bucketInfos, nEventHits] = prepareEvent(gctx, buckets);
  if (bucketInfos.empty()) {
    return {};
  }
  std::vector<std::uint8_t> hitUsage(nEventHits, 0u);

  std::vector<Pattern> candidates{};
  /// 2. Seeding: the seed buckets with more layers first, so that the hits 
  /// are claimed by the most complete seeds
  std::vector<const BucketInfo*> seedBkts{};
  seedBkts.reserve(bucketInfos.size());
  for (const BucketInfo& info : bucketInfos) {
    if (m_cfg.isSeedBucket(*info.bucket)) {
      seedBkts.push_back(std::addressof(info));
    }
  }
  std::ranges::stable_sort(seedBkts, std::greater{}, 
      [](const BucketInfo* b) { return b->nLayers(); });
  for (const BucketInfo* seedBkt : seedBkts) {
    ACTS_VERBOSE(__func__ <<"() Seeding from bucket " <<*seedBkt);
    /// 3. Seed lines in the local frame of the bucket
    for (Pattern& seed : findSeedLines(*seedBkt, beamSpot, bCache)) {
      /// 4. A seed line sharing too many hits with the candidates is a 
      /// duplicate of a muon already found: it is not tried again
      const auto nUsed{std::ranges::count_if(seed.hits, [&](const BucketHit* hit) {
        return hitUsage[hit->index] >= m_cfg.maxSeedAttempts;
      })};
      if (nUsed > m_cfg.seedLineMaxSharedFraction * seed.hits.size()) {
        continue;
      }
      /// 5. Compatible buckets: the seed line through their boxes
      const bool collisionMode{beamSpot.has_value()};
      const std::vector<const BucketInfo*> targetBkts{
          compatibleBuckets(seed, bucketInfos, collisionMode)};
      if (targetBkts.empty()) {
        continue;
      }
      /// 6. Early exit if the compatible buckets do not span enough groups
      std::bitset<s_maxGroups> hasGroup{};
      hasGroup.set(seedBkt->group);
      for (const BucketInfo* target : targetBkts) {
        if (target->nLayers() >= m_cfg.minPatternBucketLayers) {
          hasGroup.set(target->group);
        }
      }
      if (hasGroup.count() < m_cfg.minGroups) {
        continue;
      }
      /// 7. Pattern building through the seed and compatible buckets. Only candidates
      /// passing the quality cuts are returned.
      for (Pattern& candidate : 
              buildPatterns(std::move(seed), targetBkts, beamSpot, bCache)) {
        for (const BucketHit* hit : candidate.hits) {
          if (hitUsage[hit->index] < m_cfg.maxSeedAttempts) {
            ++hitUsage[hit->index];   /// Overflow protection
          }
        }
        candidates.push_back(std::move(candidate));
      }
    }
  }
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
      << nEventHits << " hits, " << candidates.size() << " candidates, "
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
             (layer == *lastLayer && pos.y() >= info.hits.back().sp->localPosition().y()));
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
      double dPhi{std::abs(phiAtEnd - info.phi)};
      if (dPhi > 180._degree) {
        dPhi = 360._degree - dPhi;
      }
      info.phiHalf = std::max(info.phiHalf, dPhi);
    }
  }
  return {std::move(infos), nEventHits};
}
template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::findSeedLines(
    const BucketInfo& bucketInfo,
    const BeamspotOpt_t& bs,
    MagneticFieldProvider::Cache& bCache) const -> std::vector<Pattern>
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
    ACTS_VERBOSE(__func__ << "() bucket has " << nLayers 
        << " layers, fewer than the " << minLayers << " required");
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
  /// Collision mode: the beam spot in the bucket's frame
  std::optional<LocalBeamspot> bsLocal{};
  if (bs) {
    const double bendingMove{
      m_bending.deviation(bucketInfo.localToGlobal * bucketInfo.centre,
                          bs->position,
                          bucketInfo.localToGlobal.linear().col(1),
                          bCache).first};
    const Transform3 toLocal{
      bucketInfo.localToGlobal.inverse(Eigen::Isometry)};
    const Vector3 toCentre{bucketInfo.centre - toLocal * bs->position};
    bsLocal.emplace(*bs, toLocal, bendingMove, 
              BeamspotStraw{*bs, toLocal, bendingMove,
                            Vector2{toCentre.head<2>() / toCentre.z()}, 
                            m_cfg.beamSpotNSigma});
    ACTS_VERBOSE(__func__ << "() local beam spot, bending move: "
        << bendingMove << " mm, straw: " << Acts::toString(bsLocal->straw));
  }
  /// Candidate seed line: its bending line and hits, in the local frame
  struct Candidate {
    LinearFit2D bendLine{};
    double chi2{0.};
    std::vector<const BucketHit*> hits{};
  };
  std::vector<Candidate> lines{};
  /// The line of a pair being filled: one buffer, swapped with the best line of the pair
  Candidate trial{};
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
          ACTS_VERBOSE(__func__ << "() pair:" 
              << std::endl << "lower hit: " << Acts::toString(*a.sp)
              << std::endl << "upper hit: " << Acts::toString(*b.sp));
          std::optional<Candidate> best{};
          for (LinearFit2D& pairLine : std::span{pairLines.data(), nLines}) {
            ACTS_VERBOSE(__func__ << "() pair line: " << pairLine);
            if (bsLocal && 
                  !bsLocal->straw.isCrossedBy(pairLine,  m_cfg.nSigma)) {
              ACTS_VERBOSE(__func__ << "() pair line does not cross the beam spot");
              continue;
            }
            trial.bendLine = std::move(pairLine);
            trial.chi2 = 0.;
            trial.hits.clear();
            trial.hits.reserve(nLayers);
            const std::size_t needed{best ? best->hits.size() : minLayers};
            for (unsigned l = 0; l < nLayers; ++l) {
              /// Not enough layers left to reach them
              if (trial.hits.size() + (nLayers - l) < needed) {
                break;
              }
              /// The two hits of the pair lie on the line: their pull is 0 by construction
              if (l == la || l == lb) {
                trial.hits.push_back(l == la ? std::addressof(a) : std::addressof(b));
                continue;
              }
              const auto inLayer{bucketInfo.layerHits(l)};
              const double layZ{inLayer.front().sp->localPosition().z()};
              /// Window: an upper bound in local y for all the hits of the layer
              const double halfWidth{m_cfg.nSigma * std::sqrt(
                square(bucketInfo.maxSigma) * (1. + square(trial.bendLine.slope)) + 
                trial.bendLine.variance(layZ))};
              /// The centre of the window: the intersection of the line with the sensor
              const double centre{sensorCrossing2D(*inLayer.front().sp, 
                                                   Vector2{0., trial.bendLine(layZ)},
                                                   Vector2{0., trial.bendLine.slope})};
              /// The closest hit of the layer: chosen by the pull in the bending plane
              const BucketHit* closest{nullptr};
              double bestPull{std::numeric_limits<double>::max()};
              for(const BucketHit& h : hitsInWindow(inLayer, centre, halfWidth)) {
                const double pull{pullSq2D(trial.bendLine, *h.sp)};
                if (pull < bestPull) {
                  closest = std::addressof(h);
                  bestPull = pull;
                }
              }
              if (closest == nullptr || bestPull >= square(m_cfg.nSigma)) {
                continue;
              }
              ACTS_VERBOSE(__func__ << "() Hit attached: " << Acts::toString(*closest->sp) 
                  << ", pull2: " << bestPull);
              trial.hits.push_back(closest);
              trial.chi2 += bestPull;
            }
            if (trial.hits.size() < minLayers || (needsStrip &&
                std::ranges::all_of(trial.hits, 
                  [](const BucketHit* hit) { return hit->sp->isStraw(); }))) {
              ACTS_VERBOSE(__func__ << "() Line rejected: " << trial.hits.size() << " hits, "
                  << minLayers << " required" << (needsStrip ? ", with a strip hit" : ""));
              continue;
            }
            if (!best || trial.hits.size() > best->hits.size() ||
                (trial.hits.size() == best->hits.size() && trial.chi2 < best->chi2)) {
              if (!best) {
                best.emplace();
              }
              std::swap(*best, trial);
            }
          }
          if (best) {
            ACTS_VERBOSE(__func__ << "() Best line " << best->bendLine
                << ", chi2: " << best->chi2 << ", hits: " << best->hits.size());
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
  /// The seed lines of the surviving lines (their phi hypotheses)
  std::vector<Pattern> seeds{};
  seeds.reserve(kept.size());
  for (const Candidate& line : kept) {
    const double tanBeta{line.bendLine.slope};
    makeSeedLines(line.hits, tanBeta, bsLocal, seeds);
  }
  ACTS_VERBOSE(__func__ << "() " << kept.size() << " of " << lines.size()
      << " lines kept, " << seeds.size() << " seed lines");
  return seeds;
}

template <CompositeSpacePointContainer Bucket_t>
void GlobalPatternFinder<Bucket_t>::findPhiAlternatives(
    const BucketHit& hit,
    std::vector<const BucketHit*>& alternatives)
{
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const BucketInfo& bucketInfo{*hit.bucketInfo};
  alternatives.clear();
  alternatives.push_back(std::addressof(hit));
  /// The layer of the hit: its position in the bucket's hits
  const std::size_t pos = std::addressof(hit) - bucketInfo.hits.data();
  const std::size_t layer = std::distance(bucketInfo.layerBegin.begin(),
      std::ranges::upper_bound(bucketInfo.layerBegin, pos)) - 1u;
  const Vector3 across{hit.sp->planeNormal().cross(hit.sp->sensorDirection())};
  /// 2D hits of one strip: the same position across it. Other strips are at least
  /// a pitch away, i.e. several sigma
  const double sigma2{hit.sp->covariance()[toUnderlying(ResIdx::bending)]};
  for (const BucketHit& other : bucketInfo.layerHits(layer)) {
    if (std::addressof(other) != std::addressof(hit) &&
        other.sp->measuresLoc0() && 
        square(across.dot(other.sp->localPosition() - 
            hit.sp->localPosition())) < sigma2) {
      alternatives.push_back(std::addressof(other));
    }
  }
}

template <CompositeSpacePointContainer Bucket_t>
void GlobalPatternFinder<Bucket_t>::makeSeedLines(
  std::span<const BucketHit* const> hits,
  const double tanBeta,
  const LocalBeamspotOpt_t& bsLocal,
  std::vector<Pattern>& seeds) const 
{
  /// A phi hypothesis
  struct Hypothesis {
    /// The moments of the line in 3D, for the fit
    LineMoments3D moments{};
    /// The hits chosen in the layers decided per hypothesis (2D hits,
    /// rotated 1D strips): one entry per such layer, nullptr if none is chosen
    std::vector<const BucketHit*> phiHits{};
    /// The number of phi hits in the hypothesis: its 2D hits
    std::size_t nPhiHits{0u};
    /// The gate chi2 of its 2D hits and its degrees of freedom: the sum over the hits it
    /// took of their residual chi2 against the line before them, to rank the hypotheses
    double gateChi2{0.};
    std::uint32_t gateNDof{0u};
  };
  /// A hit decided per hypothesis once x is known: a 2D hit, or a 1D strip rotated in the
  /// bucket's frame so that the unknown x moves its reading by more than its error
  const auto measuresX = [](const BucketHit& hit) {
    using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
    return hit.sp->measuresLoc0() ||
           (!hit.sp->isStraw() &&
            square(hit.sp->sensorDirection().y() * hit.bucketInfo->halfSize.x()) >
                hit.sp->covariance()[toUnderlying(ResIdx::bending)]);
  };
  const BucketInfo& bucketInfo{*hits.front()->bucketInfo};
  /// The line's x slope before any phi hit: towards the beam spot in collision mode
  const Vector2 preFitSlopes{bsLocal ? bsLocal->straw.slopes().x() : 0., 
                             tanBeta};
  /// The hits not measuring phi in the common part, and the beam spot; the 2D hits
  /// with their alternatives
  Hypothesis common{};
  if (bsLocal) {
    BeamspotStraw bsStraw{bsLocal->beamSpot, bsLocal->toLocal, 
                          bsLocal->bendingMove,
                          preFitSlopes, m_cfg.beamSpotNSigma};
    addHitToFit(common.moments, bsStraw, preFitSlopes);
    ACTS_VERBOSE(__func__ << "() Pre-fit slopes: " << toString(preFitSlopes) 
        << ", local beam spot: " << Acts::toString(bsStraw));
  }
  std::vector<std::vector<const BucketHit*>> alternatives{};
  for (const BucketHit* hit : hits) {
    if (!measuresX(*hit)) {
      addHitToFit(common.moments, *hit->sp, preFitSlopes);
      ACTS_VERBOSE(__func__ << "() Common hit (y-only): " << Acts::toString(*hit->sp));
      continue;
    }
    findPhiAlternatives(*hit, alternatives.emplace_back());
    ACTS_VERBOSE(__func__ << "() Found " << alternatives.back().size() -1 
        << " x-alternatives for hit: " << Acts::toString(*hit->sp));
  }
  common.phiHits.assign(alternatives.size(), nullptr);
  std::vector<Hypothesis> hypotheses{common};
  std::vector<Hypothesis> next{};
  /// The better hypothesis: the most phi hits, then the smallest chi2 / nDof
  const auto better = [](const Hypothesis& a, const Hypothesis& b) {
    if (a.nPhiHits != b.nPhiHits) {
      return a.nPhiHits > b.nPhiHits;
    }
    return a.gateChi2 * std::max(1u, b.gateNDof) < b.gateChi2 * std::max(1u, a.gateNDof);
  };
  /// Measurements common to all hypotheses: of x, the beam spot; of y, the hits not measuring phi.
  const std::size_t nCommonX{bsLocal ? 1u : 0u};
  const std::size_t nCommonY{hits.size() - alternatives.size()};
  /// The phi layers one by one: a hypothesis takes each alternative compatible with
  /// its line (two or more: a split; none: it goes on without the layer). The line is
  /// determined with two measurements of each coordinate (common ones included):
  /// before that, every alternative is taken
  for (std::size_t k = 0; k < alternatives.size(); ++k) {
    ACTS_VERBOSE(__func__ << "() Phi layer " << k << ": " << alternatives[k].size()
        << " alternatives, " << hypotheses.size() << " hypotheses");
    next.clear();
    for (Hypothesis& hypo : hypotheses) {
      std::optional<LinearFit3D> current{std::nullopt};
      if(nCommonX + hypo.nPhiHits >= 2u &&
         nCommonY + hypo.nPhiHits >= 2u) {
        current = hypo.moments.fit();
        assert(current.has_value());
        ACTS_VERBOSE(__func__ << "() Hypo " << &hypo - hypotheses.data()
            << " gate chi2 " << hypo.gateChi2 << " / " << hypo.gateNDof
            << " line " << *current);
      }
      bool extended{false};
      for (const BucketHit* alt : alternatives[k]) {
        HitResidual res{};
        if (current) {
          res = residual(*current, *alt->sp);
          if (res.chi2() >= m_chi2Cut[res.nDof]) {
            continue;
          }
        }
        extended = true;
        Hypothesis& child{next.emplace_back(hypo)};
        addHitToFit(child.moments, *alt->sp, preFitSlopes);
        child.phiHits[k] = alt;
        child.nPhiHits += alt->sp->measuresLoc0() ? 1u : 0u;
        child.gateChi2 += res.chi2();
        child.gateNDof += res.nDof;
        ACTS_VERBOSE(__func__ << "() Hypo " << &hypo - hypotheses.data()
            << ": add " << Acts::toString(*alt->sp) << " to child " << &child - next.data()
            << (current ? " with chi2 " + std::to_string(res.chi2()) : " (no gate yet)"));
      }
      if (!extended) {
        ACTS_VERBOSE(__func__ << "() Hypo " << &hypo - hypotheses.data()
            << ": no alternative compatible with fit, keep it");
        next.push_back(std::move(hypo));
      }
    }
    /// A 2D hit taken by no hypothesis starts a new one from the common part:
    /// the earlier phi hits may be the wrong ones
    for (const BucketHit* alt : alternatives[k]) {
      if (std::ranges::any_of(next, 
            [&](const Hypothesis& h) { return h.phiHits[k] == alt; })) {
        continue;
      }
      Hypothesis& fresh{next.emplace_back(common)};
      addHitToFit(fresh.moments, *alt->sp, preFitSlopes);
      fresh.phiHits[k] = alt;
      fresh.nPhiHits += alt->sp->measuresLoc0() ? 1u : 0u;
      ACTS_VERBOSE(__func__ << "() New hypo " << &fresh - next.data()
          << ": " << Acts::toString(*alt->sp));
    }
    /// Limit the combinatorics: the most phi hits, then the smallest chi2 / nDof
    if (next.size() > m_cfg.maxBucketBranches) {
      std::ranges::stable_sort(next, better);
      next.resize(m_cfg.maxBucketBranches);
      if (logger().level() <= Logging::Level::VERBOSE) {
        std::ostringstream msg{};
        msg << "Pruned to " << next.size() << " hypotheses:";
        for (const Hypothesis& hypo : next) {
          const auto addedHits{std::ranges::count_if(hypo.phiHits, 
              [](const BucketHit* h) { return h != nullptr; })};
          msg << "\n  gate chi2 " << hypo.gateChi2 << " / " << hypo.gateNDof
              << " #AddedHits " << addedHits << " #PhiHits " << hypo.nPhiHits;
        }
        ACTS_VERBOSE(__func__ << "() " << msg.str());
      }
    }
    std::swap(hypotheses, next);
  }
  /// The best first: the merge keeps the best of hypotheses that agree, and the
  /// pattern search tries the best seed line of the line first
  std::ranges::stable_sort(hypotheses, better);
  /// Two hypotheses with a single x measurement each (no beam spot, one phi hit) also share
  /// the bucket prior's centre row: the information they then have in common (a hypothesis
  /// without phi hits is alone: it exists only for lines without 2D layers)
  LineMoments3D commonWithPrior{common.moments};
  addBucketPrior(commonWithPrior, bucketInfo, 1u);
  /// The seed line of each hypothesis, best first: the fit with the bucket prior where
  /// needed, the merge with an earlier hypothesis of the same line, its hits and the chi2 cut
  const std::size_t firstSeed{seeds.size()};
  for (Hypothesis& hypo : hypotheses) {
    /// A seed line after its choice in the decided layers: still minSeedLineLayers hits (a
    /// hypothesis may have left out rotated strips)
    const auto nBending{nCommonY + std::ranges::count_if(hypo.phiHits,
          [](const BucketHit* h) { return h != nullptr; })};
    if (nBending < m_cfg.minSeedLineLayers) {
      ACTS_VERBOSE(__func__ << "() Hypo " << &hypo - hypotheses.data()
          << ": " << nBending << " bending hits < " << static_cast<int>(m_cfg.minSeedLineLayers)
          << " required for a seed line");
      continue;
    }
    /// Measurements of x: the 2D hits and the beam spot.
    const std::size_t nXMeasurements{nCommonX + hypo.nPhiHits};
    LinearFit3D fit{fitWithPrior(hypo.moments, bucketInfo, nXMeasurements)};
    /// The merge: a hypothesis agreeing in (x0, phi) with a kept one, given the
    /// measurements both fits contain
    const bool known{std::any_of(std::next(seeds.begin(), firstSeed),
                                 seeds.end(),
      [&](const Pattern& other) {
        using ParIndex = LinearFit3D::ParIndex;
        const auto nPhiOther{std::ranges::count_if(other.hits,
            [](const BucketHit* hit) { return hit->sp->measuresLoc0(); })};
        const bool withPrior{nXMeasurements == 1u && 
                             nCommonX + nPhiOther == 1u};
        const LineMoments3D& shared{withPrior ? commonWithPrior 
                                              : common.moments};
        /// One shared measurement of x and one phi hit each: both lines go through the
        /// shared point, they can differ in their slope only
        if ((withPrior || nCommonX == 1u) && hypo.nPhiHits == 1u && nPhiOther == 1u) {
          return shared.differenceChi2(fit, other.line,
            std::array{ParIndex::phi}) < m_chi2Cut[1];
        }
        return shared.differenceChi2(fit, other.line, 
          std::array{ParIndex::x0, ParIndex::phi}) < m_chi2Cut[2];
    })};
    if (known) {
      ACTS_VERBOSE(__func__ << "() Hypo " << &hypo - hypotheses.data()
          << " line " << fit << " already known from an earlier seed line");
      continue;
    }
    /// Its hits, in the order of the layers: the chosen 2D hit (or none) in each phi layer
    std::vector<const BucketHit*> seedHits{};
    seedHits.reserve(hits.size());
    std::size_t k{0u};
    for (const BucketHit* hit : hits) {
      if (!measuresX(*hit)) {
        seedHits.push_back(hit);
      } else if (const BucketHit* phiHit{hypo.phiHits[k++]}; 
                 phiHit != nullptr) {
        seedHits.push_back(phiHit);
      }
    }
    /// The quality of the seed line: the reduced chi2 of its fit, its measurements' (the
    /// bucket prior's rows only fix what they cannot)
    if (fit.chi2() > m_cfg.maxSeedLineChi2 * fit.nDof()) {
      ACTS_VERBOSE(__func__ << "() Hypo " << &hypo - hypotheses.data()
          << " line " << fit << " rejected due to high reduced chi2 "
          << fit.chi2() / std::max(1u, fit.nDof()) << " > " << m_cfg.maxSeedLineChi2);
      continue;
    }
    Pattern& seed{seeds.emplace_back()};
    seed.line = std::move(fit);
    seed.frame = std::addressof(bucketInfo);
    seed.hits = std::move(seedHits);
    ACTS_VERBOSE(__func__ << "() Hypo " << &hypo - hypotheses.data()
        << " -> seedLine " << seed);
  }
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::compatibleBuckets(
    const Pattern& seed,
    std::span<const BucketInfo> targets,
    const bool collisionMode) const -> std::vector<const BucketInfo*> 
{
  const BucketInfo& seedBkt{*seed.frame};
  const Transform3& seedToGlobal{seedBkt.localToGlobal};
  ACTS_VERBOSE(__func__ << "() Starting from seed line: " << seed.line
      << " in bucket: " << seedBkt);
  /// The seed line in the global frame, and the covariance of its intercepts 
  /// and slopes for its uncertainty at the targets
  const Vector3 linePoint{seedToGlobal * seed.line.position(0.)};
  const Vector3 lineDir{seedToGlobal.linear() * seed.line.direction()};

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
    const Vector2 lineVar{seed.line.covariance(Vector2::UnitX(), zSeed),
                          seed.line.covariance(Vector2::UnitY(), zSeed)};
    /// The crossing must be inside the box, enlarged by the drift, the line uncertainty
    /// and tolerances growing with the path
    const Vector2 deviation{std::abs(isec.pathLength()) * m_cfg.pathTolerance};
    const Vector2 halfWidth{boxHalfSize.head<2>() + drift +
                            m_cfg.nSigma * (lineVar + deviation.cwiseAbs2()).cwiseSqrt()};
    const bool insideX{std::abs(isec.position().x()) <= halfWidth.x()};
    const bool insideY{std::abs(isec.position().y()) <= halfWidth.y()};
    if (insideX && insideY) {
      ACTS_VERBOSE(__func__ << "() compatible, crossing " << toString(isec.position().head<2>())
          << ", half-widths " << toString(halfWidth) << ", Bucket: " << target);
      compatible.push_back(std::addressof(target));
    }
  }
  ACTS_VERBOSE(__func__ << "() " << compatible.size() << " compatible buckets");
  return compatible;
}

template <CompositeSpacePointContainer Bucket_t>
void GlobalPatternFinder<Bucket_t>::addBucketPrior(
  LineMoments3D& moments,
  const BucketInfo& bucket,
  const std::size_t nXMeasurements)
{
  if (nXMeasurements == 0u) {
    for (const double dz : {-bucket.halfSize.z(), bucket.halfSize.z()}) {
      moments.add(bucket.centre + Vector3::UnitZ() * dz, Vector3::UnitX(),
                  priorVariance(bucket));
    }
  } else if (nXMeasurements == 1u) {
    moments.add(bucket.centre, Vector3::UnitX(), 
                priorVariance(bucket));
  }
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::fitWithPrior(
  LineMoments3D& moments,
  const BucketInfo& bucket,
  const std::size_t nXMeasurements) -> LinearFit3D
{
  addBucketPrior(moments, bucket, nXMeasurements);
  /// Determined: two bending measurements fix y0 and tanBeta, the measurements
  /// of x or the prior x0 and tanAlpha
  std::optional<LinearFit3D> fit{moments.fit()};
  assert(fit.has_value());
  return std::move(*fit);
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::buildPatterns(
    Pattern&& seed,
    std::span<const BucketInfo* const> targets,
    const BeamspotOpt_t& beamSpot,
    MagneticFieldProvider::Cache& bCache) const -> std::vector<Pattern>
{
  const BucketInfo& seedBkt{*seed.frame};
  const Transform3& seedToGlobal{seedBkt.localToGlobal};
  /// Make a direction point outwards
  auto outwards = [](const Vector3& dir, const Vector3& point) -> Vector3 {
    return dir.dot(point) < 0. ? -dir : dir;
  };
  /// The start line in 3D: the seed line at the centre depth of the seed bucket
  const Vector3 seedPoint = seedToGlobal * seed.line.position(seedBkt.centre.z());
  const Vector3 seedDir = outwards(seedToGlobal.linear() * seed.line.direction(), seedPoint);
  const std::size_t nSeedHits{seed.hits.size()};

  /// The start of both walks: the seed, with the phi-only hits of its bucket.
  attachPhiHits(seed, seedBkt);
  const std::size_t nSeedPhiHits{seed.phiHits.size()};

  /// The compatible buckets on each side of the seed, with their path along the line
  using BucketPath = std::pair<double, const BucketInfo*>;
  std::array<std::vector<BucketPath>, 2> sides{};
  for (const BucketInfo* target : targets) {
    const double path{(target->localToGlobal * target->centre - seedPoint)
                      .dot(seedDir)};
    std::size_t side{path < 0. ? 1u : 0u};
    for (std::size_t s = 0; s < 2u; ++s) {
      if (std::ranges::any_of(sides[s], [&](const BucketPath& entry) {
            return entry.second->group == target->group &&
                   m_cfg.sameChamber(*entry.second->bucket, *target->bucket); })) {
        side = s;
      }
    }
    ACTS_VERBOSE(__func__ << "() Bucket # " 
        << std::ranges::find(targets, target) - targets.begin()
        << ", path " << path << " -> " << (side == 0u ? "outward" : "inward")
        << ((side == 0u) != (path >= 0.) ? " (moved to the side of its chamber)" : ""));
    sides[side].emplace_back(std::abs(path), target);
  }
  ACTS_VERBOSE(__func__ << "() " << sides[0].size() << " buckets outward, "
      << sides[1].size() << " inward");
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
        /// Buckets of one chamber are alternatives: they overlap and share the hits at their
        /// boundary, so a pattern with hits in one of them does not take another.
        if (std::ranges::any_of(p.hits, [&](const BucketHit* hit) {
              return hit->bucketInfo->group == target->group && 
                     m_cfg.sameChamber(*hit->bucketInfo->bucket, *target->bucket); })) {
          ACTS_VERBOSE("buildPatterns() Pattern has hits in same chamber: skip bucket " 
              << *target << std::endl << "Pattern: " << p);
          continue;
        }
        extendInBucket(p, *target, extended, bCache);
      }
      std::ranges::move(extended, std::back_inserter(patterns));
    }
    return patterns;
  };
  const std::vector<Pattern> outward{walk(seed, sides[0])};
  const std::vector<Pattern> inward{walk(std::move(seed), sides[1])};
  ACTS_VERBOSE(__func__ << "() " << outward.size() << " outward walks, "
      << inward.size() << " inward walks");
  /// Every outward pattern with every inward one (the seed hits once): 
  /// every combination of the compatible buckets
  std::vector<Pattern> patterns{};
  patterns.reserve(outward.size() * inward.size());
  for (const Pattern& out : outward) {
    for (const Pattern& in : inward) {
      Pattern& pattern{patterns.emplace_back(out)};
      pattern.hits.insert(pattern.hits.end(),
                          std::next(in.hits.begin(), nSeedHits),
                          in.hits.end());
      pattern.phiHits.insert(pattern.phiHits.end(),
                             std::next(in.phiHits.begin(), nSeedPhiHits),
                             in.phiHits.end());
      /// The quality cuts of a single pattern, as early as possible: the
      /// counting cuts, then (with an inward part) the line as one pass
      /// through the whole pattern, then its chi2 cut
      if (!passesQuality(pattern)) {
        patterns.pop_back();
        continue;
      }
      if (in.hits.size() > nSeedHits && 
            !joinWalks(pattern, in, nSeedHits, beamSpot, bCache)) {
        patterns.pop_back();
        continue;
      }
      if (pattern.line.chi2() > m_cfg.maxPatternChi2 * pattern.line.nDof()) {
        patterns.pop_back();
      }
    }
  }
  ACTS_VERBOSE(__func__ << "() " << patterns.size() << " patterns");
  return patterns;
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::enterBucket(
  const LinearFit3D& line,
  const BucketInfo& from,
  const BucketInfo& to,
  MagneticFieldProvider::Cache& bCache) const -> std::optional<BucketEntry>
{
  const Transform3 toBucket{to.localToGlobal.inverse(Eigen::Isometry) * 
                            from.localToGlobal};
  std::optional<LinearFit3D> entered{line.transformed(toBucket)};
  if (!entered) {
    return std::nullopt;
  }
  /// Over the path from the previous bucket the line may bend, its position and its
  /// slope together (BendingModel), the slope's sign following the direction of
  /// travel in depth. The path up to the first layer the line crosses: the deviation then
  /// grows through the bucket (referenced at the centre, it would cancel halfway along
  /// the path, inside a deep bucket)
  const Vector3 fromCentre{toBucket * from.centre};
  const double depthStep{to.centre.z() - fromCentre.z()};
  const double zEntry{to.layerHits(depthStep > 0. ? 0u : to.nLayers() - 1u)
                        .front().sp->localPosition().z()};
  const double entryStep{std::abs(zEntry - fromCentre.z())};
  /// A muon enters a bucket from outside its depth range: a bucket at about the same
  /// depth (another sector or chamber of the same layer) is not a step of the walk
  const double toEntry{entryStep < std::abs(depthStep) 
    ? entryStep / std::abs(depthStep) : 1.};
  const Vector3 start{from.localToGlobal * from.centre};
  const Vector3 end{start + toEntry * (to.localToGlobal * to.centre - start)};
  const auto [move, turn]{m_bending.deviation(start, end, 
                                              to.localToGlobal.linear().col(1), 
                                              bCache)};
  /// At fixed depth in the bucket: the move by 1 / cos(beta), the turn of the slope by
  /// 1 / cos^2(beta)
  const double slopeFactor{1. + square(entered->slopes().y())};
  /// The deviation is the largest of a muon of minPt, a bound and not a standard deviation:
  /// the window of nSigma standard deviations reaches it
  entered->addDeviation(AxisDirection::AxisY,
                        std::sqrt(slopeFactor) * move / m_cfg.nSigma,
                        std::copysign(slopeFactor * turn / m_cfg.nSigma, depthStep),
                        zEntry);
  /// The muon crosses the bucket: its x extent, uniform, at its centre
  entered->addPrior(to.centre, Vector3::UnitX(), 
                    priorVariance(to));
  return BucketEntry{std::move(*entered), depthStep > 0.};
}

template <CompositeSpacePointContainer Bucket_t>
void GlobalPatternFinder<Bucket_t>::extendInBucket(
    const Pattern& pattern,
    const BucketInfo& target,
    std::vector<Pattern>& extended,
    MagneticFieldProvider::Cache& bCache) const
{
  const std::size_t nLayers{target.nLayers()};
  if (nLayers < m_cfg.minPatternBucketLayers) {
    return;
  }
  /// The incoming line in the frame of the bucket
  std::optional<BucketEntry> entry{
    enterBucket(pattern.line, *pattern.frame, target, bCache)};
  if (!entry) {
    return;
  }
  /// A branch inside the bucket
  struct Branch {
    /// The line being updated with new hits
    LinearFit3D line{};
    /// The number of layers the branch missed
    std::size_t missedLayers{0u};
    /// The hits of the branch, in order of the layers
    std::vector<const BucketHit*> hits{};
  };
  /// The better branch: more layers, then the smaller chi2 / nDof of its hits in the bucket
  auto isBetter = [](const Branch& a, const Branch& b) {
    if (a.hits.size() != b.hits.size()) {
      return a.hits.size() > b.hits.size();
    }
    return a.line.chi2() * std::max(1u, b.line.nDof()) <
           b.line.chi2() * std::max(1u, a.line.nDof());
  };
  /// Candidate hit compatible with one branch
  struct Candidate {
    double chi2{0.};
    std::uint32_t nDof{0u};
    const BucketHit* hit{nullptr};
  };
  Branch start{};
  start.line = std::move(entry->line);
  std::vector<Branch> branches{std::move(start)};
  std::vector<Branch> next{};
  std::vector<Candidate> compatible{};

  for (std::size_t k = 0; k < nLayers; ++k) {
    const auto layer{target.layerHits(entry->upwards ? k : nLayers - 1 - k)};
    const double zLayer{layer.front().sp->localPosition().z()};
    next.clear();
    for (Branch& branch : branches) {
      const LinearFit3D& line{branch.line};
      const Vector2 slopes{line.slopes()};
      /// Window in y: an upper bound for all the hits of the layer
      const double halfWidth{m_cfg.nSigma *
          std::sqrt(line.covariance(Vector2::UnitY(), zLayer) +
                    square(target.maxSigma) * (1. + square(slopes.y())))};
      /// The centre of the window: the intersection of the line with the sensor
      const double centre{sensorCrossing2D(*layer.front().sp, 
                                           line.position(zLayer).head<2>(), 
                                           slopes)};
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
      }
      /// A branch may also start in a later layer, within nMissedLayers:
      /// the hits of the first layers may be another particle's
      if (branch.hits.empty() && k < m_cfg.nMissedLayers) {
        ++branch.missedLayers;
        next.push_back(std::move(branch));
      }
    }
    /// A branch started in this layer on a hit that a branch started earlier also takes:
    /// the same branch without its first hits
    std::erase_if(next, [&](const Branch& b) {
      return b.hits.size() == 1u && 
        std::ranges::any_of(next, [&](const Branch& o) {
          return o.hits.size() > 1u && o.hits.back() == b.hits.back(); });
    });
    /// The branches that missed too many layers compared with the best one
    if (!next.empty()) {
      const std::size_t fewestMissed{
          std::ranges::min(next, {}, &Branch::missedLayers).missedLayers};
      std::erase_if(next, [&](const Branch& b) {
        return b.missedLayers > fewestMissed + m_cfg.nMissedLayers;
      });
    }
    /// Keep only the best branches, to limit the combinatorics; the branch not
    /// started yet (no hits, sorted last) takes the place of the worst kept one
    if (next.size() > m_cfg.maxBucketBranches) {
      std::ranges::stable_sort(next, isBetter);
      if (next.back().hits.empty()) {
        std::swap(next[m_cfg.maxBucketBranches - 1u], next.back());
      }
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
    Pattern& ext{extended.emplace_back(pattern)};
    ext.line = std::move(branch.line);
    ext.frame = std::addressof(target);
    ext.hits.insert(ext.hits.end(), branch.hits.begin(), branch.hits.end());
    attachPhiHits(ext, target);
  }
}

template <CompositeSpacePointContainer Bucket_t>
void GlobalPatternFinder<Bucket_t>::attachPhiHits(
  Pattern& pattern,
  const BucketInfo& bucketInfo) const
{
  assert(pattern.frame == std::addressof(bucketInfo));
  /// The layers whose x a 2D hit of the pattern already measures in this bucket:
  /// one phi cluster per gas gap, so no phi-only hit there
  std::bitset<s_maxLayers> xMeasured{};
  for (const BucketHit* hit : pattern.hits) {
    if (hit->bucketInfo == std::addressof(bucketInfo) && 
          hit->sp->measuresLoc0()) {
      xMeasured.set(m_cfg.layer(*hit->sp));
    }
  }
  /// A compatible phi-only hit: its layer and its residual against the line
  struct Attached {
    std::uint8_t layer{0u};
    double chi2{0.};
    const SpacePoint_t* sp{nullptr};
  };
  std::vector<Attached> attached{};
  for (const auto& sp : *bucketInfo.bucket) {
    if (sp->measuresLoc1()) {
      continue;
    }
    const std::uint8_t layer{m_cfg.layer(*sp)};
    if (xMeasured.test(layer)) {
      continue;
    }
    const double chi2{residual(pattern.line, *sp).chi2()};
    if (chi2 >= m_chi2Cut[1] || 
          !crossesSensor(pattern.line, *sp, m_cfg.nSigma)) {
      continue;
    }
    /// The best of each layer
    const Attached hit{layer, chi2, std::addressof(*sp)};
    const auto inLayer{std::ranges::find(attached, hit.layer, &Attached::layer)};
    if (inLayer == attached.end()) {
      attached.push_back(hit);
    } else if (chi2 < inLayer->chi2) {
      *inLayer = hit;
    }
  }
  /// Added one by one: each scored by its innovation against the line updated by the
  /// previous ones
  for (const Attached& hit : attached) {
    addHitToFit(pattern.line, *hit.sp, pattern.line.slopes());
    pattern.phiHits.emplace_back(hit.sp, std::addressof(bucketInfo), 0u);
  }
}

template <CompositeSpacePointContainer Bucket_t>
bool GlobalPatternFinder<Bucket_t>::joinWalks(
  Pattern& pattern,
  const Pattern& inward,
  const std::size_t nSeedHits,
  const BeamspotOpt_t& beamSpot,
  MagneticFieldProvider::Cache& bCache) const
{
  /// The inward hits after the seed's were appended last
  const std::size_t nOutwardHits{pattern.hits.size() - (inward.hits.size() - nSeedHits)};
  assert(nOutwardHits < pattern.hits.size());
  /// The phi-only hits of a bucket
  auto phiHitsOf = [&](const BucketInfo* bucket) {
    return pattern.phiHits | std::views::filter([bucket](const BucketHit& hit) {
      return hit.bucketInfo == bucket;
    });
  };
  /// The first bucket: the innermost, the hits at the end of the pattern in its
  /// bucket (the scan stops at the seed bucket at the latest)
  const BucketInfo* first{pattern.hits.back()->bucketInfo};
  std::size_t firstBegin{pattern.hits.size()};
  while (pattern.hits[firstBegin - 1]->bucketInfo == first) {
    --firstBegin;
  }
  /// Its fit: its own measurements, at the slopes where the inward walk ended,
  /// the beam spot (collision mode) as a straw built there, and the bucket prior
  /// where they cannot fix x
  const Vector2 firstSlopes{inward.line.slopes()};
  LineMoments3D moments{};
  std::size_t nXMeasurements{0u};
  for (const BucketHit* hit : std::span{pattern.hits}.subspan(firstBegin)) {
    addHitToFit(moments, *hit->sp, firstSlopes);
    nXMeasurements += hit->sp->measuresLoc0() ? 1u : 0u;
  }
  for (const BucketHit& hit : phiHitsOf(first)) {
    addHitToFit(moments, *hit.sp, firstSlopes);
    ++nXMeasurements;
  }
  if (beamSpot) {
    const double bendingMove{
      m_bending.deviation(first->localToGlobal * first->centre,
                          beamSpot->position,
                          first->localToGlobal.linear().col(1),
                          bCache).first};
    addHitToFit(moments,
                BeamspotStraw{*beamSpot, 
                              first->localToGlobal.inverse(Eigen::Isometry),
                              bendingMove,
                              firstSlopes,
                              m_cfg.beamSpotNSigma}, 
                firstSlopes);
    ++nXMeasurements;
  }
  LinearFit3D line{fitWithPrior(moments, *first, nXMeasurements)};
  /// A next measurement: in a new bucket, the line enters it (as in the walks) and takes
  /// the bucket's phi-only hits first
  const BucketInfo* frame{first};
  auto measure = [&](const BucketHit* hit) {
    if (hit->bucketInfo != frame) {
      std::optional<BucketEntry> entry{enterBucket(line, *frame, *hit->bucketInfo, bCache)};
      if (!entry) {
        return false;
      }
      line = std::move(entry->line);
      frame = hit->bucketInfo;
      for (const BucketHit& phiHit : phiHitsOf(frame)) {
        addHitToFit(line, *phiHit.sp, line.slopes());
      }
    }
    addHitToFit(line, *hit->sp, line.slopes());
    return true;
  };
  /// The other inward hits, outwards: backwards in the pattern
  for (std::size_t i = firstBegin; i-- > nOutwardHits;) {
    if (!measure(pattern.hits[i])) {
      return false;
    }
  }
  /// The seed hits, then the outward hits: forwards
  for (std::size_t i = 0u; i < nOutwardHits; ++i) {
    if (!measure(pattern.hits[i])) {
      return false;
    }
  }
  pattern.line = std::move(line);
  pattern.frame = frame;
  return true;
}

template <CompositeSpacePointContainer Bucket_t>
bool GlobalPatternFinder<Bucket_t>::passesQuality(
    const Pattern& pattern) const
{
  if (pattern.hits.size() < m_cfg.minPatternLayers) {
    ACTS_DEBUG(__func__ << "() pattern fails layer quality cut");
    return false;
  }
  std::bitset<s_maxGroups> hasGroup{};
  std::size_t nPhiLayers{0};
  std::size_t nTriggerLayers{0};
  for (const BucketHit* hit : pattern.hits) {
    hasGroup.set(hit->bucketInfo->group);
    if (hit->sp->measuresLoc0()) {
      ++nPhiLayers;
    }
    if (m_cfg.isTrigger(*hit->sp)) {
      ++nTriggerLayers;
    }
  }
  nPhiLayers += pattern.phiHits.size();
  if (hasGroup.count() < m_cfg.minGroups) {
    ACTS_DEBUG(__func__ << "() pattern fails group quality cut");
    return false;
  }
  if (nPhiLayers < m_cfg.minPhiLayers) {
    ACTS_DEBUG(__func__ << "() pattern fails phi layer quality cut");
    return false;
  }
  if (nTriggerLayers < m_cfg.minTriggerLayers) {
    ACTS_DEBUG(__func__ << "() pattern fails trigger layer quality cut");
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
      return a.line.chi2() * std::max(1u, b.line.nDof()) <
             b.line.chi2() * std::max(1u, a.line.nDof());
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
  for (const BucketHit& hit : pattern.phiHits) {
    output.hits[hit.bucketInfo->bucket].push_back(hit.sp);
  }
  output.chi2 = pattern.line.chi2();
  output.nDof = pattern.line.nDof();

  /// The line of the last fit, from the frame of its bucket to the global frame
  const Transform3& toGlobal{pattern.frame->localToGlobal};
  const Vector2 intercepts{pattern.line.intercepts()};
  const Vector2 slopes{pattern.line.slopes()};
  output.position = toGlobal * Vector3{intercepts.x(), intercepts.y(), 0.};
  output.direction = toGlobal.linear() * 
      makeDirectionFromAxisTangents(slopes.x(), slopes.y());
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

template <CompositeSpacePointContainer Bucket_t>
void GlobalPatternFinder<Bucket_t>::BucketInfo::print(
  std::ostream& ostr) const
{
  using namespace UnitLiterals;
  ostr << "group " << static_cast<int>(group)
       << ", centre " << toString(localToGlobal * centre)
       << ", box half-size " << toString(halfSize)
       << ", phi " << phi / 1_degree << " +- " << phiHalf / 1_degree << " deg"
       << ", " << hits.size() << " hits in " << nLayers() << " layers";
  if (!hits.empty()) {
    ostr << std::endl << "  first hit: " << Acts::toString(*hits.front().sp);
  }
}

template <CompositeSpacePointContainer Bucket_t>
void GlobalPatternFinder<Bucket_t>::Pattern::print(
  std::ostream& ostr) const
{
  const auto n2Dhits{std::ranges::count_if(hits,
      [](const BucketHit* hit) { return hit->sp->measuresLoc0(); })};
  ostr << hits.size() + phiHits.size() << " hits (" << n2Dhits << " 2D hits, " << phiHits.size()
       << " phi-only), line in group " << static_cast<int>(frame->group) << ": " << line;
  /// The hits of one bucket are consecutive: a header per bucket
  const BucketInfo* bucket{nullptr};
  for (const BucketHit* hit : hits) {
    if (hit->bucketInfo != bucket) {
      bucket = hit->bucketInfo;
      ostr << std::endl << "  group " << static_cast<int>(bucket->group)
           << ", bucket at " << toString(bucket->localToGlobal * bucket->centre);
    }
    ostr << std::endl << "    " << Acts::toString(*hit->sp);
  }
  for (const BucketHit& hit : phiHits) {
    ostr << std::endl << "    phi-only: " << Acts::toString(*hit.sp);
  }
}

}  // namespace Acts::Experimental::detail::v2
