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
      const std::vector<const BucketInfo_t*> targetBuckets{
          compatibleBuckets<Topology_t>(info, seedLine, topology, bucketInfos, beamSpot)};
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
  using Line_t = SeedLine<Topology_t>;
  const auto& bucket{*bucketInfo.bucket};
  const Transform3& localToGlobal{bucketInfo.localToGlobal};
  /// The hits measuring the bending coordinate, read once: y, z and 1 / sigma^2,
  /// grouped by layer (the bucket is ordered by layer, then by y)
  struct HitData {
    const Hit_t* sp{nullptr};
    double y{0.};
    double z{0.};
    double invSigmaSq{0.};
    bool isStraw{false};
  };
  std::vector<HitData> hits{};
  hits.reserve(bucket.size());
  /// Pointer to the first hit of each layer in hits, and the end of the last layer
  std::vector<const HitData*> layerBegin{};
  double maxSigmaSq{0.};
  unsigned lastLayer{0u};
  for (const auto& sp : bucket) {
    if (!sp->measuresLoc1()) {
      continue;
    }
    const unsigned layer = topology.layer(*sp);
    if (hits.empty() || layer != lastLayer) {
      layerBegin.push_back(hits.data() + hits.size());
      lastLayer = layer;
    }
    const double sigmaSq{sp->isStraw() 
        ? sp->covariance()[toUnderlying(ResIdx::bending)] + square(sp->driftRadius()) 
        : sp->covariance()[toUnderlying(ResIdx::bending)]};
    hits.emplace_back(std::addressof(*sp), sp->localPosition().y(), 
                      sp->localPosition().z(), 1. / sigmaSq, sp->isStraw());
    maxSigmaSq = std::max(maxSigmaSq, sigmaSq);
  }
  const unsigned nLayers = layerBegin.size();
  if (nLayers < m_cfg.minSeedLineLayers) {
    return {};
  }
  layerBegin.push_back(hits.data() + hits.size());
  /// The hits of a layer
  auto layerHits = [&](const unsigned l) {
    return std::span<const HitData>{layerBegin[l], layerBegin[l + 1]};
  };
  /// Collision mode: the beam spot in the local frame of the bucket and its
  /// variance along the three axes
  std::optional<Vector3> bsLocal{};
  Vector3 bsVar{Vector3::Zero()};
  if (bs) {
    bsLocal = localToGlobal.inverse(Eigen::Isometry) * bs->position;
    bsVar.x() = bs->varianceAlong(localToGlobal.linear().col(0));
    bsVar.y() = bs->varianceAlong(localToGlobal.linear().col(1)) + 
                square(topology.beamSpotDeviation(bucket));
    bsVar.z() = bs->varianceAlong(localToGlobal.linear().col(2));
  }
  /// Variance of the beam spot along a coordinate of a line with the given slope: the
  /// uncertainty on its depth moves the line by slope * dz
  auto bsVarAlong = [&](const AxisDirection dir, const double slope) {
    assert(dir == AxisDirection::AxisX || dir == AxisDirection::AxisY);
    return bsVar[toUnderlying(dir)] + square(slope) * bsVar.z();
  };
  struct Candidate {
    LinearFit bendLine{};
    std::vector<const HitData*> hits{};
  };
  std::vector<Candidate> lines{};
  const double maxSigma{std::sqrt(maxSigmaSq)};
  const double nSigmaSq{square(m_cfg.seedLineNSigma)};
  const double bsNSigmaSq{square(m_cfg.beamSpotNSigma)};
  /// Lines through a hit of the first and one of the last seedLinePairLayers layers,
  /// at least two layers apart
  const unsigned pairLayers{std::min<unsigned>(m_cfg.seedLinePairLayers, nLayers)};
  for (unsigned la = 0; la < pairLayers; ++la) {
    for (unsigned lb = std::max(nLayers - pairLayers, la + 2u); lb < nLayers; ++lb) {
      for (const HitData& a : layerHits(la)) {
        for (const HitData& b : layerHits(lb)) {
          LineMoments pair{};
          pair.add(Vector2{a.z, a.y}, a.invSigmaSq);
          pair.add(Vector2{b.z, b.y}, b.invSigmaSq);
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
          /// Hits attached per layer: the closest within seedLineNSigma
          const double cosInvSq{1. + square(line.bendLine.slope)};
          const double window{m_cfg.seedLineNSigma * maxSigma * std::sqrt(cosInvSq)};
          /// Pull squared of a hit: distance from the line over its sigma
          auto pullSq = [&](const HitData& h) {
            return square(h.y - line.bendLine(h.z)) * h.invSigmaSq / 
                      (h.isStraw ? cosInvSq : 1.);
          };
          for (unsigned l = 0; l < nLayers; ++l) {
            const auto inLayer{layerHits(l)};
            const double yPred{line.bendLine(inLayer.front().z)};
            const auto first{std::ranges::lower_bound(inLayer, yPred - window, {}, &HitData::y)};
            const auto last{std::ranges::upper_bound(first, inLayer.end(), yPred + window, {}, &HitData::y)};
            const auto best{std::ranges::min_element(first, last, {}, pullSq)};
            if (best != last && pullSq(*best) < nSigmaSq) {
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
      const auto common{std::ranges::count_if(line.hits, [&](const HitData* hit) {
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
  std::vector<Line_t> seeds{};
  seeds.reserve(kept.size());
  for (const Candidate& line : kept) {
    Line_t& seed{seeds.emplace_back()};
    const double cosInvSq{1. + square(line.bendLine.slope)};
    LineMoments bendMoments{line.hits,
        [&](const HitData* h) { return Vector2{h->z, h->y}; },
        [&](const HitData* h) { return h->isStraw ? h->invSigmaSq / cosInvSq : h->invSigmaSq; }};
    if (bsLocal) {
      bendMoments.add(Vector2{bsLocal->z(), bsLocal->y()}, 
          1. / bsVarAlong(AxisDirection::AxisY, line.bendLine.slope));
    }
    seed.bendLine = bendMoments.fitLinear().value_or(line.bendLine);
    LineMoments nonBendMoments{line.hits | std::views::filter([](const HitData* h) { return h->sp->measuresLoc0(); }),
        [&](const HitData* h) { return Vector2{h->z, h->sp->localPosition().x()}; },
        [&](const HitData* h) { return 1. / h->sp->covariance()[toUnderlying(ResIdx::nonBending)]; }};
    if (bsLocal) {
      const double tanAlpha{(bucketInfo.centre.x() - bsLocal->x()) /
                            (bucketInfo.centre.z() - bsLocal->z())};
      nonBendMoments.add(Vector2{bsLocal->z(), bsLocal->x()}, 
          1. / bsVarAlong(AxisDirection::AxisX, tanAlpha));
    }
    seed.nonBendLine = nonBendMoments.fitLinear();
    seed.hits.reserve(line.hits.size());
    std::ranges::transform(line.hits, std::back_inserter(seed.hits),
                           [](const HitData* h) { return h->sp; });
  }
  ACTS_VERBOSE(__func__ << "() " << nLayers << " layers, " << lines.size()
                        << " lines, " << seeds.size() << " seed lines");
  return seeds;
}

template <PatternTopology Topology_t>
std::vector<const GlobalPatternFinder::BucketInfo<Topology_t>*> 
  GlobalPatternFinder::compatibleBuckets(
    const BucketInfo<Topology_t>& seedBkt, 
    const SeedLine<Topology_t>& seed,
    const Topology_t& topology,
    std::span<const BucketInfo<Topology_t>> targets,
    const BeamspotOpt_t& bs) const
{
  const Transform3& seedToGlobal{seedBkt.localToGlobal};
  using Line_t = std::pair<Vector3, Vector3>;
  std::array<Line_t, 2> lineStore{};
  const bool hasPhi{seed.nonBendLine.has_value()};
  const double tanBeta{seed.bendLine.slope};
  if (hasPhi) {
    /// The seed line at local z = 0, from its two fits
    lineStore[0] = {
        seedToGlobal * Vector3{(*seed.nonBendLine)(0.), seed.bendLine(0.), 0.},
        seedToGlobal.linear() * Acts::makeDirectionFromAxisTangents(seed.nonBendLine->slope, tanBeta)};
  } else {
    /// The lines through the x edges of the sensors; in collision mode their x slope
    /// points to the beam spot
    const Vector3 bsLocal{bs ? seedToGlobal.inverse(Eigen::Isometry) * bs->position : Vector3::Zero()};
    for (const auto [iLine, x] :
            Acts::enumerate(std::array{seedBkt.centre.x() - seedBkt.halfSize.x(), 
                                       seedBkt.centre.x() + seedBkt.halfSize.x()})) {
      const Vector3 edgeLocal{x, seed.bendLine(0.), 0.};
      double tanAlpha{0.};
      if (bs) {
        const Vector3 bsToEdge{edgeLocal - bsLocal};
        tanAlpha = bsToEdge.x() / bsToEdge.z();
      }
      lineStore[iLine] = {seedToGlobal * edgeLocal, 
        seedToGlobal.linear() * Acts::makeDirectionFromAxisTangents(tanAlpha, tanBeta)};
    }
  }
  std::span<Line_t> lines{lineStore.data(), hasPhi ? 1u : 2u};
  /// Displaced mode, no phi: the x of the muon is unknown
  const bool testNonBend{hasPhi || bs.has_value()};
  
  std::vector<const BucketInfo<Topology_t>*> compatible{};
  for (const BucketInfo<Topology_t>& target : targets) {
    /// Not a bucket of the seed's chamber
    if (topology.sameChamber(*target.bucket, *seedBkt.bucket)) {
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
      maxLineVar = maxLineVar.cwiseMax(Vector2{hasPhi ? seed.nonBendLine->variance(zSeed) : 0.,
                                               seed.bendLine.variance(zSeed)});
    }
    /// The crossings must overlap the box, enlarged by tolerances growing with the path
    Vector2 halfWidth{boxHalfSize.head<2>() +
                      maxPath * Vector2{m_cfg.nonBendingTolerance, m_cfg.bendingTolerance} +
                      m_cfg.seedLineNSigmaTolerance * maxLineVar.cwiseSqrt()};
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
}  // namespace Acts::Experimental::detail::v2
