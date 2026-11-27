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
#include "Acts/Utilities/VectorHelpers.hpp"
#include "Acts/Utilities/detail/periodic.hpp"

namespace Acts::Experimental::detail {

template <CompositeSpacePointContainer Bucket_t>
GlobalPatternFinder<Bucket_t>::GlobalPatternFinder(
    Config&& config, std::unique_ptr<const Logger> outputLogger)
    : m_cfg{std::move(config)}, m_logger{std::move(outputLogger)} {
  if (!m_cfg.bucketTransform.connected()) {
    throw std::invalid_argument("bucketTransform must be connected");
  }
  if (!m_cfg.bucketGroup.connected()) {
    throw std::invalid_argument("bucketGroup must be connected");
  }
  if (!m_cfg.seedBucket.connected()) {
    throw std::invalid_argument("seedBucket must be connected");
  }
  if (!m_cfg.localLayer.connected()) {
    throw std::invalid_argument("localLayer must be connected");
  }
  if (!m_cfg.isPrecision.connected()) {
    throw std::invalid_argument("isPrecision must be connected");
  }
  if (m_cfg.minSeedLineLayers < 2u) {
    throw std::invalid_argument("minSeedLineLayers must be at least 2");
  }
  if (m_cfg.bucketMargin < 0.) {
    throw std::invalid_argument("bucketMargin must not be negative");
  }
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::findPatterns(
    const GeometryContext& gctx, 
    std::span<const Bucket_t* const> buckets,
    const BeamspotInfo& beamSpot) const -> std::vector<OutputPattern> 
{
  /// 1. Per-bucket information: group, seed flag, transform, local box
  const std::vector<BucketInfo> bucketInfos{prepareEvent(gctx, buckets)};

  /// Hits already in an accepted pattern, per bucket (positions in the bucket)
  UsedHits usedHits{infos};
  /// Candidate patterns of all the seeds, resolved globally at the end
  std::vector<Candidate> candidates{};
  std::vector<std::uint32_t> compatible{};

  /// 2. Seeding: the seed buckets in the input order
  for (std::uint32_t bucketIdx = 0; bucketIdx < infos.size(); ++bucketIdx) {
    if (!infos[bucketIdx].isSeedBucket) {
      continue;
    }
    /// 3. Seed lines in the local frame of the bucket
    for (const SeedLine& seedLine : findSeedLines(bucketIdx, infos)) {
      /// 4. A seed line whose hits are already in a pattern is not tried again
      if (usedHits.isUsed(seedLine)) {
        continue;
      }
      /// 5. Compatible buckets: the seed line through their boxes
      compatibleBuckets(seedLine, infos, beamSpot, compatible);
      if (compatible.empty()) {
        continue;
      }
      /// 6. Pattern building on the hits of the seed and compatible buckets
      ///    (chain enumeration with the residual math); the best chain of the seed
      if (std::optional<Candidate> best{buildPattern(seedLine, compatible, infos, beamSpot)}) {
        usedHits.mark(*best);
        candidates.push_back(std::move(*best));
      }
    }
  }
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
}

template <CompositeSpacePointContainer Bucket_t>
auto GlobalPatternFinder<Bucket_t>::prepareEvent(
    const GeometryContext& gctx, 
    std::span<const Bucket_t* const> buckets) const -> std::vector<BucketInfo> 
{
  std::vector<BucketInfo> infos{};
  infos.reserve(buckets.size());
  for (const Bucket_t* bucket : buckets) {
    if (bucket->empty()) {
      continue;
    }
    BucketInfo& info{infos.emplace_back()};
    info.bucket = bucket;
    info.group = m_cfg.bucketGroup(*bucket);
    info.localToGlobal = m_cfg.bucketTransform(gctx, *bucket);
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
    const Vector3 centre{};
    /// Phi range: centre and half-width from the two ends in x (periodic)
    info.centre = info.localToGlobal * (0.5 * (lo + hi));
    info.halfSize = 0.5 * (hi - lo) + Vector3::Constant(m_cfg.bucketMargin);
  }
  ACTS_DEBUG(__func__ << "() " << infos.size() << " buckets");
  return infos;
}

}  // namespace Acts::Experimental::detail
