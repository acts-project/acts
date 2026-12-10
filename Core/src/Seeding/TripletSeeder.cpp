// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/TripletSeeder.hpp"

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/SpacePointContainer.hpp"
#include "Acts/Seeding/DoubletSeedFinder.hpp"
#include "Acts/Seeding/TripletSeedFinder.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>

#include <Eigen/Dense>

namespace Acts {

namespace {

/// The seeds of one middle space point. The doublet finders make the radial
/// cut, so the candidates may extend beyond the middle space point's range.
template <typename CandidateSps>
void createSeedsFromGroupsImpl(
    const Logger& logger, TripletSeeder::Cache& cache,
    const DoubletSeedFinder& bottomFinder, const DoubletSeedFinder& topFinder,
    const TripletSeedFinder& tripletFinder, const ITripletSeedFilter& filter,
    const SpacePointContainer& spacePoints, const CandidateSps& bottomSps,
    const ConstSpacePointProxy& middleSp, const CandidateSps& topSps,
    SeedContainer& outputSeeds) {
  MiddleSpInfo middleSpInfo = DoubletSeedFinder::computeMiddleSpInfo(middleSp);

  // create middle-top doublets
  cache.topDoublets.clear();
  topFinder.createDoublets(middleSp, middleSpInfo, topSps, cache.topDoublets);

  // no top SP found -> cannot form any triplet
  if (cache.topDoublets.empty()) {
    ACTS_VERBOSE("No compatible Tops, returning");
    return;
  }

  if (!filter.sufficientTopDoublets(spacePoints, middleSp, cache.topDoublets)) {
    return;
  }

  // create middle-bottom doublets
  cache.bottomDoublets.clear();
  bottomFinder.createDoublets(middleSp, middleSpInfo, bottomSps,
                              cache.bottomDoublets);

  // no bottom SP found -> cannot form any triplet
  if (cache.bottomDoublets.empty()) {
    ACTS_VERBOSE("No compatible Bottoms, returning");
    return;
  }

  ACTS_VERBOSE("Candidates: " << cache.bottomDoublets.size() << " bottoms and "
                              << cache.topDoublets.size()
                              << " tops for middle candidate indexed "
                              << middleSp.index());

  // the triplet top candidates of each bottom doublet go to the filter
  const auto filterCandidates =
      [&](const DoubletsForMiddleSp::Proxy& bottomDoublet,
          const TripletTopCandidates& candidates) {
        filter.filterTripletTopCandidates(spacePoints, middleSp, bottomDoublet,
                                          candidates);
      };
  TripletSeedFinder::CandidatesCallback filterCallback;
  filterCallback.connect(filterCandidates);

  // combine doublets to triplets
  if (tripletFinder.config().sortedByCotTheta) {
    cache.bottomDoublets.sortByCotTheta({0, cache.bottomDoublets.size()},
                                        cache.sortedBottoms, cache.sortStorage);
    cache.topDoublets.sortByCotTheta({0, cache.topDoublets.size()},
                                     cache.sortedTops, cache.sortStorage);

    tripletFinder.createTripletTopCandidates(
        spacePoints, middleSp, cache.bottomDoublets.subset(cache.sortedBottoms),
        cache.topDoublets.subset(cache.sortedTops), cache.tripletTopCandidates,
        filterCallback);
  } else {
    tripletFinder.createTripletTopCandidates(
        spacePoints, middleSp, cache.bottomDoublets.range(),
        cache.topDoublets.range(), cache.tripletTopCandidates, filterCallback);
  }

  filter.filterTripletsMiddleFixed(spacePoints, outputSeeds);
}

/// The lines z = zAt0 + slope * r in the r-z plane between which a candidate
/// must lie to pass the collision region cut with any of some middle space
/// points.
struct ReachInZ {
  float zLowAt0 = std::numeric_limits<float>::lowest();
  float zLowSlope = 0;
  float zHighAt0 = std::numeric_limits<float>::max();
  float zHighSlope = 0;
};

/// The outermost lines from the ends of the collision region through the
/// corners of the middle space points' r-z box. On the candidates' side of the
/// box they enclose the lines through each middle space point.
ReachInZ reachInZ(const DoubletSeedFinder::DerivedConfig& config,
                  const bool isBottom, const float zMin, const float zMax,
                  const float rMin, const float rMax) {
  // well above the rounding of the doublet finder's cut
  constexpr float zMargin = 0.5 * UnitConstants::mm;
  const float lowAt0 =
      isBottom ? config.collisionRegionMin : config.collisionRegionMax;
  const float highAt0 =
      isBottom ? config.collisionRegionMax : config.collisionRegionMin;
  ReachInZ reach;
  if (!std::isfinite(lowAt0) || !std::isfinite(highAt0)) {
    return reach;
  }
  reach.zLowAt0 = lowAt0 - zMargin;
  reach.zLowSlope = std::min((zMin - lowAt0) / rMin, (zMin - lowAt0) / rMax);
  reach.zHighAt0 = highAt0 + zMargin;
  reach.zHighSlope = std::max((zMax - highAt0) / rMin, (zMax - highAt0) / rMax);
  return reach;
}

/// Collects the indices of the groups' candidates within reach, in order.
void collectSpsInReach(const SpacePointContainer& spacePoints,
                       std::span<const SpacePointContainer::ConstRange> groups,
                       const ReachInZ& reach,
                       std::vector<SpacePointIndex>& spsInReach) {
  std::size_t total = 0;
  for (const auto& group : groups) {
    total += group.size();
  }
  spsInReach.resize(total);
  const auto zrColumn = spacePoints.zrColumn().data();
  std::size_t n = 0;
  for (const auto& group : groups) {
    const auto [begin, end] = group.range();
    for (SpacePointIndex i = begin; i < end; ++i) {
      const float z = zrColumn[i][0];
      const float r = zrColumn[i][1];
      // `&`, not `&&`, and the index written either way, so the loop has no
      // branch
      const bool within = (z >= reach.zLowAt0 + r * reach.zLowSlope) &
                          (z <= reach.zHighAt0 + r * reach.zHighSlope);
      spsInReach[n] = i;
      n += within ? 1 : 0;
    }
  }
  spsInReach.resize(n);
}

}  // namespace

TripletSeeder::TripletSeeder(std::unique_ptr<const Logger> logger_)
    : TripletSeeder(Config{}, std::move(logger_)) {}

TripletSeeder::TripletSeeder(const Config& config,
                             std::unique_ptr<const Logger> logger_)
    : m_cfg(config), m_logger(std::move(logger_)) {
  if (m_logger == nullptr) {
    throw std::invalid_argument("TripletSeeder: logger cannot be null");
  }
  if (m_cfg.middleSpBatchSize == 0) {
    throw std::invalid_argument(
        "TripletSeeder: middleSpBatchSize must be positive");
  }
}

void TripletSeeder::createSeedsFromGroup(
    Cache& cache, const DoubletSeedFinder& bottomFinder,
    const DoubletSeedFinder& topFinder, const TripletSeedFinder& tripletFinder,
    const ITripletSeedFilter& filter, const SpacePointContainer& spacePoints,
    SpacePointContainer::ConstSubset bottomSps,
    const ConstSpacePointProxy& middleSp,
    SpacePointContainer::ConstSubset topSps, SeedContainer& outputSeeds) const {
  createSeedsFromGroupsImpl(*m_logger, cache, bottomFinder, topFinder,
                            tripletFinder, filter, spacePoints, bottomSps,
                            middleSp, topSps, outputSeeds);
}

void TripletSeeder::createSeedsFromGroups(
    Cache& cache, const DoubletSeedFinder& bottomFinder,
    const DoubletSeedFinder& topFinder, const TripletSeedFinder& tripletFinder,
    const ITripletSeedFilter& filter, const SpacePointContainer& spacePoints,
    std::span<const SpacePointContainer::ConstRange> bottomSpGroups,
    const SpacePointContainer::ConstRange& middleSpGroup,
    std::span<const SpacePointContainer::ConstRange> topSpGroups,
    const std::pair<float, float>& radiusRangeForMiddle,
    SeedContainer& outputSeeds) const {
  const float bottomDeltaRMin = bottomFinder.config().deltaRMin;
  const float bottomDeltaRMax = bottomFinder.config().deltaRMax;
  const float topDeltaRMin = topFinder.config().deltaRMin;
  const float topDeltaRMax = topFinder.config().deltaRMax;

  // the cursors are ours, so the caller's groups stay untouched and can be
  // handed to another call unchanged
  cache.bottomSpGroups.assign(bottomSpGroups.begin(), bottomSpGroups.end());
  cache.topSpGroups.assign(topSpGroups.begin(), topSpGroups.end());
  // what the doublet finders get: each group's part in the radial range of a
  // batch of middle space points
  cache.bottomCandidateSpGroups = cache.bottomSpGroups;
  cache.topCandidateSpGroups = cache.topSpGroups;

  const auto radius = [](const ConstSpacePointProxy& sp) { return sp.zr()[1]; };
  [[maybe_unused]] const auto sortedByRadius = [&](const auto& group) {
    return std::ranges::is_sorted(group, {}, radius);
  };
  assert(sortedByRadius(middleSpGroup) &&
         std::ranges::all_of(bottomSpGroups, sortedByRadius) &&
         std::ranges::all_of(topSpGroups, sortedByRadius) &&
         "TripletSeeder: space point groups must be sorted by radius");

  // the middle space points in the radial range of interest
  const auto first =
      std::ranges::find_if(middleSpGroup, [&](const ConstSpacePointProxy& sp) {
        return radius(sp) >= radiusRangeForMiddle.first;
      });
  const auto last = std::ranges::find_if(
      first, middleSpGroup.end(), [&](const ConstSpacePointProxy& sp) {
        return radius(sp) > radiusRangeForMiddle.second;
      });
  const SpacePointContainer::ConstRange middleSps =
      middleSpGroup.subrange(first - middleSpGroup.begin(), last - first);

  // Cuts each group to the radial ranges of the middle space points from
  // rFirst to rLast. The predicates spell the doublet finders' radius cut, so
  // no candidate they would accept is dropped.
  const auto cutGroups = [](auto& spGroups, auto& candidateSpGroups,
                            auto reachesRange, auto withinRange) {
    for (std::size_t g = 0; g < spGroups.size(); ++g) {
      auto& spGroup = spGroups[g];
      spGroup = spGroup.subrange(std::ranges::find_if(spGroup, reachesRange) -
                                 spGroup.begin());
      candidateSpGroups[g] = spGroup.subrange(
          0, std::ranges::find_if_not(spGroup, withinRange) - spGroup.begin());
    }
  };

  // The middle space points go in batches of nearby radii that share one cut
  // of the groups; the doublet finders then cut each one's range exactly.
  const std::size_t batchSize = m_cfg.middleSpBatchSize;
  for (std::size_t batchBegin = 0; batchBegin < middleSps.size();
       batchBegin += batchSize) {
    const auto batch = middleSps.subrange(
        batchBegin, std::min(batchSize, middleSps.size() - batchBegin));

    const float rFirst = radius(batch.front());
    const float rLast = radius(batch.back());
    cutGroups(
        cache.topSpGroups, cache.topCandidateSpGroups,
        [&](const ConstSpacePointProxy& sp) {
          return sp.zr()[1] - rFirst >= topDeltaRMin;
        },
        [&](const ConstSpacePointProxy& sp) {
          return sp.zr()[1] - rLast <= topDeltaRMax;
        });
    cutGroups(
        cache.bottomSpGroups, cache.bottomCandidateSpGroups,
        [&](const ConstSpacePointProxy& sp) {
          return rFirst - sp.zr()[1] <= bottomDeltaRMax;
        },
        [&](const ConstSpacePointProxy& sp) {
          return rLast - sp.zr()[1] >= bottomDeltaRMin;
        });

    // The batch's middle space points are split in parts by z. A candidate
    // outside the lines from the ends of the collision region through a
    // part's middle space points fails the collision region cut with each of
    // them, so it is left out for the part once.
    cache.middleSpsByZ.clear();
    for (std::uint32_t i = 0; i < batch.size(); ++i) {
      cache.middleSpsByZ.emplace_back(batch[i].zr()[0], i);
    }
    std::ranges::sort(cache.middleSpsByZ);
    cache.zPartOfMiddleSp.resize(batch.size());
    for (std::size_t part = 0; part < Cache::zParts; ++part) {
      const std::size_t partBegin = part * batch.size() / Cache::zParts;
      const std::size_t partEnd = (part + 1) * batch.size() / Cache::zParts;
      if (partBegin == partEnd) {
        continue;
      }
      float rMin = std::numeric_limits<float>::max();
      float rMax = std::numeric_limits<float>::lowest();
      for (std::size_t j = partBegin; j < partEnd; ++j) {
        const std::uint32_t i = cache.middleSpsByZ[j].second;
        rMin = std::min(rMin, radius(batch[i]));
        rMax = std::max(rMax, radius(batch[i]));
        cache.zPartOfMiddleSp[i] = static_cast<std::uint32_t>(part);
      }
      const float zMin = cache.middleSpsByZ[partBegin].first;
      const float zMax = cache.middleSpsByZ[partEnd - 1].first;
      collectSpsInReach(
          spacePoints, cache.topCandidateSpGroups,
          reachInZ(topFinder.config(), false, zMin, zMax, rMin, rMax),
          cache.topSpsInReach[part]);
      collectSpsInReach(
          spacePoints, cache.bottomCandidateSpGroups,
          reachInZ(bottomFinder.config(), true, zMin, zMax, rMin, rMax),
          cache.bottomSpsInReach[part]);
    }

    for (std::uint32_t i = 0; i < batch.size(); ++i) {
      const std::uint32_t part = cache.zPartOfMiddleSp[i];
      createSeedsFromGroupsImpl(
          *m_logger, cache, bottomFinder, topFinder, tripletFinder, filter,
          spacePoints, spacePoints.subset(cache.bottomSpsInReach[part]),
          batch[i], spacePoints.subset(cache.topSpsInReach[part]), outputSeeds);
    }
  }
}

}  // namespace Acts
