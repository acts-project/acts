// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.hpp"
#include "Acts/Utilities/Delegate.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Geometry/GeometryContext.hpp"

#include <compare>
#include <span>

/// The Global Pattern Finder (GPF) is a fast reconstruction algorithm whose
/// primary purpose is to identify and collect detector hits belonging to the
/// same particle trajectory. In contrast to conventional tracking algorithms,
/// the GPF does not attempt to estimate track parameters; instead, it focuses
/// on efficiently identifying compatible hit patterns that can subsequently be
/// used by downstream reconstruction algorithms.
///
///  The basic assumption of the GPF is that, to first order, the trajectory can
/// be described by a bending and a non-bending coordinate, where the bending
/// coordinate describes the direction in which the trajectory changes due to
/// the magnetic field, while the non-bending coordinate remains approximately constant
/// over the relevant detector region. As a consequence, the detector can be
/// sectorized in the non-bending coordinate. This sectorization reduces the
/// search space and allows the GPF to efficiently identify compatible hits
/// across the detector layers.
///
///  The detector is assumed to be organized in layers, which are grouped
/// into a number of groups. The layers are ordered along the trajectory by a
/// user-provided ordering of the hits (Config::layerOrder). This allows the
/// pattern-finding algorithm to operate independently of the actual detector
/// geometry.
///
///  The precise definition of the bending and non-bending coordinates, as well
/// as the corresponding sectorization, is detector-dependent. The pattern-finding
/// strategy itself is independent of these specific coordinate choices.
///  **** This first implementation is developed for a toroidal magnetic field
/// where the bending coordinate is the polar angle theta, while the non-bending
/// one is the azimuthal angle phi. ****
///
///  The hits are space points satisfying the @ref CompositeSpacePoint concept,
/// expressed in the global frame: their localPosition(), sensorDirection(),
/// toNextSensor() and planeNormal() are global. The hit type declares it with
/// static constexpr bool isGlobalFrame = true and provides its group index and
/// precision flag. The detector geometry stays with the experiment: the layer 
/// ordering, the hit overlap and the phi-only hits that can be attached to a 
/// pattern hit are provided by the user. All the hits are owned by the user and 
/// must outlive the output patterns.
///
///  The definition of the sectorization concept, together
///  with the main @ref PatternStateAux object used by the GPF, are provided in the GlobalPatternFinderAuxiliaries.

//******** Integrate in the docs */
/// Bucket-driven Global Pattern Finder (GPFstudies/06_GPFrefactor/CODE_PLAN.md).
/// The input is the user's buckets of space points in the local frame of the
/// bucket. Seed lines are searched in the seed buckets; for each seed line the
/// compatible buckets are selected first, and only their hits are tested by
/// the pattern math. The hits of a bucket are converted to the global frame
/// (GlobalHit) the first time a seed reaches the bucket.
namespace Acts::Experimental::detail {
template <CompositeSpacePointContainer Bucket_t>
class GlobalPatternFinder {
 public:
  /// Global-frame hit
  using Hit_t = GlobalHit<Bucket_t>;
  /// Local-frame hit
  using LocalHit_t = typename Hit_t::LocalHit_t;

  /// Transform from the local frame of a bucket to the global frame
  using BucketTransform_t = Delegate<Transform3(const GeometryContext&, const Bucket_t&)>;
  /// Group (station) of a bucket in the pattern topology
  using BucketGroup_t = Delegate<std::uint8_t(const Bucket_t&)>;
  /// Whether seed lines are searched in a bucket
  using SeedBucket_t = Delegate<bool(const Bucket_t&)>;
  /// Layer of a space point inside its bucket, increasing along the local z axis
  using LocalLayer_t = Delegate<std::uint8_t(const LocalHit_t&)>;
  /// Whether a space point is a precision measurement
  using IsPrecision_t = Delegate<bool(const LocalHit_t&)>;
  /// (optional) Whether two space points share detector information
  using HitOverlap_t = Delegate<bool(const LocalHit_t&, const LocalHit_t&)>;

  /// Configuration
  struct Config {
    ///////// Seed lines
    /// Minimum number of layers of a seed line
    std::uint8_t minSeedLineLayers{6u};
    /// Number of standard deviations (discs for straws) of a hit attached to a seed line
    double seedLineNSigma{2.};
    ///////// Compatible buckets
    /// Margin added to the half-sizes of a bucket box, covering the size of the
    /// measurements (drift radius, strip width)
    double bucketMargin{30. * UnitConstants::mm};
    /// Margin around the phi range of a bucket
    double bucketPhiTolerance{1. * UnitConstants::degree};
    /// Margin around the theta range of a bucket
    double bucketThetaTolerance{2. * UnitConstants::degree};
    /// Delegates
    BucketTransform_t bucketTransform{};
    BucketGroup_t bucketGroup{};
    SeedBucket_t seedBucket{};
    LocalLayer_t localLayer{};
    IsPrecision_t isPrecision{};
    HitOverlap_t hitOverlap{};
  };

  /// Pattern found by the finder: the user's space points of the pattern
  struct OutputPattern {
    /// The space points, owned by the user
    std::vector<const LocalHit_t*> hits{};
  };

  /// Standard constructor
  ///  @param config: Configuration, validated here
  ///  @param outputLogger: Logger
  explicit GlobalPatternFinder(
      Config&& config,
      std::unique_ptr<const Logger> outputLogger =
          getDefaultLogger("GlobalPatternFinder", Logging::Level::INFO));
  
  /// Find the patterns of an event
  ///  @param gctx: Geometry context for alignment
  ///  @param buckets: The user's buckets, in a deterministic order
  ///  @param beamSpot: Beam spot information
  ///  @return: The patterns
  std::vector<OutputPattern> 
    findPatterns(const GeometryContext& gctx, 
                 std::span<const Bucket_t* const> buckets,
                 const BeamspotInfo& beamSpot) const;
 private:
  /// Per-bucket information, computed once
  struct BucketInfo {
    /// The user's bucket
    const Bucket_t* bucket{nullptr};
    /// Group of the bucket
    std::uint8_t group{0u};
    /// Bucket transform
    Transform3 localToGlobal{Transform3::Identity()};
    /// Box of the bucket in its local frame (x: non-bending, y: bending, z: depth):
    /// centre and half-sizes, from its hits and their uncertainties
    Vector3 centre{Vector3::Zero()};
    Vector3 halfSize{Vector3::Zero()};
  };
  /// Per-bucket information of an event: group, phi and theta ranges
  ///  @param gctx: Geometry context to retrieve the bucket transforms
  ///  @param buckets: The user's buckets, in a deterministic order
  ///  @return: One entry per bucket, in the input order
  std::vector<BucketInfo> prepareEvent(const GeometryContext& gctx, 
                                       std::span<const Bucket_t* const> buckets) const;

  /// Configuration
  Config m_cfg;
  /// Logger
  std::unique_ptr<const Logger> m_logger{};
  /// Access to the logger
  const Logger& logger() const { return *m_logger; }
};

}  // namespace Acts::Experimental::detail

#include "Acts/Seeding/GlobalPatternFinder2.ipp"
