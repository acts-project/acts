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
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Geometry/GeometryContext.hpp"

#include <optional>
#include <vector>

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
/// The space points of a bucket must be ordered by their layer and, inside a
/// layer, by their bending coordinate (local y).
namespace Acts::Experimental::detail::v2 {
class GlobalPatternFinder {
 public:
  /// Optional beamspot
  using BeamspotOpt_t = std::optional<BeamspotInfo>;

  /// Configuration
  struct Config {
    ///////// Seed lines
    /// Number of layers at each end of a bucket from which the two hits of a seed
    /// pair are taken
    std::uint8_t seedLinePairLayers{2u};
    /// Minimum number of layers of a seed line
    std::uint8_t minSeedLineLayers{4u};
    /// Number of standard deviations (discs for straws) of a hit attached to a seed line
    double seedLineNSigma{2.};
    /// Collision mode: number of allowed standard deviations of the beam spot, widened 
    /// by the deviation of the bucket, from a seed pair line
    double beamSpotNSigma{3.};
    /// Maximum fraction of its hits that a seed line may share with a better
    /// (longer) seed line of the same bucket; above it the line is dropped
    double seedLineMaxSharedFraction{0.5};
    /// A seed line whose space points are all already in at least maxSeedAttempts
    /// candidate patterns is not tried again
    std::uint8_t maxSeedAttempts{3u};
    ///////// Compatible buckets
    /// Margin added to the half-sizes of a bucket box per local axis (x: non-bending,
    /// y: bending, z: depth):
    Vector3 bucketMargin{30. * UnitConstants::mm, 130. * UnitConstants::mm, 30. * UnitConstants::mm};
    /// Bending tolerance per unit path from the seed to the target bucket
    double bendingTolerance{0.05};
    /// Non-bending tolerance per unit path from the seed to the target bucket
    double nonBendingTolerance{0.1};
    /// Number of standard deviations of the bending fit of the seed line, propagated to a
    /// bucket, added to the bending tolerance
    double seedLineNSigmaTolerance{3.};
  };

  /// Pattern found by the finder: the user's space points of the pattern
  template <PatternTopology Topology_t>
  struct OutputPattern {
    /// The space points, owned by the user
    std::vector<const LocalHit_t<Topology_t>*> hits{};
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
  ///  @param topology: The pattern topology of the user's buckets
  ///  @param buckets: The user's buckets 
  ///  @param beamSpot: Beam spot information (collision mode), or none (displaced mode)
  ///  @return: The patterns
  template <PatternTopology Topology_t>
  std::vector<OutputPattern<Topology_t>>
    findPatterns(const GeometryContext& gctx, const Topology_t& topology,
                 BucketSpan_t<Topology_t> buckets,
                 const BeamspotOpt_t& beamSpot) const;
 protected:
  /// A space point of a bucket measuring the bending coordinate:
  /// its local position and the weight of its residual (straws: discs)
  template <PatternTopology Topology_t>
  struct BucketHit {
    /// The user's space point
    const LocalHit_t<Topology_t>* sp{nullptr};
    /// Local bending coordinate
    double y{0.};
    /// Local depth
    double z{0.};
    /// 1 / sigma^2 (straws: drift radius and its uncertainty, isotropic)
    double invSigmaSq{0.};
    /// Whether the hit is a straw (perpendicular residual)
    bool isStraw{false};
  };
  /// Per-bucket information, computed once
  template <PatternTopology Topology_t>
  struct BucketInfo {
    /// Bucket transform
    Transform3 localToGlobal{Transform3::Identity()};
    /// Center of the bucket in local frame
    Vector3 centre{Vector3::Zero()};
    /// Half-sizes in local axes (x: non-bending, y: bending, z: depth)
    Vector3 halfSize{Vector3::Zero()};
    /// The user's bucket
    const Bucket_t<Topology_t>* bucket{nullptr};
    /// Phi of the centre 
    double phi{0.};
    /// Half-width in phi (from the two ends in x)
    double phiHalf{0.};
    /// Group of the bucket
    std::uint8_t group{0u};
    /// The hits measuring the bending coordinate, ordered by layer, then by y
    std::vector<BucketHit<Topology_t>> hits{};
    /// Index in hits of the first hit of each layer, and the end of the last layer
    std::vector<std::size_t> layerBegin{};
    /// Largest sigma of the hits: the half-width of the search windows in the layers
    double maxSigma{0.};
    /// Number of layers with hits measuring the bending coordinate
    std::size_t nLayers() const { return layerBegin.empty() ? 0u : layerBegin.size() - 1u; }
    /// The hits of a layer
    std::span<const BucketHit<Topology_t>> layerHits(const std::size_t layer) const {
      return std::span{hits}.subspan(layerBegin[layer], layerBegin[layer + 1] - layerBegin[layer]);
    }
  };
  /// Per-bucket information of an event: group, phi and theta ranges
  ///  @param gctx: Geometry context to retrieve the bucket transforms
  ///  @param buckets: The user's buckets, in a deterministic order
  ///  @return: One entry per bucket, in the input order
  template <PatternTopology Topology_t>
  std::vector<BucketInfo<Topology_t>> 
    prepareEvent(const GeometryContext& gctx, 
                 const Topology_t& topology,
                 BucketSpan_t<Topology_t> buckets) const;
  /// Seed line of a bucket: a straight-line fit in the bending plane and
  /// non-bending plane of the bucket, expressed in the local frame
  template <PatternTopology Topology_t>
  struct SeedLine {
    /// The fit of the bending coordinate, y(z), in the local frame of the seed bucket
    LinearFit bendLine{};
    /// The fit of the non-bending coordinate, x(z), if the line has hits measuring phi
    std::optional<LinearFit> nonBendLine{};
    /// The hits of the line (one per layer): positions in the bucket
    std::vector<const LocalHit_t<Topology_t>*> hits{};
  };
  /// Seed lines of a bucket, found in its local frame with the straws as discs
  ///  @param bucketInfo: The bucket information
  ///  @param topology: The pattern topology of the user's buckets
  ///  @param bs: Beam spot information, for collision mode
  ///  @return: The seed lines, best first (more layers first)
  template <PatternTopology Topology_t>
  std::vector<SeedLine<Topology_t>> 
    findSeedLines(const BucketInfo<Topology_t>& bucketInfo,
                  const Topology_t& topology,
                  const BeamspotOpt_t& bs) const;
  /// Find the compatible buckets of a seed line
  ///  @param seedBkt: The seed bucket information
  ///  @param seed: The seed line in the local frame
  ///  @param topology: The pattern topology of the user's buckets
  ///  @param targets: The buckets of the event, ordered by phi
  ///  @param bs: Beam spot information, for collision mode
  ///  @return: The compatible buckets in targets
  template <PatternTopology Topology_t>
  std::vector<const BucketInfo<Topology_t>*>
    compatibleBuckets(const BucketInfo<Topology_t>& seedBkt, 
                      const SeedLine<Topology_t>& seed,
                      const Topology_t& topology,
                      std::span<const BucketInfo<Topology_t>> targets,
                      const BeamspotOpt_t& bs) const;

  /// Configuration
  Config m_cfg;
  /// Logger
  std::unique_ptr<const Logger> m_logger{};
  /// Access to the logger
  const Logger& logger() const { return *m_logger; }
};

}  // namespace Acts::Experimental::detail::v2

#include "Acts/Seeding/GlobalPatternFinder2.ipp"
