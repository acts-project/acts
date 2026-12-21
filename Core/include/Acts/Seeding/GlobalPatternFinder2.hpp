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
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"
#include "Acts/Utilities/Delegate.hpp"

#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <span>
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
/// Bucket-driven Global Pattern Finder
/// The input is the user's buckets of space points in the local frame of the
/// bucket. Seed lines are searched in the seed buckets; for each seed line the
/// compatible buckets are selected first, and only their hits are tested by
/// the pattern math. The hits of a bucket are converted to the global frame
/// (GlobalHit) the first time a seed reaches the bucket.
/// The space points of a bucket must be ordered by their layer and, inside a
/// layer, by their bending coordinate (local y).
////
//// Remove Acts::detail from calls after removing v2 from namespace
namespace Acts::Experimental::detail::v2 {

template <CompositeSpacePointContainer Bucket_t>
class GlobalPatternFinder {
 public:
  /// The user's space point stored in a bucket, expressed in the local frame 
  /// of the bucket
  using SpacePoint_t = RemovePointer_t<typename Bucket_t::value_type>;
  /// Optional beamspot
  using BeamspotOpt_t = std::optional<BeamspotInfo>;

  /// Configuration
  struct Config {
    /// *************** Seed lines & Pattern seeding ***************
    /// Number of standard deviations of a hit from a line (seed lines, patterns) 
    /// and of a line from a bucket (compatible buckets)
    double nSigma{2.};
    /// Collision mode: number of standard deviations of the widened beam spot
    /// from a seed pair line
    double beamSpotNSigma{3.};
    /// Layers required on a seed line: all the layers of its bucket but
    /// maxSeedLineMissedLayers, at most maxRequiredSeedLineLayers, at least minSeedLineLayers.
    /// Number of layers of its bucket a seed line may miss (detector inefficiencies)
    std::uint8_t maxSeedLineMissedLayers{1u};
    /// Number of layers that suffice for a seed line in buckets with many layers
    std::uint8_t maxRequiredSeedLineLayers{6u};
    /// Minimum number of layers of a seed line in any bucket
    std::uint8_t minSeedLineLayers{4u};
    /// Minimum depth separation of the two layers of a seed pair
    double seedMinPairSeparation{100. * UnitConstants::mm};
    /// Maximum reduced chi2 of a seed line's fit: its measurements (hits, beam spot) over
    /// their degrees of freedom
    double maxSeedLineChi2{5.};
    /// In a bucket with straw and strip layers, a seed line needs at least one strip hit
    bool seedLineRequiresStrip{true};
    /// Maximum fraction of its hits that a seed line may share with a better
    /// (longer) seed line of the same bucket, or that may be already used by the
    /// candidate patterns; above it the line is dropped
    double seedLineMaxSharedFraction{0.5};
    /// A space point in maxSeedAttempts accepted candidate patterns is used
    std::uint8_t maxSeedAttempts{2u};
    /// *************** Compatible buckets ***************
    /// Margin added to the half-sizes of a bucket box per local axis (x: non-bending,
    /// y: bending, z: depth):
    Vector3 bucketMargin{30. * UnitConstants::mm, 130. * UnitConstants::mm, 30. * UnitConstants::mm};
    /// Deviation of a straight line from the muon per unit path from the seed
    /// (non-bending, bending): compatible buckets
    Vector2 pathTolerance{0.05, 0.02};
    /// *************** Magnetic field ******************
    /// Magnetic field: the line carried between buckets, and from a bucket to the beam
    /// spot, may bend as a muon of transverse momentum minPt in it (pattern prior)
    std::shared_ptr<const MagneticFieldProvider> bField{};
    /// Lowest transverse momentum of the muons searched
    double minPt{5. * UnitConstants::GeV};
    /// Curvature added everywhere along a path (multiple scattering, accuracy of the field)
    double minCurvature{2.5e-6 / UnitConstants::mm};
    /// Number of steps of the integration of the field along a path
    std::uint8_t nFieldSteps{12u};
    /// *************** Pattern building ***************
    /// A branch inside a bucket that missed more layers than the best branch by
    /// more than this amount is dropped
    std::uint8_t nMissedLayers{2u};
    /// Minimum number of layers of a bucket attached to a pattern
    std::uint8_t minPatternBucketLayers{3u};
    /// Maximum number of branches inside a bucket (a branch per compatible hit of a layer):
    /// the best are kept (most layers, then the smallest chi2 / nDof)
    std::uint8_t maxBucketBranches{4u};
    /// Number of the best branches of a bucket that extend the pattern
    std::uint8_t nExitBranches{1u};
    /// A candidate sharing more than this fraction of the hits of the smaller of the
    /// two with a better candidate (more hits, then the smaller chi2 / nDof) is dropped
    double patternMaxSharedFraction{0.65};
    /// *************** PU & Fake rate suppression ***************
    /// Minimum number of groups (stations) of the pattern
    std::uint8_t minGroups{2u};
    /// Minimum number of phi layers required to accept a pattern
    std::uint8_t minPhiLayers{1u};
    /// Minimum number of layers of a pattern (one hit per layer)
    std::uint8_t minPatternLayers{10u};
    /// Minimum number of trigger layers of a pattern (the hits that are not precision hits)
    std::uint8_t minTriggerLayers{1u};
    /// Maximum reduced chi2 of a pattern: its measurements over their degrees of freedom
    double maxPatternChi2{2.};
    /// *************** Delegates describing the buckets ***************
    /// Detector description of the buckets (all must be connected)
    /// Transform from the local frame of a bucket to the global frame
    Delegate<Transform3(const GeometryContext&, const Bucket_t&)> localToGlobal{};
    /// Group (station) of a bucket
    Delegate<std::uint8_t(const Bucket_t&)> group{};
    /// Whether seed lines are searched in a bucket
    Delegate<bool(const Bucket_t&)> isSeedBucket{};
    /// Whether two buckets belong to the same chamber (never combined in a pattern)
    Delegate<bool(const Bucket_t&, const Bucket_t&)> sameChamber{};
    /// Logical layer of a space point inside its bucket
    Delegate<std::uint8_t(const SpacePoint_t&)> layer{};
    /// Whether a space point is a trigger hit; the others are precision hits
    Delegate<bool(const SpacePoint_t&)> isTrigger{};
  };

  /// Pattern found by the finder: the user's space points of the pattern
  struct OutputPattern {
    /// Chi2 of the pattern
    double chi2{0.};
    /// Degrees of freedom of the pattern: its measurements less the line parameters they fix.
    std::uint32_t nDof{0u};
    /// The pattern's fitted line in the global frame: a point on it and its unit direction,
    /// oriented along increasing depth in the pattern's last bucket
    Vector3 position{Vector3::Zero()};
    Vector3 direction{Vector3::UnitZ()};
    /// The space points, owned by the user
    using SpacePointVec = std::vector<const SpacePoint_t*>;
    std::unordered_map<const Bucket_t*, SpacePointVec> hits{};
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
  ///  @param mctx: Magnetic field context for the field provider
  ///  @param buckets: The user's buckets 
  ///  @param beamSpot: Beam spot information (collision mode), or none (displaced mode)
  ///  @return: The patterns
  std::vector<OutputPattern>
    findPatterns(const GeometryContext& gctx,
                 const MagneticFieldContext& mctx,
                 std::span<const Bucket_t* const> buckets,
                 const BeamspotOpt_t& beamSpot) const;
 protected:
  /// Forward declaration of the bucket information
  struct BucketInfo;
  /// A reduced representation of a space point of a bucket measuring
  /// the bending coordinate. This is used in the hot loop of seeding,
  /// where seeds are built in the bending plane.
  struct BucketHit {
    /// The user's space point
    const SpacePoint_t* sp{nullptr};
    /// The bucket of the hit
    const BucketInfo* bucketInfo{nullptr};
    /// Index of the hit in the event, for its usage by the candidate patterns
    std::uint32_t index{0u};
  };
  /// Per-bucket information, computed once
  struct BucketInfo {
    /// Bucket transform
    Transform3 localToGlobal{Transform3::Identity()};
    /// Center of the bucket in local frame
    Vector3 centre{Vector3::Zero()};
    /// Half-sizes in local axes (x: non-bending, y: bending, z: depth)
    Vector3 halfSize{Vector3::Zero()};
    /// The user's bucket
    const Bucket_t* bucket{nullptr};
    /// Phi of the centre 
    double phi{0.};
    /// Half-width in phi (from the two ends in x)
    double phiHalf{0.};
    /// Group of the bucket
    std::uint8_t group{0u};
    /// The hits measuring the bending coordinate, ordered by layer, then by y.
    std::vector<BucketHit> hits{};
    /// Index in hits of the first hit of each layer, and the end of the last layer.
    std::vector<std::size_t> layerBegin{};
    /// Largest sigma of the hits: the half-width of the search windows in the layers.
    double maxSigma{0.};
    /// Number of layers with hits measuring the bending coordinate
    std::size_t nLayers() const { return layerBegin.empty() ? 0u : layerBegin.size() - 1u; }
    /// The hits of a layer
    std::span<const BucketHit> layerHits(const std::size_t layer) const {
      return std::span{hits}.subspan(layerBegin[layer], 
                                     layerBegin[layer + 1] - layerBegin[layer]);
    }
    /// Prints the bucket: group, centre (local and global), half-sizes, phi range,
    /// layers and hits per layer
    ///  @param ostr: The output stream
    void print(std::ostream& ostr) const;
    /// Output stream operator
    friend std::ostream& operator<<(std::ostream& ostr, const BucketInfo& info) {
      info.print(ostr);
      return ostr;
    }
  };
  /// Per-bucket information of an event: group, phi and theta ranges
  ///  @param gctx: Geometry context to retrieve the bucket transforms
  ///  @param buckets: The user's buckets, in a deterministic order
  ///  @return: One entry per bucket, in the input order, plus the
  ///           total number of hits in the event (for the hit usage)
  std::pair<std::vector<BucketInfo>, std::uint32_t> 
    prepareEvent(const GeometryContext& gctx,
                 std::span<const Bucket_t* const> buckets) const;
  /// A pattern: a line with its hits, in the local frame of its last bucket.
  /// A seed line is a pattern of one bucket: its frame the seed bucket, its 
  /// line the seed fit, no phi-only hits yet                
  struct Pattern {
    /// The line carried to the next bucket: the last fit, in the local frame
    /// of its bucket, with the pattern's chi2 and measurements
    LinearFit3D line{};
    /// The bucket in whose frame the line is expressed
    const BucketInfo* frame{nullptr};
    /// The hits of the pattern, measuring the bending coordinate
    std::vector<const BucketHit*> hits{};
    /// The phi-only hits of the pattern: they measure x only, so they enter neither the
    /// hit usage, the overlap resolution nor the layer counts (no index)
    std::vector<BucketHit> phiHits{};
    /// Prints the pattern: its line in the frame of its last bucket, then its hits
    /// bucket by bucket and its phi-only hits
    ///  @param ostr: The output stream
    void print(std::ostream& ostr) const;
    /// Output stream operator
    friend std::ostream& operator<<(std::ostream& ostr, const Pattern& pattern) {
      pattern.print(ostr);
      return ostr;
    }
  };
  /// Seed lines of a bucket, found in its local frame: lines through pairs of
  /// hits of its straw layers (tangent to the two drift circles), or of its strip
  /// layers in a bucket without straws, at least seedMinPairSeparation apart
  /// in local z. The hits of all the layers, straws and strips, are attached.
  ///  @param bucketInfo: The bucket information
  ///  @param bs: Beam spot information, for collision mode
  ///  @param bCache: Magnetic field cache
  ///  @return: The seed lines, best first (more layers first)
  std::vector<Pattern> 
    findSeedLines(const BucketInfo& bucketInfo,
                  const BeamspotOpt_t& bs,
                  MagneticFieldProvider::Cache& bCache) const;
  /// Collision mode: the beam spot in the bucket's frame, as a straw for the line
  /// from it to the bucket centre (the pairs are tested against it).
  struct LocalBeamspot {
    /// The beam spot
    const BeamspotInfo& beamSpot;
    /// Transform of the frame where the beam spot is expressed
    Transform3 toLocal{};
    /// The largest bending move from the bucket's centre to the beam spot
    double bendingMove{0.};
    /// The beam spot, as a straw
    BeamspotStraw straw;
  };
  using LocalBeamspotOpt_t = std::optional<LocalBeamspot>;
  /// The seed lines of one bending line: every consistent choice of its 2D hits
  /// among their phi alternatives (phi hypothesis) is fitted in 3D with the
  /// bucket and the beam spot, and kept if its reduced chi2 passes; hypotheses
  /// whose lines agree in (x0, tanAlpha) within the chi2 cut are one.
  ///  @param hits: The hits of the line, one per layer
  ///  @param tanBeta: The slope of the bending line
  ///  @param bsLocal: The beam spot in the bucket's frame, in collision mode
  ///  @param seeds: The seed lines, appended to
  void 
    makeSeedLines(std::span<const BucketHit* const> hits,
                  const double tanBeta,
                  const LocalBeamspotOpt_t& bsLocal,
                  std::vector<Pattern>& seeds) const;   
  /// The phi alternatives of a 2D hit: the 2D hits of its layer on the same strip
  /// (the same position across it), combined with other phi strips; the hit first.
  ///  @param hit: The 2D hit
  ///  @param alternatives: Filled with the alternatives
  static void 
    findPhiAlternatives(const BucketHit& hit,
                        std::vector<const BucketHit*>& alternatives);   
  /// Find the compatible buckets of a seed line
  ///  @param seed: The seed in the local frame
  ///  @param targets: The buckets of the event, ordered by phi
  ///  @param collisionMode: Whether the muons come from the beam spot
  ///  @return: The compatible buckets in targets
  std::vector<const BucketInfo*>
    compatibleBuckets(const Pattern& seed,
                      std::span<const BucketInfo> targets,
                      const bool collisionMode) const;
  /// Number of possible group indices: the range of the group delegate's result
  static constexpr std::size_t s_maxGroups{std::numeric_limits<std::uint8_t>::max() + 1u};
  /// Number of possible layer indices: the range of the layer delegate's result
  static constexpr std::size_t s_maxLayers{std::numeric_limits<std::uint8_t>::max() + 1u};
  /// The bucket prior added to a bucket's measurements where they cannot fix x: the muon
  /// crosses the bucket, its x extent uniform. Without an x measurement at the bucket's two
  /// ends in depth (fixing x0 and tanAlpha), with one at its centre (with it fixing both);
  /// with two or more none (the measurements fix x). The rows so contribute nothing to the
  /// chi2 and cancel the parameters they fix: the fit's chi2 and degrees of freedom are
  /// those of the measurements.
  ///  @param moments: The measurements of the bucket; the prior rows are added to them
  ///  @param bucket: The bucket
  ///  @param nXMeasurements: The number of measurements of x among them
  static void addBucketPrior(LineMoments3D& moments,
                             const BucketInfo& bucket,
                             const std::size_t nXMeasurements);
  /// The fit of a bucket's measurements with the bucket prior where needed (addBucketPrior).
  /// Shared by the seed and by the first bucket of a joined pattern: the farthest inward
  /// bucket, where the single pass starts from its own measurements only (the seed's, its
  /// phi included, enter once, when the pass reaches the seed bucket).
  ///  @param moments: The measurements of the bucket, with at least two bending
  ///                  measurements at different depths; the prior rows are added to them
  ///  @param bucket: The bucket
  ///  @param nXMeasurements: The number of measurements of x among them
  ///  @return: The fit, in the bucket's frame
  static LinearFit3D fitWithPrior(LineMoments3D& moments,
                                  const BucketInfo& bucket,
                                  const std::size_t nXMeasurements);
  /// The variance of the bucket prior: the bucket's x extent, uniform
  static double priorVariance(const BucketInfo& bucket) {
    return square(bucket.halfSize.x()) / 3.;
  }
  /// Build a pattern from a seed line and its compatible buckets
  ///  @param seed: The seed in the local frame
  ///  @param targets: The compatible buckets of the seed line
  ///  @param beamSpot: The beam spot (collision mode), measured in each pattern's
  ///                   innermost bucket
  ///  @param bCache: Magnetic field cache
  ///  @return: The patterns passing the quality cuts: every combination
  ///           of the buckets in which the pattern was extended
  std::vector<Pattern> 
    buildPatterns(Pattern&& seed,
                  std::span<const BucketInfo* const> targets,
                  const BeamspotOpt_t& beamSpot,
                  MagneticFieldProvider::Cache& bCache) const;
  /// A line entering a bucket: in its frame, with the deviation over the path and the
  /// bucket prior, and the direction of travel in depth (the order of the layers)
  struct BucketEntry {
    LinearFit3D line{};
    bool upwards{true};
  };
  /// The line moved into the frame of the next bucket: the bending over the path from
  /// the previous one (BendingModel, the turn's sign following the direction of travel in
  /// depth) and the bucket prior (its x extent, uniform: information, not a measurement)
  ///  @param line: The line, in the frame of @p from
  ///  @param from: The bucket of the line's frame
  ///  @param to: The bucket entered
  ///  @param bCache: Magnetic field cache
  ///  @return: None if the line is parallel to the plane z = 0 of the bucket
  std::optional<BucketEntry> enterBucket(const LinearFit3D& line, 
                                         const BucketInfo& from,
                                         const BucketInfo& to,
                                         MagneticFieldProvider::Cache& bCache) const;
  /// Extend a pattern in a bucket
  ///  @param pattern: The pattern to extend
  ///  @param target: The bucket to extend the pattern in
  ///  @param extended: The extended patterns are appended to this vector
  ///  @param bCache: Magnetic field cache
  void extendInBucket(const Pattern& pattern,
                      const BucketInfo& target,
                      std::vector<Pattern>& extended,
                      MagneticFieldProvider::Cache& bCache) const;
  /// Attach the phi-only hits of a bucket to a pattern whose line is in the bucket's frame:
  /// the best of each layer compatible with the line in x and crossing its strip within
  /// its length; the line is updated with them (its chi2 and measurements)
  ///  @param pattern: The pattern, its line in the frame of the bucket
  ///  @param bucketInfo: The bucket
  void attachPhiHits(Pattern& pattern, const BucketInfo& bucketInfo) const;
  /// A pattern joined from the two walks of a seed line refitted as one pass, from its
  /// inward end to its outward end: the first (farthest inward) bucket fitted with the
  /// bucket prior where needed, then each bucket entered (enterBucket) and its measurements
  /// added. Each measurement enters once and each transition is crossed once, so the
  /// line's chi2 and measurements are exact for the model of the walks.
  ///  @param pattern: The outward pattern with the inward hits and phi-only hits appended;
  ///                  its line (the outward walk's) is overwritten with the refitted line
  ///                  of the whole pattern, in the frame of its outermost bucket, with its 
  ///                  chi2 and measurements
  ///  @param inward: The inward pattern it was joined with: where its hits start in 
  ///                 @p pattern (its hit count) and the slopes at which the first bucket's
  ///                 measurements are built (its line, at the inward end)
  ///  @param nSeedHits: The number of seed hits (first in both patterns)
  ///  @param beamSpot: The beam spot (collision mode): measured in the pattern's innermost
  ///                   bucket, where the line starts, as a straw built there
  ///  @param bCache: Magnetic field cache
  ///  @return: False if the line cannot enter a bucket (the pattern is then dropped)
  bool joinWalks(Pattern& pattern, 
                 const Pattern& inward, 
                 const std::size_t nSeedHits,
                 const BeamspotOpt_t& beamSpot,
                 MagneticFieldProvider::Cache& bCache) const;
  /// Whether a pattern satisfies the quality cuts of the configuration
  ///  @param pattern: The pattern
  ///  @return: True if the pattern passes the quality cuts
  bool passesQuality(const Pattern& pattern) const;
  /// Resolution of the overlapping candidates: from the best (more hits, 
  /// then the smaller chi2 / nDof), a candidate sharing more than 
  /// patternMaxSharedFraction of the hits of the smaller of the two with 
  /// a kept candidate is dropped
  std::vector<const Pattern*>
    resolveOverlaps(std::span<Pattern> candidates,
                    const std::uint32_t nEventHits) const;

  /// Convert a pattern to the output format
  ///  @param pattern: The pattern
  ///  @return: The output pattern with the user's space points
  OutputPattern toOutputPattern(const Pattern& pattern) const;

  /// The hits of a layer (ordered by y) within a window around a predicted y
  ///  @param layer: The hits of the layer, ordered by y
  ///  @param yPred: The predicted y of the line at the layer
  ///  @param halfWidth: The half-width of the window around yPred
  static std::span<const BucketHit> 
    hitsInWindow(std::span<const BucketHit> layer,
                 const double yPred, 
                 const double halfWidth);

  /// Configuration
  Config m_cfg;
  /// The chi2 cuts at the same probability as nSigma for one degree of freedom
  std::array<double, 3> m_chi2Cut{0., square(m_cfg.nSigma),
    -2. * std::log(std::erfc(m_cfg.nSigma / std::numbers::sqrt2))};
  /// The bending of a muon of minPt over a path
  BendingModel m_bending{BendingModel::Config{.bField = m_cfg.bField,
                                              .minPt = m_cfg.minPt,
                                              .minCurvature = m_cfg.minCurvature, 
                                              .nSteps = m_cfg.nFieldSteps}};
  /// Logger
  std::unique_ptr<const Logger> m_logger{};
  /// Access to the logger
  const Logger& logger() const { return *m_logger; }
};

}  // namespace Acts::Experimental::detail::v2

#include "Acts/Seeding/GlobalPatternFinder2.ipp"
