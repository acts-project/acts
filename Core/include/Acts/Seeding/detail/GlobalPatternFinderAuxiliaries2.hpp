// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/CompositeSpacePoint.hpp"
#include "Acts/Utilities/Helpers.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Geometry/GeometryContext.hpp"

#include <bitset>
#include <cstdint>
#include <format>
#include <sstream>
#include <concepts>
#include <span>

/// Auxiliary data structures and concepts used by the Global Pattern Finder.
///
/// This file defines the hit object used by the Global Pattern Finder, the
/// concept used to abstract the detector-specific sectorization, together
/// with the main PatternStateAux object used internally by the Global Pattern
/// Finder.

namespace Acts::Experimental::detail::v2 {
/// Pattern topology: the user's buckets of space points and how to read them.
/// The bucket type is declared by the topology (Topology_t::Bucket_t)
template <typename Topology_t>
concept PatternTopology =
    CompositeSpacePointContainer<typename Topology_t::Bucket_t> &&
    requires(const Topology_t& topology, const GeometryContext& gctx,
             const typename Topology_t::Bucket_t& bucket,
             const RemovePointer_t<typename Topology_t::Bucket_t::value_type>& spacePoint) {
      /// Transform from the local frame of the bucket to the global frame
      { topology.localToGlobal(gctx, bucket) } -> std::same_as<Transform3>;
      /// Group (station) of the bucket in the pattern topology
      { topology.group(bucket) } -> std::same_as<std::uint8_t>;
      /// Whether seed lines are searched in the bucket
      { topology.isSeedBucket(bucket) } -> std::same_as<bool>;
      /// Whether two buckets belong to the same chamber (their space points may be
      /// shared: such buckets are never combined in a pattern)
      { topology.sameChamber(bucket, bucket) } -> std::same_as<bool>;
      /// Logical layer of a space point inside its bucket
      { topology.layer(spacePoint) } -> std::same_as<std::uint8_t>;
      /// Number of groups (stations) of the pattern topology, a constant expression
      { Topology_t::nGroups } -> std::convertible_to<std::uint8_t>;
      requires (Topology_t::nGroups > 0u);
    };
/// The bucket type of a pattern topology
template <PatternTopology Topology_t>
using Bucket_t = typename Topology_t::Bucket_t;
/// The buckets of an event, as seen by the pattern finder
template <PatternTopology Topology_t>
using BucketSpan_t = std::span<const Bucket_t<Topology_t>* const>;
/// The user's space point stored in a bucket, expressed in the local frame 
/// of the bucket
template <PatternTopology Topology_t>
using LocalHit_t = RemovePointer_t<typename Bucket_t<Topology_t>::value_type>;

/// @brief Global-frame data of a user's space point for the pattern math: the
///        four frame-dependent vectors transformed once with the transform of
///        the space point's bucket, the space point and its bucket (owned by
///        the user), its group and its layer inside the bucket.
///  @tparam Topology_t: The pattern topology
template <PatternTopology Topology_t>
struct GlobalHit {
  /// @brief Constructor
  ///  @param localHit: Space point in the local frame of its bucket
  ///  @param parent: Its bucket
  ///  @param localToGlobal: Transform of the bucket
  ///  @param groupIdx: Group of the space point in the pattern topology
  ///  @param layerIdx: Layer of the space point inside its bucket
  GlobalHit(const LocalHit_t<Topology_t>& localHit, const Bucket_t<Topology_t>& parent,
            const Transform3& localToGlobal, const std::uint8_t groupIdx,
            const std::uint8_t layerIdx)
      : position{localToGlobal * localHit.localPosition()},
        sensorDirection{localToGlobal.linear() * localHit.sensorDirection()},
        toNextSensor{localToGlobal.linear() * localHit.toNextSensor()},
        planeNormal{localToGlobal.linear() * localHit.planeNormal()},
        hit{std::addressof(localHit)},
        bucket{std::addressof(parent)},
        group{groupIdx},
        layer{layerIdx} {}
  /// @brief Position in the global frame
  Vector3 position{Vector3::Zero()};
  /// @brief Sensor direction in the global frame
  Vector3 sensorDirection{Vector3::Zero()};
  /// @brief Direction to the next sensor and 
  Vector3 toNextSensor{Vector3::Zero()};
  /// @brief plane normal
  Vector3 planeNormal{Vector3::Zero()};
  /// @brief The user's space point
  const LocalHit_t<Topology_t>* hit{nullptr};
  /// @brief The user's bucket containing the spacepoint
  const Bucket_t<Topology_t>* bucket{nullptr};
  /// @brief Group in the pattern topology
  std::uint8_t group{0u};
  /// @brief Local layer inside the bucket
  std::uint8_t layer{0u};
};

/// @brief Beamspot information, used as an additional constraint on the
///  pattern line when the lever arm of the hits is too small. The beamspot
///  is also used to compute the pattern bending plane through linear
///  regression in the transverse plane. The beamspot is modelled as a
///  cylinder along the beam axis (z), whose radius and half-length act as
///  the transverse and longitudinal uncertainties of the constraint. They
///  should therefore be large enough to also cover the deviation of the
///  straight pattern line from the true trajectory in the transverse plane
///  close to the beam, e.g. due to the bending in the solenoidal field of the
///  inner detector.
struct BeamspotInfo {
  /// @brief Beamspot position
  Vector3 position{Vector3::Zero()};
  /// @brief Beamspot radius
  double radius{15 * UnitConstants::um};
  /// @brief Beamspot (half-)length
  double length{50 * UnitConstants::mm};
  /// @brief Variance along a given direction, in the global frame
  double varianceAlong(const Vector3& dir) const {
    assert(dir.isApprox(dir.normalized(), 1e-6));
    return square(radius) * hypotSquare(dir.x(), dir.y()) +
           square(length) * square(dir.z());
  }
};

/// @brief Pattern state object storing pattern information during construction
template <CompositeSpacePoint Hit_t>
struct PatternStateAux {
  /// @brief Configuration object of the residual calculator
  struct Config {
    /// @brief Minimum distance between two hits for being used to
    ///         compute a reliable pattern line. Use the beamspot otherwise.
    double minHitDistance4Line{200. * UnitConstants::mm};
  };
  /// @brief Small struct to encapsulate the result of the line compatibility test
  struct LineTestRes {
    /// @brief Distance of the test hit from the pattern line
    double residual{0.};
    /// @brief Uncertainty on the residual
    double sigma{0.};
    /// @brief Number of degrees of freedom of the residual (1 or 2)
    std::uint8_t nDof{0u};
  };
  /// @brief Enum for the bending plane parameter covariance
  enum class BendPlaneCov : std::int8_t {
    ePhiPhi,        ///< Variance of the plane azimuth phi
    eOffsetOffset,  ///< Variance of the plane offset from the beam axis
    ePhiOffset      ///< Covariance of the plane azimuth and offset
  };
  using BendPlaneCov_t = std::array<double, 3>;
  
  /// ************ Retrieve the logger **********
  /// @brief Return the logger
  const Logger& logger() const { return *m_logger; }

  /// @brief Configuration options
  const Config* m_cfg{nullptr};
  /// @brief Logger
  const Logger* m_logger{nullptr};

};

/// Result of a weighted least-squares line fit v = v0 + slope * (u - u0), expressed
/// at the weighted centroid of the points, where v0 and the slope are uncorrelated
struct LinearFit {
  /// Weighted centroid of the points
  Vector2 point{Vector2::Zero()};
  /// dv / du
  double slope{0.};
  /// Variances and covariance of (intercept, slope)
  double varIntercept{0.};
  double varSlope{0.};
  /// Value of the line at u
  double operator()(const double u) const;
  /// Variance of the value of the line at u
  double variance(const double u) const;
};
/// A callable mapping the elements of a range onto a Result_t
template <typename Fn_t, typename Range_t, typename Result_t>
concept RangeProjection = std::convertible_to<
    std::invoke_result_t<Fn_t&, std::ranges::range_reference_t<Range_t>>, Result_t>;
/// Weighted moments of points (u, v), accumulated relative to the first point
/// (no cancellation far from the origin), for straight-line regressions
class LineMoments {
 public:
  /// Empty moments
  LineMoments() = default;
  /// Moments of a range of objects
  ///  @param objects: The objects
  ///  @param point: Projection of an object onto its point (u, v)
  ///  @param weight: Weight of an object (1 / sigma_v^2)
  template <std::ranges::input_range Range_t, RangeProjection<Range_t, Vector2> Point_t,
            RangeProjection<Range_t, double> Weight_t>
  LineMoments(Range_t&& objects, Point_t point, Weight_t weight);
  /// Adds a point with its weight (1 / sigma_v^2)
  void add(const Vector2& point, const double weight);
  /// Least-squares fit of v as a function of u (u exact, v measured)
  ///  @return: None if fewer than two points or all at the same u
  std::optional<LinearFit> fitLinear() const;

 private:
  Vector2 m_ref{Vector2::Zero()};
  double m_w{0.}, m_su{0.}, m_sv{0.}, m_suu{0.}, m_suv{0.};
  std::uint32_t m_n{0u};
};

}  // namespace Acts::Experimental::detail::v2
#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.ipp"
