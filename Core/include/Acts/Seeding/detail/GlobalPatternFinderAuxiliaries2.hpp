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

#include <bitset>
#include <cstdint>
#include <format>
#include <sstream>

/// Auxiliary data structures and concepts used by the Global Pattern Finder.
///
/// This file defines the hit object used by the Global Pattern Finder, the
/// concept used to abstract the detector-specific sectorization, together
/// with the main PatternStateAux object used internally by the Global Pattern
/// Finder.

namespace Acts::Experimental::detail {
/// @brief Global-frame data of a user's space point for the pattern math: the
///        four frame-dependent vectors transformed once with the transform of
///        the space point's bucket, the space point and its bucket (owned by
///        the user), its group and its layer inside the bucket.
///  @tparam Bucket_t: The user's bucket, a container of (pointers to) space points
template <CompositeSpacePointContainer Bucket_t>
struct GlobalHit {
  /// @brief The user's space point
  using LocalHit_t = RemovePointer_t<typename Bucket_t::value_type>;
  /// @brief Constructor
  ///  @param localHit: Space point in the local frame of its bucket
  ///  @param parent: Its bucket
  ///  @param localToGlobal: Transform of the bucket
  ///  @param groupIdx: Group of the space point in the pattern topology
  ///  @param layerIdx: Layer of the space point inside its bucket
  GlobalHit(const LocalHit_t& localHit, const Bucket_t& parent,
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
  const LocalHit_t* hit{nullptr};
  /// @brief The user's bucket containing the spacepoint
  const Bucket_t* bucket{nullptr};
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
  double radius{30. * UnitConstants::cm};
  /// @brief Beamspot (half-)length
  double length{2. * UnitConstants::m};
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

}  // namespace Acts::Experimental::detail
#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.ipp"
