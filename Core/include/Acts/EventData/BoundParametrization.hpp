// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/BoundParametrizationError.hpp"
#include "Acts/Utilities/AngleHelpers.hpp"
#include "Acts/Utilities/CompilerAttributes.hpp"
#include "Acts/Utilities/JacobianHelpers.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/Result.hpp"
#include "Acts/Utilities/UnitVectors.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"
#include "Acts/Utilities/detail/periodic.hpp"

#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>

namespace Acts {

/// Interpretation of the coordinates of a bound state.
///
/// @ingroup eventdata_tracks
/// @see @ref bound_track_parametrization
///
/// This value owns its interpretation independently of any @ref Acts::Surface
/// or @ref Acts::GeometryContext. Construction and copying do not allocate. Vectors and
/// covariance matrices retain their existing Eigen storage. The private storage
/// representation has no stable binary layout contract.
///
/// The public operations define the coordinate interpretation used by surfaces
/// and steppers. Both coordinate-based and unit-direction derivative methods
/// are supported API for custom implementations. Concrete representations and
/// visitor dispatch are private implementation details.
///
/// Global-spherical and telescope coordinates use the same angular convention
/// in different fixed frames. Each can represent its own poles, where the
/// inverse direction derivative is singular.
///
/// Computational methods require finite inputs and representable arithmetic
/// results. These caller preconditions are checked with assertions. Use
/// @ref isValid for explicit validation of untrusted coordinates.
/// Runtime chart singularities remain errors in release builds.
class BoundParametrization {
 private:
  static constexpr double kDefaultMinTransverse = 1e-12;

  enum class Frame { Global, Telescope };

  template <Frame frame>
  struct Spherical {
    // Global component index of each chart axis. Both frames are right-handed.
    static constexpr int xIndex = frame == Frame::Global ? 0 : 1;
    static constexpr int yIndex = frame == Frame::Global ? 1 : 2;
    static constexpr int zIndex = frame == Frame::Global ? 2 : 0;
    static constexpr auto kPhi = eBoundDir0;
    static constexpr auto kTheta = eBoundDir1;

    static Matrix<3, 2> toGlobalRows(const Matrix<3, 2>& local) {
      Matrix<3, 2> global;
      global.row(xIndex) = local.row(0);
      global.row(yIndex) = local.row(1);
      global.row(zIndex) = local.row(2);
      return global;
    }

    /// The convention carries no state, so all instances are equal.
    constexpr bool operator==(const Spherical&) const noexcept = default;

    template <typename Derived>
    Vector3 direction(const Eigen::MatrixBase<Derived>& parameters) const {
      const double phi = parameters[kPhi];
      const double theta = parameters[kTheta];
      assertFiniteAngles(phi, theta);
      const auto [cp, sp] = cosSin(phi);
      const auto [ct, st] = cosSin(theta);
      Vector3 result;
      result[xIndex] = cp * st;
      result[yIndex] = sp * st;
      result[zIndex] = ct;
      return result;
    }

    Vector2 directionCoordinates(const Vector3& direction) const {
      assert(isValidDirection(direction) &&
             "Direction must be finite and nonzero with a representable norm");
      // Angles are scale invariant: no normalization is needed. Preserve the
      // atan2 endpoint convention used by bound/free conversion at +/-pi.
      return {(direction[xIndex] == 0. && direction[yIndex] == 0.)
                  ? 0.
                  : std::atan2(direction[yIndex], direction[xIndex]),
              std::atan2(transverseNorm(direction[xIndex], direction[yIndex]),
                         direction[zIndex])};
    }

    template <typename Derived>
    double phi(const Eigen::MatrixBase<Derived>& parameters) const {
      if constexpr (frame == Frame::Telescope) {
        const Vector3 global = direction(parameters);
        return global.x() == 0. && global.y() == 0.
                   ? 0.
                   : VectorHelpers::phi(global);
      }
      assertFiniteAngles(parameters[kPhi], parameters[kTheta]);
      return parameters[kPhi];
    }

    template <typename Derived>
    double theta(const Eigen::MatrixBase<Derived>& parameters) const {
      if constexpr (frame == Frame::Telescope) {
        const Vector3 global = direction(parameters);
        return std::atan2(transverseNorm(global.x(), global.y()), global.z());
      }
      assertFiniteAngles(parameters[kPhi], parameters[kTheta]);
      return parameters[kTheta];
    }

    template <typename Derived>
    double sinTheta(const Eigen::MatrixBase<Derived>& parameters) const {
      if constexpr (frame == Frame::Telescope) {
        const Vector3 global = direction(parameters);
        return transverseNorm(global.x(), global.y());
      }
      return std::sin(theta(parameters));
    }

    template <typename Derived>
    Matrix<3, 2> directionJacobian(
        const Eigen::MatrixBase<Derived>& parameters) const {
      const double phi = parameters[kPhi];
      const double theta = parameters[kTheta];
      assertFiniteAngles(phi, theta);
      const auto [cp, sp] = cosSin(phi);
      const auto [ct, st] = cosSin(theta);
      return toGlobalRows(detail::sphericalDirectionJacobian(
          Vector3(cp * st, sp * st, ct), cp, sp, st));
    }

    Matrix<3, 2> directionJacobianFromUnitDirection(
        const Vector3& direction) const {
      assertUnitDirection(direction);
      const double transverse =
          transverseNorm(direction[xIndex], direction[yIndex]);
      // Encoding chooses phi = 0 at an exact pole.
      double cp = 1.;
      double sp = 0.;
      if (transverse != 0.) {
        const Azimuth azimuth =
            makeAzimuth(direction[xIndex], direction[yIndex], transverse);
        cp = azimuth.cosPhi;
        sp = azimuth.sinPhi;
      }
      return toGlobalRows(detail::sphericalDirectionJacobian(
          Vector3(direction[xIndex], direction[yIndex], direction[zIndex]), cp,
          sp, transverse));
    }

    Result<Matrix<2, 3>> directionCoordinatesJacobianFromUnitDirection(
        const Vector3& direction, double minTransverse) const {
      assertUnitDirection(direction);
      assertValidThreshold(minTransverse);
      const double transverse =
          transverseNorm(direction[xIndex], direction[yIndex]);
      if (transverse <= minTransverse) {
        return Result<Matrix<2, 3>>::failure(
            BoundParametrizationError::SingularDirection);
      }
      const Azimuth azimuth =
          makeAzimuth(direction[xIndex], direction[yIndex], transverse);
      const auto local = detail::sphericalCoordinatesJacobian(
          azimuth.cosPhi, azimuth.sinPhi, direction[zIndex], transverse,
          azimuth.cosPhiOverTransverse, azimuth.sinPhiOverTransverse);
      return Result<Matrix<2, 3>>::success(
          toGlobalRows(local.transpose()).transpose());
    }

    template <typename Derived>
    bool isValid(
        const Eigen::MatrixBase<Derived>& parameters,
        bool validateCoordinateRange = true, double epsilon = 1e-6,
        double maxAbsEta = std::numeric_limits<double>::infinity()) const {
      if (!parameters.allFinite()) {
        return false;
      }
      const double phi = parameters[kPhi];
      const double theta = parameters[kTheta];
      constexpr double pi = std::numbers::pi;
      if (validateCoordinateRange &&
          !(phi + epsilon >= -pi && phi - epsilon < pi &&
            theta + epsilon >= 0. && theta - epsilon <= pi)) {
        return false;
      }
      if (std::isfinite(maxAbsEta)) {
        const double eta = AngleHelpers::etaFromTheta(this->theta(parameters));
        return std::isfinite(eta) && std::abs(eta) - epsilon <= maxAbsEta;
      }
      return true;
    }

    template <typename Derived>
    BoundVector canonicalize(
        const Eigen::MatrixBase<Derived>& parameters) const {
      assertFinite(parameters);
      BoundVector result = parameters;
      std::tie(result[kPhi], result[kTheta]) =
          detail::normalizePhiTheta(result[kPhi], result[kTheta]);
      return result;
    }

    template <typename Derived>
    Result<BoundMatrix> canonicalizationJacobian(
        const Eigen::MatrixBase<Derived>& parameters) const {
      assertFinite(parameters);
      const double theta = detail::radian_pos(parameters[kTheta]);
      if (theta == 0. || theta == std::numbers::pi) {
        return Result<BoundMatrix>::failure(
            BoundParametrizationError::UndefinedCanonicalization);
      }
      BoundMatrix jacobian = BoundMatrix::Identity();
      if (theta > std::numbers::pi) {
        jacobian(kTheta, kTheta) = -1.;
      }
      return Result<BoundMatrix>::success(jacobian);
    }

    template <typename Derived, typename Covariance>
    Result<void> canonicalizeInPlace(
        Eigen::MatrixBase<Derived>& parameters,
        Eigen::MatrixBase<Covariance>& covariance) const {
      assertFinite(parameters);
      assertFinite(covariance);
      // Same fold criterion as canonicalizationJacobian(), without
      // materializing the diagonal Jacobian.
      const double theta = detail::radian_pos(parameters[kTheta]);
      if (theta == 0. || theta == std::numbers::pi) {
        // Preserve an axial state already expressed in its canonical basis.
        constexpr double pi = std::numbers::pi;
        if ((parameters[kTheta] == 0. || parameters[kTheta] == pi) &&
            parameters[kPhi] >= -pi && parameters[kPhi] < pi) {
          return Result<void>::success();
        }
        return Result<void>::failure(
            BoundParametrizationError::UndefinedCanonicalization);
      }
      if (theta > std::numbers::pi) {
        covariance.row(kTheta) *= -1.;
        covariance.col(kTheta) *= -1.;
      }
      std::tie(parameters[kPhi], parameters[kTheta]) =
          detail::normalizePhiTheta(parameters[kPhi], parameters[kTheta]);
      return Result<void>::success();
    }

    template <typename Derived, typename Covariance>
    Result<std::pair<BoundVector, BoundMatrix>> canonicalize(
        const Eigen::MatrixBase<Derived>& parameters,
        const Eigen::MatrixBase<Covariance>& covariance) const {
      std::pair<BoundVector, BoundMatrix> result{parameters, covariance};
      const auto status = canonicalizeInPlace(result.first, result.second);
      if (!status.ok()) {
        return status.error();
      }
      return result;
    }

    template <typename Left, typename Right>
    BoundVector difference(const Eigen::MatrixBase<Left>& lhs,
                           const Eigen::MatrixBase<Right>& rhs) const {
      BoundVector result = lhs - rhs;
      // A finite difference implies finite inputs: a nonfinite operand always
      // yields a nonfinite result.
      assertFinite(result);
      detail::wrapPhiThetaResidual(result[kPhi], result[kTheta]);
      return result;
    }

    // Evaluated for every measurement candidate. Forced inline because the
    // live assertions push it just above the inlining threshold, and an
    // out-of-line call costs as much as the residual itself.
    template <typename Measured, typename Predicted, typename Indices>
    ACTS_ALWAYS_INLINE Vector<Measured::RowsAtCompileTime> subspaceDifference(
        const Eigen::MatrixBase<Measured>& measured,
        const Eigen::MatrixBase<Predicted>& predicted,
        const Indices& indices) const {
      constexpr int kSize = Measured::RowsAtCompileTime;
      Vector<kSize> result;
      for (int i = 0; i < kSize; ++i) {
        const auto index = static_cast<std::size_t>(indices[i]);
        double residual = measured[i] - predicted[index];
        assert(std::isfinite(residual) && "Nonfinite measurement residual");
        if (index == kPhi || index == kTheta) {
          residual = detail::radian_sym(residual);
        }
        result[i] = residual;
      }
      return result;
    }

    template <typename Parameters, typename Delta>
    BoundVector update(const Eigen::MatrixBase<Parameters>& parameters,
                       const Eigen::MatrixBase<Delta>& delta) const {
      return canonicalize(parameters + delta);
    }

   private:
    static std::pair<double, double> cosSin(double angle) {
      if constexpr (frame == Frame::Telescope) {
        // Exact cardinal directions distinguish an axial track from a track
        // with a tiny but physical transverse component and defined azimuth.
        if (std::abs(angle) == std::numbers::pi / 2.) {
          return {0., std::copysign(1., angle)};
        }
        if (std::abs(angle) == std::numbers::pi) {
          return {-1., std::copysign(0., angle)};
        }
      }
      return {std::cos(angle), std::sin(angle)};
    }

    /// Transverse norm @f$\sqrt{x^2+y^2}@f$ without spurious over- or underflow.
    /// Uses the direct formula whenever the sum of squares is a normal number,
    /// which matches VectorHelpers::perp, and std::hypot otherwise. Both keep
    /// the relative accuracy of the transverse components near the poles.
    static double transverseNorm(double x, double y) {
      const double squared = hypotSquare(x, y);
      if (squared >= std::numeric_limits<double>::min() &&
          squared <= std::numeric_limits<double>::max()) [[likely]] {
        return std::sqrt(squared);
      }
      return std::hypot(x, y);
    }
    /// Azimuthal cosine and sine of a direction and their ratios to the
    /// transverse fraction.
    struct Azimuth {
      double cosPhi;
      double sinPhi;
      double cosPhiOverTransverse;
      double sinPhiOverTransverse;
    };
    /// Evaluate the azimuth for a nonzero transverse fraction, using a single
    /// division whenever the reciprocal of the fraction is representable.
    static Azimuth makeAzimuth(double x, double y, double transverse) {
      if (transverse >= std::numeric_limits<double>::min()) [[likely]] {
        const double invTransverse = 1. / transverse;
        const double cosPhi = x * invTransverse;
        const double sinPhi = y * invTransverse;
        return {cosPhi, sinPhi, cosPhi * invTransverse, sinPhi * invTransverse};
      }
      const double cosPhi = x / transverse;
      const double sinPhi = y / transverse;
      return {cosPhi, sinPhi, cosPhi / transverse, sinPhi / transverse};
    }
    static void assertFiniteAngles([[maybe_unused]] double phi,
                                   [[maybe_unused]] double theta) {
      assert(std::isfinite(phi) && std::isfinite(theta) &&
             "Nonfinite bound direction coordinates");
    }
    template <typename Derived>
    static void assertFinite(
        [[maybe_unused]] const Eigen::MatrixBase<Derived>& values) {
      assert(values.allFinite() && "Nonfinite bound coordinates or covariance");
    }
    static void assertValidThreshold([[maybe_unused]] double threshold) {
      assert(std::isfinite(threshold) && threshold >= 0. && threshold < 1. &&
             "Invalid direction conditioning threshold");
    }
    static void assertUnitDirection([[maybe_unused]] const Vector3& direction) {
      assert(direction.allFinite() &&
             std::abs(direction.squaredNorm() - 1.) < 1e-6 &&
             "Direction must be a finite unit vector");
    }
  };
  using GlobalSpherical = Spherical<Frame::Global>;
  using TelescopeSpherical = Spherical<Frame::Telescope>;
  using Variant = std::variant<GlobalSpherical, TelescopeSpherical>;
  // The supported alternatives cannot make the variant valueless by throwing.
  static_assert(std::is_nothrow_copy_constructible_v<Variant>);
  static_assert(std::is_nothrow_copy_assignable_v<Variant>);
  static_assert(std::is_nothrow_move_constructible_v<Variant>);
  static_assert(std::is_nothrow_move_assignable_v<Variant>);
  Variant m_chart;

  template <typename Visitor>
  ACTS_ALWAYS_INLINE decltype(auto) visit(Visitor&& visitor) const {
    return std::visit(std::forward<Visitor>(visitor), m_chart);
  }

  explicit constexpr BoundParametrization(Variant chart) : m_chart(chart) {}

 public:
  /// Construct the canonical global-spherical interpretation.
  /// @return Allocation-free parametrization value
  static constexpr BoundParametrization globalSpherical() noexcept {
    return BoundParametrization(GlobalSpherical{});
  }

  /// Construct the fixed telescope convention. Chart x, y and z point along
  /// global Y, Z and X, respectively. Global ±Z lies on the chart equator.
  /// @return Allocation-free parametrization value
  static constexpr BoundParametrization telescope() noexcept {
    return BoundParametrization(TelescopeSpherical{});
  }

  /// Whether two values describe the same parametrization.
  /// @param other Parametrization to compare with
  /// @return True if both hold the same convention with equal parameters
  constexpr bool operator==(const BoundParametrization& other) const noexcept {
    return m_chart == other.m_chart;
  }

  /// Whether algorithms requiring global spherical coordinates are supported.
  /// @return True for the canonical convention
  constexpr bool isGlobalSpherical() const noexcept {
    return std::holds_alternative<GlobalSpherical>(m_chart);
  }

  /// Check the input domain of directionCoordinates().
  /// @param direction Global direction three-vector
  /// @return Whether the vector is finite and has a nonzero, representable norm
  static bool isValidDirection(const Vector3& direction) {
    if (!direction.allFinite()) {
      return false;
    }
    const double largest = direction.cwiseAbs().maxCoeff();
    const double limit = std::numeric_limits<double>::max();
    // Only directions close to overflow need a scaled norm check.
    return largest > 0. && (largest <= 0.5 * limit ||
                            (direction / largest).norm() <= limit / largest);
  }

  /// Decode the global direction without copying the bound vector.
  /// @tparam Derived Eigen vector, map or expression type
  /// @param parameters Bound coordinates
  /// @return Global unit direction, including at the poles
  /// @pre Direction coordinates are finite (asserted).
  template <typename Derived>
  Vector3 direction(const Eigen::MatrixBase<Derived>& parameters) const {
    return visit(
        [&](const auto& chart) { return chart.direction(parameters); });
  }

  /// Global azimuthal direction angle.
  /// @tparam Derived Eigen vector, map or expression type
  /// @param parameters Bound coordinates
  /// @return Global azimuth @f$\phi@f$ in radians, preserving the stored canonical convention
  /// @pre Direction coordinates are finite (asserted).
  template <typename Derived>
  double phi(const Eigen::MatrixBase<Derived>& parameters) const {
    return visit([&](const auto& chart) { return chart.phi(parameters); });
  }

  /// Global polar direction angle.
  /// @tparam Derived Eigen vector, map or expression type
  /// @param parameters Bound coordinates
  /// @return Global polar angle @f$\theta@f$ in radians
  /// @pre Direction coordinates are finite (asserted).
  template <typename Derived>
  double theta(const Eigen::MatrixBase<Derived>& parameters) const {
    return visit([&](const auto& chart) { return chart.theta(parameters); });
  }

  /// Transverse component of the global unit direction.
  /// @tparam Derived Eigen vector, map or expression type
  /// @param parameters Bound coordinates
  /// @return Sine of the global polar direction angle
  template <typename Derived>
  double sinTheta(const Eigen::MatrixBase<Derived>& parameters) const {
    return visit([&](const auto& chart) { return chart.sinTheta(parameters); });
  }

  /// Encode a global direction into the two direction coordinates.
  /// @param direction Nonzero global direction; normalization is ignored
  /// @return Direction coordinates with @f$\phi \in [-\pi,\pi]@f$ and @f$\phi=0@f$ at an exact pole
  /// @note Preserves atan2's signed endpoint convention. Use canonicalize()
  /// when the half-open canonical interval @f$[-\pi,\pi)@f$ is required.
  /// @pre Direction is finite and nonzero, with a representable norm (asserted).
  Vector2 directionCoordinates(const Vector3& direction) const {
    return visit([&](const auto& chart) {
      return chart.directionCoordinates(direction);
    });
  }

  /// Derivative of global unit direction with respect to direction coordinates.
  /// @see @ref canonical-direction-jacobians
  /// @tparam Derived Eigen vector, map or expression type
  /// @param parameters Bound coordinates
  /// @return A @f$3 \times 2@f$ Jacobian (rank deficient at the poles)
  /// @pre Direction coordinates are finite (asserted).
  template <typename Derived>
  Matrix<3, 2> directionJacobian(
      const Eigen::MatrixBase<Derived>& parameters) const {
    return visit(
        [&](const auto& chart) { return chart.directionJacobian(parameters); });
  }

  /// Derivative of global direction at coordinates encoded from a unit vector.
  /// Avoids re-encoding angles and evaluating trigonometric functions in
  /// surface and propagation Jacobians.
  /// @see @ref canonical-direction-jacobians
  /// @param direction Global unit direction
  /// @return A @f$3 \times 2@f$ Jacobian; at an exact pole uses the encoding convention @f$\phi=0@f$
  /// @pre Direction is finite and normalized (asserted).
  Matrix<3, 2> directionJacobianFromUnitDirection(
      const Vector3& direction) const {
    return visit([&](const auto& chart) {
      return chart.directionJacobianFromUnitDirection(direction);
    });
  }

  /// Derivative of encoding evaluated at a global unit direction.
  /// Includes the tangent projection, without computing a normalization factor.
  /// @see @ref canonical-direction-jacobians
  /// @param direction Global unit direction
  /// @param minTransverse Minimum transverse fraction for acceptable conditioning
  /// @return A @f$2 \times 3@f$ Jacobian or @ref BoundParametrizationError::SingularDirection at or below the conditioning threshold
  /// @pre Direction is finite and normalized (asserted).
  /// @pre @p minTransverse lies in @f$[0,1)@f$ (asserted).
  Result<Matrix<2, 3>> directionCoordinatesJacobianFromUnitDirection(
      const Vector3& direction,
      double minTransverse = kDefaultMinTransverse) const {
    return visit([&](const auto& chart) {
      return chart.directionCoordinatesJacobianFromUnitDirection(direction,
                                                                 minTransverse);
    });
  }

  /// Validate storage values and optional canonical ranges and pseudorapidity
  /// acceptance. This is separate from derivative conditioning: valid values
  /// include poles.
  /// @tparam Derived Eigen vector, map or expression type
  /// @param parameters Bound coordinates
  /// @param validateCoordinateRange Whether to check canonical coordinate ranges
  /// @param epsilon Numerical tolerance for ranges and pseudorapidity acceptance
  /// @param maxAbsEta Maximum absolute global pseudorapidity @f$|\eta|@f$
  /// @return Whether all values satisfy the requested checks
  template <typename Derived>
  bool isValid(
      const Eigen::MatrixBase<Derived>& parameters,
      bool validateCoordinateRange = true, double epsilon = 1e-6,
      double maxAbsEta = std::numeric_limits<double>::infinity()) const {
    return visit([&](const auto& chart) {
      return chart.isValid(parameters, validateCoordinateRange, epsilon,
                           maxAbsEta);
    });
  }

  /// Canonicalize coordinates without changing the represented direction.
  /// @tparam Derived Eigen vector, map or expression type
  /// @param parameters Bound coordinates
  /// @return Canonical bound coordinates
  /// @pre Inputs and arithmetic results are finite (asserted).
  template <typename Derived>
  BoundVector canonicalize(const Eigen::MatrixBase<Derived>& parameters) const {
    return visit(
        [&](const auto& chart) { return chart.canonicalize(parameters); });
  }

  /// Local covariance-basis transformation associated with canonicalization.
  /// Let @f$t = \theta \bmod 2\pi@f$ lie in @f$[0,2\pi)@f$. For
  /// @f$t > \pi@f$ the same unit direction has coordinates
  /// @f$(\phi + \pi, 2\pi - t)@f$, with the azimuth wrapped to
  /// @f$[-\pi,\pi)@f$. Thus the local Jacobian in bound-coordinate order is
  /// @f$J = \mathrm{diag}(1,1,1,-1,1,1)@f$ on the folded branch and the
  /// identity on the unfolded branch. Azimuth wrapping has local derivative
  /// @f$+1@f$ in periodic coordinates. At either pole the fold has no unique
  /// derivative.
  /// @tparam Derived Eigen vector, map or expression type
  /// @param parameters Original bound coordinates
  /// @return Jacobian from the original to canonical coordinate basis
  /// @pre Input coordinates are finite (asserted).
  /// @note Returns @ref BoundParametrizationError::UndefinedCanonicalization exactly at a pole.
  template <typename Derived>
  Result<BoundMatrix> canonicalizationJacobian(
      const Eigen::MatrixBase<Derived>& parameters) const {
    return visit([&](const auto& chart) {
      return chart.canonicalizationJacobian(parameters);
    });
  }

  /// Canonicalize a state and transform its covariance into the same basis.
  /// With @f$J@f$ from @ref canonicalizationJacobian, the covariance becomes
  /// @f$C^{\prime}=J C J^{T}@f$. Folding reverses the sign of the @f$\theta@f$
  /// cross terms and preserves the @f$\theta@f$ variance.
  /// @tparam Derived Eigen vector, map or expression type
  /// @tparam Covariance Eigen covariance matrix or map type
  /// @param parameters Original bound coordinates
  /// @param covariance Covariance in the original coordinate basis
  /// @return Canonical coordinates and transformed covariance
  /// @pre Input coordinates and covariance are finite (asserted).
  /// @note At an already-canonical pole the stored coordinates and covariance
  /// are preserved. A noncanonical input at a pole returns
  /// @ref BoundParametrizationError::UndefinedCanonicalization.
  template <typename Derived, typename Covariance>
  Result<std::pair<BoundVector, BoundMatrix>> canonicalize(
      const Eigen::MatrixBase<Derived>& parameters,
      const Eigen::MatrixBase<Covariance>& covariance) const {
    return visit([&](const auto& chart) {
      return chart.canonicalize(parameters, covariance);
    });
  }

  /// Canonicalize a state and its covariance in place.
  ///
  /// Same transformation as the copying canonicalize() overload. Both inputs
  /// are left untouched on failure.
  /// @tparam Derived Eigen bound vector type
  /// @tparam Covariance Eigen bound covariance matrix type
  /// @param parameters Bound coordinates, canonicalized on success
  /// @param covariance Covariance in the original coordinate basis,
  ///        transformed into the canonical basis on success
  /// @return Success or @ref BoundParametrizationError::UndefinedCanonicalization for noncanonical coordinates at a pole
  /// @pre Input coordinates and covariance are finite (asserted).
  template <typename Derived, typename Covariance>
  Result<void> canonicalizeInPlace(
      Eigen::MatrixBase<Derived>& parameters,
      Eigen::MatrixBase<Covariance>& covariance) const {
    return visit([&](const auto& chart) {
      return chart.canonicalizeInPlace(parameters, covariance);
    });
  }

  /// Coordinate residual @f$\vec{x}_L-\vec{x}_R@f$, respecting this parametrization's topology.
  /// @tparam Left Left Eigen vector or map type
  /// @tparam Right Right Eigen vector or map type
  /// @param lhs Left bound coordinates @f$\vec{x}_L@f$
  /// @param rhs Right bound coordinates @f$\vec{x}_R@f$
  /// @return Residual suitable for a small filtering/smoothing update
  /// @pre Inputs and arithmetic results are finite (asserted).
  template <typename Left, typename Right>
  BoundVector difference(const Eigen::MatrixBase<Left>& lhs,
                         const Eigen::MatrixBase<Right>& rhs) const {
    return visit([&](const auto& chart) { return chart.difference(lhs, rhs); });
  }

  /// Coordinate residual of a measurement in a subspace of the bound
  /// coordinates, respecting this parametrization's topology.
  ///
  /// Equivalent to embedding @p measured into @p predicted at @p indices,
  /// taking difference() with @p predicted and projecting the result back onto
  /// the subspace, without forming the full bound vectors.
  /// @tparam Measured Fixed-size Eigen vector or map type of the subspace
  /// @tparam Predicted Eigen bound vector or map type
  /// @tparam Indices Indexable container of the measured bound indices
  /// @param measured Measured coordinates in the subspace
  /// @param predicted Bound coordinates
  /// @param indices Bound index of each measured coordinate, without duplicates
  /// @return Measured minus predicted coordinates in the selected subspace, with angular residuals wrapped
  /// @pre The residual is finite (asserted), which implies finite measured and
  /// predicted coordinates in the subspace.
  template <typename Measured, typename Predicted, typename Indices>
  ACTS_ALWAYS_INLINE Vector<Measured::RowsAtCompileTime> subspaceDifference(
      const Eigen::MatrixBase<Measured>& measured,
      const Eigen::MatrixBase<Predicted>& predicted,
      const Indices& indices) const {
    constexpr int kSize = Measured::RowsAtCompileTime;
    static_assert(kSize > 0 && kSize <= static_cast<int>(eBoundSize) &&
                      Measured::ColsAtCompileTime == 1,
                  "Subspace residual requires a fixed-size column vector");
    return visit([&](const auto& chart) __attribute__((always_inline)) {
      return chart.subspaceDifference(measured, predicted, indices);
    });
  }

  /// Apply a small coordinate update and canonicalize the result.
  /// @tparam Parameters Eigen vector or map type
  /// @tparam Delta Eigen update vector or expression type
  /// @param parameters Original coordinates
  /// @param delta Small coordinate increment
  /// @return Canonical updated coordinates
  /// @pre Inputs and arithmetic results are finite (asserted).
  template <typename Parameters, typename Delta>
  BoundVector update(const Eigen::MatrixBase<Parameters>& parameters,
                     const Eigen::MatrixBase<Delta>& delta) const {
    return visit(
        [&](const auto& chart) { return chart.update(parameters, delta); });
  }
};

static_assert(std::is_trivially_copyable_v<BoundParametrization>);

}  // namespace Acts
