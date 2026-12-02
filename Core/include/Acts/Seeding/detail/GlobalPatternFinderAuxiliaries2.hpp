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
#include "Acts/Seeding/detail/CompSpacePointAuxiliaries.hpp"
#include "Acts/Utilities/Helpers.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Utilities/AxisDefinitions.hpp"
#include "Acts/Utilities/detail/Line3DWithPartialDerivatives.hpp"

#include <cstdint>
#include <optional>
#include <ostream>
#include <span>

/// Auxiliary data structures and concepts used by the Global Pattern Finder.
///
/// This file defines the hit object used by the Global Pattern Finder, the
/// concept used to abstract the detector-specific sectorization, together
/// with the main PatternStateAux object used internally by the Global Pattern
/// Finder.

namespace Acts::Experimental::detail::v2 {

/// The hits of a layer (ordered by y) within a window around a predicted y
///  @param layer: The hits of the layer, ordered by y
///  @param yPred: The predicted y of the line at the layer
///  @param halfWidth: The half-width of the window around yPred
template <typename Hit_t>
constexpr std::span<const Hit_t> 
  hitsInWindow(std::span<const Hit_t> layer,
               const double yPred, 
               const double halfWidth) {
  const auto first{std::ranges::lower_bound(layer, yPred - halfWidth, {}, 
                                                  &Hit_t::y)};
  const auto last{std::ranges::upper_bound(first, layer.end(), yPred + halfWidth, {},
                                                 &Hit_t::y)};
  return {first, last};
}

/// Variance of a hit's bending measurement across its sensor: a straw is a disc (its drift
/// radius and the radius uncertainty), a strip its own resolution
template <CompositeSpacePoint SpacePoint_t>
double bendingVariance(const SpacePoint_t& spacePoint);

/// Result of a weighted least-squares line fit v = v0 + slope * (u - u0), 
/// expressed at the weighted centroid of the points, where v0 and the slope
/// are uncorrelated.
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

/// Weighted moments of points (u, v), accumulated relative to the first point
/// (no cancellation far from the origin), for straight-line regressions
class LineMoments {
 public:
  /// Adds a point with its weight
  ///  @param point: The point (u, v)
  ///  @param weight: The weight of the point (1 / sigma_v^2)
  void add(const Vector2& point, const double weight);
  /// Least-squares fit of v as a function of u (u exact, v measured)
  ///  @return: None if fewer than two points or all at the same u
  std::optional<LinearFit> fitLinear() const;

 private:
  Vector2 m_ref{Vector2::Zero()};
  double m_w{0.}, m_su{0.}, m_sv{0.}, m_suu{0.}, m_suv{0.};
  std::uint32_t m_n{0u};
};

/// Result of a weighted least-squares straight-line fit in 3D, in the local frame
/// of a bucket: the intercepts and slopes of the line at z = 0, (x0, y0, tanAlpha,
/// tanBeta), and their covariance, with each slope in the slot of its angle.
struct LinearFit3D {
  using Line_t = Acts::detail::Line3DWithPartialDerivatives<double>;
  using Cov_t = SquareMatrix<Line_t::s_nPars>;
  using ParIndex = Line_t::ParIndex;
  /// Parameters of the line at z = 0
  Vector4 parameters{Vector4::Zero()};
  /// Covariance of the parameters
  Cov_t covariance{Cov_t::Zero()};
  /// Unit direction of the line
  Vector3 direction() const;
  /// Point of the line at depth z
  Vector3 position(const double z) const;
  /// The same line in another frame: its parameters at z = 0 of that frame and their
  /// covariance (straight-line propagation between the two reference planes)
  ///  @param toFrame: The transform from this line's frame to the other one
  ///  @return: None if the line is parallel to the plane z = 0 of the other frame
  std::optional<LinearFit3D> transformed(const Transform3& toFrame) const;
  /// Prints the parameters with their uncertainties
  ///  @param ostr: The output stream
  void print(std::ostream& ostr) const;
  /// Output stream operator
  friend std::ostream& operator<<(std::ostream& ostr, const LinearFit3D& fit) {
    fit.print(ostr);
    return ostr;
  }
};
/// Moments of a straight-line fit in 3D: measurements of the line's position along
/// transverse directions at given depths (each strip or wire across itself, the beam
/// spot), in the local frame of a bucket. The fit is linear in (x0, y0, tanAlpha,
/// tanBeta) at z = 0
class LineMoments3D {
 public:
  /// Adds a measurement of the line's position along a transverse direction
  ///  @param position: A point of the measurement (a hit, the beam spot), local frame
  ///  @param direction: The measured direction, transverse (its z component is ignored)
  ///  @param variance: The variance of the measurement along direction
  void add(const Vector3& position, const Vector3& direction, const double variance);
  /// Adds a line with its covariance as a measurement (the prior of a bucket)
  ///  @param line: The line with its covariance (positive definite), in the frame of the fit
  void addLine(const LinearFit3D& line);
  /// Solves the normal equations
  ///  @return: None if they are singular
  std::optional<LinearFit3D> fit() const;
 private:
  /// Normal matrix and vector in (x0, y0, tanAlpha, tanBeta)
  SquareMatrix<4> m_a{SquareMatrix<4>::Zero()};
  Vector4 m_b{Vector4::Zero()};
};

/// Residual of a hit against a line, in the local frame of the hit's bucket: one component
/// per measurement of the hit (bending: across the strip or wire; nonBending: across the 
/// second strip of a combined hit)
struct HitResidual {
  /// Measured minus predicted, along each measured direction (unmeasured: 0)
  Vector2 residual{Vector2::Zero()};
  /// Their covariance: the hit's variances and the line's uncertainty (unmeasured: 1)
  SquareMatrix2 covariance{SquareMatrix2::Identity()};
  /// Number of measurements: 1 (tube, 1D strip) or 2 (combined strip)
  std::uint32_t nDof{0u};
  /// r^T S^-1 r: the unmeasured component contributes 0
  double chi2() const;
};

/// Whether a line crosses a 1D hit's sensor within its length: the line's position along the
/// unmeasured direction (along the strip or wire) at the hit's depth, relative to the sensor's
/// centre, within the half-length (from the hit's covariance along the sensor) plus nSigma of
/// the line's uncertainty along it
///  @param line: The line, in the local frame of the hit's bucket
///  @param spacePoint: A 1D hit (tube, eta-only or phi-only strip)
///  @param nSigma: Number of standard deviations of the line's uncertainty
template <CompositeSpacePoint SpacePoint_t>
bool crossesSensor(const LinearFit3D& line, 
                   const SpacePoint_t& spacePoint, 
                   const double nSigma);

/// Residual of a hit against a line, with its covariance: one row per measurement of the hit
/// (the bending one; the second strip of a combined hit), the line's uncertainty included
///  @param line: The line, in the local frame of the hit's bucket
///  @param spacePoint: The hit, in the same frame
///  @return: the residuals, their covariance and nDof.
template <CompositeSpacePoint SpacePoint_t>
HitResidual residual(const LinearFit3D& line, 
                     const SpacePoint_t& spacePoint);

}  // namespace Acts::Experimental::detail::v2
#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.ipp"
