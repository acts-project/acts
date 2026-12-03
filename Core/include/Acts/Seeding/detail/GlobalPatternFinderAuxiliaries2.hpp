// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/EventData/CompositeSpacePoint.hpp"
#include "Acts/Seeding/detail/CompSpacePointAuxiliaries.hpp"
#include "Acts/Seeding/CompositeSpacePointLineSeeder.hpp"
#include "Acts/Utilities/AxisDefinitions.hpp"
#include "Acts/Utilities/detail/Line3DWithPartialDerivatives.hpp"

#include <concepts>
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

/// Result of a weighted least-squares line fit v = v0 + slope * (u - u0), 
/// expressed at the weighted centroid of the points, where v0 and the slope
/// are uncorrelated.
struct LinearFit2D {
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
class LineMoments2D {
 public:
  /// Adds a point with its weight
  ///  @param point: The point (u, v)
  ///  @param weight: The weight of the point (1 / sigma_v^2)
  void add(const Vector2& point, const double weight);
  /// Least-squares fit of v as a function of u (u exact, v measured)
  ///  @return: None if fewer than two points or all at the same u
  std::optional<LinearFit2D> fit() const;

 private:
  Vector2 m_ref{Vector2::Zero()};
  double m_w{0.}, m_su{0.}, m_sv{0.}, m_suu{0.}, m_suv{0.};
  std::uint32_t m_n{0u};
};

/// The line tangent to two drift circles, with its uncertainty. This
/// line model is faster to evaluate the line at many hit positions,
/// since no trigonometric functions are needed, and the line is expressed
/// at the point where the intercept and slope are uncorrelated.
///  @param pars: The parameters of the tangent line
LinearFit2D makeLine2D(
  const CompositeSpacePointLineSeeder::TwoCircleTangentPars& pars);

/// Variance of a strip measurement in the bending plane: for a 1D strip
/// rotated from the local x axis also its unknown position along it (its 
/// length variance) times sin(alpha) contributes to the variance along y.
template <CompositeSpacePoint SpacePoint_t>
double stripBendVar2D(const SpacePoint_t& spacePoint);

/// Pull squared of a hit from a 2D line in the bending plane, including 
/// the line's uncertainty: a strip along y, a straw by the distance of 
/// the line from its wire against its drift radius (no disc approximation).
/// This method is used during seeding, where the L/R ambiguity of a straw
/// is taken into account to build seed lines.
template <CompositeSpacePoint SpacePoint_t>
double pullSq2D(const LinearFit2D& line, 
                const SpacePoint_t& spacePoint);

//// Temporaryy
/// The beam spot in the local frame of a bucket
struct LocalBeamspot {
  /// Position
  Vector3 position{Vector3::Zero()};
  /// Variance along the local axes (y: widened by the bending allowance of the bucket)
  Vector3 variance{Vector3::Zero()};
  /// Variance along x or y of a line with the given slope through the beam spot:
  /// the uncertainty on its depth moves the line by slope * dz
  double varianceAlong(const AxisDirection dir, const double slope) const;
  /// Pull squared of the beam spot from a bending line, with the line's uncertainty
  double pullSq(const LinearFit2D& line) const;
  /// Window in y, at depth z, of the hits that make with a hit (u: depth, v: y) of
  /// variance varHit a line passing the beam spot within nSigma; the second hit has a
  /// sigma of at most maxSigma, the slope of the line is bounded by the window itself
  ///  @return: Centre and half-width of the window
  std::pair<double, double> pairWindow(const Vector2& hit, const double varHit, const double z,
                                       const double maxSigma, const double nSigma) const;
};
/////

/// Result of a weighted least-squares straight-line fit in 3D, in the local frame
/// of a bucket: the intercepts and slopes of the line at z = 0, (x0, y0, tanAlpha,
/// tanBeta), and their covariance, with each slope in the slot of its angle.
class LinearFit3D {
 public:
  using Line_t = Acts::detail::Line3DWithPartialDerivatives<double>;
  using Cov_t = SquareMatrix<Line_t::s_nPars>;
  using ParIndex = Line_t::ParIndex;
  /// Unit direction of the line
  Vector3 direction() const;
  /// Point of the line at depth z
  ///  @param z: The depth of the point
  Vector3 position(const double z) const;
  /// Line's parameters
  const Vector4& parameters() const { return m_parameters; }
  /// Full covariance of the parameters
  const Cov_t& covariance() const { return m_covariance; }
  /// Covariance of the line's position at depth z along a local axis
  ///  @param axis: AxisX (x0, tanAlpha) or AxisY (y0, tanBeta)
  ///  @param z: The depth of the position
  double covariance(const AxisDirection axis, 
                    const double z) const;
  /// Covariance of the line's position at depth z along a transverse direction
  ///  @param direction: The direction, transverse and normalised
  ///  @param z: The depth of the position
  double covariance(const Vector2& direction, 
                    const double z) const;
  /// Covariance of the line's position at depth z along two transverse directions
  ///  @param dirA: The first direction, transverse and normalised
  ///  @param dirB: The second direction, transverse and normalised
  ///  @param z: The depth of the position
  SquareMatrix2 covariance(const Vector2& dirA, 
                           const Vector2& dirB,
                           const double z) const;
  /// Adds a measurement of the line's position along a transverse direction
  ///  @param point: A point of the measurement
  ///  @param direction: The measured direction (its z component is ignored)
  ///  @param variance: The variance of the measurement along direction
  void add(const Vector3& point, 
           const Vector3& direction, 
           const double variance);
  /// The same line in another frame: its parameters at z = 0 of that frame
  /// and their covariance
  ///  @param toFrame: The transform from this line's frame to the other one
  ///  @return: None if the line is parallel to the plane z = 0 of @p toFrame
  std::optional<LinearFit3D> transformed(const Transform3& toFrame) const;
  /// Adds the uncertainty of an unknown deviation of the line in the plane 
  /// of a local axis and depth.
  ///  @param axis: AxisX (x0, tanAlpha) or AxisY (y0, tanBeta)
  ///  @param position: Deviation of the position at zRef
  ///  @param slope: Deviation of the slope
  ///  @param zRef: The depth of the position deviation
  void addDeviation(const AxisDirection axis, 
                    const double position, const double slope,
                    const double zRef);
  /// Prints the parameters with their uncertainties
  ///  @param ostr: The output stream
  void print(std::ostream& ostr) const;
  /// Output stream operator
  friend std::ostream& operator<<(std::ostream& ostr, const LinearFit3D& fit) {
    fit.print(ostr);
    return ostr;
  }
 private:
  friend class LineMoments3D;
  /// The derivatives of the line's position at depth z along a transverse
  /// direction, (x0 + tanAlpha z, y0 + tanBeta z) * direction, in the parameters
  ///  @param direction: The measured direction, transverse and normalised
  ///  @param z: The depth of the measurement
  static Vector4 positionGradient(const Vector2& direction, 
                                  const double z);
  /// Parameters of the line at z = 0
  Vector4 m_parameters{Vector4::Zero()};
  /// Covariance of the parameters
  Cov_t m_covariance{Cov_t::Zero()};
};
/// Moments of a straight-line fit in 3D: measurements of the line's position along
/// transverse directions at given depths (each strip or wire across itself, the beam
/// spot), in the local frame of a bucket. The fit is linear in (x0, y0, tanAlpha,
/// tanBeta) at z = 0
class LineMoments3D {
 public:
  /// Adds a measurement of the line's position along a transverse direction
  ///  @param point: A point of the measurement
  ///  @param direction: The measured direction (its z component is ignored)
  ///  @param variance: The variance of the measurement along direction
  void add(const Vector3& point, 
           const Vector3& direction, 
           const double variance);
  /// Solves the normal equations
  ///  @return: None if they are singular
  std::optional<LinearFit3D> fit() const;
 private:
  /// Normal matrix and vector in (x0, y0, tanAlpha, tanBeta)
  SquareMatrix<4> m_a{SquareMatrix<4>::Zero()};
  Vector4 m_b{Vector4::Zero()};
};

/// Whether a hit measures a component
///  @param spacePoint: The hit, in the local frame of its bucket
///  @param idx: The component (the hit must measure it)
template <CompositeSpacePoint SpacePoint_t>
bool measures(const SpacePoint_t& spacePoint, 
              const CompSpacePointAuxiliaries::ResidualIdx idx) {
  return idx == CompSpacePointAuxiliaries::ResidualIdx::bending ? spacePoint.measuresLoc1()
                                                                : spacePoint.measuresLoc0();
}

/// The transverse direction a hit measures in one component, across a strip or wire:
/// bending across sensorDirection; nonBending across toNextSensor (the second strip of a
/// combined hit) or across sensorDirection (the strip of a phi-only hit)
///  @param spacePoint: The hit, in the local frame of its bucket
///  @param idx: The component (the hit must measure it)
template <CompositeSpacePoint SpacePoint_t>
Vector2 measuredDirection(const SpacePoint_t& spacePoint,
                          const CompSpacePointAuxiliaries::ResidualIdx idx);

/// The variance of a hit's measurement in one component, for a line of the given slopes:
/// bending: the hit's variance, for a straw the disc (drift radius and its uncertainty) times
/// 1 + t^2 (seen at fixed depth, t the line's slope across the wire); nonBending: the hit's
/// covariance. At zero slopes: the hit's own variance
///  @param spacePoint: The hit, in the local frame of its bucket
///  @param idx: The component (the hit must measure it)
///  @param slopes: The line's slopes (tanAlpha, tanBeta)
template <CompositeSpacePoint SpacePoint_t>
double measuredVariance(const SpacePoint_t& spacePoint,
                        const CompSpacePointAuxiliaries::ResidualIdx idx,
                        const Vector2& slopes);

/// Adds a hit to a line fit, the moments of a fit (LineMoments3D) or a fitted line
/// (LinearFit3D): a measurement per measured component.
///  @param fit: The fit
///  @param spacePoint: The hit, in the local frame of the fit
///  @param slopes: The line's slopes before the hit (tanAlpha, tanBeta), for the straws
template <typename Fit_t, CompositeSpacePoint SpacePoint_t>
  requires std::same_as<Fit_t, LineMoments3D> || 
           std::same_as<Fit_t, LinearFit3D>
void addHitToFit(Fit_t& fit,
                 const SpacePoint_t& spacePoint,
                 const Vector2& slopes);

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
