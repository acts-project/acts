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
#include "Acts/Seeding/detail/CompSpacePointFitPlane.hpp"
#include "Acts/Utilities/AxisDefinitions.hpp"
#include "Acts/Utilities/detail/Line3DWithPartialDerivatives.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"

#include <concepts>
#include <cstdint>
#include <memory>
#include <utility>
#include <optional>
#include <ostream>

/// Auxiliary data structures and concepts used by the Global Pattern Finder.
///
/// This file defines the hit object used by the Global Pattern Finder, the
/// concept used to abstract the detector-specific sectorization, together
/// with the main PatternStateAux object used internally by the Global Pattern
/// Finder.

namespace Acts::Experimental::detail::v2 {

/// to-do: add namespace

/// The largest bending of a muon of minimum transverse momentum from the origin over a
/// straight path: the field integrated along the path, with a minimum curvature everywhere
/// (scattering, accuracy of the field)
class BendingModel {
 public:
  /// Configuration of the bending model
  struct Config {
    /// The magnetic field provider
    std::shared_ptr<const MagneticFieldProvider> bField{};
    /// The lowest transverse momentum of the muons
    double minPt{0.};
    /// The curvature added everywhere along a path
    double minCurvature{0.};
    /// The number of steps of the integration along a path
    std::uint32_t nSteps{0u};
  };
  explicit BendingModel(Config&& cfg) : m_cfg{std::move(cfg)} {}
  /// The largest deviation from the straight path from start to end (global), across it
  /// in the direction of a bending axis made perpendicular to it, e: with b = (d x B) . e
  /// and p the momentum of a muon of minPt from the origin through start, the move of the
  /// end int b (L - s) ds / p and the turn int b ds / p
  ///  @param start: The start of the path
  ///  @param end: The end of the path
  ///  @param bendAxis: The bending axis (unit, global), not along the path
  ///  @param cache: The magnetic field cache
  ///  @return: The move of the end and the turn, both positive
  std::pair<double, double> deviation(const Vector3& start,
                                      const Vector3& end,
                                      const Vector3& bendAxis,
                                      MagneticFieldProvider::Cache& cache) const;
 private:
  Config m_cfg{};
};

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
  /// Prints the parameters with their uncertainties
  ///  @param ostr: The output stream
  void print(std::ostream& ostr) const;
  /// Output stream operator
  friend std::ostream& operator<<(std::ostream& ostr, const LinearFit2D& fit) {
    fit.print(ostr);
    return ostr;
  }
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

/// The line of a fit plane in the bending plane of the bucket frame, with 
/// its uncertainty: on the plane where the coordinate not measured by the fit
/// plane is zero, exact for any orientation of the sensors. Expressed at the 
/// point where the intercept and the slope are uncorrelated.
///  @param plane: The fit plane, in the local frame of the bucket
LinearFit2D makeLine2D(const FitPlane& plane);

/// The line through two strips in the bending plane of the bucket frame, with
/// its uncertainty: through their stored points, each weighted by the spread of
/// its crossing seen along the line. Exact for any orientation of the strips.
///  @param first: The first strip, in the local frame of the bucket
///  @param second: The second strip, at a different depth
template <CompositeSpacePoint SpacePoint_t>
LinearFit2D makeStripLine2D(const SpacePoint_t& first, const SpacePoint_t& second);

/// The stored y at which a hit's sensor (a wire or a 1D strip) crosses a line:
/// the hit is slid along its sensor to the line's x.
///  @param hit: The hit, in the local frame of the bucket
///  @param linePoint: The line's (x, y) at the hit's depth
///  @param slopes: The line's slopes (dx/dz, dy/dz)
///  @return: The stored y for which the hit's sensor crosses the line
template <CompositeSpacePoint SpacePoint_t>
double sensorCrossing2D(const SpacePoint_t& hit, const Vector2& linePoint,
                        const Vector2& slopes);

/// The variance of a strip's residual from a 2D line in the bending plane, at the
/// strip's stored point (dy = y - line(z) at its depth), from the hit alone (the
/// line's own uncertainty is not included). The track crosses the strip's plane
/// within the strip's spread around the stored point: across the strip by its
/// bending variance, and along a second direction by its non-bending variance.
/// Exact for any orientation of the strips.
///  @param hit: The strip (1D or 2D), in the local frame of its bucket
///  @param slope: The line's slope dy/dz in the bending plane
///  @return: The variance of the residual dy
template <CompositeSpacePoint SpacePoint_t>
double stripResidualVariance2D(const SpacePoint_t& hit, const double slope);

/// Pull squared of a hit from a 2D line in the bending plane (on x = 0), including the
/// line's uncertainty, exact for any sensor orientation: a straw by the 3D distance of
/// the line from its wire against its drift radius; a strip by its y residual, with the
/// variance of stripResidualVariance2D.
///  @param line: The line, in the local frame of the hit's bucket
///  @param hit: The hit, in the same frame
template <CompositeSpacePoint SpacePoint_t>
double pullSq2D(const LinearFit2D& line, 
                const SpacePoint_t& hit);

/// Beamspot of the event: a Gaussian around its axis, whose sizes include the
/// inner detector effects (scattering, secondary magnetic fields, ...) but not 
/// the main bending field. Ideally, truth muon hits in the first layers of the
/// muon system are always compatible with a straight line to the beamspot.
struct BeamspotInfo {
  /// Beamspot position
  Vector3 position{Vector3::Zero()};
  /// Beamspot direction (unit)
  Vector3 direction{Vector3::UnitZ()};
  /// Beamspot sigma across the beam axis (with the "inner detector effects")
  double radius{70. * UnitConstants::mm};
  /// Beamspot sigma along the beam axis (with the "inner detector effects")
  double length{175. * UnitConstants::mm};
};

/// The beam spot as a straw of drift radius 0 in the local frame of a bucket, set
/// up for a line of given slopes so that it can be used as a straw measurement:
///  - the wire lies in the bucket's plane at the beam spot's local z, through the
///    beam spot, along the direction in which the line moves when it is moved
///    parallel to itself along the beam: the beam axis itself in the barrel, the
///    radial direction in the endcap;
///  - the beam spot is a Gaussian of sigma BeamspotInfo::radius across the beam
///    axis and BeamspotInfo::length along it, seen in this plane along the line;
///  - covariance()[bending], across the wire: the beam spot's radius squared;
///  - covariance()[nonBending], along the wire: not measured; as for a tube along
///    its wire, the half-length squared within which the line may pass: the beam 
///    spot's spread along the wire taken at extentNSigma, with the largest bending
///    move (bendingMove, at fixed depth) added in quadrature.
class BeamspotStraw {
 public:
  ///  @param beamSpot: The physical beam spot, in the global frame
  ///  @param toLocal: The transform from the global frame to the local frame
  ///  @param bendingMove: The largest move across the path, from the bucket's centre 
  ///                      to the beam spot, of a muon from a straight line (BendingModel)
  ///  @param slopes: The slopes (tanAlpha, tanBeta) of the line the straw is built for
  ///  @param extentNSigma: The number of standard deviations of the beam spot's
  ///                       spread along the wire that make its hard half-length.
  BeamspotStraw(const BeamspotInfo& beamSpot, 
                const Transform3& toLocal,
                const double bendingMove, 
                const Vector2& slopes,
                const double extentNSigma);
  /// The CompositeSpacePoint interface
  const Vector3& localPosition() const { return m_position; }
  const Vector3& sensorDirection() const { return m_direction; }
  const Vector3& toNextSensor() const { return m_toNext; }
  const Vector3& planeNormal() const { return m_normal; }
  double driftRadius() const { return 0.; }
  double time() const { return 0.; }
  const std::array<double, 3>& covariance() const { return m_covariance; }
  bool isStraw() const { return true; }
  bool hasTime() const { return false; }
  /// Measured across the apparent wire only; along it, its extent
  bool measuresLoc0() const { return false; }
  bool measuresLoc1() const { return true; }
  /// The slopes (tanAlpha, tanBeta) of the line the straw is built for
  const Vector2& slopes() const { return m_slopes; }
  /// Whether a line known only in the bending plane (its x free) passes within the
  /// beam spot: within its half-length along the wire (changed with the line's own
  /// bending slope) and lineNSigma of the beam spot's radius and of the line's
  /// uncertainty in quadrature across it.
  ///  @param line: The line, in the local frame of the bucket
  ///  @param lineNSigma: The number of standard deviations accepted across the wire
  bool isCrossedBy(const LinearFit2D& line,
                   const double lineNSigma) const;
  /// The window of the second hits of a pair: for a first hit, the range in y, in the
  /// layer at depth z, where a second hit must lie for the line through the two to pass
  /// within the beam spot.
  ///  @param hit: The first hit of the pair
  ///  @param z: The depth of the layer of the second hits
  ///  @param maxSigma: The largest sigma in y of the hits of that layer (the second
  ///                   hit's own uncertainty is not known yet)
  ///  @param lineNSigma: The number of standard deviations accepted across the wire,
  ///                     for the beam spot's radius and the line's uncertainty together
  ///  @return: The centre and the half-width of the window in y
  template <CompositeSpacePoint SpacePoint_t>
  std::pair<double, double> pairWindow(const SpacePoint_t& hit,
                                       const double z,
                                       const double maxSigma,
                                       const double lineNSigma) const;
 private:
  /// The half-width in y, at the beam spot's depth, within which a line known only in
  /// the bending plane (its x free) passes within the beam spot:
  ///  - along the wire, a bound: the half-length projected on y; in the endcap it
  ///    changes with the magnitude of the line's bending slope, compared with the one
  ///    the straw is built for;
  ///  - across the wire, Gaussian: the beam spot's radius and the line's uncertainty
  ///    at that depth, in quadrature, taken at lineNSigma.
  ///  @param line: The line, in the bending plane of the bucket
  ///  @param lineNSigma: The number of standard deviations accepted across the wire
  ///  @return: The half-width in y
  double bendingHalfWidth(const LinearFit2D& line,
                          const double lineNSigma) const;
  /// The beam spot, in the local frame of the bucket
  Vector3 m_position{Vector3::Zero()};
  /// The apparent wire, in the plane of the bucket
  Vector3 m_direction{Vector3::UnitX()};
  /// Across the apparent wire, in the plane, and the plane's normal
  Vector3 m_toNext{Vector3::UnitY()};
  Vector3 m_normal{Vector3::UnitZ()};
  /// The beam axis in the local frame
  Vector3 m_axis{Vector3::UnitZ()};
  /// Along the apparent wire (half-length squared), across it, time
  std::array<double, 3> m_covariance{filledArray<double, 3>(0.)};
  /// The slopes of the line this straw was built for.
  Vector2 m_slopes{Vector2::Zero()};
  /// The beam spot's half-length along it (including the bending move).
  double m_beamHalfLength{0.};
};
static_assert(CompositeSpacePoint<BeamspotStraw>);

/// Result of a weighted least-squares straight-line fit in 3D, in the local frame
/// of a bucket: the intercepts and slopes of the line at z = 0, (x0, y0, tanAlpha,
/// tanBeta), and their covariance, with each slope in the slot of its angle.
class LinearFit3D {
 public:
  using Line_t = Acts::detail::Line3DWithPartialDerivatives<double>;
  using Cov_t = SquareMatrix<Line_t::s_nPars>;
  using ParIndex = Line_t::ParIndex;
  /// The slopes (tanAlpha, tanBeta)
  Vector2 slopes() const;
  /// The intercepts
  Vector2 intercepts() const;
  /// Unit direction of the line
  Vector3 direction() const;
  /// Point of the line at depth z
  ///  @param z: The depth of the point
  Vector3 position(const double z) const;
  /// Line's parameters
  const Vector4& parameters() const { return m_parameters; }
  /// Full covariance of the parameters
  const Cov_t& covariance() const { return m_covariance; }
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
  /// The chi2 of the fit: its first fit over its rows, then the innovation of each
  /// measurement added (priors are information, not measurements)
  double chi2() const { return m_chi2; }
  /// The number of its measurements (the degrees of freedom are nMeasurements - 4)
  std::uint32_t nMeasurements() const { return m_nMeasurements; }
  /// The degrees of freedom: its measurements less the line parameters (the prior rows
  /// added with addPrior fix what the measurements cannot, they are no measurements)
  std::uint32_t nDof() const {
    return m_nMeasurements > Line_t::s_nPars ? m_nMeasurements - Line_t::s_nPars : 0u;
  }
  /// The residual of a measured point from the line along a transverse direction,
  /// at the point's depth (measured minus line)
  ///  @param point: A point of the measurement
  ///  @param direction: The measured direction, transverse and normalised
  double residual(const Vector3& point,
                  const Vector2& direction) const;
  /// Adds a measurement of the line's position along a transverse direction (Kalman
  /// update): the chi2 grows by its innovation, the residual squared over its variance
  /// and the line's, and it counts as a measurement
  ///  @param point: A point of the measurement
  ///  @param direction: The measured direction (its z component is ignored)
  ///  @param variance: The variance of the measurement along direction
  void add(const Vector3& point, 
           const Vector3& direction, 
           const double variance);
  /// Adds information on the line's position along a transverse direction (the same
  /// update): neither in the chi2 nor counted as a measurement
  ///  @param point: A point of the information
  ///  @param direction: The direction (its z component is ignored)
  ///  @param variance: Its variance along direction
  void addPrior(const Vector3& point,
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
  /// The Kalman update with a measurement or a prior
  ///  @param point: A point of the measurement
  ///  @param direction: The measured direction (its z component is ignored)
  ///  @param variance: Its variance along direction
  ///  @return: The chi2 of its innovation
  double update(const Vector3& point,
                const Vector3& direction,
                const double variance);
  /// Parameters of the line at z = 0
  Vector4 m_parameters{Vector4::Zero()};
  /// Covariance of the parameters
  Cov_t m_covariance{Cov_t::Zero()};
  /// The chi2 of the fit and its number of measurements
  double m_chi2{0.};
  std::uint32_t m_nMeasurements{0u};
};
/// Moments of a straight-line fit in 3D: measurements of the line's position along
/// transverse directions at given depths (each strip or wire across itself, the beam
/// spot), in the local frame of a bucket. The fit is linear in (x0, y0, tanAlpha,
/// tanBeta) at z = 0
class LineMoments3D {
 public:
  /// Adds a measurement of the line's position along a transverse direction: to the
  /// information matrix and vector and the weighted squares
  ///  @param point: A point of the measurement
  ///  @param direction: The measured direction (its z component is ignored)
  ///  @param variance: The variance of the measurement along direction
  void add(const Vector3& point, 
           const Vector3& direction, 
           const double variance);
  /// Solves the normal equations: the line, its chi2 over all the rows and their number
  ///  @return: None if they are singular
  std::optional<LinearFit3D> fit() const;
  /// How incompatible two fits that share these measurements are, on the chosen
  /// parameters: the chi2 of their difference, with the correlation from the shared
  /// measurements taken into account (0 if the difference has no uncertainty).
  ///  @param a: The first fit, of these moments plus its own measurements
  ///  @param b: The second fit, of these moments plus its own measurements
  ///  @param pars: The indices of the compared parameters
  template <std::size_t N>
  double differenceChi2(const LinearFit3D& a, 
                        const LinearFit3D& b,
                        const std::array<LinearFit3D::ParIndex, N>& pars) const;
 private:
  /// The information matrix (normal matrix); its inverse is the covariance
  SquareMatrix<4> m_information{SquareMatrix<4>::Zero()};
  /// The information vector; parameters = covariance * this
  Vector4 m_informationVec{Vector4::Zero()};
  /// Sum of the squared measured positions over their variances, for the chi2
  double m_weightedSquares{0.};
  /// The number of measurements
  std::uint32_t m_nRows{0u};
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

/// One measured component of a hit as a measurement of the line's position at
/// the hit's depth: residual = <direction, (hit - line(z))_xy>, with its
/// variance. Exact for any sensor orientation, for a line of the given slopes:
///  - a straw's drift (bending): the 3D distance of the line from the wire, its
///    disc (drift radius and uncertainty) as variance;
///  - a strip, or a twin straw along its wire: the offset along the measured
///    direction m of where the line crosses the sensor's plane (normal N).
///  @param spacePoint: The hit, in the local frame of its bucket
///  @param idx: The component (the hit must measure it)
///  @param slopes: The line's slopes (tanAlpha, tanBeta)
///  @return: The unit direction in x-y and the variance
template <CompositeSpacePoint SpacePoint_t>
std::pair<Vector2, double> measurementRow(const SpacePoint_t& spacePoint,
                                          const CompSpacePointAuxiliaries::ResidualIdx idx,
                                          const Vector2& slopes);

/// An upper bound of the spread in the bending coordinate (local y, as a
/// variance) of the lines compatible with a hit, around its stored point,
/// independent of any line, for the search windows: a straw as a disc (drift
/// radius and its uncertainty, stretched by 1 / w_x for a wire not along x), a
/// strip by its measured position (bending variance, plus its spread along
/// itself seen in y). Exact for sensors along x, growing with their rotation.
///  @param spacePoint: The hit, in the local frame of its bucket
template <CompositeSpacePoint SpacePoint_t>
double bendingSpreadBound(const SpacePoint_t& spacePoint);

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
