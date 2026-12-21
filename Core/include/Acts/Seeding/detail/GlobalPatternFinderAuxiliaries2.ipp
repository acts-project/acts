// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.hpp"

#include "Acts/Definitions/Tolerance.hpp"
#include "Acts/Seeding/detail/CompSpacePointAuxiliaries.hpp"
#include "Acts/Utilities/AxisDefinitions.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/UnitVectors.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"

#include <format>

namespace Acts::Experimental::detail::v2 {

inline std::pair<double, double>
BendingModel::deviation(const Vector3& start,
                        const Vector3& end,
                        const Vector3& bendAxis,
                        MagneticFieldProvider::Cache& cache) const {
  const Vector3 delta{end - start};
  const double path{delta.norm()};
  if (path < s_epsilon) {
    return {0., 0.};
  }
  const Vector3 dir{delta / path};
  /// b = (d x B) . e = B . (e x d), e the bending axis made perpendicular to the path
  const Vector3 bendNormal{bendAxis.cross(dir).normalized()};
  /// The field integrals at the centres of the steps: the turn int b ds and the move of
  /// the end int b (L - s) ds; no field outside the map
  const double step{path / m_cfg.nSteps};
  double turnInt{0.};
  double moveInt{0.};
  for (std::uint32_t i = 0u; i < m_cfg.nSteps; ++i) {
    const double s{(i + 0.5) * step};
    const Result<Vector3> field{m_cfg.bField->getField(start + s * dir, cache)};
    if (field.ok()) {
      const double b{field->dot(bendNormal)};
      turnInt += b;
      moveInt += b * (path - s);
    }
  }
  /// 1 / p of a muon of minPt from the origin through start: p = pT / sin(theta)
  const double invP{VectorHelpers::perp(start) /
                    (std::max(start.norm(), s_epsilon) * m_cfg.minPt)};
  return {m_cfg.minCurvature * 0.5 * square(path) + invP * step * std::abs(moveInt),
          m_cfg.minCurvature * path + invP * step * std::abs(turnInt)};
}
              
inline double 
LinearFit2D::operator()(const double u) const {
  return point.y() + slope * (u - point.x());
}

inline double 
LinearFit2D::variance(const double u) const {
  return varIntercept + square(u - point.x()) * varSlope;
}

inline void 
LineMoments2D::add(const Vector2& point, 
                 const double weight) {
  if (m_n == 0u) {
    m_ref = point;
  }
  const Vector2 d{point - m_ref};
  m_w += weight;
  m_su += weight * d.x();
  m_sv += weight * d.y();
  m_suu += weight * d.x() * d.x();
  m_suv += weight * d.x() * d.y();
  ++m_n;
}

inline std::optional<LinearFit2D> 
LineMoments2D::fit() const {
  // Insufficient measurements or total weight
  if (m_n < 2u || m_w < s_epsilon) {
    return std::nullopt;
  }
  // Weighted centroid, relative to the reference point
  const double cu{m_su / m_w};
  const double cv{m_sv / m_w};
  // Weighted variance in u and covariance between u and v
  const double muu{m_suu - m_w * cu * cu};
  const double muv{m_suv - m_w * cu * cv};
  // No sufficient spread in u to determine the slope
  if (muu < s_epsilon) {
    return std::nullopt;
  }
  LinearFit2D fit{};
  fit.point = m_ref + Vector2{cu, cv};
  fit.slope = muv / muu;
  fit.varIntercept = 1. / m_w;
  fit.varSlope = 1. / muu;
  return fit;
}

inline void 
LinearFit2D::print(std::ostream& ostr) const {
  ostr << "Centroid: " << toString(point)
       << " +- " << toString(Vector2{0, std::sqrt(varIntercept)})
       << " slope " << slope << " +- " << std::sqrt(varSlope);
}

inline LinearFit2D 
makeLine2D(const FitPlane& plane) {
  const auto [pars, cov] = FitPlane::makeLine2D(plane);
  /// Stored at the point where the intercept and the slope are uncorrelated
  const double u0{-cov(0, 1) / cov(1, 1)};
  LinearFit2D line{};
  line.point = Vector2{u0, pars[0] + pars[1] * u0};
  line.slope = pars[1];
  line.varIntercept = cov(0, 0) - square(cov(0, 1)) / cov(1, 1);
  line.varSlope = cov(1, 1);
  return line;
}

template <CompositeSpacePoint SpacePoint_t>
LinearFit2D makeStripLine2D(const SpacePoint_t& first, const SpacePoint_t& second) {
  assert(!first.isStraw() && !second.isStraw());
  const Vector3& p1{first.localPosition()};
  const Vector3& p2{second.localPosition()};
  assert(std::abs(p2.z() - p1.z()) > s_epsilon);
  /// Two points fix the line; their spreads, seen along it, its uncertainty
  const double slope{(p2.y() - p1.y()) / (p2.z() - p1.z())};
  LineMoments2D pair{};
  pair.add(Vector2{p1.z(), p1.y()}, 1. / stripResidualVariance2D(first, slope));
  pair.add(Vector2{p2.z(), p2.y()}, 1. / stripResidualVariance2D(second, slope));
  return *pair.fit();
}

template <CompositeSpacePoint SpacePoint_t>
double sensorCrossing2D(const SpacePoint_t& hit, 
                        const Vector2& linePoint,
                        const Vector2& slopes) {
  /// A 2D hit is a point: no position along a sensor
  if (!hit.isStraw() && hit.measuresLoc0()) {
    return linePoint.y();
  }
  const Vector3& pos{hit.localPosition()};
  const Vector3& s{hit.sensorDirection()};
  return linePoint.y() + (pos.x() - linePoint.x()) *
      (s.y() - s.z() * slopes.y()) / (s.x() - s.z() * slopes.x());
}

template <CompositeSpacePoint SpacePoint_t>
double stripResidualVariance2D(const SpacePoint_t& hit, 
                               const double slope) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  assert(!hit.isStraw() && hit.measuresLoc1());

  const Vector3& along{hit.sensorDirection()};
  const Vector3& normal{hit.planeNormal()};
  const double firstVar{hit.covariance()[toUnderlying(ResIdx::bending)]};
  const double secondVar{hit.covariance()[toUnderlying(ResIdx::nonBending)]};

  /// Across the strip, in its plane: the first measured direction
  const Vector3 first{along.cross(normal)};
  /// The second measured direction: along the strip for a 1D strip
  /// (its length), across the second strip for a 2D one
  const Vector3 second{hit.measuresLoc0() ? Vector3{normal.cross(hit.toNextSensor())}
                                          : along};
  /// The crossing's offset is alpha across + beta along: the bending
  /// measurement fixes alpha, the second one <second, offset> = c alpha + k beta
  const double c{second.dot(first)};
  const double k{second.dot(along)};
  assert(std::abs(k) > s_epsilon);
  /// The change of the residual when the crossing moves by v: its y changes
  /// by v_y, and the line's y at its depth by slope v_z
  auto residualShift = [&](const Vector3& v) { return v.y() - slope * v.z(); };
  const double shiftAcross{residualShift(first)};
  const double shiftAlong{residualShift(along)};
  return firstVar * square(shiftAcross - c * shiftAlong / k) +
         secondVar * square(shiftAlong / k);
}

template <CompositeSpacePoint SpacePoint_t> 
double pullSq2D(const LinearFit2D& line, 
                const SpacePoint_t& hit) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  assert(hit.measuresLoc1());

  const Vector3& pos{hit.localPosition()};
  const Vector3& along{hit.sensorDirection()};
  const double bendVar{hit.covariance()[toUnderlying(ResIdx::bending)]};

  if (!hit.isStraw()) {
    return square(pos.y() - line(pos.z())) /
           (stripResidualVariance2D(hit, line.slope) + line.variance(pos.z()));
  }
  assert(std::abs(along.x()) > s_epsilon);
  /// The wire's point on the line's plane x = 0
  const double t{pos.x() / along.x()};
  const double zW{pos.z() - t * along.z()};
  const double yW{pos.y() - t * along.y()};
  /// Scale: turns the y difference into the true perpendicular 
  /// distance between the two lines (= cosTheta if wire along x axis).
  const double a{along.y() - along.z() * line.slope};
  const double scaleSq{square(along.x()) /
                        (square(along.x()) * (1. + square(line.slope)) + square(a))};
  const double residual{std::abs(yW - line(zW)) * std::sqrt(scaleSq) -
                        hit.driftRadius()};
  return square(residual) / (bendVar + line.variance(zW) * scaleSq);
}

inline
BeamspotStraw::BeamspotStraw(const BeamspotInfo& beamSpot,
                             const Transform3& toLocal,
                             const double bendingMove,
                             const Vector2& slopes,
                             const double extentNSigma)
    : m_position{toLocal * beamSpot.position}, 
      m_axis{(toLocal.linear() * beamSpot.direction).normalized()},
      m_slopes{slopes} {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  /// How the line moves in this plane when its end at the beam spot slides by a unit
  /// length along the beam (the line moved back along itself to keep its z): the beam
  /// spot is seen stretched in this direction (the "apparent wire"), and the norm turns
  /// lengths along the beam into lengths in this plane.
  Vector2 beamShift{m_axis.head<2>() - m_axis.z() * slopes};
  /// We check the line is not along the beam
  const double beamShiftSq{beamShift.squaredNorm()};
  assert(beamShiftSq > s_epsilon);
  /// The apparent wire in this plane: its direction, and the direction across it
  const Vector2 wireDir{beamShift / std::sqrt(beamShiftSq)};
  m_direction = Vector3{wireDir.x(), wireDir.y(), 0.};
  m_toNext = m_normal.cross(m_direction);

  /// The beam spot seen in this plane along the line is a Gaussian ellipse: the radius
  /// gives radius^2 (1 + s s^T - u u^T), the length gives length^2 u u^T
  /// (s: the line's slopes, u: beamShift)
  const double radiusSq{square(beamSpot.radius)};
  const double slopeAlongWire{wireDir.dot(slopes)};
  /// Its variance along the wire: from the radius (all of it in the endcap, a
  /// fraction tanBeta of it in the barrel) and from the length
  const double alongVariance{
      radiusSq * (1. + square(slopeAlongWire) - beamShiftSq) +
      square(beamSpot.length) * beamShiftSq};
  /// The bending: the largest move of a muon of minPt between the beam spot and the
  /// bucket, a bound and not a Gaussian. At fixed depth it grows by 1 / cos(beta)
  const double bendingSq{square(bendingMove) * (1. + square(slopes.y()))};
  /// The extent along the wire, as a variance: extentNSigma of the beam spot plus the
  /// bending bound, once
  m_covariance[toUnderlying(ResIdx::nonBending)] =
      square(extentNSigma) * alongVariance + bendingSq;
  /// The half-length along the beam: extentNSigma of the beam spot's length plus the
  /// bending move brought back along the beam (divided by the shift per unit length)
  m_beamHalfLength = std::sqrt(square(extentNSigma * beamSpot.length) +
                               bendingSq / beamShiftSq);
  /// Across: the radius, as the variance of the line's 3D distance from the
  /// apparent wire (as a tube's disc); measurementRow turns it into the
  /// variance at fixed depth, radius^2 (1 + t^2), as the covariance above
  m_covariance[toUnderlying(ResIdx::bending)] = radiusSq;
}

inline bool
BeamspotStraw::isCrossedBy(const LinearFit2D& line, 
                           const double lineNSigma) const {
  return std::abs(line(m_position.z()) - m_position.y()) <= 
            bendingHalfWidth(line, lineNSigma);
}

template <CompositeSpacePoint SpacePoint_t>
std::pair<double, double> BeamspotStraw::pairWindow(const SpacePoint_t& hit, 
                                                    const double z,
                                                    const double maxSigma, 
                                                    const double lineNSigma) const {
  /// The line from the beam spot through the hit, with the uncertainty at the beam
  /// spot's depth of the line through the two hits
  const Vector3& hitPos{hit.localPosition()};
  const double t{(m_position.z() - hitPos.z()) / (z - hitPos.z())};
  LinearFit2D toHit{};
  toHit.point = Vector2{m_position.z(), m_position.y()};
  toHit.slope = (hitPos.y() - m_position.y()) / (hitPos.z() - m_position.z());
  toHit.varIntercept = bendingSpreadBound(hit) * square(1. - t) + 
                       square(maxSigma * t);
  /// The half-width of the region for that line
  const double halfWidth{bendingHalfWidth(toHit, lineNSigma)};
  /// Distance in local z from the beamspot to the hit
  const double depth{std::abs(m_position.z() - hitPos.z())};
  /// The region grows by growth d: the derivative of its part along the beam,
  /// m_beamHalfLength |axis_y - axis_z slope|, with respect to the slope
  const double growth{-m_beamHalfLength * m_axis.z() *
                      std::copysign(1., m_axis.y() - m_axis.z() * toHit.slope)};
  /// The slopes of the lines that pass within it, depth |d| <= halfWidth + growth d
  /// (depth > growth for a muon: the beam's half-length is shorter than the lever arm)
  const double slopeLow{toHit.slope - halfWidth / (depth + growth)};
  const double slopeHigh{toHit.slope + halfWidth / std::max(depth - growth, s_epsilon)};
  /// The window of the second hit: the y of those lines at its depth
  const double yLow{hitPos.y() + slopeLow * (z - hitPos.z())};
  const double yHigh{hitPos.y() + slopeHigh * (z - hitPos.z())};
  return {0.5 * (yLow + yHigh), 0.5 * std::abs(yHigh - yLow)};
}

inline double
BeamspotStraw::bendingHalfWidth(const LinearFit2D& line, 
                                const double lineNSigma) const {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const double halfLengthSq{m_covariance[toUnderlying(ResIdx::nonBending)]};
  const double radiusSq{m_covariance[toUnderlying(ResIdx::bending)]};
  /// Along the wire, a bound: the half-length projected on y, at the straw's slope
  const double straw{std::sqrt(halfLengthSq) * std::abs(m_direction.y())};
  /// The y shift per unit move along the beam, at the line's and at the straw's slope
  const double lineShift{std::abs(m_axis.y() - m_axis.z() * line.slope)};
  const double strawShift{std::abs(m_axis.y() - m_axis.z() * m_slopes.y())};
  /// The beam's part of the half-length changes with it
  const double alongBound{straw + m_beamHalfLength * (lineShift - strawShift)};
  /// Across the wire, Gaussian: the radius in this plane (times the straw's slope
  /// factor) projected on y, with the line's uncertainty
  const double slopeAcrossWire{m_toNext.head<2>().dot(m_slopes)};
  const double acrossVariance{radiusSq * (1. + square(slopeAcrossWire))};
  return alongBound + lineNSigma * 
    std::sqrt(acrossVariance * square(m_toNext.y()) +
              line.variance(m_position.z()));
}

inline Vector2
LinearFit3D::slopes() const {
  return Vector2{
    m_parameters[toUnderlying(ParIndex::phi)],
    m_parameters[toUnderlying(ParIndex::theta)]};
}

inline Vector2
LinearFit3D::intercepts() const {
  return Vector2{
    m_parameters[toUnderlying(ParIndex::x0)],
    m_parameters[toUnderlying(ParIndex::y0)]};
}

inline Vector3 
LinearFit3D::direction() const {
  const Vector2 tangents{slopes()};
  return makeDirectionFromAxisTangents(tangents.x(), 
                                       tangents.y());
}

inline Vector3 
LinearFit3D::position(const double z) const {
  const Vector2 transverse{intercepts() + z * slopes()};
  return Vector3{transverse.x(), transverse.y(), z};
}

inline double 
LinearFit3D::covariance(const Vector2& direction, 
                        const double z) const {
  const Vector4 row{positionGradient(direction, z)};
  return row.dot(m_covariance * row);
}

inline SquareMatrix2 
LinearFit3D::covariance(const Vector2& dirA, 
                        const Vector2& dirB,
                        const double z) const {
  const Vector4 gradA{positionGradient(dirA, z)};
  const Vector4 gradB{positionGradient(dirB, z)};
  const Vector4 covRowB{m_covariance * gradB};
  const double covAB{gradA.dot(covRowB)};
  const double covAA{gradA.dot(m_covariance * gradA)};
  const double covBB{gradB.dot(covRowB)};
  return SquareMatrix2{{covAA, covAB},
                       {covAB, covBB}};
}

inline double
LinearFit3D::residual(const Vector3& point,
                      const Vector2& direction) const {
  const Vector3 offset{point - position(point.z())};
  return direction.dot(offset.head<2>());
}

inline void 
LinearFit3D::add(const Vector3& point, 
                 const Vector3& direction,
                 const double variance) {
  m_chi2 += update(point, direction, variance);
  ++m_nMeasurements;
}

inline void
LinearFit3D::addPrior(const Vector3& point,
                      const Vector3& direction,
                      const double variance) {
  update(point, direction, variance);
}

inline double
LinearFit3D::update(const Vector3& point,
                    const Vector3& direction,
                    const double variance) {
  const Vector2 measDir{direction.head<2>().normalized()};
  /// The innovation: the residual against the line, with its gradient
  const double offset{residual(point, measDir)};
  const Vector4 grad{positionGradient(measDir, point.z())};
  /// The covariance along the gradient, over the variance of the residual: the gain
  const Vector4 covRow{m_covariance * grad};
  const double residualVar{grad.dot(covRow) + variance};
  m_parameters += covRow * (offset / residualVar);
  m_covariance -= covRow * covRow.transpose() / residualVar;
  return square(offset) / residualVar;
}

inline std::optional<LinearFit3D> 
LinearFit3D::transformed(const Transform3& toFrame) const {
  constexpr auto ix0{toUnderlying(ParIndex::x0)};
  constexpr auto iy0{toUnderlying(ParIndex::y0)};
  constexpr auto iAlpha{toUnderlying(ParIndex::phi)};
  constexpr auto iBeta{toUnderlying(ParIndex::theta)};
  const SquareMatrix3 rotation{toFrame.linear()};
  /// The line in the other frame: a point (the old one at z = 0) and the direction with
  /// unit depth in the old frame, (tanAlpha, tanBeta, 1)
  const Vector2 inter{intercepts()};
  const Vector2 slope{slopes()};
  const Vector3 point{toFrame.translation() +
      rotation * Vector3{inter.x(), inter.y(), 0.}};
  const Vector3 newDir{
      rotation * Vector3{slope.x(), slope.y(), 1.}};
  /// We check that the new direction has a non-zero depth
  const double g0{rotation(2, 0)};
  const double g1{rotation(2, 1)};
  const double varZ{square(g0) * m_covariance(iAlpha, iAlpha) +
                    2. * g0 * g1 * m_covariance(iAlpha, iBeta) +
                    square(g1) * m_covariance(iBeta, iBeta)};
  if (square(newDir.z()) <= varZ) {
    return std::nullopt;
  }
  /// Its slopes in the other frame, and its point at z = 0 there
  const Vector3 newTangents{newDir / newDir.z()};
  const Vector3 newPoint{point - point.z() * newTangents};
  /// The same fit (chi2, measurements)
  LinearFit3D result{*this};
  result.m_parameters[ix0] = newPoint.x();
  result.m_parameters[iy0] = newPoint.y();
  result.m_parameters[iAlpha] = newTangents.x();
  result.m_parameters[iBeta] = newTangents.y();
  /// Jacobian of the new intercepts and slopes in the old ones: a change dP of the point and
  /// dD of the direction moves the tangents by (dD - T dD_z) / D_z and the point at z = 0
  /// by dP - dP_z T - P_z dT
  Cov_t jacobian{Cov_t::Zero()};
  auto column = [&](const std::size_t k, const Vector3& dPoint, const Vector3& dDir) {
    const Vector3 dTangents{(dDir - newTangents * dDir.z()) / newDir.z()};
    const Vector3 dNewPoint{dPoint - dPoint.z() * newTangents - point.z() * dTangents};
    jacobian(ix0, k) = dNewPoint.x();
    jacobian(iy0, k) = dNewPoint.y();
    jacobian(iAlpha, k) = dTangents.x();
    jacobian(iBeta, k) = dTangents.y();
  };
  column(ix0, rotation.col(0), Vector3::Zero());
  column(iy0, rotation.col(1), Vector3::Zero());
  column(iAlpha, Vector3::Zero(), rotation.col(0));
  column(iBeta, Vector3::Zero(), rotation.col(1));
  result.m_covariance = jacobian * m_covariance * jacobian.transpose();
  return result;
}

inline void 
LinearFit3D::addDeviation(const AxisDirection axis, 
                          const double position,
                          const double slope, 
                          const double zRef) {
  assert(axis == AxisDirection::AxisX || axis == AxisDirection::AxisY);
  const bool isX{axis == AxisDirection::AxisX};
  const auto iv{toUnderlying(isX ? ParIndex::x0 : ParIndex::y0)};
  const auto is{toUnderlying(isX ? ParIndex::phi : ParIndex::theta)};
  /// In (position at zRef, slope), fully correlated; moved to the intercept at z = 0
  /// (value at z = 0 = value at zRef - zRef slope)
  const Vector2 deviation{position - zRef * slope, slope};
  const SquareMatrix2 added{deviation * deviation.transpose()};
  m_covariance(iv, iv) += added(0, 0);
  m_covariance(iv, is) += added(0, 1);
  m_covariance(is, iv) += added(1, 0);
  m_covariance(is, is) += added(1, 1);
}

inline Vector4 
LinearFit3D::positionGradient(const Vector2& direction, 
                            const double z) {
  /// Each slope in the slot of its angle
  Vector4 row{};
  row[toUnderlying(ParIndex::x0)] = direction.x();
  row[toUnderlying(ParIndex::y0)] = direction.y();
  row[toUnderlying(ParIndex::phi)] = direction.x() * z;
  row[toUnderlying(ParIndex::theta)] = direction.y() * z;
  return row;
}

inline void 
LinearFit3D::print(std::ostream& ostr) const {
  /// Each parameter with its uncertainty, the angles in degrees
  auto par = [&](const ParIndex idx) {
    const auto i{toUnderlying(idx)};
    return std::pair{m_parameters[i], std::sqrt(m_covariance(i, i))};
  };
  const auto [x0, sigmaX0] = par(ParIndex::x0);
  const auto [y0, sigmaY0] = par(ParIndex::y0);
  const auto [tanAlpha, sigmaTanAlpha] = par(ParIndex::phi);
  const auto [tanBeta, sigmaTanBeta] = par(ParIndex::theta);
  ostr << std::format("x0: {:.2f} +- {:.2f}, y0: {:.2f} +- {:.2f}, "
                      "tanAlpha: {:.4f} +- {:.4f}, tanBeta: {:.4f} +- {:.4f}, "
                      "chi2: {:.2f}, nDof: {}",
                      x0, sigmaX0, y0, sigmaY0, tanAlpha, sigmaTanAlpha,
                      tanBeta, sigmaTanBeta, chi2(), nDof());
}

inline void 
LineMoments3D::add(const Vector3& point, 
                   const Vector3& direction,
                   const double variance) {
  const Vector2 measDir{direction.head<2>().normalized()};
  const Vector4 grad{LinearFit3D::positionGradient(measDir, point.z())};
  const double measured{measDir.dot(point.head<2>())};
   /// Accumulate the information matrix and vector, and the weighted squares.
  m_information += grad * grad.transpose() / variance;
  m_informationVec += grad * (measured / variance);
  m_weightedSquares += square(measured) / variance;
  ++m_nRows;
}

inline std::optional<LinearFit3D> 
LineMoments3D::fit() const {
  LinearFit3D fit{};
  bool invertible{false};
  m_information.computeInverseWithCheck(fit.m_covariance, 
                                        invertible);
  if (!invertible) {
    return std::nullopt;
  }
  fit.m_parameters = fit.m_covariance * m_informationVec;
  /// The chi2 of the returned line: sum (y - g.p)^2 / V = weightedSquares - 
  /// 2 informationVec.p + p.information.p. Exact for the returned parameters: 
  /// the error of the solve enters at second order.
  const Vector4& pars{fit.m_parameters};
  const double chi2{m_weightedSquares - 
                    2. * m_informationVec.dot(pars) + 
                    pars.dot(m_information * pars)};
  fit.m_chi2 = std::max(0., chi2);
  fit.m_nMeasurements = m_nRows;
  return fit;
}

template <std::size_t N>
double LineMoments3D::differenceChi2(const LinearFit3D& a, 
                                     const LinearFit3D& b,
                                     const std::array<LinearFit3D::ParIndex, N>& pars) const {
  /// The parameters as indices
  std::array<std::size_t, N> idx{};
  std::ranges::transform(pars, idx.begin(),
    [](const LinearFit3D::ParIndex par) { return toUnderlying(par); 
  });
  /// The covariance of the difference: C_a + C_b - C_a M C_b - (C_a M C_b)^T, 
  /// with M the information matrix of the shared measurements
  const SquareMatrix<4> cross{a.covariance() * m_information * b.covariance()};
  const SquareMatrix<4> diffCov{a.covariance() + b.covariance() - 
                                cross - cross.transpose()};
  SquareMatrix<N> inverse{};
  bool invertible{false};
  diffCov(idx, idx).computeInverseWithCheck(inverse, invertible);
  if (!invertible) {
    return 0.;
  }
  const Vector<N> delta{a.parameters()(idx) - b.parameters()(idx)};
  return delta.dot(inverse * delta);
}

template <CompositeSpacePoint SpacePoint_t>
std::pair<Vector2, double> 
  measurementRow(const SpacePoint_t& spacePoint,
                 const CompSpacePointAuxiliaries::ResidualIdx idx,
                 const Vector2& slopes) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const Vector3 lineDir{slopes.x(), slopes.y(), 1.};
  double variance{spacePoint.covariance()[toUnderlying(idx)]};
  Vector2 row{};
  if (spacePoint.isStraw() && idx == ResIdx::bending) {
    /// The 3D distance from the wire: along the normal to wire and line
    const Vector3 normal{spacePoint.sensorDirection().cross(lineDir).normalized()};
    row = normal.template head<2>();
    variance += square(spacePoint.driftRadius());
  } else {
    /// Across the strip (or the second strip of a 2D hit, or along a twin's
    /// wire), at the line's crossing with the sensor's plane
    const Vector3& planeNormal{spacePoint.planeNormal()};
    const Vector3& strip{idx == ResIdx::nonBending && spacePoint.measuresLoc1()
                                ? spacePoint.toNextSensor()
                                : spacePoint.sensorDirection()};
    const Vector3 measured{planeNormal.cross(strip)};
    row = (measured - planeNormal * measured.dot(lineDir) / planeNormal.dot(lineDir))
              .template head<2>();
  }
  const double norm{row.norm()};
  return {row / norm, variance / square(norm)};
}

template <CompositeSpacePoint SpacePoint_t>
double bendingSpreadBound(const SpacePoint_t& spacePoint) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  assert(spacePoint.measuresLoc1());
  const auto& cov{spacePoint.covariance()};
  const Vector3& dir{spacePoint.sensorDirection()};
  if (spacePoint.isStraw()) {
    return (cov[toUnderlying(ResIdx::bending)] + square(spacePoint.driftRadius())) /
           square(dir.x());
  }
  return cov[toUnderlying(ResIdx::bending)] +
         square(dir.y()) * cov[toUnderlying(ResIdx::nonBending)];
}

template <typename Fit_t, CompositeSpacePoint SpacePoint_t>
  requires std::same_as<Fit_t, LineMoments3D> || 
           std::same_as<Fit_t, LinearFit3D>
void addHitToFit(Fit_t& fit,
                 const SpacePoint_t& spacePoint,
                 const Vector2& slopes) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const Vector3& position{spacePoint.localPosition()};
  for (const ResIdx idx : {ResIdx::bending, ResIdx::nonBending}) {
    if (!measures(spacePoint, idx)) {
      continue;
    }
    const auto [direction, variance] = measurementRow(spacePoint, idx, slopes);
    fit.add(position, Vector3{direction.x(), direction.y(), 0.}, variance);
  }
}

template <CompositeSpacePoint SpacePoint_t>
bool crossesSensor(const LinearFit3D& line, 
                   const SpacePoint_t& spacePoint, 
                   const double nSigma) {
  /// A hit measuring both directions has no unmeasured direction
  assert(spacePoint.measuresLoc0() != spacePoint.measuresLoc1());
  const Vector3& hitPos{spacePoint.localPosition()};
  const Vector2 slopes{line.slopes()};
  const Vector3 lineDir{slopes.x(), slopes.y(), 1.};
  /// The position along the sensor of the line's crossing with its plane: moving
  /// the line by v at the hit's depth moves it by <alongRow, v>
  const Vector3& sensor{spacePoint.sensorDirection()};
  const Vector3& planeNormal{spacePoint.planeNormal()};
  const Vector2 alongRow{(sensor - 
                         planeNormal * sensor.dot(lineDir) / planeNormal.dot(lineDir))
                         .template head<2>()};
  const double offset{alongRow.dot(
                      (line.position(hitPos.z()) - hitPos).template head<2>())};
  const double lineVar{line.covariance(alongRow, hitPos.z())};
  /// The half-length: the hit's covariance along the sensor, (half length)^2
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const ResIdx nonMeasured{spacePoint.measuresLoc1() ? ResIdx::nonBending 
                                                     : ResIdx::bending};
  const double halfLength{std::sqrt(spacePoint.covariance()[toUnderlying(nonMeasured)])};
  return std::abs(offset) <= halfLength + nSigma * std::sqrt(lineVar);
}

inline double HitResidual::chi2() const {
  return residual.dot(covariance.inverse() * residual);
}

template <CompositeSpacePoint SpacePoint_t>
HitResidual residual(const LinearFit3D& line, 
                     const SpacePoint_t& spacePoint) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const Vector3& hitPos{spacePoint.localPosition()};
  const Vector2 slopes{line.slopes()};
  HitResidual result{};
  /// The measured directions, indexed by component
  std::array<Vector2, 2> measDirs{};
  std::size_t measIdx{0u};
  for (const ResIdx idx : {ResIdx::bending, ResIdx::nonBending}) {
    if (!measures(spacePoint, idx)) {
      continue;
    }
    measIdx = toUnderlying(idx);
    const auto [direction, variance] = measurementRow(spacePoint, idx, slopes);
    measDirs[measIdx] = direction;
    result.residual[measIdx] = line.residual(hitPos, direction);
    /// Add the hit's covariance
    result.covariance(measIdx, measIdx) = variance;
    ++result.nDof;
  }
  /// Add the line's covariance
  if (result.nDof == 2u) {
    result.covariance += 
        line.covariance(measDirs[0], measDirs[1], hitPos.z());
  } else {
    result.covariance(measIdx, measIdx) += 
        line.covariance(measDirs[measIdx], hitPos.z());
  }
  return result;
}

}  // namespace Acts::Experimental::detail::v2
