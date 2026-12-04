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
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/UnitVectors.hpp"

#include <format>

namespace Acts::Experimental::detail::v2 {

/// Convert an angle to degrees (for printouts)
constexpr double inDeg(double angle) {
  return angle / UnitConstants::degree;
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

inline LinearFit2D 
makeLine2D(const CompositeSpacePointLineSeeder::TwoCircleTangentPars& pars) {
  /// d tan(theta) / d theta = 1 + tan^2(theta)
  const double slope{std::tan(pars.theta)};
  const double dSlope{1. + square(slope)};
  const double varSlope{square(pars.dTheta * dSlope)};
  const double cov{pars.covThetaY0 * dSlope};
  /// Stored at the point where the intercept
  /// and the slope are uncorrelated
  const double u0{-cov / varSlope};
  
  LinearFit2D line{};
  line.point = Vector2{u0, pars.y0 + slope * u0};
  line.slope = slope;
  line.varIntercept = square(pars.dY0) - square(cov) / varSlope;
  line.varSlope = varSlope;
  return line;
}

template <CompositeSpacePoint SpacePoint_t>
SpacePoint2D makeSpacePoint2D(const SpacePoint_t& spacePoint) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  assert(spacePoint.measuresLoc1());
  SpacePoint2D hit{};
  hit.z = spacePoint.localPosition().z();
  hit.y = spacePoint.localPosition().y();
  const double bendCov{
    spacePoint.covariance()[toUnderlying(ResIdx::bending)]};
  if (spacePoint.isStraw()) {
    hit.driftR = spacePoint.driftRadius();
    hit.sigmaSq = bendCov;
  } else {
    if (spacePoint.measuresLoc0()) {
      hit.sigmaSq = bendCov;
    } else {
      const Vector2 n{measuredDirection(spacePoint, ResIdx::bending)};
      hit.sigmaSq =  bendCov / square(n.y()) + square(n.x()) * 
        spacePoint.covariance()[toUnderlying(ResIdx::nonBending)];
    }
  }
  return hit;
}

inline double 
pullSq2D(const LinearFit2D& line, 
         const SpacePoint2D& hit) {
  const double deltaY{hit.y - line(hit.z)};
  const double lineVar{line.variance(hit.z)};
  if (!hit.isStraw()) {
    return square(deltaY) / (hit.sigmaSq + lineVar);
  }
  const double cosInvSq{1. + square(line.slope)};
  const double residual{
    std::abs(deltaY) / std::sqrt(cosInvSq) - *hit.driftR};
  return square(residual) / 
            (hit.sigmaSq + lineVar / cosInvSq);
}

inline
BeamspotStraw::BeamspotStraw(const BeamspotInfo& beamSpot,
                             const Transform3& toLocal,
                             const double bendingDeviation,
                             const Vector2& slopes,
                             const double extentNSigma)
    : m_position{toLocal * beamSpot.position}, 
      m_axis{(toLocal.linear() * beamSpot.direction).normalized()},
      m_slopes{slopes},
      m_beamHalfLength{std::hypot(extentNSigma * beamSpot.length, bendingDeviation)} {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  /// The shift of the line in this plane per unit move along the beam (the same as
  /// moving it back along itself until its z is unchanged): its direction is the
  /// apparent wire, its norm scales the extents along the beam into this plane
  /// (a line parallel to the axis, which never occurs for a muon, takes the axis')
  Vector2 beamShift{m_axis.head<2>() - m_axis.z() * slopes};
  if (beamShift.norm() < s_epsilon) {
    beamShift = m_axis.head<2>().norm() > s_epsilon ? Vector2{m_axis.head<2>()} 
                                                  : Vector2::UnitX();
  }
  /// The apparent wire's unit direction, in the plane, and across it
  const Vector2 wireDir{beamShift.normalized()};
  m_direction = Vector3{wireDir.x(), wireDir.y(), 0.};
  m_toNext = m_normal.cross(m_direction);
  /// The beam spot seen in this plane along the line: a Gaussian of covariance
  /// radius^2 (1 + s s^T - u u^T) + length^2 u u^T (s the slopes, u the shift)
  const double radiusSq{square(beamSpot.radius)};
  const double slopeAlongWire{wireDir.dot(slopes)};
  /// Along the wire: the radius (all of it in the endcap, times tanBeta in 
  /// the barrel) and the length
  const double alongVariance{
      radiusSq * (1. + square(slopeAlongWire) - beamShift.squaredNorm()) +
      square(beamSpot.length) * beamShift.squaredNorm()};
  /// Along: nSigma of the beam spot and the largest bending displacement, a bound
  m_covariance[toUnderlying(ResIdx::nonBending)] =
      square(extentNSigma) * alongVariance + 
      square(bendingDeviation) * beamShift.squaredNorm();
  /// Across: the across variance divided by the slope factor of measuredVariance, 
  /// i.e. the radius
  m_covariance[toUnderlying(ResIdx::bending)] = radiusSq;
}

inline bool
BeamspotStraw::isCrossedBy(const LinearFit2D& line, 
                           const double lineNSigma) const {
  return std::abs(line(m_position.z()) - m_position.y()) <= 
            bendingHalfWidth(line, lineNSigma);
}

inline std::pair<double, double>
BeamspotStraw::pairWindow(const SpacePoint2D& hit, 
                          const double z,
                          const double maxSigma, 
                          const double lineNSigma) const {
  /// The line from the beam spot through the hit, with the uncertainty at the beam
  /// spot's depth of the line through the two hits
  const double t{(m_position.z() - hit.z) / (z - hit.z)};
  LinearFit2D toHit{};
  toHit.point = Vector2{m_position.z(), m_position.y()};
  toHit.slope = (hit.y - m_position.y()) / (hit.z - m_position.z());
  toHit.varIntercept = hit.discVariance() * square(1. - t) + square(maxSigma * t);
  /// The half-width of the region for that line
  const double halfWidth{bendingHalfWidth(toHit, lineNSigma)};
  /// Distance in local z from the beamspot to the hit
  const double depth{std::abs(m_position.z() - hit.z)};
  /// The region grows by growth d: the derivative of its part along the beam,
  /// m_beamHalfLength |axis_y - axis_z slope|, with respect to the slope
  const double growth{-m_beamHalfLength * m_axis.z() *
                      std::copysign(1., m_axis.y() - m_axis.z() * toHit.slope)};
  /// The slopes of the lines that pass within it, depth |d| <= halfWidth + growth d
  /// (depth > growth for a muon: the beam's half-length is shorter than the lever arm)
  const double slopeLow{toHit.slope - halfWidth / (depth + growth)};
  const double slopeHigh{toHit.slope + halfWidth / std::max(depth - growth, s_epsilon)};
  /// The window of the second hit: the y of those lines at its depth
  const double yLow{hit.y + slopeLow * (z - hit.z)};
  const double yHigh{hit.y + slopeHigh * (z - hit.z)};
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

inline Vector3 
LinearFit3D::direction() const {
  return makeDirectionFromAxisTangents(
    m_parameters[toUnderlying(ParIndex::phi)],
    m_parameters[toUnderlying(ParIndex::theta)]);
}

inline Vector3 
LinearFit3D::position(const double z) const {
  return Vector3{
    m_parameters[toUnderlying(ParIndex::x0)] +
          z * m_parameters[toUnderlying(ParIndex::phi)],
    m_parameters[toUnderlying(ParIndex::y0)] + 
          z * m_parameters[toUnderlying(ParIndex::theta)],
    z};
}

inline double 
LinearFit3D::covariance(const AxisDirection axis, 
                        const double z) const {
  assert(axis == AxisDirection::AxisX || 
         axis == AxisDirection::AxisY);
  const bool isX{axis == AxisDirection::AxisX};
  /// The position at depth z, value + slope z, is linear in the parameters
  const auto v{toUnderlying(isX ? ParIndex::x0 : ParIndex::y0)};
  const auto t{toUnderlying(isX ? ParIndex::phi : ParIndex::theta)};
  return m_covariance(v, v) + 2. * z * m_covariance(v, t) + 
         square(z) * m_covariance(t, t);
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

inline void 
LinearFit3D::add(const Vector3& point, 
                 const Vector3& direction,
                 const double variance) {
  const Vector3 offset{point - position(point.z())};
  const Vector2 measDir{direction.head<2>().normalized()};
  const Vector4 grad{positionGradient(measDir, point.z())};
  const double residual{measDir.dot(offset.head<2>())};
  /// The covariance along the gradient, over the variance of the residual: the gain
  const Vector4 covRow{m_covariance * grad};
  const double residualVar{grad.dot(covRow) + variance};
  m_parameters += covRow * (residual / residualVar);
  m_covariance -= covRow * covRow.transpose() / residualVar;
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
  const Vector3 point{toFrame.translation() +
      rotation * Vector3{m_parameters[ix0], m_parameters[iy0], 0.}};
  const Vector3 newDir{
      rotation * Vector3{m_parameters[iAlpha], m_parameters[iBeta], 1.}};
  if (std::abs(newDir.z()) < s_epsilon) {
    return std::nullopt;
  }
  /// Its slopes in the other frame, and its point at z = 0 there
  const Vector3 newTangents{newDir / newDir.z()};
  const Vector3 newPoint{point - point.z() * newTangents};
  LinearFit3D result{};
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
                      "tanAlpha: {:.4f} +- {:.4f}, tanBeta: {:.4f} +- {:.4f}",
                      x0, sigmaX0, y0, sigmaY0, tanAlpha, sigmaTanAlpha,
                      tanBeta, sigmaTanBeta);
}

inline void 
LineMoments3D::add(const Vector3& point, 
                   const Vector3& direction,
                   const double variance) {
  const Vector2 measDir{direction.head<2>().normalized()};
  const Vector4 grad{LinearFit3D::positionGradient(measDir, point.z())};
  /// Accumulate the weighted normal matrix and right-hand side
  m_a += grad * grad.transpose() / variance;
  m_b += grad * (measDir.dot(point.head<2>()) / variance);
}

inline std::optional<LinearFit3D> 
LineMoments3D::fit() const {
  LinearFit3D fit{};
  bool invertible{false};
  m_a.computeInverseWithCheck(fit.m_covariance, 
                              invertible);
  if (!invertible) {
    return std::nullopt;
  }
  fit.m_parameters = fit.m_covariance * m_b;
  return fit;
}

template <CompositeSpacePoint SpacePoint_t>
Vector2 measuredDirection(const SpacePoint_t& spacePoint,
                          const CompSpacePointAuxiliaries::ResidualIdx idx) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const Vector3& alongSensor{idx == ResIdx::nonBending && spacePoint.measuresLoc1()
                                 ? spacePoint.toNextSensor()
                                 : spacePoint.sensorDirection()};
  return Vector3::UnitZ().cross(alongSensor).template head<2>().normalized();
}

template <CompositeSpacePoint SpacePoint_t>
double measuredVariance(const SpacePoint_t& spacePoint,
                        const CompSpacePointAuxiliaries::ResidualIdx idx,
                        const Vector2& slopes) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const double variance{spacePoint.covariance()[toUnderlying(idx)]};
  if (idx == ResIdx::nonBending || !spacePoint.isStraw()) {
    return variance;
  }
  /// A straw is a disc: seen at fixed depth, its variance grows with
  /// the line's slope across the wire
  const double slope{measuredDirection(spacePoint, idx).dot(slopes)};
  return (variance + square(spacePoint.driftRadius())) * (1. + square(slope));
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
    const Vector2 direction{measuredDirection(spacePoint, idx)};
    fit.add(position, Vector3{direction.x(), direction.y(), 0.},
            measuredVariance(spacePoint, idx, slopes));
  }
}

template <CompositeSpacePoint SpacePoint_t>
bool crossesSensor(const LinearFit3D& line, 
                   const SpacePoint_t& spacePoint, 
                   const double nSigma) {
  /// A hit measuring both directions has no unmeasured direction
  assert(spacePoint.measuresLoc0() != spacePoint.measuresLoc1());
  const Vector3& position{spacePoint.localPosition()};
  const double z{position.z()};
  /// The unmeasured direction: along the sensor, in its plane
  const Vector2 sensor{spacePoint.sensorDirection().template head<2>()
                       .normalized()};
  const double offset{sensor.dot(
                      (line.position(z) - position).template head<2>())};
  const double lineVar{line.covariance(sensor, z)};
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
  using ParIndex = LinearFit3D::ParIndex;
  const Vector3& position{spacePoint.localPosition()};
  const double z{position.z()};
  /// The line at the depth of the hit, and its slopes
  const Vector2 offset{(position - line.position(z)).head<2>()};
  const Vector2 slopes{line.parameters()[toUnderlying(ParIndex::phi)],
                       line.parameters()[toUnderlying(ParIndex::theta)]};
  HitResidual result{};
  /// The measured directions, indexed by component
  std::array<Vector2, 2> measDirs{};
  std::size_t measIdx{0u};
  for (const ResIdx idx : {ResIdx::bending, ResIdx::nonBending}) {
    if (!measures(spacePoint, idx)) {
      continue;
    }
    measIdx = toUnderlying(idx);
    measDirs[measIdx] = measuredDirection(spacePoint, idx);
    result.residual[measIdx] = measDirs[measIdx].dot(offset);
    /// Add the hit's covariance
    result.covariance(measIdx, measIdx) = 
        measuredVariance(spacePoint, idx, slopes);
    ++result.nDof;
  }
  /// Add the line's covariance
  if (result.nDof == 2u) {
    result.covariance += 
        line.covariance(measDirs[0], measDirs[1], z);
  } else {
    result.covariance(measIdx, measIdx) += 
        line.covariance(measDirs[measIdx], z);
  }
  return result;
}

}  // namespace Acts::Experimental::detail::v2
