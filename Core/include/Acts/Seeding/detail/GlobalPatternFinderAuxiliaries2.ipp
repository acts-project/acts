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
#include "Acts/Surfaces/detail/LineHelper.hpp"
#include "Acts/Surfaces/detail/PlanarHelper.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/StringHelpers.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"
#include "Acts/Utilities/UnitVectors.hpp"

#include <format>

namespace Acts::Experimental::detail::v2 {

/// Convert an angle to degrees (for printouts)
constexpr double inDeg(double angle) {
  return angle / UnitConstants::degree;
}

template <CompositeSpacePoint SpacePoint_t>
double bendingVariance(const SpacePoint_t& spacePoint) {
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const double var{spacePoint.covariance()[toUnderlying(ResIdx::bending)]};
  return spacePoint.isStraw() ? var + square(spacePoint.driftRadius()) 
                              : var;
}

inline double LinearFit::operator()(const double u) const {
  return point.y() + slope * (u - point.x());
}

inline double LinearFit::variance(const double u) const {
  return varIntercept + square(u - point.x()) * varSlope;
}

inline void LineMoments::add(const Vector2& point, 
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

inline std::optional<LinearFit> LineMoments::fitLinear() const {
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
  LinearFit fit{};
  fit.point = m_ref + Vector2{cu, cv};
  fit.slope = muv / muu;
  fit.varIntercept = 1. / m_w;
  fit.varSlope = 1. / muu;
  return fit;
}

inline Vector3 LinearFit3D::direction() const {
  return makeDirectionFromAxisTangents(parameters[toUnderlying(ParIndex::phi)],
                                       parameters[toUnderlying(ParIndex::theta)]);
}

inline Vector3 LinearFit3D::position(const double z) const {
  return Vector3{parameters[toUnderlying(ParIndex::x0)] +
                    z * parameters[toUnderlying(ParIndex::phi)],
                 parameters[toUnderlying(ParIndex::y0)] + 
                    z * parameters[toUnderlying(ParIndex::theta)],
                 z};
}

inline std::optional<LinearFit3D> LinearFit3D::transformed(const Transform3& toFrame) const {
  constexpr auto ix0{toUnderlying(ParIndex::x0)};
  constexpr auto iy0{toUnderlying(ParIndex::y0)};
  constexpr auto iAlpha{toUnderlying(ParIndex::phi)};
  constexpr auto iBeta{toUnderlying(ParIndex::theta)};
  const SquareMatrix3 rotation{toFrame.linear()};
  /// The line in the other frame: a point (the old one at z = 0) and the direction with
  /// unit depth in the old frame, (tanAlpha, tanBeta, 1)
  const Vector3 point{rotation * Vector3{parameters[ix0], parameters[iy0], 0.} +
                      toFrame.translation()};
  const Vector3 newDir{rotation * Vector3{parameters[iAlpha], parameters[iBeta], 1.}};
  if (std::abs(newDir.z()) < s_epsilon) {
    return std::nullopt;
  }
  /// Its slopes in the other frame, and its point at z = 0 there
  const Vector3 newTangents{newDir / newDir.z()};
  const Vector3 newPoint{point - point.z() * newTangents};
  LinearFit3D result{};
  result.parameters[ix0] = newPoint.x();
  result.parameters[iy0] = newPoint.y();
  result.parameters[iAlpha] = newTangents.x();
  result.parameters[iBeta] = newTangents.y();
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
  result.covariance = jacobian * covariance * jacobian.transpose();
  return result;
}

inline void LinearFit3D::print(std::ostream& ostr) const {
  /// Each parameter with its uncertainty, the angles in degrees
  auto par = [&](const ParIndex idx) {
    const auto i{toUnderlying(idx)};
    return std::pair{parameters[i], std::sqrt(covariance(i, i))};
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

inline void LineMoments3D::add(const Vector3& position, const Vector3& direction,
                               const double variance) {
  using ParIndex = LinearFit3D::ParIndex;
  /// Normalised measurement direction in the x-y plane
  const Vector2 m{direction.head<2>().normalized()};
  /// The line at depth z, (x0 + tanAlpha z, y0 + tanBeta z), seen along m: 
  /// each slope in the slot of its angle.
  Vector4 row{};
  row[toUnderlying(ParIndex::x0)] = m.x();
  row[toUnderlying(ParIndex::y0)] = m.y();
  row[toUnderlying(ParIndex::phi)] = m.x() * position.z();
  row[toUnderlying(ParIndex::theta)] = m.y() * position.z();
  /// Accumulate the weighted normal matrix and right-hand side
  m_a += row * row.transpose() / variance;
  m_b += row * (m.dot(position.head<2>()) / variance);
}

inline void LineMoments3D::addLine(const LinearFit3D& line) {
  const LinearFit3D::Cov_t information{line.covariance.inverse()};
  m_a += information;
  m_b += information * line.parameters;
}

inline std::optional<LinearFit3D> LineMoments3D::fit() const {
  LinearFit3D fit{};
  bool invertible{false};
  m_a.computeInverseWithCheck(fit.covariance, invertible);
  if (!invertible) {
    return std::nullopt;
  }
  fit.parameters = fit.covariance * m_b;
  return fit;
}

inline double HitResidual::chi2() const {
  return residual.dot(covariance.inverse() * residual);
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
  /// The line's variance: we compute first the derivative of the line 
  /// position along the sensor: (x0 + tanAlpha z) * Sx + (y0 + tanBeta z) * Sy
  using ParIndex = LinearFit3D::ParIndex;
  Vector4 gradient{Vector4::Zero()};
  gradient[toUnderlying(ParIndex::x0)] = sensor.x();
  gradient[toUnderlying(ParIndex::y0)] = sensor.y();
  gradient[toUnderlying(ParIndex::phi)] = sensor.x() * z;
  gradient[toUnderlying(ParIndex::theta)] = sensor.y() * z;
  const double lineVar{gradient.dot(line.covariance * gradient)};
  /// The half-length: the hit's covariance along the sensor, (half length)^2
  using ResIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const ResIdx nonMeasured{spacePoint.measuresLoc1() ? ResIdx::nonBending 
                                                     : ResIdx::bending};
  const double halfLength{std::sqrt(spacePoint.covariance()[toUnderlying(nonMeasured)])};
  return std::abs(offset) <= halfLength + nSigma * std::sqrt(lineVar);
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
  const Vector2 slopes{line.parameters[toUnderlying(ParIndex::phi)],
                       line.parameters[toUnderlying(ParIndex::theta)]};
  HitResidual result{};
  /// Jacobian of the residuals in the line's intercepts and slopes: the line's position at
  /// depth z, (x0 + tanAlpha z, y0 + tanBeta z), seen along the measured direction.
  /// A component the hit does not measure keeps a zero row.
  using Jacobian_t = Eigen::Matrix<double, 2, LinearFit3D::Line_t::s_nPars>;
  Jacobian_t jacobian{Jacobian_t::Zero()};
  auto measure = [&](const ResIdx idx) -> Vector2 {
    const auto i{toUnderlying(idx)};
    const Vector3& sensorDir{(idx == ResIdx::bending || !spacePoint.measuresLoc1()) 
      ? spacePoint.sensorDirection() :  spacePoint.toNextSensor()};
    const Vector2 measDir{Vector3::UnitZ().cross(sensorDir).template head<2>()
                          .normalized()};
    result.residual[i] = measDir.dot(offset);
    jacobian(i, toUnderlying(ParIndex::x0)) = measDir.x();
    jacobian(i, toUnderlying(ParIndex::y0)) = measDir.y();
    jacobian(i, toUnderlying(ParIndex::phi)) = measDir.x() * z;
    jacobian(i, toUnderlying(ParIndex::theta)) = measDir.y() * z;
    ++result.nDof;
    return measDir;
  };
  if (spacePoint.measuresLoc1()) {
    const Vector2 measDir{measure(ResIdx::bending)};
    /// A straw is a disc: seen at fixed depth, its variance grows with the line's slope
    /// along the measured direction
    constexpr auto i{toUnderlying(ResIdx::bending)};
    result.covariance(i, i) = bendingVariance(spacePoint) *
                              (spacePoint.isStraw() ? 1. + square(measDir.dot(slopes)) : 1.);
  }
  if (spacePoint.measuresLoc0()) {
    measure(ResIdx::nonBending);
    constexpr auto i{toUnderlying(ResIdx::nonBending)};
    result.covariance(i, i) = spacePoint.covariance()[i];
  }
  /// The line's uncertainty on the measured components (and their correlation)
  result.covariance += jacobian * line.covariance * jacobian.transpose();
  return result;
}

}  // namespace Acts::Experimental::detail::v2
