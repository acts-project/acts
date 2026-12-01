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
  return makeDirectionFromPhiTheta(parameters[toUnderlying(ParIndex::phi)],
                                   parameters[toUnderlying(ParIndex::theta)]);
}

inline Vector3 LinearFit3D::position(const double z) const {
  const Vector3 dir{direction()};
  return Vector3{parameters[toUnderlying(ParIndex::x0)],
                 parameters[toUnderlying(ParIndex::y0)], 
                 0.} + (z / dir.z()) * dir;
}

inline LinearFit3D::Cov_t LinearFit3D::slopesCovariance() const {
  const Cov_t jacobian{Line_t::lineToSlopesJacobian(parameters)};
  return jacobian * covariance * jacobian.transpose();
}

inline void LinearFit3D::print(std::ostream& ostr) const {
  /// Each parameter with its uncertainty, the angles in degrees
  auto par = [&](const ParIndex idx) {
    const auto i{toUnderlying(idx)};
    return std::pair{parameters[i], std::sqrt(covariance(i, i))};
  };
  const auto [x0, sigmaX0] = par(ParIndex::x0);
  const auto [y0, sigmaY0] = par(ParIndex::y0);
  const auto [theta, sigmaTheta] = par(ParIndex::theta);
  const auto [phi, sigmaPhi] = par(ParIndex::phi);
  ostr << std::format("x0: {:.2f} +- {:.2f}, y0: {:.2f} +- {:.2f}, "
                      "theta: {:.3f} +- {:.3f}, phi: {:.3f} +- {:.3f}",
                      x0, sigmaX0, y0, sigmaY0, inDeg(theta), 
                      inDeg(sigmaTheta), inDeg(phi), inDeg(sigmaPhi));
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

inline std::optional<LinearFit3D> LineMoments3D::fit() const {
  using ParIndex = LinearFit3D::ParIndex;
  LinearFit3D::Cov_t covSlopes{};
  bool invertible{false};
  m_a.computeInverseWithCheck(covSlopes, invertible);
  if (!invertible) {
    return std::nullopt;
  }
  /// The intercepts and slopes, each slope in the slot of its angle
  const Vector4 slopes{covSlopes * m_b};
  const double tanAlpha{slopes[toUnderlying(ParIndex::phi)]};
  const double tanBeta{slopes[toUnderlying(ParIndex::theta)]};
  /// Along the depth axis phi is not defined
  if (square(tanAlpha) + square(tanBeta) < s_epsilon) {
    return std::nullopt;
  }
  const Vector3 dir{makeDirectionFromAxisTangents(tanAlpha, tanBeta)};
  LinearFit3D fit{};
  fit.parameters[toUnderlying(ParIndex::x0)] = slopes[toUnderlying(ParIndex::x0)];
  fit.parameters[toUnderlying(ParIndex::y0)] = slopes[toUnderlying(ParIndex::y0)];
  fit.parameters[toUnderlying(ParIndex::theta)] = VectorHelpers::theta(dir);
  fit.parameters[toUnderlying(ParIndex::phi)] = VectorHelpers::phi(dir);
  const LinearFit3D::Cov_t jacobian{LinearFit3D::Line_t::slopesToLineJacobian(fit.parameters)};
  fit.covariance = jacobian * covSlopes * jacobian.transpose();
  return fit;
}
}  // namespace Acts::Experimental::detail::v2
