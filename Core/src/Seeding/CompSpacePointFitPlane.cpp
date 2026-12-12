// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/detail/CompSpacePointFitPlane.hpp"

#include "Acts/Definitions/Tolerance.hpp"
#include "Acts/Utilities/Enumerate.hpp"
#include "Acts/Utilities/Helpers.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"
#include "Acts/Surfaces/detail/PlanarHelper.hpp"

#include <array>
#include <cassert>
#include <cmath>

namespace Acts::Experimental::detail {

namespace {
/// Covariance of the plane's (y0, theta)
SquareMatrix<2> planeCov(const FitPlane& fit) {
  return SquareMatrix<2>{{square(fit.dY0), fit.covY0Theta},
                         {fit.covY0Theta, square(fit.dTheta)}};
}
} // namespace

std::pair<Vector3, Vector3> 
    FitPlane::makeLine(const FitPlane& fit) {
  const double sinT{std::sin(fit.theta)};
  const double cosT{std::cos(fit.theta)};
  Vector3 dir{copySign<Vector3, double>(sinT * fit.eY + cosT * fit.eZ, sinT)};
  const auto isect{Acts::detail::PlanarHelper::intersectPlane(
      fit.y0 * fit.eY, dir, Vector3::UnitZ(), 0.)};
  assert(isect.isValid());
  return {isect.position(), std::move(dir)};
}

std::pair<Vector2, SquareMatrix<2>> 
    FitPlane::makeLine2D(const FitPlane& fit) {
  /// The measured coordinate k; on the plane where the other is zero.
  const int k{std::abs(fit.eY.y()) >= std::abs(fit.eY.x()) ? 1 : 0};
  const double tanT{std::tan(fit.theta)};
  const double den{fit.eY[k] - tanT * fit.eZ[k]};
  const Vector2 line{fit.y0 / den, 
                     (tanT * fit.eZ.z() - fit.eY.z()) / den};
  /// Jacobian w.r.t. (y0, theta): differentiating line * den in t gives
  /// d line / dt = ((0, eZ_z) + eZ_k line) / den, and dt / dtheta = 1 + t^2
  SquareMatrix<2> jac{SquareMatrix<2>::Zero()};
  const double dTandTheta{1. + square(tanT)};
  jac(0, 0) = 1. / den;
  jac(0, 1) = fit.eZ[k] * line[0] * dTandTheta / den;
  jac(1, 1) = (fit.eZ.z() + fit.eZ[k] * line[1]) * dTandTheta / den;
  return {line, jac * planeCov(fit) * jac.transpose()};
}

std::pair<FitPlane::LinePars_t, SquareMatrix<4>> 
    FitPlane::intersect(const FitPlane& a, 
                        const FitPlane& b) {
  using Line_t =  Acts::detail::Line3DWithPartialDerivatives<double>;
  const std::array<const FitPlane*, 2> planes{&a, &b};
  /// The two planes as <p, n> = d, with n = cos(theta) eY - sin(theta) eZ and
  /// d = y0 cos(theta), and the line where they cross: the point at z = 0 and
  /// t = (tanAlpha, tanBeta, 1) solve the planes (n_a, n_b, e_z) with
  /// right-hand sides (d_a, d_b, 0) and (0, 0, 1). By Cramer, the solution is
  /// sum_i rhs_i c_i with c_a = (n_b x e_z) / D, c_b = (e_z x n_a) / D and
  /// t = (n_a x n_b) / D, D = <e_z, n_a x n_b> (zero if the planes share a
  /// direction in x-y).
  std::array<Vector3, 2> n{};
  std::array<double, 2> cosT{};
  std::array<double, 2> sinT{};
  for (const auto [i, plane] : enumerate(planes)) {
    cosT[i] = std::cos(plane->theta);
    sinT[i] = std::sin(plane->theta);
    n[i] = cosT[i] * plane->eY - sinT[i] * plane->eZ;
  }
  const Vector3 axis{n[0].cross(n[1])};
  assert(std::abs(axis.z()) > s_epsilon);
  const std::array<Vector3, 2> c {n[1].cross(Vector3::UnitZ()) / axis.z(),
                                  Vector3::UnitZ().cross(n[0]) / axis.z()};
  const Vector3 pos{a.y0 * cosT[0] * c[0] + b.y0 * cosT[1] * c[1]};
  const Vector3 slopes{axis / axis.z()};

  using enum Line_t::ParIndex;
  SquareMatrix<4> cov{SquareMatrix<4>::Zero()};
  /// Changing plane i only, the line must stay in the other plane at z = 0,
  /// so it moves along c_i: dPos = c_i (dd_i - <pos, dn_i>),
  /// dSlopes = -c_i <slopes, dn_i>
  for (const auto [i, plane] : enumerate(planes)) {
    const Vector3 dN{-sinT[i] * plane->eY - cosT[i] * plane->eZ};
    Vector4 alongPos{Vector4::Zero()};
    Vector4 alongSlopes{Vector4::Zero()};
    alongPos[toUnderlying(x0)] = 
        alongSlopes[toUnderlying(phi)] = c[i].x();
    alongPos[toUnderlying(y0)] = 
        alongSlopes[toUnderlying(theta)] = c[i].y();
    Matrix<4, 2> jac{};
    jac.col(0) = cosT[i] * alongPos;
    jac.col(1) = (-plane->y0 * sinT[i] - pos.dot(dN)) * alongPos -
                 slopes.dot(dN) * alongSlopes;
    cov += jac * planeCov(*plane) * jac.transpose();
  }
  /// The line parameters, and the covariance of the angles through the
  /// slopes, defined if the line is not along z
  LinePars_t pars{};
  pars[toUnderlying(x0)] = pos.x();
  pars[toUnderlying(y0)] = pos.y();
  pars[toUnderlying(theta)] = VectorHelpers::theta(slopes);
  pars[toUnderlying(phi)] = VectorHelpers::phi(slopes);
  if (slopes.head<2>().squaredNorm() > s_epsilon) {
    const auto toLine{Line_t::slopesToLineJacobian(pars)};
    cov = toLine * cov * toLine.transpose();
  }
  return {pars, cov};
}

}  // namespace Acts::Experimental::detail
