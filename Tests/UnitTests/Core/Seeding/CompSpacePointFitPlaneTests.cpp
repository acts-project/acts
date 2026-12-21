// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Seeding/detail/CompSpacePointFitPlane.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/UnitVectors.hpp"
#include "Acts/Utilities/detail/Line3DWithPartialDerivatives.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <array>
#include <cmath>
#include <random>

using namespace Acts;
using namespace Acts::Experimental::detail;
using Line_t = Acts::detail::Line3DWithPartialDerivatives<double>;
using ParIndex = Line_t::ParIndex;

namespace ActsTests {

namespace {
using RandomEngine = std::mt19937;

/// A rotation about z, y and x, each angle uniform within +- size
SquareMatrix3 randomRotation(RandomEngine& rng, const double size) {
  std::uniform_real_distribution<double> uni{-size, size};
  return SquareMatrix3{AngleAxis3(uni(rng), Vector3::UnitZ()) *
                       AngleAxis3(uni(rng), Vector3::UnitY()) *
                       AngleAxis3(uni(rng), Vector3::UnitX())};
}

/// The fit plane of a sensor frame (eY measured, eZ normal) containing the line
/// through pos along dir
FitPlane planeOf(const Vector3& eY, const Vector3& eZ, const Vector3& pos,
                 const Vector3& dir) {
  FitPlane plane{.eY = eY, .eZ = eZ};
  plane.theta = std::atan2(dir.dot(eY), dir.dot(eZ));
  plane.y0 = pos.dot(eY) - std::tan(plane.theta) * pos.dot(eZ);
  return plane;
}

/// The distance of a point from a fit plane
double distanceFromPlane(const FitPlane& plane, const Vector3& point) {
  const Vector3 normal{std::cos(plane.theta) * plane.eY -
                       std::sin(plane.theta) * plane.eZ};
  return point.dot(normal) - plane.y0 * std::cos(plane.theta);
}

/// A random measured line: |tanAlpha| < 0.3, |tanBeta| < 1, in a chamber
/// metres away from the origin
std::pair<Vector3, Vector3> randomLine(RandomEngine& rng) {
  std::uniform_real_distribution<double> uni{-1., 1.};
  const Vector3 pos{1000. * uni(rng), 5000. * uni(rng), 0.};
  const Vector3 dir{Vector3{0.3 * uni(rng), uni(rng), 1.}.normalized()};
  return {pos, dir};
}

/// The line parameters as a vector
Vector4 asVector(const Line_t::ParamVector& pars) {
  return Vector4{pars[0], pars[1], pars[2], pars[3]};
}

/// The 2x2 covariance of a plane's (y0, theta)
SquareMatrix<2> planeCov(const FitPlane& plane) {
  return SquareMatrix<2>{{square(plane.dY0), plane.covY0Theta},
                         {plane.covY0Theta, square(plane.dTheta)}};
}
}  // namespace

BOOST_AUTO_TEST_SUITE(SeedingSuite)

/// Two fit planes of rotated sensors (a bending and a non-bending one, from
/// alignment-size rotations to 0.5 rad) cross at the true line
BOOST_AUTO_TEST_CASE(FitPlaneIntersectExact) {
  RandomEngine rng{901};
  for (const double rotSize : {1.e-3, 0.5}) {
    double maxPos{0.}, maxDir{0.};
    for (int n = 0; n < 2000; ++n) {
      const auto [pos, dir] = randomLine(rng);
      const SquareMatrix3 rotA{randomRotation(rng, rotSize)};
      const SquareMatrix3 rotB{randomRotation(rng, rotSize)};
      /// Bending: measures along y; non-bending: along x
      const FitPlane bending{planeOf(rotA.col(1), rotA.col(2), pos, dir)};
      const FitPlane nonBending{planeOf(rotB.col(0), rotB.col(2), pos, dir)};
      const auto [pars, cov] = FitPlane::intersect(bending, nonBending);
      const Vector3 recoPos{pars[toUnderlying(ParIndex::x0)], pars[toUnderlying(ParIndex::y0)], 0.};
      const Vector3 recoDir{makeDirectionFromPhiTheta(pars[toUnderlying(ParIndex::phi)],
                                                      pars[toUnderlying(ParIndex::theta)])};
      maxPos = std::max(maxPos, (recoPos - pos).norm());
      maxDir = std::max(maxDir, 1. - std::abs(recoDir.dot(dir)));
    }
    BOOST_TEST_CONTEXT("rotation " << rotSize) {
      BOOST_TEST_MESSAGE("intersect, rotation " << rotSize << ": max position "
                                                << maxPos << " mm, 1 - cos "
                                                << maxDir);
      BOOST_CHECK_LT(maxPos, 1.e-8);
      BOOST_CHECK_LT(maxDir, 1.e-14);
    }
  }
}

/// The covariance of the crossing line against the numerical Jacobian of its
/// parameters in the planes' (y0, theta), with correlated plane uncertainties
BOOST_AUTO_TEST_CASE(FitPlaneIntersectCovariance) {
  RandomEngine rng{902};
  std::uniform_real_distribution<double> uni{-1., 1.};
  double maxDev{0.};
  for (int n = 0; n < 500; ++n) {
    const auto [pos, dir] = randomLine(rng);
    const SquareMatrix3 rotA{randomRotation(rng, 0.5)};
    const SquareMatrix3 rotB{randomRotation(rng, 0.5)};
    std::array<FitPlane, 2> planes{planeOf(rotA.col(1), rotA.col(2), pos, dir),
                                   planeOf(rotB.col(0), rotB.col(2), pos, dir)};
    for (FitPlane& plane : planes) {
      plane.dY0 = 0.05 + 0.5 * std::abs(uni(rng));
      plane.dTheta = 1.e-4 + 1.e-3 * std::abs(uni(rng));
      plane.covY0Theta = 0.8 * uni(rng) * plane.dY0 * plane.dTheta;
    }
    const auto [pars, cov] = FitPlane::intersect(planes[0], planes[1]);
    /// Central differences in each plane's (y0, theta)
    Matrix<4, 4> jac{Matrix<4, 4>::Zero()};
    for (std::size_t i = 0; i < 2; ++i) {
      for (std::size_t k = 0; k < 2; ++k) {
        const double step{k == 0 ? 1.e-4 : 1.e-7};
        std::array<FitPlane, 2> up{planes}, down{planes};
        (k == 0 ? up[i].y0 : up[i].theta) += step;
        (k == 0 ? down[i].y0 : down[i].theta) -= step;
        jac.col(2 * i + k) = (asVector(FitPlane::intersect(up[0], up[1]).first) -
                              asVector(FitPlane::intersect(down[0], down[1]).first)) /
                             (2. * step);
      }
    }
    SquareMatrix<4> inputCov{SquareMatrix<4>::Zero()};
    inputCov.block<2, 2>(0, 0) = planeCov(planes[0]);
    inputCov.block<2, 2>(2, 2) = planeCov(planes[1]);
    const SquareMatrix<4> expected{jac * inputCov * jac.transpose()};
    for (int r = 0; r < 4; ++r) {
      for (int c = 0; c < 4; ++c) {
        maxDev = std::max(maxDev, std::abs(cov(r, c) - expected(r, c)) /
                                      std::sqrt(expected(r, r) * expected(c, c)));
      }
    }
  }
  BOOST_TEST_MESSAGE("intersect covariance vs finite differences: max deviation "
                     << maxDev);
  BOOST_CHECK_LT(maxDev, 1.e-5);
}

/// makeLine: a line of the plane, at z = 0, oriented with a non-negative
/// component along eY, perpendicular to the sensors
BOOST_AUTO_TEST_CASE(FitPlaneMakeLine) {
  RandomEngine rng{903};
  double maxDist{0.}, maxDir{0.};
  for (int n = 0; n < 2000; ++n) {
    const auto [pos, dir] = randomLine(rng);
    const SquareMatrix3 rot{randomRotation(rng, 0.5)};
    const FitPlane plane{planeOf(rot.col(1), rot.col(2), pos, dir)};
    const auto [linePos, lineDir] = FitPlane::makeLine(plane);
    CHECK_CLOSE_ABS(linePos.z(), 0., 1.e-9);
    CHECK_CLOSE_ABS(lineDir.norm(), 1., 1.e-12);
    BOOST_CHECK_GE(lineDir.dot(plane.eY), -1.e-12);
    /// In the plane: the point and a second point along the direction
    maxDist = std::max({maxDist, std::abs(distanceFromPlane(plane, linePos)),
                        std::abs(distanceFromPlane(plane, linePos + 1000. * lineDir))});
    /// Perpendicular to the sensors: no component along the sensor direction
    maxDir = std::max(maxDir, std::abs(lineDir.dot(rot.col(0))));
  }
  BOOST_TEST_MESSAGE("makeLine: max distance from the plane " << maxDist
                     << " mm, max component along the sensor " << maxDir);
  BOOST_CHECK_LT(maxDist, 1.e-8);
  BOOST_CHECK_LT(maxDir, 1.e-12);
}

/// makeLine2D: the line of the plane where the coordinate it does not measure
/// is zero; it is the crossing with that plane (intersect), and its covariance
/// is the numerical one
BOOST_AUTO_TEST_CASE(FitPlaneMakeLine2D) {
  RandomEngine rng{904};
  std::uniform_real_distribution<double> uni{-1., 1.};
  double maxDist{0.}, maxIsect{0.}, maxCov{0.};
  for (int n = 0; n < 2000; ++n) {
    const auto [pos, dir] = randomLine(rng);
    const SquareMatrix3 rot{randomRotation(rng, 0.5)};
    const bool bending{n % 2 == 0};
    /// Bending: measures y, the line on x = 0; non-bending: x, on y = 0
    FitPlane plane{planeOf(bending ? rot.col(1) : rot.col(0), rot.col(2), pos, dir)};
    plane.dY0 = 0.05 + 0.5 * std::abs(uni(rng));
    plane.dTheta = 1.e-4 + 1.e-3 * std::abs(uni(rng));
    plane.covY0Theta = 0.8 * uni(rng) * plane.dY0 * plane.dTheta;
    const auto [line, cov] = FitPlane::makeLine2D(plane);
    const int k{bending ? 1 : 0};
    /// Points of the 2D line in 3D, the other coordinate zero
    for (const double z : {-500., 0., 700.}) {
      Vector3 point{Vector3::Zero()};
      point[k] = line[0] + line[1] * z;
      point.z() = z;
      maxDist = std::max(maxDist, std::abs(distanceFromPlane(plane, point)));
    }
    /// The same as the crossing with the plane where the other coordinate is 0
    const FitPlane otherZero{.eY = bending ? Vector3::UnitX() : Vector3::UnitY()};
    const auto [pars, isectCov] = FitPlane::intersect(plane, otherZero);
    const Vector3 isectDir{makeDirectionFromPhiTheta(pars[toUnderlying(ParIndex::phi)],
                                                     pars[toUnderlying(ParIndex::theta)])};
    const double isectPos{pars[toUnderlying(bending ? ParIndex::y0 : ParIndex::x0)]};
    maxIsect = std::max({maxIsect, std::abs(isectPos - line[0]),
                         std::abs(isectDir[k] / isectDir.z() - line[1])});
    /// The covariance by central differences
    SquareMatrix<2> jac{};
    for (int c = 0; c < 2; ++c) {
      const double step{c == 0 ? 1.e-4 : 1.e-7};
      FitPlane up{plane}, down{plane};
      (c == 0 ? up.y0 : up.theta) += step;
      (c == 0 ? down.y0 : down.theta) -= step;
      jac.col(c) = (FitPlane::makeLine2D(up).first - FitPlane::makeLine2D(down).first) /
                   (2. * step);
    }
    const SquareMatrix<2> expected{jac * planeCov(plane) * jac.transpose()};
    for (int r = 0; r < 2; ++r) {
      for (int c = 0; c < 2; ++c) {
        maxCov = std::max(maxCov, std::abs(cov(r, c) - expected(r, c)) /
                                      std::sqrt(expected(r, r) * expected(c, c)));
      }
    }
  }
  BOOST_TEST_MESSAGE("makeLine2D: max distance from the plane "
                     << maxDist << " mm, vs intersect " << maxIsect
                     << ", covariance vs finite differences " << maxCov);
  BOOST_CHECK_LT(maxDist, 1.e-8);
  BOOST_CHECK_LT(maxIsect, 1.e-8);
  BOOST_CHECK_LT(maxCov, 1.e-5);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
