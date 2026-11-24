// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/EventData/BoundParametrization.hpp"
#include "Acts/Utilities/JacobianHelpers.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <limits>
#include <numbers>
#include <type_traits>

using namespace Acts;

namespace ActsTests {
BOOST_AUTO_TEST_SUITE(BoundParametrizationSuite)

constexpr auto chart = BoundParametrization::globalSpherical();
static_assert(chart.isGlobalSpherical());
static_assert(std::is_trivially_copyable_v<BoundParametrization>);
static_assert(std::is_nothrow_copy_constructible_v<BoundParametrization>);
static_assert(noexcept(BoundParametrization::globalSpherical()));

BOOST_AUTO_TEST_CASE(Equality) {
  constexpr auto a = BoundParametrization::globalSpherical();
  constexpr auto b = BoundParametrization::globalSpherical();
  constexpr auto telescope = BoundParametrization::telescope();
  static_assert(!telescope.isGlobalSpherical());
  static_assert(telescope != a);
  static_assert(telescope == BoundParametrization::telescope());
  static_assert(a == b);
  static_assert(!(a != b));
  BOOST_CHECK(a == b);
}

BOOST_AUTO_TEST_CASE(ValuesMapsAndExpressions) {
  BoundVector values(1., 2., 0.3, 1.2, 0.01, 4.);
  Eigen::Map<BoundVector> map(values.data());
  const Eigen::Map<const BoundVector> constMap(values.data());
  auto copied = chart;
  const Vector3 expected = makeDirectionFromPhiTheta(0.3, 1.2);
  BOOST_CHECK_EQUAL(copied.direction(map), expected);
  BOOST_CHECK_EQUAL(chart.direction(constMap), expected);
  BOOST_CHECK_EQUAL(chart.direction(values + BoundVector::Zero()), expected);
  CHECK_CLOSE_ABS(chart.directionCoordinates(3. * expected), Vector2(0.3, 1.2),
                  1e-14);
  BOOST_CHECK_EQUAL(chart.phi(map), 0.3);
  BOOST_CHECK_EQUAL(chart.theta(constMap), 1.2);
  BOOST_CHECK(chart.isValid(constMap));
  BOOST_CHECK_EQUAL(chart.canonicalize(map), values);
  BOOST_CHECK_EQUAL(chart.difference(map, constMap), BoundVector::Zero());
  BOOST_CHECK_EQUAL(chart.update(map, BoundVector::Zero()), values);
}

BOOST_AUTO_TEST_CASE(EncodingScaleAndSeam) {
  for (double scale : {1e-200, 1., 1e200}) {
    CHECK_CLOSE_ABS(
        chart.directionCoordinates(scale * Vector3(1., 1., 1.)),
        Vector2(std::numbers::pi / 4., std::atan2(std::sqrt(2.), 1.)), 1e-14);
  }
  // Preserve the signed atan2 endpoints used by free-to-bound conversion.
  BOOST_CHECK_EQUAL(chart.directionCoordinates(Vector3(-1., 0., 0.))[0],
                    std::numbers::pi);
  BOOST_CHECK_EQUAL(chart.directionCoordinates(Vector3(-1., -0., 0.))[0],
                    -std::numbers::pi);
}

void checkDerivatives(const BoundParametrization& parametrization) {
  constexpr double h = 1e-6;
  for (double phi : {-2.8, -0.2, 1.4, 3.0}) {
    for (double theta : {0.01, 0.7, 1.5, 3.13}) {
      BoundVector values(1., 2., phi, theta, 0.01, 4.);
      const Vector3 dir = parametrization.direction(values);
      const auto forward = parametrization.directionJacobian(values);
      CHECK_CLOSE_ABS(parametrization.directionJacobianFromUnitDirection(dir),
                      forward, 1e-14);
      const auto unitInverse =
          parametrization.directionCoordinatesJacobianFromUnitDirection(dir);
      BOOST_REQUIRE(unitInverse.ok());
      const auto& inverse = *unitInverse;
      // The legacy helpers reconstruct sin(theta) from 1 - cos(theta)^2,
      // which loses precision near the poles. Finite differences below test
      // the new derivatives independently.
      if (parametrization.isGlobalSpherical()) {
        CHECK_CLOSE_OR_SMALL(forward, sphericalToFreeDirectionJacobian(dir),
                             1e-10, 1e-12);
        CHECK_CLOSE_OR_SMALL(inverse, freeToSphericalDirectionJacobian(dir),
                             1e-10, 1e-12);
      }
      CHECK_CLOSE_ABS((inverse * forward).eval(), SquareMatrix2::Identity(),
                      1e-12);
      for (int i = 0; i < 2; ++i) {
        auto plus = values;
        auto minus = values;
        plus[eBoundDir0 + i] += h;
        minus[eBoundDir0 + i] -= h;
        const Vector3 numerical = (parametrization.direction(plus) -
                                   parametrization.direction(minus)) /
                                  (2. * h);
        CHECK_CLOSE_ABS(forward.col(i), numerical, 1e-8);
      }
      for (int i = 0; i < 3; ++i) {
        Vector3 plus = dir;
        Vector3 minus = dir;
        constexpr double cartesianStep = 2e-7;
        plus[i] += cartesianStep;
        minus[i] -= cartesianStep;
        const Vector2 numerical =
            (parametrization.directionCoordinates(plus) -
             parametrization.directionCoordinates(minus)) /
            (2. * cartesianStep);
        CHECK_CLOSE_ABS(inverse.col(i), numerical, 1e-6);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(Derivatives) {
  checkDerivatives(chart);
  checkDerivatives(BoundParametrization::telescope());
}

BOOST_AUTO_TEST_CASE(UnitDirectionDerivativesNearPoles) {
  // Squaring the transverse component underflows, but its azimuth is defined.
  const Vector3 almostAxial(0., 1e-200, 1.);
  CHECK_CLOSE_ABS(chart.directionJacobianFromUnitDirection(almostAxial).col(1),
                  Vector3::UnitY(), 1e-14);
  for (double z : {-1., 1.}) {
    for (double transverse : {0., 1e-14, 1e-10}) {
      const Vector3 direction = Vector3(transverse, 0., z).normalized();
      const auto forward = chart.directionJacobianFromUnitDirection(direction);
      BOOST_CHECK(forward.allFinite());
      const auto inverse =
          chart.directionCoordinatesJacobianFromUnitDirection(direction);
      if (transverse <= 1e-12) {
        BOOST_REQUIRE(!inverse.ok());
        BOOST_CHECK(inverse.error() ==
                    BoundParametrizationError::SingularDirection);
      } else {
        BOOST_REQUIRE(inverse.ok());
        CHECK_CLOSE_ABS((*inverse * forward).eval(), SquareMatrix2::Identity(),
                        1e-14);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(PolesAndInvalidInputs) {
  BoundVector values = BoundVector::Zero();
  BOOST_CHECK(chart.isValid(values));
  BOOST_CHECK_EQUAL(chart.direction(values), Vector3::UnitZ());
  BOOST_CHECK_EQUAL(chart.directionCoordinates(Vector3::UnitZ()),
                    Vector2::Zero());
  BOOST_CHECK_EQUAL(chart.directionCoordinates(-Vector3::UnitZ()),
                    Vector2(0., std::numbers::pi));
  values[eBoundDir0] = std::numbers::pi / 2.;
  CHECK_CLOSE_ABS(chart.directionJacobian(values).col(1), Vector3::UnitY(),
                  1e-14);
  CHECK_CLOSE_ABS(
      chart.directionJacobianFromUnitDirection(Vector3::UnitZ()).col(1),
      Vector3::UnitX(), 1e-14);
  auto checkError = [](const auto& result, BoundParametrizationError error) {
    BOOST_REQUIRE(!result.ok());
    BOOST_CHECK(result.error() == error);
    BOOST_CHECK_EQUAL(result.error().category().name(),
                      "BoundParametrizationError");
    BOOST_CHECK(!result.error().message().empty());
  };
  checkError(
      chart.directionCoordinatesJacobianFromUnitDirection(Vector3::UnitZ()),
      BoundParametrizationError::SingularDirection);
  checkError(chart.canonicalizationJacobian(values),
             BoundParametrizationError::UndefinedCanonicalization);
  values[eBoundDir1] = std::numbers::pi;
  checkError(chart.canonicalizationJacobian(values),
             BoundParametrizationError::UndefinedCanonicalization);
  values[eBoundDir1] = 1e-8;
  BOOST_CHECK(chart
                  .directionCoordinatesJacobianFromUnitDirection(
                      chart.direction(values), 1e-9)
                  .ok());
  checkError(chart.directionCoordinatesJacobianFromUnitDirection(
                 chart.direction(values), 1e-7),
             BoundParametrizationError::SingularDirection);
  values[eBoundDir0] = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK(!chart.isValid(values));
  values[eBoundDir0] = 0.;
  values[eBoundQOverP] = std::numeric_limits<double>::infinity();
  BOOST_CHECK(!chart.isValid(values, false));
}

BOOST_AUTO_TEST_CASE(AxialCovarianceCanonicalization) {
  constexpr double pi = std::numbers::pi;
  BoundMatrix cov = BoundMatrix::Identity();
  cov(eBoundDir1, eBoundLoc0) = cov(eBoundLoc0, eBoundDir1) = 0.25;
  for (double theta : {0., pi}) {
    for (double phi : {-pi, 0.7}) {
      const BoundVector original(1., 2., phi, theta, 0.1, 4.);
      BoundVector parameters = original;
      BoundMatrix covariance = cov;
      BOOST_REQUIRE(chart.canonicalizeInPlace(parameters, covariance).ok());
      BOOST_CHECK_EQUAL(parameters, original);
      BOOST_CHECK_EQUAL(covariance, cov);
      const auto copy = chart.canonicalize(original, cov);
      BOOST_REQUIRE(copy.ok());
      BOOST_CHECK_EQUAL(copy->first, original);
      BOOST_CHECK_EQUAL(copy->second, cov);
    }
  }
  for (const Vector2& angles :
       {Vector2(0., 2. * pi), Vector2(0., -pi), Vector2(pi, 0.)}) {
    const BoundVector original(1., 2., angles[0], angles[1], 0.1, 4.);
    BoundVector parameters = original;
    BoundMatrix covariance = cov;
    const auto result = chart.canonicalizeInPlace(parameters, covariance);
    BOOST_REQUIRE(!result.ok());
    BOOST_CHECK(result.error() ==
                BoundParametrizationError::UndefinedCanonicalization);
    BOOST_CHECK_EQUAL(parameters, original);
    BOOST_CHECK_EQUAL(covariance, cov);
  }
}

void checkResidualAndCovarianceBasis(
    const BoundParametrization& parametrization) {
  BoundVector lhs(1., 2., std::numbers::pi - 0.01, 1.2, 0.01, 4.);
  BoundVector rhs = lhs;
  rhs[eBoundDir0] = -std::numbers::pi + 0.01;
  const BoundVector delta = parametrization.difference(lhs, rhs);
  BOOST_CHECK_CLOSE(delta[eBoundDir0], -0.02, 1e-9);
  CHECK_CLOSE_ABS(parametrization.update(rhs, delta), lhs, 1e-14);

  BoundMatrix covariance = BoundMatrix::Identity();
  covariance(eBoundLoc0, eBoundDir1) = 0.2;
  covariance(eBoundDir1, eBoundLoc0) = 0.2;
  covariance(eBoundDir0, eBoundDir1) = -0.3;
  covariance(eBoundDir1, eBoundDir0) = -0.3;
  const Eigen::Map<const BoundMatrix> covMap(covariance.data());
  for (double theta : {-0.7, 0.7, 3.8, 7.0}) {
    BoundVector raw = lhs;
    raw[eBoundDir1] = theta;
    const Eigen::Map<const BoundVector> map(raw.data());
    const auto result = parametrization.canonicalize(map, covMap);
    BOOST_REQUIRE(result.ok());
    const auto& [canonical, transformed] = *result;
    CHECK_CLOSE_ABS(parametrization.direction(canonical),
                    parametrization.direction(raw), 1e-14);
    const auto jacobianResult = parametrization.canonicalizationJacobian(map);
    BOOST_REQUIRE(jacobianResult.ok());
    const BoundMatrix& jacobian = *jacobianResult;
    const double sign = (theta == -0.7 || theta == 3.8) ? -1. : 1.;
    BOOST_CHECK_EQUAL(transformed(eBoundLoc0, eBoundDir1), sign * 0.2);
    BOOST_CHECK_EQUAL(transformed(eBoundDir0, eBoundDir1), sign * -0.3);
    BOOST_CHECK_EQUAL(transformed(eBoundDir1, eBoundDir1), 1.);
    constexpr double h = 1e-6;
    for (unsigned int i = 0; i < eBoundSize; ++i) {
      BoundVector plus = raw;
      BoundVector minus = raw;
      plus[i] += h;
      minus[i] -= h;
      const BoundVector numerical =
          parametrization.difference(parametrization.canonicalize(plus),
                                     parametrization.canonicalize(minus)) /
          (2. * h);
      CHECK_CLOSE_ABS(jacobian.col(i), numerical, 1e-8);
    }
    const Matrix<3, 2> before = parametrization.directionJacobian(raw);
    const Matrix<3, 2> after = parametrization.directionJacobian(canonical);
    CHECK_CLOSE_ABS((before * covariance.block<2, 2>(eBoundDir0, eBoundDir0) *
                     before.transpose())
                        .eval(),
                    (after * transformed.block<2, 2>(eBoundDir0, eBoundDir0) *
                     after.transpose())
                        .eval(),
                    1e-13);
  }
}

BOOST_AUTO_TEST_CASE(PeriodicResidualAndCovarianceBasis) {
  checkResidualAndCovarianceBasis(chart);
  checkResidualAndCovarianceBasis(BoundParametrization::telescope());
}

BOOST_AUTO_TEST_CASE(TelescopeFrame) {
  constexpr auto telescope = BoundParametrization::telescope();
  BoundVector values = BoundVector::Zero();
  for (double sign : {-1., 1.}) {
    const Vector3 axial = sign * Vector3::UnitZ();
    const Vector2 angles = telescope.directionCoordinates(axial);
    BOOST_CHECK_EQUAL(
        angles, Vector2(sign * std::numbers::pi / 2., std::numbers::pi / 2.));
    values.segment<2>(eBoundDir0) = angles;
    BOOST_CHECK_EQUAL(telescope.direction(values), axial);
    BOOST_CHECK_EQUAL(telescope.phi(values), 0.);
    BOOST_CHECK_EQUAL(telescope.sinTheta(values), 0.);
    BOOST_CHECK_EQUAL(telescope.theta(values),
                      sign > 0. ? 0. : std::numbers::pi);
    BOOST_CHECK(!telescope.isValid(values, true, 0., 8.));
    // At the beam axis the chart's two angular derivatives are orthonormal.
    Matrix<3, 2> expected;
    expected.col(0) = -sign * Vector3::UnitY();
    expected.col(1) = -Vector3::UnitX();
    BOOST_CHECK_EQUAL(telescope.directionJacobian(values), expected);
    BOOST_CHECK_EQUAL(telescope.directionJacobianFromUnitDirection(axial),
                      expected);
    const auto inverse =
        telescope.directionCoordinatesJacobianFromUnitDirection(axial);
    BOOST_REQUIRE(inverse.ok());
    BOOST_CHECK_EQUAL(*inverse, expected.transpose());

    const Vector3 pole = sign * Vector3::UnitX();
    values.segment<2>(eBoundDir0) = telescope.directionCoordinates(pole);
    BOOST_CHECK_EQUAL(telescope.direction(values), pole);
    BOOST_CHECK(telescope.isValid(values, true, 1e-6, 0.1));
    const auto singular =
        telescope.directionCoordinatesJacobianFromUnitDirection(pole, 0.);
    BOOST_REQUIRE(!singular.ok());
    BOOST_CHECK(singular.error() ==
                BoundParametrizationError::SingularDirection);
  }

  const Vector3 global = Vector3(2., -3., 4.).normalized();
  values.segment<2>(eBoundDir0) = telescope.directionCoordinates(global);
  CHECK_CLOSE_ABS(telescope.direction(values), global, 1e-14);
  CHECK_CLOSE_ABS(telescope.phi(values), VectorHelpers::phi(global), 1e-14);
  CHECK_CLOSE_ABS(telescope.theta(values), VectorHelpers::theta(global), 1e-14);
}

BOOST_AUTO_TEST_SUITE_END()
}  // namespace ActsTests
