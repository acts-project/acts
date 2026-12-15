// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Propagator/ActorList.hpp"
#include "Acts/Propagator/ConstrainedStep.hpp"
#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/EigenStepperDenseExtension.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/PropagatorError.hpp"
#include "Acts/Propagator/StraightLineStepper.hpp"
#include "Acts/Propagator/VoidNavigator.hpp"
#include "Acts/Surfaces/CurvilinearSurface.hpp"
#include "Acts/Surfaces/CylinderBounds.hpp"
#include "Acts/Surfaces/CylinderSurface.hpp"
#include "Acts/Surfaces/PerigeeSurface.hpp"
#include "Acts/Surfaces/PlaneSurface.hpp"
#include "Acts/Surfaces/RectangleBounds.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/Diagnostics.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <random>
#include <type_traits>
#include <utility>

// The actor loop is under test or the reference here
ACTS_PUSH_IGNORE_DEPRECATED()

namespace bdata = boost::unit_test::data;

using namespace Acts;
using namespace Acts::UnitLiterals;
using Acts::VectorHelpers::makeVector4;
using Acts::VectorHelpers::perp;

namespace ActsTests {

// Create a test context
GeometryContext tgContext = GeometryContext::dangerouslyDefaultConstruct();
MagneticFieldContext mfContext = MagneticFieldContext();

using Covariance = BoundMatrix;

/// An observer that measures the perpendicular distance
struct PerpendicularMeasure {
  /// Simple result struct to be returned
  struct this_result {
    double distance = std::numeric_limits<double>::max();
  };

  using State = this_result;

  PerpendicularMeasure() = default;

  template <typename propagator_state_t, typename stepper_t,
            typename navigator_t>
  void operator()(propagator_state_t& state, const stepper_t& stepper,
                  const navigator_t& /*navigator*/, State& result) const {
    result.distance = perp(stepper.position(state.stepping));
  }
};

/// An observer that measures the perpendicular distance
template <typename Surface>
struct SurfaceObserver {
  // the surface to be intersected
  const Surface* surface = nullptr;
  // the tolerance for intersection
  double tolerance = 1e-5;

  // TODO https://github.com/acts-project/acts/issues/2738
  /// Distance limit to discard intersections "behind us"
  /// @note this is only necessary because some surfaces have more than one
  ///       intersection
  double nearLimit = -100 * UnitConstants::um;

  /// Simple result struct to be returned
  struct this_result {
    std::size_t surfaces_passed = 0;
    double surface_passed_r = std::numeric_limits<double>::max();
  };

  using State = this_result;

  template <typename propagator_state_t, typename stepper_t,
            typename navigator_t>
  Result<void> act(propagator_state_t& state, const stepper_t& stepper,
                   const navigator_t& /*navigator*/, State& result,
                   const Logger& logger) const {
    if (surface == nullptr || result.surfaces_passed != 0) {
      return Result<void>::success();
    }

    // calculate the intersections with the surface
    const auto multiIntersection = surface->intersect(
        state.geoContext, stepper.position(state.stepping),
        state.options.direction * stepper.direction(state.stepping),
        BoundaryTolerance::None());

    const double farLimit = std::numeric_limits<double>::max();

    if (const auto intersectionIt = std::ranges::find_if(
            multiIntersection,
            [&](const auto& intersection) {
              return intersection.isValid() &&
                     detail::checkPathLength(intersection.pathLength(),
                                             nearLimit, farLimit, logger);
            });
        intersectionIt != multiIntersection.end()) {
      // Adjust the step size so that we cannot cross the target surface
      stepper.releaseStepSize(state.stepping, ConstrainedStep::Type::Actor);
      stepper.updateStepSize(state.stepping, intersectionIt->pathLength(),
                             ConstrainedStep::Type::Actor);

      // return true if we fall below tolerance
      if (std::abs(intersectionIt->pathLength()) <= tolerance) {
        ++result.surfaces_passed;
        result.surface_passed_r = perp(stepper.position(state.stepping));
        stepper.releaseStepSize(state.stepping, ConstrainedStep::Type::Actor);
      }
    }

    return Result<void>::success();
  }

  template <typename propagator_state_t, typename stepper_t,
            typename navigator_t>
  bool checkAbort(propagator_state_t& /*state*/, const stepper_t& /*stepper*/,
                  const navigator_t& /*navigator*/, State& result,
                  const Logger& /*logger*/) const {
    return result.surfaces_passed != 0;
  }
};

// Global definitions
using BFieldType = ConstantBField;
using EigenStepperType = EigenStepper<>;
using EigenPropagatorType = Propagator<EigenStepperType>;

const double Bz = 2_T;
auto bField = std::make_shared<BFieldType>(Vector3{0, 0, Bz});
EigenStepperType estepper(bField);
EigenPropagatorType epropagator(std::move(estepper), VoidNavigator());

auto mCylinder = std::make_shared<CylinderBounds>(10_mm, 1000_mm);
auto mSurface =
    Surface::makeShared<CylinderSurface>(Transform3::Identity(), mCylinder);
auto cCylinder = std::make_shared<CylinderBounds>(150_mm, 1000_mm);
auto cSurface =
    Surface::makeShared<CylinderSurface>(Transform3::Identity(), cCylinder);

const int ntests = 5;

BOOST_AUTO_TEST_SUITE(PropagatorSuite)

// This tests the Options
BOOST_AUTO_TEST_CASE(PropagatorOptions_) {
  using NullOptionsType = EigenPropagatorType::Options<>;
  NullOptionsType null_options(tgContext, mfContext);

  using ActorList = ActorList<DefaultActor, PerpendicularMeasure>;
  using OptionsType = EigenPropagatorType::Options<ActorList>;
  OptionsType options(tgContext, mfContext);
}

BOOST_DATA_TEST_CASE(
    cylinder_passage_observer_,
    bdata::random((bdata::engine = std::mt19937(), bdata::seed = 0,
                   bdata::distribution = std::uniform_real_distribution<double>(
                       0.4_GeV, 10_GeV))) ^
        bdata::random(
            (bdata::engine = std::mt19937(), bdata::seed = 1,
             bdata::distribution = std::uniform_real_distribution<double>(
                 -std::numbers::pi, std::numbers::pi))) ^
        bdata::random(
            (bdata::engine = std::mt19937(), bdata::seed = 2,
             bdata::distribution = std::uniform_real_distribution<double>(
                 1., std::numbers::pi - 1.))) ^
        bdata::random((bdata::engine = std::mt19937(), bdata::seed = 3,
                       bdata::distribution =
                           std::uniform_int_distribution<std::uint8_t>(0, 1))) ^
        bdata::random((bdata::engine = std::mt19937(), bdata::seed = 4,
                       bdata::distribution =
                           std::uniform_real_distribution<double>(-1_ns,
                                                                  1_ns))) ^
        bdata::xrange(ntests),
    pT, phi, theta, charge, time, index) {
  double dcharge = -1 + 2 * charge;
  static_cast<void>(index);

  using CylinderObserver = SurfaceObserver<CylinderSurface>;
  using ActorList = ActorList<DefaultActor, CylinderObserver>;

  // setup propagation options
  EigenPropagatorType::Options<ActorList> options(tgContext, mfContext);

  options.pathLimit = 20_m;
  options.stepping.maxStepSize = 1_cm;

  // set the surface to be passed by
  options.actor.get<CylinderObserver>().surface = mSurface.get();

  using so_result = typename CylinderObserver::State;

  // define start parameters
  double x = 0;
  double y = 0;
  double z = 0;
  double px = pT * std::cos(phi);
  double py = pT * std::sin(phi);
  double pz = pT / std::tan(theta);
  double q = dcharge;
  Vector3 pos(x, y, z);
  Vector3 mom(px, py, pz);
  BoundTrackParameters start = BoundTrackParameters::createCurvilinear(
      makeVector4(pos, time), mom.normalized(), q / mom.norm(), std::nullopt,
      ParticleHypothesis::pion());
  // propagate to the cylinder surface
  auto state = epropagator.makeState(options);
  epropagator.propagate(state, start).value();
  auto& sor = state.actor.get<so_result>();

  BOOST_CHECK_EQUAL(sor.surfaces_passed, 1u);
  CHECK_CLOSE_ABS(sor.surface_passed_r, 10., 1e-5);
}

BOOST_DATA_TEST_CASE(
    curvilinear_additive_,
    bdata::random((bdata::engine = std::mt19937(), bdata::seed = 0,
                   bdata::distribution = std::uniform_real_distribution<double>(
                       0.4_GeV, 10_GeV))) ^
        bdata::random(
            (bdata::engine = std::mt19937(), bdata::seed = 1,
             bdata::distribution = std::uniform_real_distribution<double>(
                 -std::numbers::pi, std::numbers::pi))) ^
        bdata::random(
            (bdata::engine = std::mt19937(), bdata::seed = 2,
             bdata::distribution = std::uniform_real_distribution<double>(
                 1., std::numbers::pi - 1.))) ^
        bdata::random((bdata::engine = std::mt19937(), bdata::seed = 3,
                       bdata::distribution =
                           std::uniform_int_distribution<std::uint8_t>(0, 1))) ^
        bdata::random((bdata::engine = std::mt19937(), bdata::seed = 4,
                       bdata::distribution =
                           std::uniform_real_distribution<double>(-1_ns,
                                                                  1_ns))) ^
        bdata::xrange(ntests),
    pT, phi, theta, charge, time, index) {
  double dcharge = -1 + 2 * charge;
  static_cast<void>(index);

  // setup propagation options - the tow step options
  EigenPropagatorType::Options<> options_2s(tgContext, mfContext);
  options_2s.pathLimit = 50_cm;
  options_2s.stepping.maxStepSize = 1_cm;

  // define start parameters
  double x = 0;
  double y = 0;
  double z = 0;
  double px = pT * std::cos(phi);
  double py = pT * std::sin(phi);
  double pz = pT / std::tan(theta);
  double q = dcharge;
  Vector3 pos(x, y, z);
  Vector3 mom(px, py, pz);
  /// a covariance matrix to transport
  Covariance cov;
  // take some major correlations (off-diagonals)
  cov << 10_mm, 0, 0.123, 0, 0.5, 0, 0, 10_mm, 0, 0.162, 0, 0, 0.123, 0, 0.1, 0,
      0, 0, 0, 0.162, 0, 0.1, 0, 0, 0.5, 0, 0, 0, 1. / (10_GeV), 0, 0, 0, 0, 0,
      0, 0;
  BoundTrackParameters start = BoundTrackParameters::createCurvilinear(
      makeVector4(pos, time), mom.normalized(), q / mom.norm(), cov,
      ParticleHypothesis::pion());
  // propagate to a path length of 100 with two steps of 50
  const auto& mid_parameters =
      epropagator.propagate(start, options_2s).value().endParameters;
  const auto& end_parameters_2s =
      epropagator.propagate(*mid_parameters, options_2s).value().endParameters;

  // setup propagation options - the one step options
  EigenPropagatorType::Options<> options_1s(tgContext, mfContext);
  options_1s.pathLimit = 100_cm;
  options_1s.stepping.maxStepSize = 1_cm;
  // propagate to a path length of 100 in one step
  const auto& end_parameters_1s =
      epropagator.propagate(start, options_1s).value().endParameters;

  // test that the propagation is additive
  CHECK_CLOSE_REL(end_parameters_1s->position(tgContext),
                  end_parameters_2s->position(tgContext), 0.001);

  BOOST_CHECK(end_parameters_1s->covariance().has_value());
  const auto& cov_1s = *(end_parameters_1s->covariance());
  BOOST_CHECK(end_parameters_2s->covariance().has_value());
  const auto& cov_2s = *(end_parameters_2s->covariance());

  // CHECK_CLOSE_COVARIANCE(cov_1s, cov_2s, 0.001);
  for (unsigned int i = 0; i < cov_1s.rows(); i++) {
    for (unsigned int j = 0; j < cov_1s.cols(); j++) {
      CHECK_CLOSE_OR_SMALL(cov_1s(i, j), cov_2s(i, j), 0.001, 1e-6);
    }
  }
}

BOOST_DATA_TEST_CASE(
    cylinder_additive_,
    bdata::random((bdata::engine = std::mt19937(), bdata::seed = 0,
                   bdata::distribution = std::uniform_real_distribution<double>(
                       0.4_GeV, 10_GeV))) ^
        bdata::random(
            (bdata::engine = std::mt19937(), bdata::seed = 1,
             bdata::distribution = std::uniform_real_distribution<double>(
                 -std::numbers::pi, std::numbers::pi))) ^
        bdata::random(
            (bdata::engine = std::mt19937(), bdata::seed = 2,
             bdata::distribution = std::uniform_real_distribution<double>(
                 1., std::numbers::pi - 1.))) ^
        bdata::random((bdata::engine = std::mt19937(), bdata::seed = 3,
                       bdata::distribution =
                           std::uniform_int_distribution<std::uint8_t>(0, 1))) ^
        bdata::random((bdata::engine = std::mt19937(), bdata::seed = 4,
                       bdata::distribution =
                           std::uniform_real_distribution<double>(-1_ns,
                                                                  1_ns))) ^
        bdata::xrange(ntests),
    pT, phi, theta, charge, time, index) {
  double dcharge = -1 + 2 * charge;
  static_cast<void>(index);

  // setup propagation options - 2 setp options
  EigenPropagatorType::Options<> options_2s(tgContext, mfContext);
  options_2s.pathLimit = 10_m;
  options_2s.stepping.maxStepSize = 1_cm;

  // define start parameters
  double x = 0;
  double y = 0;
  double z = 0;
  double px = pT * std::cos(phi);
  double py = pT * std::sin(phi);
  double pz = pT / std::tan(theta);
  double q = dcharge;
  Vector3 pos(x, y, z);
  Vector3 mom(px, py, pz);
  /// a covariance matrix to transport
  Covariance cov;
  // take some major correlations (off-diagonals)
  cov << 10_mm, 0, 0.123, 0, 0.5, 0, 0, 10_mm, 0, 0.162, 0, 0, 0.123, 0, 0.1, 0,
      0, 0, 0, 0.162, 0, 0.1, 0, 0, 0.5, 0, 0, 0, 1. / (10_GeV), 0, 0, 0, 0, 0,
      0, 0;
  BoundTrackParameters start = BoundTrackParameters::createCurvilinear(
      makeVector4(pos, time), mom.normalized(), q / mom.norm(), cov,
      ParticleHypothesis::pion());
  // propagate to a final surface with one stop in between
  const auto& mid_parameters =
      epropagator.propagate(start, *mSurface, options_2s).value().endParameters;

  const auto& end_parameters_2s =
      epropagator.propagate(*mid_parameters, *cSurface, options_2s)
          .value()
          .endParameters;

  // setup propagation options - one step options
  EigenPropagatorType::Options<> options_1s(tgContext, mfContext);
  options_1s.pathLimit = 10_m;
  options_1s.stepping.maxStepSize = 1_cm;
  // propagate to a final surface in one stop
  const auto& end_parameters_1s =
      epropagator.propagate(start, *cSurface, options_1s).value().endParameters;

  // test that the propagation is additive
  CHECK_CLOSE_REL(end_parameters_1s->position(tgContext),
                  end_parameters_2s->position(tgContext), 0.001);

  BOOST_CHECK(end_parameters_1s->covariance().has_value());
  const auto& cov_1s = (*(end_parameters_1s->covariance()));
  BOOST_CHECK(end_parameters_2s->covariance().has_value());
  const auto& cov_2s = (*(end_parameters_2s->covariance()));

  // CHECK_CLOSE_COVARIANCE(cov_1s, cov_2s, 0.001);
  for (unsigned int i = 0; i < cov_1s.rows(); i++) {
    for (unsigned int j = 0; j < cov_1s.cols(); j++) {
      CHECK_CLOSE_OR_SMALL(cov_1s(i, j), cov_2s(i, j), 0.001, 1e-6);
    }
  }
}

BOOST_AUTO_TEST_CASE(BasicPropagatorInterface) {
  auto field = std::make_shared<ConstantBField>(Vector3{0, 0, 2_T});
  EigenStepper<> eigenStepper{field};
  VoidNavigator navigator{};

  std::shared_ptr<PlaneSurface> startSurface =
      CurvilinearSurface(Vector3::Zero(), Vector3::UnitX()).planeSurface();
  std::shared_ptr<PlaneSurface> targetSurface =
      CurvilinearSurface(Vector3::UnitX() * 20_mm, Vector3::UnitX())
          .planeSurface();

  BoundVector startPars;
  startPars << 0, 0, 0, std::numbers::pi / 2., 1 / 1_GeV, 0;

  BoundTrackParameters startParameters{startSurface, startPars, std::nullopt,
                                       ParticleHypothesis::pion()};

  BoundTrackParameters startCurv = BoundTrackParameters::createCurvilinear(
      Vector4::Zero(), Vector3::UnitX(), 1. / 1_GeV, std::nullopt,
      ParticleHypothesis::pion());

  auto gctx = GeometryContext::dangerouslyDefaultConstruct();
  MagneticFieldContext mctx;

  {
    EigenPropagatorType::Options<> options{gctx, mctx};

    Propagator propagator{eigenStepper, navigator};
    static_assert(std::is_base_of_v<BasePropagator, decltype(propagator)>,
                  "Propagator does not inherit from BasePropagator");
    const BasePropagator* base =
        static_cast<const BasePropagator*>(&propagator);

    // Ensure the propagation does the same thing
    auto result =
        propagator.propagate(startParameters, *targetSurface, options);
    BOOST_REQUIRE(result.ok());
    BOOST_CHECK_EQUAL(&result.value().endParameters.value().referenceSurface(),
                      targetSurface.get());

    auto resultBase =
        base->propagateToSurface(startParameters, *targetSurface,
                                 static_cast<PropagatorPlainOptions>(options));

    BOOST_REQUIRE(resultBase.ok());
    BOOST_CHECK_EQUAL(&resultBase.value().referenceSurface(),
                      targetSurface.get());

    BOOST_CHECK_EQUAL(result.value().endParameters.value().parameters(),
                      resultBase.value().parameters());

    // Propagation call with curvilinear also works
    auto resultCurv =
        base->propagateToSurface(startCurv, *targetSurface,
                                 static_cast<PropagatorPlainOptions>(options));
    BOOST_CHECK(resultCurv.ok());
  }

  StraightLineStepper slStepper{};
  {
    Propagator<StraightLineStepper>::Options<> options{gctx, mctx};

    Propagator propagator{slStepper, navigator};
    static_assert(std::is_base_of_v<BasePropagator, decltype(propagator)>,
                  "Propagator does not inherit from BasePropagator");
    const BasePropagator* base =
        static_cast<const BasePropagator*>(&propagator);

    // Ensure the propagation does the same thing
    auto result =
        propagator.propagate(startParameters, *targetSurface, options);
    BOOST_REQUIRE(result.ok());
    BOOST_CHECK_EQUAL(&result.value().endParameters.value().referenceSurface(),
                      targetSurface.get());

    auto resultBase =
        base->propagateToSurface(startParameters, *targetSurface,
                                 static_cast<PropagatorPlainOptions>(options));

    BOOST_REQUIRE(resultBase.ok());
    BOOST_CHECK_EQUAL(&resultBase.value().referenceSurface(),
                      targetSurface.get());

    BOOST_CHECK_EQUAL(result.value().endParameters.value().parameters(),
                      resultBase.value().parameters());

    // Propagation call with curvilinear also works
    auto resultCurv =
        base->propagateToSurface(startCurv, *targetSurface,
                                 static_cast<PropagatorPlainOptions>(options));
    BOOST_CHECK(resultCurv.ok());
  }

  EigenStepper<EigenStepperDenseExtension> denseEigenStepper{field};

  {
    Propagator propagator{denseEigenStepper, navigator};
    static_assert(!std::is_base_of_v<BasePropagator, decltype(propagator)>,
                  "Propagator unexpectedly inherits from BasePropagator");
  }
}

// Coincident additional surfaces are reached by steps of zero length, which
// must not leave a zero step constraint for the step to the path limit.
BOOST_AUTO_TEST_CASE(AlreadyOnAdditionalSurfaceIsReachedByZeroStep) {
  Propagator propagator{StraightLineStepper{}, VoidNavigator{}};
  auto gctx = GeometryContext::dangerouslyDefaultConstruct();
  MagneticFieldContext mctx;

  BoundTrackParameters start = BoundTrackParameters::createCurvilinear(
      Vector4::Zero(), Vector3::UnitX(), 1. / 1_GeV, std::nullopt,
      ParticleHypothesis::pion());
  auto first =
      CurvilinearSurface(Vector3::Zero(), Vector3::UnitX()).planeSurface();
  auto second =
      CurvilinearSurface(Vector3::Zero(), Vector3::UnitX()).planeSurface();

  decltype(propagator)::Options<> options{gctx, mctx};
  options.navigation.registerAdditionalSurface(*first);
  options.navigation.registerAdditionalSurface(*second);
  options.pathLimit = 1_mm;
  options.maxSteps = 3;

  auto result = propagator.propagate(start, options);
  BOOST_REQUIRE(result.ok());
  CHECK_CLOSE_ABS(result->pathLength, 1_mm, 1_nm);
  BOOST_CHECK_EQUAL(result->statistics.stepping.nSuccessfulSteps, 3);
}

// A target behind the start is not reached, so the caller selects the
// direction
BOOST_AUTO_TEST_CASE(TargetBehindStart) {
  auto field = std::make_shared<ConstantBField>(Vector3{0, 0, 2_T});
  Propagator propagator{EigenStepper<>{field}, VoidNavigator{}};

  auto gctx = GeometryContext::dangerouslyDefaultConstruct();
  MagneticFieldContext mctx;

  BoundTrackParameters start = BoundTrackParameters::createCurvilinear(
      Vector4::Zero(), Vector3::UnitX(), 1. / 1_GeV, std::nullopt,
      ParticleHypothesis::pion());
  auto target = Surface::makeShared<PerigeeSurface>(Vector3{-10_mm, 0, 0});

  EigenPropagatorType::Options<> options{gctx, mctx};
  BOOST_CHECK(!propagator.propagate(start, *target, options).ok());

  options.direction = Direction::Backward();
  auto result = propagator.propagate(start, *target, options);
  BOOST_REQUIRE(result.ok());
  BOOST_CHECK_EQUAL(&result->endParameters->referenceSurface(), target.get());
  CHECK_CLOSE_ABS(result->pathLength, -10_mm, 1_um);
}

// A track that turns before reaching the target may keep trying backward
// corrections. The existing step limit bounds those attempts.
BOOST_AUTO_TEST_CASE(UnreachableTargetStopsAtStepLimit) {
  auto field = std::make_shared<ConstantBField>(Vector3{0, 0, 2_T});
  Propagator propagator{EigenStepper<>{field}, VoidNavigator{}};

  auto gctx = GeometryContext::dangerouslyDefaultConstruct();
  MagneticFieldContext mctx;

  // The radius of the track is about 167 mm
  BoundTrackParameters start = BoundTrackParameters::createCurvilinear(
      Vector4::Zero(), Vector3::UnitX(), 1. / 100_MeV, std::nullopt,
      ParticleHypothesis::pion());
  const Transform3 transform(
      Translation3(Vector3{500_mm, 0, 0}) *
      AngleAxis3(std::numbers::pi / 2, Vector3::UnitY()));
  const std::shared_ptr<const Surface> unbounded =
      Surface::makeShared<PlaneSurface>(transform);
  const std::shared_ptr<const Surface> bounded =
      Surface::makeShared<PlaneSurface>(
          transform, std::make_shared<RectangleBounds>(2_m, 2_m));

  for (const auto& [name, target] :
       {std::pair{"unbounded", unbounded}, std::pair{"bounded", bounded}}) {
    BOOST_TEST_CONTEXT(name) {
      EigenPropagatorType::Options<> options{gctx, mctx};
      options.maxSteps = 200;
      options.loopProtection = false;
      auto result = propagator.propagate(start, *target, options);
      BOOST_REQUIRE(!result.ok());
      BOOST_CHECK_EQUAL(
          result.error(),
          make_error_code(PropagatorError::StepCountLimitReached));
    }
  }
}

// The point of closest approach to a perigee moves with the direction. Reached
// on another surface shortly before it, the propagation targets a second
// surface just past it, which the straight line puts closer. That surface
// leaves the perigee behind, and the propagation steps back onto it.
BOOST_AUTO_TEST_CASE(TargetCrossedByTheLastStep) {
  auto field = std::make_shared<ConstantBField>(Vector3{0, 0, 2_T});
  Propagator propagator{EigenStepper<>{field}, VoidNavigator{}};

  auto gctx = GeometryContext::dangerouslyDefaultConstruct();
  MagneticFieldContext mctx;

  auto target = Surface::makeShared<PerigeeSurface>(Vector3::Zero());

  // A plane across the track at the path length
  const auto planeAt = [&](const BoundTrackParameters& start,
                           double pathLength) {
    EigenPropagatorType::Options<> options{gctx, mctx};
    options.pathLimit = pathLength;
    auto result = propagator.propagate(start, options);
    BOOST_REQUIRE(result.ok());
    const BoundTrackParameters& parameters = result->endParameters.value();
    return CurvilinearSurface(parameters.position(gctx), parameters.direction())
        .planeSurface();
  };

  for (double startX : {-50_mm, -200_mm, -500_mm}) {
    for (double momentum : {0.5_GeV, 2_GeV}) {
      BoundTrackParameters start = BoundTrackParameters::createCurvilinear(
          Vector4{startX, 5_mm, 0, 0}, Vector3::UnitX(), 1. / momentum,
          std::nullopt, ParticleHypothesis::pion());

      EigenPropagatorType::Options<> options{gctx, mctx};
      auto direct = propagator.propagate(start, *target, options);
      BOOST_REQUIRE(direct.ok());
      const double pathLength = direct->pathLength;

      for (double before : {2_mm, 10_mm, 20_mm}) {
        for (double past : {10_um, 100_um, 1_mm}) {
          if (before >= pathLength) {
            continue;
          }
          BOOST_TEST_CONTEXT("start x " << startX << ", momentum " << momentum
                                        << ", before " << before << ", past "
                                        << past) {
            auto first = planeAt(start, pathLength - before);
            auto second = planeAt(start, pathLength + past);

            EigenPropagatorType::Options<> withPlanes{gctx, mctx};
            withPlanes.navigation.registerAdditionalSurface(*first);
            withPlanes.navigation.registerAdditionalSurface(*second);
            auto result = propagator.propagate(start, *target, withPlanes);
            BOOST_CHECK(result.ok());
            if (result.ok()) {
              BOOST_CHECK_EQUAL(&result->endParameters->referenceSurface(),
                                target.get());
              CHECK_CLOSE_ABS(result->pathLength, pathLength, 1_um);
            }
          }
        }
      }
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests

ACTS_POP_IGNORE_DEPRECATED()
