// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/TrackingVolume.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Propagator/ActorList.hpp"
#include "Acts/Propagator/DefaultActor.hpp"
#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/Navigator.hpp"
#include "Acts/Propagator/Propagation.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Surfaces/CylinderSurface.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/Diagnostics.hpp"
#include "ActsTests/CommonHelpers/CylindricalTrackingGeometry.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numbers>
#include <utility>
#include <vector>

// The actor loop is under test or the reference here
ACTS_PUSH_IGNORE_DEPRECATED()

namespace bdata = boost::unit_test::data;

using namespace Acts;
using namespace Acts::UnitLiterals;

namespace ActsTests {

namespace {

const auto gctx = GeometryContext::dangerouslyDefaultConstruct();
const MagneticFieldContext mctx;

// The builder owns the detector elements, so it must outlive the geometry
CylindricalTrackingGeometry geometryBuilder(gctx);
const auto geometry = geometryBuilder();

using TestStepper = EigenStepper<>;
using TestPropagator = Propagator<TestStepper, Navigator>;

TestPropagator makePropagator() {
  auto field = std::make_shared<ConstantBField>(Vector3(0, 0, 2_T));
  return TestPropagator(TestStepper(field), Navigator({geometry}));
}

/// What the caller sees after one step
struct StepRecord {
  const Surface* surface = nullptr;
  Vector3 position = Vector3::Zero();
  Vector3 direction = Vector3::Zero();
  double pathLength = 0;
  std::size_t steps = 0;

  bool operator==(const StepRecord&) const = default;
};

/// Records every step of the actor loop, as an actor of the old interface
struct StepRecorder {
  struct State {
    std::vector<StepRecord> records;
  };

  template <typename propagator_state_t, typename stepper_t,
            typename navigator_t>
  Result<void> act(propagator_state_t& state, const stepper_t& stepper,
                   const navigator_t& navigator, State& actorState,
                   const Logger& /*logger*/) const {
    if (state.stage == PropagatorStage::postStep) {
      actorState.records.push_back({navigator.currentSurface(state.navigation),
                                    stepper.position(state.stepping),
                                    stepper.direction(state.stepping),
                                    state.pathLength, state.steps});
    }
    return Result<void>::success();
  }
};

BoundTrackParameters makeStart(double phi, double theta, double p, double q) {
  BoundMatrix covariance = BoundMatrix::Identity() * 1e-4;
  return BoundTrackParameters::createCurvilinear(Vector4::Zero(), phi, theta,
                                                 q / p, covariance,
                                                 ParticleHypothesis::pion());
}

struct Outcome {
  std::vector<StepRecord> records;
  Result<TestPropagator::ResultType> result =
      Result<TestPropagator::ResultType>::failure(PropagatorError::Failure);
};

struct Setup {
  double pathLimit = std::numeric_limits<double>::max();
  Direction direction = Direction::Forward();
  unsigned int maxSteps = 1000;
};

template <typename options_t>
void configure(options_t& options, const Setup& setup) {
  options.pathLimit = setup.pathLimit;
  options.direction = setup.direction;
  options.maxSteps = setup.maxSteps;
}

Outcome runActorLoop(const TestPropagator& propagator,
                     const BoundTrackParameters& start, const Surface* target,
                     const Setup& setup) {
  using Actors = ActorList<DefaultActor, StepRecorder>;
  TestPropagator::Options<Actors> options(gctx, mctx);
  configure(options, setup);
  auto state = propagator.makeState(options);
  Outcome outcome;
  outcome.result = propagator.propagate(state, start, target, true);
  outcome.records = state.actor.get<StepRecorder::State>().records;
  return outcome;
}

Outcome runStepLoop(const TestPropagator& propagator,
                    const BoundTrackParameters& start, const Surface* target,
                    const Setup& setup) {
  TestPropagator::Options<> options(gctx, mctx);
  configure(options, setup);
  Propagation propagation(propagator, options);
  Outcome outcome;
  if (auto init = propagation.initialize(start, target); !init.ok()) {
    outcome.result = init.error();
    return outcome;
  }
  while (true) {
    if (auto res = propagation.advance(); !res.ok()) {
      outcome.result = res.error();
      return outcome;
    }
    if (propagation.stopReason().has_value()) {
      break;
    }
    outcome.records.push_back({propagation.currentSurface(),
                               propagation.position(), propagation.direction(),
                               propagation.state().pathLength,
                               propagation.state().steps});
  }
  outcome.result = propagation.finalize();
  return outcome;
}

void checkSameOutcome(const Outcome& actorLoop, const Outcome& stepLoop) {
  BOOST_REQUIRE_EQUAL(actorLoop.records.size(), stepLoop.records.size());
  for (std::size_t i = 0; i < actorLoop.records.size(); ++i) {
    BOOST_CHECK(actorLoop.records[i] == stepLoop.records[i]);
  }
  BOOST_REQUIRE_EQUAL(actorLoop.result.ok(), stepLoop.result.ok());
  if (!actorLoop.result.ok()) {
    BOOST_CHECK(actorLoop.result.error() == stepLoop.result.error());
    return;
  }
  const auto& a = *actorLoop.result;
  const auto& b = *stepLoop.result;
  BOOST_CHECK_EQUAL(a.steps, b.steps);
  BOOST_CHECK_EQUAL(a.pathLength, b.pathLength);
  BOOST_REQUIRE_EQUAL(a.endParameters.has_value(), b.endParameters.has_value());
  if (a.endParameters.has_value()) {
    BOOST_CHECK(a.endParameters->parameters() == b.endParameters->parameters());
    BOOST_CHECK(*a.endParameters->covariance() ==
                *b.endParameters->covariance());
    // Curvilinear end surfaces are new objects in each result
    const Surface& sa = a.endParameters->referenceSurface();
    const Surface& sb = b.endParameters->referenceSurface();
    BOOST_CHECK_EQUAL(sa.geometryId(), sb.geometryId());
    BOOST_CHECK(sa.localToGlobalTransform(gctx).matrix() ==
                sb.localToGlobalTransform(gctx).matrix());
  }
}

const auto phis = bdata::xrange(-3.0, 3.0, 1.1);
const auto thetas = bdata::make({0.3, 1.0, std::numbers::pi / 2, 2.4});
const auto momenta = bdata::make({0.3_GeV, 1_GeV, 10_GeV});
const auto charges = bdata::make({-1., 1.});

}  // namespace

BOOST_AUTO_TEST_SUITE(PropagatorSuite)

BOOST_DATA_TEST_CASE(PropagationStepsLikeActorLoop,
                     phis * thetas * momenta * charges, phi, theta, p, q) {
  const auto propagator = makePropagator();
  const auto start = makeStart(phi, theta, p, q);

  const auto target =
      Surface::makeShared<CylinderSurface>(Transform3::Identity(), 100_mm, 2_m);

  // To the end of the world, with a path limit inside the geometry, backward,
  // with a step count limit, and to a target surface inside the geometry
  const std::vector<std::pair<const Surface*, Setup>> cases = {
      {nullptr, {}},
      {nullptr, {.pathLimit = 120_mm}},
      {nullptr, {.direction = Direction::Backward()}},
      {nullptr, {.maxSteps = 5}},
      {target.get(), {}},
  };
  for (const auto& [surface, setup] : cases) {
    checkSameOutcome(runActorLoop(propagator, start, surface, setup),
                     runStepLoop(propagator, start, surface, setup));
  }
}

BOOST_AUTO_TEST_CASE(PropagationAdvancesToSurfaces) {
  const auto propagator = makePropagator();
  const auto start = makeStart(0.3, 1.2, 1_GeV, 1);

  const Outcome actorLoop = runActorLoop(propagator, start, nullptr, {});
  BOOST_REQUIRE(actorLoop.result.ok());
  std::vector<const Surface*> expected;
  for (const auto& record : actorLoop.records) {
    if (record.surface != nullptr) {
      expected.push_back(record.surface);
    }
  }
  BOOST_REQUIRE(!expected.empty());

  Propagation propagation(propagator, TestPropagator::Options<>(gctx, mctx));
  BOOST_REQUIRE(propagation.initialize(start).ok());
  std::vector<const Surface*> surfaces;
  while (true) {
    BOOST_REQUIRE(propagation.advanceToNextSurface().ok());
    if (propagation.stopReason().has_value()) {
      break;
    }
    BOOST_REQUIRE(propagation.currentSurface() != nullptr);
    surfaces.push_back(propagation.currentSurface());
  }
  BOOST_CHECK(surfaces == expected);
  BOOST_CHECK(propagation.stopReason() == PropagationStop::endOfWorld);

  auto result = propagation.finalize();
  BOOST_REQUIRE(result.ok());
  BOOST_CHECK_EQUAL(result->pathLength, actorLoop.result->pathLength);
}

BOOST_AUTO_TEST_CASE(PropagationStopConditions) {
  const auto propagator = makePropagator();
  const auto start = makeStart(0.3, 1.2, 1_GeV, 1);

  auto stopOf = [&](const Surface* target, double pathLimit) {
    TestPropagator::Options<> options(gctx, mctx);
    options.pathLimit = pathLimit;
    Propagation propagation(propagator, options);
    BOOST_REQUIRE(propagation.initialize(start, target).ok());
    BOOST_CHECK(!propagation.stopReason().has_value());
    bool targetSeen = false;
    while (true) {
      BOOST_REQUIRE(propagation.advanceToNextSurface().ok());
      if (propagation.stopReason().has_value()) {
        break;
      }
      targetSeen |= propagation.currentSurface() == target;
    }
    const PropagationStop stop = *propagation.stopReason();
    // The caller sees the target surface before the stop, and the propagation
    // is still on it afterwards
    BOOST_CHECK_EQUAL(targetSeen, stop == PropagationStop::target);
    if (stop == PropagationStop::target) {
      BOOST_CHECK_EQUAL(propagation.currentSurface(), target);
    }

    // A stopped propagation does not step
    const std::size_t steps = propagation.state().steps;
    const double pathLength = propagation.state().pathLength;
    BOOST_REQUIRE(propagation.advanceToNextSurface().ok());
    BOOST_CHECK(propagation.stopReason() == stop);
    BOOST_CHECK_EQUAL(propagation.state().steps, steps);
    BOOST_CHECK_EQUAL(propagation.state().pathLength, pathLength);

    // A new start clears the stop
    BOOST_REQUIRE(propagation.initialize(start, target).ok());
    BOOST_CHECK(!propagation.stopReason().has_value());
    return stop;
  };

  const auto target =
      Surface::makeShared<CylinderSurface>(Transform3::Identity(), 100_mm, 2_m);
  BOOST_CHECK_EQUAL(stopOf(target.get(), std::numeric_limits<double>::max()),
                    PropagationStop::target);
  BOOST_CHECK_EQUAL(stopOf(nullptr, 50_mm), PropagationStop::pathLimit);
  BOOST_CHECK_EQUAL(stopOf(nullptr, std::numeric_limits<double>::max()),
                    PropagationStop::endOfWorld);
}

BOOST_AUTO_TEST_CASE(PropagationVolumeConstraint) {
  const auto propagator = makePropagator();
  const auto start = makeStart(0.3, 1.2, 1_GeV, 1);

  TestPropagator::Options<> options(gctx, mctx);
  Propagation unconstrained(propagator, options);
  BOOST_REQUIRE(unconstrained.initialize(start).ok());
  BOOST_REQUIRE(unconstrained.currentVolume() != nullptr);
  const TrackingVolume* startVolume = unconstrained.currentVolume();

  options.constrainToVolumeIds = {
      static_cast<std::uint32_t>(startVolume->geometryId().volume())};
  Propagation propagation(propagator, options);
  BOOST_REQUIRE(propagation.initialize(start).ok());
  while (!propagation.stopReason().has_value()) {
    BOOST_REQUIRE(propagation.advance().ok());
  }
  BOOST_CHECK(propagation.stopReason() == PropagationStop::volumeConstraint);
  BOOST_REQUIRE(propagation.currentVolume() != nullptr);
  BOOST_CHECK_NE(propagation.currentVolume(), startVolume);
}

BOOST_AUTO_TEST_CASE(PropagationCallerBreak) {
  const auto propagator = makePropagator();
  const auto start = makeStart(0.3, 1.2, 1_GeV, 1);

  // The caller stops at the first surface, and the same propagation starts
  // again from there
  Propagation propagation(propagator, TestPropagator::Options<>(gctx, mctx));
  BOOST_REQUIRE(propagation.initialize(start).ok());
  // The start surface is the current one, also if it is no detector surface
  BOOST_CHECK_EQUAL(propagation.currentSurface(), &start.referenceSurface());
  BOOST_REQUIRE(propagation.advanceToNextSurface().ok());
  BOOST_REQUIRE(propagation.currentSurface() != nullptr);
  const Surface& first = *propagation.currentSurface();
  // The caller ended the loop, so the propagation has no reason to stop
  BOOST_CHECK(!propagation.stopReason().has_value());

  auto result = propagation.finalize();
  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE(result->endParameters.has_value());
  BOOST_CHECK_EQUAL(&result->endParameters->referenceSurface(), &first);

  BOOST_REQUIRE(propagation.initialize(*result->endParameters).ok());
  BOOST_CHECK_EQUAL(propagation.state().steps, 0u);
  BOOST_CHECK_EQUAL(propagation.currentSurface(), &first);
  BOOST_REQUIRE(propagation.advanceToNextSurface().ok());
  BOOST_REQUIRE(!propagation.stopReason().has_value());
  BOOST_CHECK_NE(propagation.currentSurface(), &first);
}

BOOST_AUTO_TEST_CASE(PropagationReuse) {
  const auto propagator = makePropagator();
  const auto first = makeStart(0.3, 1.2, 1_GeV, 1);
  const auto second = makeStart(-1.4, 2.0, 0.5_GeV, -1);
  const auto target =
      Surface::makeShared<CylinderSurface>(Transform3::Identity(), 100_mm, 2_m);

  auto follow = [&](auto& propagation) {
    std::vector<std::pair<const Surface*, Vector3>> visits;
    while (true) {
      BOOST_REQUIRE(propagation.advanceToNextSurface().ok());
      if (propagation.stopReason().has_value()) {
        return visits;
      }
      visits.emplace_back(propagation.currentSurface(), propagation.position());
    }
  };

  // A propagation that stopped starts again like a new one
  Propagation reused(propagator, TestPropagator::Options<>(gctx, mctx));
  BOOST_REQUIRE(reused.initialize(first, target.get()).ok());
  follow(reused);
  BOOST_CHECK(reused.stopReason() == PropagationStop::target);
  BOOST_REQUIRE(reused.initialize(second).ok());
  const auto reusedVisits = follow(reused);

  Propagation fresh(propagator, TestPropagator::Options<>(gctx, mctx));
  BOOST_REQUIRE(fresh.initialize(second).ok());
  BOOST_CHECK(reusedVisits == follow(fresh));
  BOOST_CHECK(reused.stopReason() == fresh.stopReason());
  BOOST_CHECK_EQUAL(reused.state().pathLength, fresh.state().pathLength);

  // A failed start does not keep the stop of the previous propagation
  BOOST_REQUIRE(reused.stopReason().has_value());
  const auto outside = BoundTrackParameters::createCurvilinear(
      Vector4(100_m, 0, 0, 0), 0.3, 1.2, 1 / 1_GeV, std::nullopt,
      ParticleHypothesis::pion());
  BOOST_REQUIRE(!reused.initialize(outside).ok());
  BOOST_CHECK(!reused.stopReason().has_value());
}

BOOST_AUTO_TEST_CASE(PropagationKeepsStartSurface) {
  const auto propagator = makePropagator();

  // The start parameters, and with them the curvilinear surface, are gone
  // after the start, but the propagation is still on that surface
  Propagation propagation(propagator, TestPropagator::Options<>(gctx, mctx));
  std::weak_ptr<const Surface> startSurface;
  {
    const auto start = makeStart(0.3, 1.2, 1_GeV, 1);
    startSurface = start.referenceSurface().getSharedPtr();
    BOOST_REQUIRE(propagation.initialize(start).ok());
  }
  BOOST_REQUIRE(!startSurface.expired());
  BOOST_CHECK_EQUAL(propagation.currentSurface(), startSurface.lock().get());

  // A new start releases it
  const auto next = makeStart(-1.4, 2.0, 0.5_GeV, -1);
  BOOST_REQUIRE(propagation.initialize(next).ok());
  BOOST_CHECK(startSurface.expired());
}

BOOST_AUTO_TEST_CASE(PropagationRunObserves) {
  const auto propagator = makePropagator();
  const auto start = makeStart(0.3, 1.2, 1_GeV, 1);
  const TestPropagator::Options<> options(gctx, mctx);

  const auto expected = runStepLoop(propagator, start, nullptr, {});
  BOOST_REQUIRE(expected.result.ok());

  Propagation propagation(propagator, options);
  BOOST_REQUIRE(propagation.initialize(start).ok());
  std::size_t calls = 0;
  std::size_t stoppedCalls = 0;
  const auto result = propagation.run([&](auto& p) {
    ++calls;
    stoppedCalls += p.stopReason().has_value() ? 1 : 0;
    return Result<void>::success();
  });
  BOOST_REQUIRE(result.ok());
  // Before the first step, after every step and after the stop
  BOOST_CHECK_EQUAL(calls, expected.records.size() + 2);
  BOOST_CHECK_EQUAL(stoppedCalls, 1u);
  BOOST_CHECK_EQUAL(result->pathLength, expected.result->pathLength);

  // A failing observer ends the run
  BOOST_REQUIRE(propagation.initialize(start).ok());
  const auto failed = propagation.run([](auto& /*p*/) {
    return Result<void>::failure(PropagatorError::Failure);
  });
  BOOST_REQUIRE(!failed.ok());
  BOOST_CHECK(failed.error() == PropagatorError::Failure);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests

ACTS_POP_IGNORE_DEPRECATED()
