// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/Navigator.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/detail/SteppingLogger.hpp"
#include "Acts/Utilities/Diagnostics.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsTests/CommonHelpers/CubicTrackingGeometry.hpp"

// The actor loop is under test or the reference here
ACTS_PUSH_IGNORE_DEPRECATED()

using namespace Acts;
using namespace UnitLiterals;
using namespace ActsTests;

/// These tests intend to check the behaviour of the navigator in cases where
/// the straight-line approach for the layer resolving can fail. This is in
/// particular the case with bent tracks in telescope-like geometries, and can
/// be fixed by not doing the bounds check in the initial resolving.

using MagneticField = ConstantBField;
using Stepper = EigenStepper<>;
using TestPropagator = Propagator<Stepper, Navigator>;

const auto geoCtx = GeometryContext::dangerouslyDefaultConstruct();
const MagneticFieldContext magCtx;

std::vector<double> xPositionsOfPassedSurfaces(Navigator::Config navCfg,
                                               double bz) {
  auto magField = std::make_shared<MagneticField>(Vector3(0.0, 0.0, bz));
  CubicTrackingGeometry cubicBuilder(geoCtx);

  navCfg.trackingGeometry = cubicBuilder();
  Stepper stepper(std::move(magField));
  TestPropagator propagator(
      stepper, Navigator(navCfg, getDefaultLogger("nav", Logging::VERBOSE)),
      getDefaultLogger("nav", Logging::VERBOSE));

  // Start with a slightly tilted direction that does not hit the surfaces at
  // x=2000 with 0 B-Field
  Vector3 dir = Vector3{1.0_m, 0.3_m, 0.0_m};

  // Start a bit in the volume 2, so we do not have any boundary checking for
  // the volume transition in the log
  BoundTrackParameters start = BoundTrackParameters::createCurvilinear(
      Vector4(0.01, 0, 0, 0), dir.normalized(), 1 / 1_GeV, std::nullopt,
      ParticleHypothesis::pion());

  TestPropagator::Options<ActorList<DefaultActor, detail::SteppingLogger>> opts(
      geoCtx, magCtx);

  auto state = propagator.makeState(opts);
  auto res = propagator.propagate(state, start);

  BOOST_CHECK(res.ok());

  const auto &stepLog = state.actor.get<detail::SteppingLogger::State>();

  std::vector<double> xPositions;
  for (const auto &step : stepLog.steps) {
    if (step.surface) {
      xPositions.push_back(step.surface->center(geoCtx)[ePos0]);
    }
  }

  return xPositions;
}

BOOST_AUTO_TEST_CASE(with_boundary_check_no_bfield) {
  auto navCfg = Navigator::Config{};
  const auto xPositions = xPositionsOfPassedSurfaces(navCfg, 0.0_T);

  // without bfield we exit at the side so we don't hit the surfaces at x ~
  // 2000 and also not the boundary surface at x = 3000, regardless of the
  // boundary checking
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 999.0), 1);
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 1001.0),
                    1);
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 1999.0),
                    0);
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 2001.0),
                    0);
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 3000.0),
                    0);
}

BOOST_AUTO_TEST_CASE(with_boundary_check_with_bfield) {
  auto navCfg = Navigator::Config{};
  const auto xPositions = xPositionsOfPassedSurfaces(navCfg, 0.5_T);

  // With default navigation config we miss the surfaces at x ~ 2000, but hit
  // the boundary surface at x = 3000
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 999.0), 1);
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 1001.0),
                    1);
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 1999.0),
                    0);
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 2001.0),
                    0);
  BOOST_CHECK_EQUAL(std::count(xPositions.begin(), xPositions.end(), 3000.0),
                    1);
}

ACTS_POP_IGNORE_DEPRECATED()
