// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/detail/TestSourceLink.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/SolenoidBField.hpp"
#include "Acts/Propagator/AdaptiveStepTolerance.hpp"
#include "Acts/Propagator/AtlasStepper.hpp"
#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/Navigator.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/StraightLineStepper.hpp"
#include "Acts/Propagator/SympyStepper.hpp"
#include "Acts/TrackFitting/GainMatrixSmoother.hpp"
#include "Acts/TrackFitting/GainMatrixUpdater.hpp"
#include "Acts/TrackFitting/KalmanFitter.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <functional>
#include <memory>
#include <optional>
#include <random>
#include <utility>

#include "FitterTestsCommon.hpp"

using namespace Acts;
using namespace Acts::detail::Test;
using namespace Acts::UnitLiterals;

namespace ActsTests {

using StraightPropagator =
    Acts::Propagator<Acts::StraightLineStepper, Acts::Navigator>;
using ConstantFieldStepper = Acts::EigenStepper<>;
using ConstantFieldPropagator =
    Acts::Propagator<ConstantFieldStepper, Acts::Navigator>;

using KalmanUpdater = Acts::GainMatrixUpdater;
using KalmanSmoother = Acts::GainMatrixSmoother;
using KalmanFitter =
    Acts::KalmanFitter<ConstantFieldPropagator, VectorMultiTrajectory>;

static const auto pion = Acts::ParticleHypothesis::pion();

KalmanUpdater kfUpdater;
KalmanSmoother kfSmoother;

// Construct initial track parameters.
Acts::BoundTrackParameters makeParameters(
    const Acts::ParticleHypothesis& particleHypothesis = pion) {
  // create covariance matrix from reasonable standard deviations
  Acts::BoundVector stddev;
  stddev[Acts::eBoundLoc0] = 100_um;
  stddev[Acts::eBoundLoc1] = 100_um;
  stddev[Acts::eBoundTime] = 25_ns;
  stddev[Acts::eBoundDir0] = 2_degree;
  stddev[Acts::eBoundDir1] = 2_degree;
  stddev[Acts::eBoundQOverP] = 1 / 100_GeV;
  Acts::BoundMatrix cov = stddev.cwiseProduct(stddev).asDiagonal();
  // define a track in the transverse plane along x
  Acts::Vector4 mPos4(-3_m, 0., 0., 42_ns);
  return Acts::BoundTrackParameters::createCurvilinear(
      mPos4, 0_degree, 90_degree, 1_e / 1_GeV, cov, particleHypothesis);
}

// Instantiate the tester
const FitterTester tester;

// reconstruction propagator and fitter
auto kfLogger = getDefaultLogger("KalmanFilter", Logging::INFO);
const auto kfZeroPropagator =
    makeConstantFieldPropagator<ConstantFieldStepper>(tester.geometry, 0_T);
const auto kfZero = KalmanFitter(kfZeroPropagator, std::move(kfLogger));

std::default_random_engine rng(42);

auto makeDefaultKalmanFitterOptions() {
  KalmanFitterExtensions<VectorMultiTrajectory> extensions;
  extensions.calibrator
      .connect<&testSourceLinkCalibratorStrict<VectorMultiTrajectory>>();
  extensions.updater.connect<&KalmanUpdater::operator()<VectorMultiTrajectory>>(
      &kfUpdater);
  extensions.smoother
      .connect<&KalmanSmoother::operator()<VectorMultiTrajectory>>(&kfSmoother);
  extensions.surfaceAccessor.connect<
      &Acts::detail::Test::TestSourceLink::SurfaceAccessor::operator()>(
      &tester.surfaceAccessor);

  return KalmanFitterOptions(
      tester.geoCtx, tester.magCtx, tester.calCtx, extensions,
      PropagatorPlainOptions(tester.geoCtx, tester.magCtx));
}

/// Checks that the calibrator is never handed a track state whose "best
/// available" parameters have not been computed yet, see
/// https://github.com/acts-project/acts/issues/5777
struct CalibratorContractChecker {
  mutable std::size_t nCalls = 0;

  template <typename trajectory_t>
  void operator()(const GeometryContext& gctx, const CalibrationContext& cctx,
                  const SourceLink& sourceLink,
                  typename trajectory_t::TrackStateProxy trackState) const {
    // filtering and smoothing have not happened yet, so the corresponding
    // components must not be allocated
    BOOST_CHECK(!trackState.hasFiltered());
    BOOST_CHECK(!trackState.hasSmoothed());
    // consequently the best available parameters are the predicted ones. we
    // compare the storage addresses to make sure no copy is involved
    BOOST_REQUIRE(trackState.hasPredicted());
    BOOST_CHECK_EQUAL(trackState.parameters().data(),
                      trackState.predicted().data());
    BOOST_CHECK_EQUAL(trackState.covariance().data(),
                      trackState.predictedCovariance().data());
    BOOST_CHECK(trackState.parameters().allFinite());
    BOOST_CHECK(trackState.covariance().allFinite());

    ++nCalls;

    testSourceLinkCalibrator<trajectory_t>(gctx, cctx, sourceLink, trackState);
  }
};

BOOST_AUTO_TEST_SUITE(TrackFittingSuite)

// The calibrator must see valid parameters. Before
// https://github.com/acts-project/acts/issues/5777 the filtered parameters
// were allocated up front, so `parameters()` returned uninitialized memory.
BOOST_AUTO_TEST_CASE(CalibratorSeesValidParameters) {
  auto start = makeParameters();
  auto kfOptions = makeDefaultKalmanFitterOptions();

  CalibratorContractChecker checker;
  kfOptions.extensions.calibrator
      .connect<&CalibratorContractChecker::operator()<VectorMultiTrajectory>>(
          &checker);

  bool expected_reversed = false;
  bool expected_smoothed = true;
  tester.test_ZeroFieldNoSurfaceForward(kfZero, kfOptions, start, rng,
                                        expected_reversed, expected_smoothed,
                                        true);

  BOOST_CHECK_GT(checker.nCalls, 0u);
}

BOOST_AUTO_TEST_CASE(ZeroFieldNoSurfaceForward) {
  auto start = makeParameters();
  auto kfOptions = makeDefaultKalmanFitterOptions();

  bool expected_reversed = false;
  bool expected_smoothed = true;
  tester.test_ZeroFieldNoSurfaceForward(kfZero, kfOptions, start, rng,
                                        expected_reversed, expected_smoothed,
                                        true);
}

BOOST_AUTO_TEST_CASE(ZeroFieldWithSurfaceForward) {
  auto start = makeParameters();
  auto kfOptions = makeDefaultKalmanFitterOptions();

  // regular smoothing
  kfOptions.reverseFiltering = false;
  bool expected_reversed = false;
  bool expected_smoothed = true;
  tester.test_ZeroFieldWithSurfaceForward(kfZero, kfOptions, start, rng,
                                          expected_reversed, expected_smoothed,
                                          true);

  // reverse filtering instead of smoothing
  kfOptions.reverseFiltering = true;
  kfOptions.reverseFilteringCovarianceScaling = 100.0;
  expected_reversed = true;
  expected_smoothed = false;
  tester.test_ZeroFieldWithSurfaceForward(kfZero, kfOptions, start, rng,
                                          expected_reversed, expected_smoothed,
                                          true);
}

BOOST_AUTO_TEST_CASE(ZeroFieldWithSurfaceBackward) {
  auto start = makeParameters();
  auto kfOptions = makeDefaultKalmanFitterOptions();

  // regular smoothing
  kfOptions.reverseFiltering = false;
  bool expected_reversed = false;
  bool expected_smoothed = true;
  tester.test_ZeroFieldWithSurfaceBackward(kfZero, kfOptions, start, rng,
                                           expected_reversed, expected_smoothed,
                                           true);

  // reverse filtering instead of smoothing
  kfOptions.reverseFiltering = true;
  kfOptions.reverseFilteringCovarianceScaling = 100.0;
  expected_reversed = true;
  expected_smoothed = false;
  tester.test_ZeroFieldWithSurfaceBackward(kfZero, kfOptions, start, rng,
                                           expected_reversed, expected_smoothed,
                                           true);
}

BOOST_AUTO_TEST_CASE(ZeroFieldWithSurfaceAtExit) {
  auto start = makeParameters();
  auto kfOptions = makeDefaultKalmanFitterOptions();

  bool expected_reversed = false;
  bool expected_smoothed = true;
  tester.test_ZeroFieldWithSurfaceAtExit(kfZero, kfOptions, start, rng,
                                         expected_reversed, expected_smoothed,
                                         true);
}

BOOST_AUTO_TEST_CASE(ZeroFieldShuffled) {
  auto start = makeParameters();
  auto kfOptions = makeDefaultKalmanFitterOptions();

  bool expected_reversed = false;
  bool expected_smoothed = true;
  tester.test_ZeroFieldShuffled(kfZero, kfOptions, start, rng,
                                expected_reversed, expected_smoothed, true);
}

BOOST_AUTO_TEST_CASE(ZeroFieldWithHole) {
  auto start = makeParameters();
  auto kfOptions = makeDefaultKalmanFitterOptions();

  bool expected_reversed = false;
  bool expected_smoothed = true;
  tester.test_ZeroFieldWithHole(kfZero, kfOptions, start, rng,
                                expected_reversed, expected_smoothed, true);
}

BOOST_AUTO_TEST_CASE(ZeroFieldWithOutliers) {
  auto start = makeParameters();

  // fitter options w/o target surface. outlier distance is set to be below the
  // default outlier distance in the `MeasurementsCreator`
  auto kfOptions = makeDefaultKalmanFitterOptions();

  TestOutlierFinder tof{5_mm};
  kfOptions.extensions.outlierFinder
      .connect<&TestOutlierFinder::operator()<VectorMultiTrajectory>>(&tof);

  bool expected_reversed = false;
  bool expected_smoothed = true;
  tester.test_ZeroFieldWithOutliers(kfZero, kfOptions, start, rng,
                                    expected_reversed, expected_smoothed, true);
}

BOOST_AUTO_TEST_CASE(ZeroFieldWithReverseFiltering) {
  auto start = makeParameters();

  auto test = [&](double threshold, bool reverse, bool expected_reversed,
                  bool expected_smoothed) {
    auto kfOptions = makeDefaultKalmanFitterOptions();

    TestReverseFilteringLogic trfl{threshold};
    kfOptions.extensions.reverseFilteringLogic
        .connect<&TestReverseFilteringLogic::operator()<VectorMultiTrajectory>>(
            &trfl);

    kfOptions.reverseFiltering = reverse;
    kfOptions.reverseFilteringCovarianceScaling = 100.0;

    tester.test_ZeroFieldWithReverseFiltering(kfZero, kfOptions, start, rng,
                                              expected_reversed,
                                              expected_smoothed, true);
  };

  // Track of 1 GeV with a threshold set at 0.1 GeV, reversed filtering should
  // not be used
  test(0.1_GeV, false, false, true);

  // Track of 1 GeV with a threshold set at 10 GeV, reversed filtering should
  // be used
  test(10._GeV, false, true, false);

  // Track of 1 GeV with a threshold set at 10 GeV, reversed filtering should
  // be used
  test(0.1_GeV, true, true, false);
}

// TODO this is not really Kalman fitter specific. is probably better tested
// with a synthetic trajectory.
BOOST_AUTO_TEST_CASE(GlobalCovariance) {
  auto start = makeParameters();
  auto kfOptions = makeDefaultKalmanFitterOptions();

  tester.test_GlobalCovariance(kfZero, kfOptions, start, rng);
}

BOOST_AUTO_TEST_CASE(OutputTrackParticleHypothesis) {
  auto start = makeParameters(Acts::ParticleHypothesis::muon());
  auto kfOptions = makeDefaultKalmanFitterOptions();

  tester.test_ParticleHypothesis(kfZero, kfOptions, start, rng);
}

BOOST_AUTO_TEST_CASE(AdaptiveStepToleranceEstimatorMath) {
  // Anisotropic covariance on a curvilinear surface: tight in u (20 um),
  // wide in v (5 mm), with 2 mrad angular uncertainty in both angles.
  BoundVector stddev = BoundVector::Zero();
  stddev[eBoundLoc0] = 20_um;
  stddev[eBoundLoc1] = 5_mm;
  stddev[eBoundDir0] = 2e-3;
  stddev[eBoundDir1] = 2e-3;
  stddev[eBoundQOverP] = 1e-3 / 1_GeV;
  stddev[eBoundTime] = 1_ns;
  BoundMatrix cov = stddev.cwiseProduct(stddev).asDiagonal();

  const Vector4 pos4(0., 0., 0., 0.);
  const auto params = BoundTrackParameters::createCurvilinear(
      pos4, 0_degree, 90_degree, 1_e / 1_GeV, cov, pion);
  const Vector3 dir = params.direction();

  detail::AdaptiveStepToleranceState tolState;
  detail::setAdaptiveStepToleranceAnchor(
      tolState, params.referenceSurface(), tester.geoCtx,
      params.position(tester.geoCtx), dir, cov, 0.0);

  // At ds = 0, minimum transverse uncertainty must pick up the tight 20 um axis
  const double sigma0 = detail::estimateMinTransverseUncertainty(tolState, 0.0);
  CHECK_CLOSE_REL(sigma0, 20_um, 1e-6);

  // At ds = 100 mm, angular divergence grows the tight axis to sqrt(20^2 +
  // 200^2) um
  const double sigma100 =
      detail::estimateMinTransverseUncertainty(tolState, 100_mm);
  const double expected100 = std::hypot(20_um, 100_mm * 2e-3);
  CHECK_CLOSE_REL(sigma100, expected100, 1e-6);
}

BOOST_AUTO_TEST_CASE(AdaptiveStepToleranceStepperAgnostic) {
  // Verify that the exact same stepper-agnostic adaptive tolerance coupling
  // works identically across SympyStepper, EigenStepper, and AtlasStepper in
  // an inhomogeneous magnetic field.
  auto field = std::make_shared<SolenoidBField>(
      SolenoidBField::Config{3_m, 6_m, 1000, 1.0_T});

  Navigator::Config simNavCfg{tester.geometry};
  simNavCfg.resolvePassive = false;
  simNavCfg.resolveMaterial = true;
  simNavCfg.resolveSensitive = true;
  Navigator simNav(simNavCfg, getDefaultLogger("SimNav", Logging::WARNING));
  Propagator<EigenStepper<>, Navigator> simProp(EigenStepper<>(field),
                                                std::move(simNav));

  BoundVector stddev = BoundVector::Zero();
  stddev[eBoundLoc0] = 2_mm;
  stddev[eBoundLoc1] = 2_mm;
  stddev[eBoundDir0] = 2_degree;
  stddev[eBoundDir1] = 2_degree;
  stddev[eBoundQOverP] = 0.2 / 1_GeV;
  stddev[eBoundTime] = 1_ns;
  const BoundMatrix cov = stddev.cwiseProduct(stddev).asDiagonal();

  // Track starting at x = -2.5 m along +x with p = 3 GeV in 1 T solenoid
  const auto start = BoundTrackParameters::createCurvilinear(
      Vector4(-2.5_m, 0., 0., 0.), 10_degree, 90_degree, 1_e / 3_GeV, cov,
      pion);

  std::default_random_engine localRng(12345);
  const auto measurements =
      createMeasurements(simProp, tester.geoCtx, tester.magCtx, start,
                         tester.resolutions, localRng);
  const auto sourceLinks =
      FitterTester::prepareSourceLinks(measurements.sourceLinks);
  BOOST_REQUIRE_GE(sourceLinks.size(), 4u);

  auto testStepper = [&]<typename stepper_t>(const char* name) {
    Navigator::Config navCfg{tester.geometry};
    navCfg.resolvePassive = false;
    navCfg.resolveMaterial = true;
    navCfg.resolveSensitive = true;
    Navigator navigator(navCfg,
                        getDefaultLogger("Navigator", Logging::WARNING));
    stepper_t stepper(field);
    Propagator<stepper_t, Navigator> prop(std::move(stepper),
                                          std::move(navigator));
    Acts::KalmanFitter<decltype(prop), VectorMultiTrajectory> fitter(
        std::move(prop), getDefaultLogger(name, Logging::WARNING));

    auto runFit = [&](bool adaptive, StepperStatistics& stats) {
      auto kfOptions = makeDefaultKalmanFitterOptions();
      kfOptions.referenceSurface = nullptr;
      kfOptions.stepperStatistics = &stats;
      kfOptions.adaptiveStepTolerance.enabled = adaptive;
      kfOptions.adaptiveStepTolerance.uncertaintyFactor = 0.05;
      kfOptions.adaptiveStepTolerance.maxStepTolerance = 1_mm;

      TrackContainer tracks{std::make_shared<VectorTrackContainer>(),
                            std::make_shared<VectorMultiTrajectory>()};
      auto res = fitter.fit(sourceLinks.begin(), sourceLinks.end(), start,
                            kfOptions, tracks);
      if (!res.ok()) {
        BOOST_FAIL(name << " fit failed: " << res.error().message());
      }
      auto firstMeas = findFirstMeasurementState(res.value());
      BOOST_REQUIRE(firstMeas.ok());
      return std::make_pair(
          BoundVector(firstMeas.value().smoothed()),
          BoundMatrix(firstMeas.value().smoothedCovariance()));
    };

    StepperStatistics baseStats;
    StepperStatistics adaptStats;
    auto [baseParams, baseCov] = runFit(false, baseStats);
    auto [adaptParams, adaptCov] = runFit(true, adaptStats);

    BOOST_TEST_MESSAGE(name << ": base attempted=" << baseStats.nAttemptedSteps
                            << " (rej=" << baseStats.nRejectedSteps
                            << ") vs adaptive attempted="
                            << adaptStats.nAttemptedSteps
                            << " (rej=" << adaptStats.nRejectedSteps << ")");
    BOOST_CHECK_LT(adaptStats.nAttemptedSteps, baseStats.nAttemptedSteps);

    // Fitted track parameters must stay closely consistent with baseline
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(eBoundSize); ++i) {
      const double sigma = std::sqrt(baseCov(i, i));
      const double diff = std::abs(adaptParams[i] - baseParams[i]);
      BOOST_CHECK_LT(diff, 0.05 * sigma);
    }
  };

  testStepper.template operator()<SympyStepper>("SympyStepper");
  testStepper.template operator()<EigenStepper<>>("EigenStepper");
  testStepper.template operator()<AtlasStepper>("AtlasStepper");
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
