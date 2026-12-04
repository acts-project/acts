// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Common.hpp"
#include "Acts/Definitions/Direction.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Surfaces/PerigeeSurface.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/Diagnostics.hpp"
#include "Acts/Utilities/Result.hpp"
#include "Acts/Vertexing/FullBilloirVertexFitter.hpp"
#include "Acts/Vertexing/HelicalTrackLinearizer.hpp"
#include "Acts/Vertexing/ImpactPointEstimator.hpp"
#include "Acts/Vertexing/VertexingError.hpp"
#include "Acts/Vertexing/VertexingOptions.hpp"
#include "Acts/Vertexing/ZScanVertexFinder.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <numbers>
#include <random>
#include <string>
#include <system_error>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

using namespace Acts;
using namespace Acts::UnitLiterals;

namespace ActsTests {

using Covariance = BoundMatrix;
using Propagator = Acts::Propagator<EigenStepper<>>;

// Create a test context
GeometryContext geoContext = GeometryContext::dangerouslyDefaultConstruct();
MagneticFieldContext magFieldContext = MagneticFieldContext();

// Vertex x/y position distribution
std::uniform_real_distribution<double> vXYDist(-0.1_mm, 0.1_mm);
// Vertex z position distribution
std::uniform_real_distribution<double> vZDist(-20_mm, 20_mm);
// Track d0 distribution
std::uniform_real_distribution<double> d0Dist(-0.01_mm, 0.01_mm);
// Track z0 distribution
std::uniform_real_distribution<double> z0Dist(-0.2_mm, 0.2_mm);
// Track pT distribution
std::uniform_real_distribution<double> pTDist(0.4_GeV, 10_GeV);
// Track phi distribution
std::uniform_real_distribution<double> phiDist(-std::numbers::pi,
                                               std::numbers::pi);
// Track theta distribution
std::uniform_real_distribution<double> thetaDist(1., std::numbers::pi - 1.);
// Track charge helper distribution
std::uniform_real_distribution<double> qDist(-1, 1);
// Track IP resolution distribution
std::uniform_real_distribution<double> resIPDist(0., 100_um);
// Track angular distribution
std::uniform_real_distribution<double> resAngDist(0., 0.1);
// Track q/p resolution distribution
std::uniform_real_distribution<double> resQoPDist(-0.01, 0.01);

BOOST_AUTO_TEST_SUITE(VertexingSuite)

BOOST_AUTO_TEST_CASE(zscan_finder_options_reference_and_fit_prior) {
  // A straight track rises by one millimetre in z per millimetre in x.
  // Moving the perigee reference from x=0 to x=10 therefore changes its z
  // coordinate from 2 to 12, independently of any track weighting.
  auto field = std::make_shared<ConstantBField>(Vector3::Zero());
  auto propagator = std::make_shared<Propagator>(EigenStepper<>(field));
  ImpactPointEstimator estimator(
      ImpactPointEstimator::Config(field, propagator));
  ZScanVertexFinder::Config cfg(estimator);
  cfg.extractParameters.connect<&InputTrack::extractParameters>();
  cfg.useLogPt = false;

  auto surface = Surface::makeShared<PerigeeSurface>(Vector3::Zero());
  BoundVector parameters = BoundVector::Zero();
  parameters[eBoundLoc0] = 5_mm;
  parameters[eBoundLoc1] = 2_mm;
  parameters[eBoundDir0] = 0.;
  parameters[eBoundDir1] = std::numbers::pi / 4.;
  parameters[eBoundQOverP] = 1. / 1_GeV;
  BoundTrackParameters track(surface, parameters,
                             BoundMatrix::Identity() * 1e-6,
                             ParticleHypothesis::pion());
  std::vector<InputTrack> tracks{InputTrack{&track}};

  Vertex reference(Vector4(10_mm, 5_mm, 6_mm, 3_ns));
  reference.setFullCovariance(SquareMatrix4::Identity());
  VertexingOptions options(geoContext, magFieldContext);
  options.seedReference = reference;

  const auto find = [&](const ZScanVertexFinder::Config& config) {
    ZScanVertexFinder finder(config);
    auto state = finder.makeState(magFieldContext);
    ACTS_PUSH_IGNORE_DEPRECATED()
    auto result = finder.find(tracks, options, state);
    ACTS_POP_IGNORE_DEPRECATED()
    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE_EQUAL(result->size(), 1u);
    return result->front();
  };

  // The default policy uses reference-based impact parameters without a fit
  // constraint, retaining the reference x, y and time in the output.
  const Vertex withReference = find(cfg);
  CHECK_CLOSE_ABS(withReference.fullPosition(),
                  Vector4(10_mm, 5_mm, 12_mm, 3_ns), 1e-5_mm);

  cfg.useReferenceForImpactParameters = false;
  const Vertex withoutImpactParameters = find(cfg);
  CHECK_CLOSE_ABS(withoutImpactParameters.fullPosition(),
                  Vector4(10_mm, 5_mm, 2_mm, 3_ns), 1e-5_mm);

  // Disabling weights leaves reference-based propagation enabled.
  cfg.useReferenceForImpactParameters = true;
  cfg.disableAllWeights = true;
  const Vertex withoutWeights = find(cfg);
  CHECK_CLOSE_ABS(withoutWeights.fullPosition(), withReference.fullPosition(),
                  1e-5_mm);

  // Moving the reference away from the track suppresses its IP weight enough
  // to remove it from the mode calculation, unless weights are disabled.
  options.seedReference->setPosition(Vector3(10_mm, 0., 6_mm));
  cfg.disableAllWeights = false;
  BOOST_CHECK_EQUAL(find(cfg).position().z(), 0.);
  cfg.disableAllWeights = true;
  CHECK_CLOSE_ABS(find(cfg).position().z(), 12_mm, 1e-5_mm);

  // A reference without transverse uncertainty retains the previous fallback.
  options.seedReference->setFullCovariance(SquareMatrix4::Zero());
  CHECK_CLOSE_ABS(find(cfg).position().z(), 2_mm, 1e-5_mm);

  options.seedReference.reset();
  CHECK_CLOSE_ABS(find(cfg).fullPosition(), Vector4(0., 0., 2_mm, 0.), 1e-5_mm);

  // Legacy callers can change the constraint and fit flag between calls.
  ACTS_PUSH_IGNORE_DEPRECATED()
  options.constraint = reference;
  CHECK_CLOSE_ABS(find(cfg).fullPosition(),
                  withoutImpactParameters.fullPosition(), 1e-5_mm);
  options.useConstraintInFit = true;
  ACTS_POP_IGNORE_DEPRECATED()
  CHECK_CLOSE_ABS(find(cfg).fullPosition(), withReference.fullPosition(),
                  1e-5_mm);

  ZScanVertexFinder finder(cfg);
  auto state = finder.makeState(magFieldContext);
  options.fitConstraint = reference;
  ACTS_PUSH_IGNORE_DEPRECATED()
  auto rejected = finder.find(tracks, options, state);
  ACTS_POP_IGNORE_DEPRECATED()
  BOOST_REQUIRE(!rejected.ok());
  BOOST_CHECK(rejected.error() == VertexingError::InvalidInput);
}

///
/// @brief Unit test for ZScanVertexFinder
///
BOOST_AUTO_TEST_CASE(zscan_finder_test) {
  unsigned int nTests = 50;

  for (unsigned int iTest = 0; iTest < nTests; ++iTest) {
    // Number of tracks
    unsigned int nTracks = 30;

    // Set up RNG
    int mySeed = 31415;
    std::mt19937 gen(mySeed);

    // Set up constant B-Field
    auto bField = std::make_shared<ConstantBField>(Vector3{0.0, 0.0, 1_T});

    // Set up Eigenstepper
    EigenStepper<> stepper(bField);

    // Set up propagator with void navigator
    auto propagator = std::make_shared<Propagator>(stepper);

    // Create perigee surface
    std::shared_ptr<PerigeeSurface> perigeeSurface =
        Surface::makeShared<PerigeeSurface>(Vector3(0., 0., 0.));

    // Create position of vertex and perigee surface
    double x = vXYDist(gen);
    double y = vXYDist(gen);
    double z = vZDist(gen);

    // Calculate d0 and z0 corresponding to vertex position
    double d0_v = std::hypot(x, y);
    double z0_v = z;

    // Start constructing nTracks tracks in the following
    std::vector<BoundTrackParameters> tracks;

    // Construct random track emerging from vicinity of vertex position
    // Vector to store track objects used for vertex fit
    for (unsigned int iTrack = 0; iTrack < nTracks; iTrack++) {
      // Construct positive or negative charge randomly
      double q = std::copysign(1., qDist(gen));

      // Construct random track parameters
      BoundVector paramVec = BoundVector::Zero();
      paramVec[eBoundLoc0] = d0_v + d0Dist(gen);
      paramVec[eBoundLoc1] = z0_v + z0Dist(gen);
      paramVec[eBoundDir0] = phiDist(gen);
      paramVec[eBoundDir1] = thetaDist(gen);
      paramVec[eBoundQOverP] = q / pTDist(gen);

      // Resolutions
      double resD0 = resIPDist(gen);
      double resZ0 = resIPDist(gen);
      double resPh = resAngDist(gen);
      double resTh = resAngDist(gen);
      double resQp = resQoPDist(gen);

      // Fill vector of track objects with simple covariance matrix
      Covariance covMat;

      covMat << resD0 * resD0, 0., 0., 0., 0., 0., 0., resZ0 * resZ0, 0., 0.,
          0., 0., 0., 0., resPh * resPh, 0., 0., 0., 0., 0., 0., resTh * resTh,
          0., 0., 0., 0., 0., 0., resQp * resQp, 0., 0., 0., 0., 0., 0., 1.;

      tracks.emplace_back(perigeeSurface, paramVec, std::move(covMat),
                          ParticleHypothesis::pion());
    }

    std::vector<InputTrack> inputTracks;
    for (const auto& trk : tracks) {
      inputTracks.emplace_back(&trk);
    }

    using VertexFinder = ZScanVertexFinder;

    ImpactPointEstimator::Config ipEstimatorCfg(bField, propagator);
    ImpactPointEstimator ipEstimator(ipEstimatorCfg);

    VertexFinder::Config cfg(ipEstimator);
    cfg.extractParameters.connect<&InputTrack::extractParameters>();

    VertexFinder finder(cfg);

    VertexSeedingOptions options{geoContext, magFieldContext};

    auto state = finder.makeState(magFieldContext);
    auto res = finder.seed(inputTracks, options, state);

    BOOST_CHECK(res.ok());

    if (!res.ok()) {
      std::cout << res.error().message() << std::endl;
    }

    if (res.ok()) {
      BOOST_CHECK(!(*res).empty());
      Vector3 result = (*res).back().position.head<3>();
      CHECK_CLOSE_ABS(result[eZ], z, 1_mm);
    }
  }
}

// Dummy user-defined InputTrackStub type
struct InputTrackStub {
  explicit InputTrackStub(const BoundTrackParameters& params)
      : m_parameters(params) {}

  const BoundTrackParameters& parameters() const { return m_parameters; }

  // store e.g. link to original objects here

 private:
  BoundTrackParameters m_parameters;
};

///
/// @brief Unit test for ZScanVertexFinder with user-defined input track type
///
BOOST_AUTO_TEST_CASE(zscan_finder_usertrack_test) {
  unsigned int nTests = 50;

  for (unsigned int iTest = 0; iTest < nTests; ++iTest) {
    // Number of tracks
    unsigned int nTracks = 30;

    // Set up RNG
    int mySeed = 31415;
    std::mt19937 gen(mySeed);

    // Set up constant B-Field
    auto bField = std::make_shared<ConstantBField>(Vector3{0.0, 0.0, 1_T});

    // Set up Eigenstepper
    EigenStepper<> stepper(bField);

    // Set up propagator with void navigator
    auto propagator = std::make_shared<Propagator>(stepper);

    // Create perigee surface
    std::shared_ptr<PerigeeSurface> perigeeSurface =
        Surface::makeShared<PerigeeSurface>(Vector3(0., 0., 0.));

    // Create position of vertex and perigee surface
    double x = vXYDist(gen);
    double y = vXYDist(gen);
    double z = vZDist(gen);

    // Calculate d0 and z0 corresponding to vertex position
    double d0_v = std::hypot(x, y);
    double z0_v = z;

    // Start constructing nTracks tracks in the following
    std::vector<InputTrackStub> tracks;

    // Construct random track emerging from vicinity of vertex position
    // Vector to store track objects used for vertex fit
    for (unsigned int iTrack = 0; iTrack < nTracks; iTrack++) {
      // Construct positive or negative charge randomly
      double q = std::copysign(1., qDist(gen));

      // Construct random track parameters
      BoundVector paramVec;
      double z0track = z0_v + z0Dist(gen);
      paramVec << d0_v + d0Dist(gen), z0track, phiDist(gen), thetaDist(gen),
          q / pTDist(gen), 0.;

      // Resolutions
      double resD0 = resIPDist(gen);
      double resZ0 = resIPDist(gen);
      double resPh = resAngDist(gen);
      double resTh = resAngDist(gen);
      double resQp = resQoPDist(gen);

      // Fill vector of track objects with simple covariance matrix
      Covariance covMat;

      covMat << resD0 * resD0, 0., 0., 0., 0., 0., 0., resZ0 * resZ0, 0., 0.,
          0., 0., 0., 0., resPh * resPh, 0., 0., 0., 0., 0., 0., resTh * resTh,
          0., 0., 0., 0., 0., 0., resQp * resQp, 0., 0., 0., 0., 0., 0., 1.;

      tracks.emplace_back(BoundTrackParameters(perigeeSurface, paramVec,
                                               std::move(covMat),
                                               ParticleHypothesis::pion()));
    }

    std::vector<InputTrack> inputTracks;
    for (const auto& trk : tracks) {
      inputTracks.emplace_back(&trk);
    }

    using VertexFinder = ZScanVertexFinder;

    ImpactPointEstimator::Config ipEstimatorCfg(bField, propagator);
    ImpactPointEstimator ipEstimator(ipEstimatorCfg);

    VertexFinder::Config cfg(ipEstimator);

    // Create a custom std::function to extract BoundTrackParameters from
    // user-defined InputTrackStub
    auto extractParameters = [](const InputTrack& params) {
      return params.as<InputTrackStub>()->parameters();
    };

    cfg.extractParameters.connect(extractParameters);
    VertexFinder finder(cfg);
    auto state = finder.makeState(magFieldContext);

    VertexSeedingOptions options{geoContext, magFieldContext};

    auto res = finder.seed(inputTracks, options, state);

    BOOST_CHECK(res.ok());

    if (!res.ok()) {
      std::cout << res.error().message() << std::endl;
    }

    if (res.ok()) {
      BOOST_CHECK(!(*res).empty());
      Vector3 result = (*res).back().position.head<3>();
      CHECK_CLOSE_ABS(result[eZ], z, 1_mm);
    }
  }
}

BOOST_AUTO_TEST_CASE(zscan_reference_policy) {
  // A straight track rises by one millimetre in z per millimetre in x.
  // Moving the perigee reference from x=0 to x=10 therefore changes its z
  // coordinate from 2 to 12, independently of any track weighting.
  auto field = std::make_shared<ConstantBField>(Vector3::Zero());
  auto propagator = std::make_shared<Propagator>(EigenStepper<>(field));
  ImpactPointEstimator estimator(
      ImpactPointEstimator::Config(field, propagator));
  ZScanVertexFinder::Config cfg(estimator);
  cfg.extractParameters.connect<&InputTrack::extractParameters>();
  cfg.useLogPt = false;

  auto surface = Surface::makeShared<PerigeeSurface>(Vector3::Zero());
  BoundVector parameters = BoundVector::Zero();
  parameters[eBoundLoc0] = 5_mm;
  parameters[eBoundLoc1] = 2_mm;
  parameters[eBoundDir0] = 0.;
  parameters[eBoundDir1] = std::numbers::pi / 4.;
  parameters[eBoundQOverP] = 1. / 1_GeV;
  BoundTrackParameters track(surface, parameters,
                             BoundMatrix::Identity() * 1e-6,
                             ParticleHypothesis::pion());
  std::vector<InputTrack> tracks{InputTrack{&track}};

  Vertex reference(Vector4(10_mm, 5_mm, 6_mm, 3_ns));
  reference.setFullCovariance(SquareMatrix4::Identity());
  cfg.disableAllWeights = true;
  ZScanVertexFinder finder(cfg);
  auto state = finder.makeState(magFieldContext);
  VertexSeedingOptions options{geoContext, magFieldContext, &reference};
  auto native = finder.seed(tracks, options, state);
  BOOST_REQUIRE(native.ok());
  BOOST_REQUIRE_EQUAL(native->size(), 1u);
  CHECK_CLOSE_ABS(native->front().position, Vector4(10_mm, 5_mm, 12_mm, 3_ns),
                  1e-5_mm);

  BOOST_CHECK(!native->front().covariance);
  cfg.useReferenceForImpactParameters = false;
  ZScanVertexFinder rawFinder(cfg);
  auto rawState = rawFinder.makeState(magFieldContext);
  auto raw = rawFinder.seed(tracks, options, rawState);
  BOOST_REQUIRE(raw.ok());
  BOOST_REQUIRE_EQUAL(raw->size(), 1u);
  CHECK_CLOSE_ABS(raw->front().position, Vector4(10_mm, 5_mm, 2_mm, 3_ns),
                  1e-5_mm);

  for (bool useIP : {false, true}) {
    ACTS_PUSH_IGNORE_DEPRECATED()
    VertexingOptions legacy(geoContext, magFieldContext, reference, useIP);
    auto result = finder.find(tracks, legacy, state);
    ACTS_POP_IGNORE_DEPRECATED()
    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE_EQUAL(result->size(), 1u);
    CHECK_CLOSE_ABS(result->front().fullPosition(),
                    Vector4(10_mm, 5_mm, useIP ? 12_mm : 2_mm, 3_ns), 1e-5_mm);
  }

  options.reference = nullptr;
  auto absent = finder.seed(tracks, options, state);
  BOOST_REQUIRE(absent.ok());
  BOOST_REQUIRE_EQUAL(absent->size(), 1u);
  CHECK_CLOSE_ABS(absent->front().position, Vector4(0., 0., 2_mm, 0.), 1e-5_mm);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
