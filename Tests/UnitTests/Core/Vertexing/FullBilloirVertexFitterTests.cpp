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
#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/MagneticField/MagneticFieldQuery.hpp"
#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Surfaces/PerigeeSurface.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/Result.hpp"
#include "Acts/Vertexing/FullBilloirVertexFitter.hpp"
#include "Acts/Vertexing/HelicalTrackLinearizer.hpp"
#include "Acts/Vertexing/IVertexFitter.hpp"
#include "Acts/Vertexing/TrackAtVertex.hpp"
#include "Acts/Vertexing/Vertex.hpp"
#include "Acts/Vertexing/VertexingError.hpp"
#include "Acts/Vertexing/VertexingOptions.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <cmath>
#include <iostream>
#include <memory>
#include <numbers>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace Acts;
using namespace Acts::UnitLiterals;

namespace ActsTests {

using Covariance = BoundMatrix;

// Create a test context
GeometryContext geoContext = GeometryContext::dangerouslyDefaultConstruct();
MagneticFieldContext magFieldContext = MagneticFieldContext();

// 4D vertex distributions
// x-/y-position
std::uniform_real_distribution<double> vXYDist(-0.1_mm, 0.1_mm);
// z-position
std::uniform_real_distribution<double> vZDist(-20_mm, 20_mm);
// time
std::uniform_real_distribution<double> vTDist(-1_ns, 1_ns);

// Track parameter distributions
// d0
std::uniform_real_distribution<double> d0Dist(-0.01_mm, 0.01_mm);
// z0
std::uniform_real_distribution<double> z0Dist(-0.2_mm, 0.2_mm);
// pT
std::uniform_real_distribution<double> pTDist(0.4_GeV, 10_GeV);
// phi
std::uniform_real_distribution<double> phiDist(-std::numbers::pi,
                                               std::numbers::pi);
// theta
std::uniform_real_distribution<double> thetaDist(1., std::numbers::pi - 1.);
// charge helper
std::uniform_real_distribution<double> qDist(-1, 1);
// time
std::uniform_real_distribution<double> tDist(-0.002_ns, 0.002_ns);

// Track parameter resolution distributions
// impact parameters
std::uniform_real_distribution<double> resIPDist(0., 100_um);
// angles
std::uniform_real_distribution<double> resAngDist(0., 0.1);
// q/p
std::uniform_real_distribution<double> resQoPDist(-0.1, 0.1);
// Track time resolution distribution
std::uniform_real_distribution<double> resTDist(0.1_ns, 0.2_ns);

// Number of tracks distritbution
std::uniform_int_distribution<std::uint32_t> nTracksDist(3, 10);

// Dummy user-defined InputTrack type
struct InputTrackStub {
  explicit InputTrackStub(const BoundTrackParameters& params)
      : m_parameters(params) {}

  const BoundTrackParameters& parameters() const { return m_parameters; }

  // store e.g. link to original objects here

 private:
  BoundTrackParameters m_parameters;
};

BOOST_AUTO_TEST_SUITE(VertexingSuite)

///
/// @brief Unit test for FullBilloirVertexFitter
/// with default input track type (= BoundTrackParameters)
///
// Count only the PCA lookup cache; propagation uses the underlying provider
// independently, so its own cache construction cannot mask a fitter regression.
class CountingLookupField final : public MagneticFieldProvider {
 public:
  explicit CountingLookupField(
      std::shared_ptr<const MagneticFieldProvider> field)
      : m_field(std::move(field)) {}

  Cache makeCache(const MagneticFieldContext& mctx) const override {
    ++cacheCreations;
    return m_field->makeCache(mctx);
  }

  Result<Vector3> getField(const Vector3& position,
                           Cache& cache) const override {
    ++lookups;
    if (failLookups) {
      return Result<Vector3>::failure(MagneticFieldError::OutOfBounds);
    }
    return m_field->getField(position, cache);
  }

  mutable int cacheCreations = 0;
  mutable int lookups = 0;
  bool failLookups = false;

 private:
  std::shared_ptr<const MagneticFieldProvider> m_field;
};

BOOST_AUTO_TEST_CASE(billoir_vertex_fitter_defaulttrack_test) {
  // Set up RNG
  int seed = 31415;
  std::mt19937 gen(seed);
  // Set up constant B-Field
  auto bField = std::make_shared<ConstantBField>(Vector3{0.0, 0.0, 1_T});

  // Set up Eigenstepper
  EigenStepper<> stepper(bField);
  // Set up propagator with void navigator
  auto propagator = std::make_shared<Propagator<EigenStepper<>>>(stepper);

  HelicalTrackLinearizer::Config ltConfig;
  ltConfig.propagator = propagator;
  HelicalTrackLinearizer linearizer(ltConfig);

  // Constraint for vertex fit
  Vertex constraint;
  Vertex customConstraint;
  // Some arbitrary values
  SquareMatrix4 covMatVtx = SquareMatrix4::Zero();
  double ns2 = Acts::UnitConstants::ns * Acts::UnitConstants::ns;
  covMatVtx(0, 0) = 30_mm2;
  covMatVtx(1, 1) = 30_mm2;
  covMatVtx(2, 2) = 30_mm2;
  covMatVtx(3, 3) = 30 * ns2;
  constraint.setFullCovariance(covMatVtx);
  constraint.setFullPosition(Vector4(0, 0, 0, 0));
  customConstraint.setFullCovariance(covMatVtx);
  customConstraint.setFullPosition(Vector4(0, 0, 0, 0));

  // Set up Billoir vertex fitter with default tracks
  using VertexFitter = FullBilloirVertexFitter;
  VertexFitter::Config vertexFitterCfg;
  vertexFitterCfg.extractParameters.connect<&InputTrack::extractParameters>();
  vertexFitterCfg.trackLinearizer
      .connect<&HelicalTrackLinearizer::linearizeTrack>(&linearizer);
  // A track linearizer is required.
  auto invalidCfg = vertexFitterCfg;
  invalidCfg.trackLinearizer = {};
  BOOST_CHECK_THROW(VertexFitter{invalidCfg}, std::invalid_argument);

  VertexFitter billoirFitter(vertexFitterCfg);
  auto lookupField = std::make_shared<CountingLookupField>(bField);
  MagneticFieldQuery field(*lookupField, magFieldContext);
  // Vertexing options for default tracks
  VertexingOptions vfOptions(geoContext, magFieldContext);
  VertexingOptions vfOptionsConstr(geoContext, magFieldContext);
  vfOptionsConstr.seedReference = constraint;
  vfOptionsConstr.fitConstraint = constraint;

  // Create a custom std::function to extract BoundTrackParameters from
  // user-defined InputTrack
  auto extractParameters = [](const InputTrack& params) {
    return params.as<InputTrackStub>()->parameters();
  };

  // Set up Billoir vertex fitter with user-defined input tracks
  VertexFitter::Config customVertexFitterCfg;
  customVertexFitterCfg.extractParameters.connect(extractParameters);
  customVertexFitterCfg.trackLinearizer
      .connect<&HelicalTrackLinearizer::linearizeTrack>(&linearizer);
  VertexFitter customBilloirFitter(customVertexFitterCfg);
  // Vertexing options for custom tracks
  VertexingOptions customVfOptions(geoContext, magFieldContext);
  VertexingOptions customVfOptionsConstr(geoContext, magFieldContext);
  customVfOptionsConstr.seedReference = customConstraint;
  customVfOptionsConstr.fitConstraint = customConstraint;

  BOOST_TEST_CONTEXT(
      "Testing FullBilloirVertexFitter when input track vector is empty.") {
    const std::vector<const BoundTrackParameters*> emptyVector;
    const std::vector<InputTrack> emptyVectorInput;

    // Without constraint
    Vertex fittedVertex =
        billoirFitter.fit(emptyVectorInput, vfOptions, field).value();

    Vector3 origin(0., 0., 0.);
    SquareMatrix4 zeroMat = SquareMatrix4::Zero();
    BOOST_CHECK_EQUAL(fittedVertex.position(), origin);
    BOOST_CHECK_EQUAL(fittedVertex.fullCovariance(), zeroMat);

    // With constraint
    fittedVertex =
        billoirFitter.fit(emptyVectorInput, vfOptionsConstr, field).value();

    BOOST_CHECK_EQUAL(fittedVertex.position(), origin);
    BOOST_CHECK_EQUAL(fittedVertex.fullCovariance(), zeroMat);
  }

  // A spatially invertible prior can still be singular in a 4D fit.
  Vertex spatialPrior;
  spatialPrior.setCovariance(SquareMatrix3::Identity());
  VertexFitInput invalidInput{{}, Vector4::Zero(), spatialPrior};
  auto invalidFit = billoirFitter.fit(invalidInput, geoContext, field);
  BOOST_REQUIRE(!invalidFit.ok());
  BOOST_CHECK(invalidFit.error() == VertexingError::InvalidInput);

  // Number of events
  const int nEvents = 100;
  for (int eventIdx = 0; eventIdx < nEvents; ++eventIdx) {
    // Number of tracks
    std::uint32_t nTracks = nTracksDist(gen);

    // Create position of vertex and perigee surface
    double x = vXYDist(gen);
    double y = vXYDist(gen);
    double z = vZDist(gen);
    double t = vTDist(gen);

    Vector4 trueVertex(x, y, z, t);
    std::shared_ptr<PerigeeSurface> perigeeSurface =
        Surface::makeShared<PerigeeSurface>(Vector3(0., 0., 0.));

    // Calculate d0 and z0 corresponding to the vertex position
    double d0V = std::hypot(x, y);
    double z0V = z;

    // Vector to store track objects used for vertex fit
    std::vector<BoundTrackParameters> tracks;
    std::vector<InputTrackStub> customTracks;

    // Calculate random track emerging from vicinity of vertex position
    for (std::uint32_t iTrack = 0; iTrack < nTracks; iTrack++) {
      // Charge
      double q = std::copysign(1., qDist(gen));

      // Track parameters
      BoundVector paramVec;
      paramVec << d0V + d0Dist(gen), z0V + z0Dist(gen), phiDist(gen),
          thetaDist(gen), q / pTDist(gen), t + tDist(gen);

      // Resolutions
      double resD0 = resIPDist(gen);
      double resZ0 = resIPDist(gen);
      double resPh = resAngDist(gen);
      double resTh = resAngDist(gen);
      double resQp = resQoPDist(gen);
      double resT = resTDist(gen);

      // Fill vector of track objects with simple covariance matrix
      Covariance covMat;

      covMat << resD0 * resD0, 0., 0., 0., 0., 0., 0., resZ0 * resZ0, 0., 0.,
          0., 0., 0., 0., resPh * resPh, 0., 0., 0., 0., 0., 0., resTh * resTh,
          0., 0., 0., 0., 0., 0., resQp * resQp, 0., 0., 0., 0., 0., 0.,
          resT * resT;
      tracks.emplace_back(BoundTrackParameters(perigeeSurface, paramVec, covMat,
                                               ParticleHypothesis::pion()));
      customTracks.emplace_back(
          BoundTrackParameters(perigeeSurface, paramVec, std::move(covMat),
                               ParticleHypothesis::pion()));
    }

    std::vector<InputTrack> inputTracks;
    for (const auto& trk : tracks) {
      inputTracks.push_back(InputTrack{&trk});
    }

    std::vector<InputTrack> customInputTracks;
    for (const auto& trk : customTracks) {
      customInputTracks.push_back(InputTrack{&trk});
    }

    auto fit = [&trueVertex, &nTracks, &field](const auto& fitter,
                                               const auto& trksPtr,
                                               const auto& vfOpts) {
      auto fittedVertex = fitter.fit(trksPtr, vfOpts, field).value();
      if (!fittedVertex.tracks().empty()) {
        CHECK_CLOSE_ABS(fittedVertex.position(), trueVertex.head(3), 1_mm);
        auto tracksAtVtx = fittedVertex.tracks();
        auto trackAtVtx = tracksAtVtx[0];
        CHECK_CLOSE_ABS(fittedVertex.time(), trueVertex[3], 1_ns);
      }

      std::cout << "\nFitting " << nTracks << " tracks" << std::endl;
      std::cout << "True Vertex:\n" << trueVertex << std::endl;
      std::cout << "Fitted Vertex:\n"
                << fittedVertex.fullPosition() << std::endl;
    };

    BOOST_TEST_CONTEXT(
        "Testing FullBilloirVertexFitter without vertex constraint.") {
      fit(billoirFitter, inputTracks, vfOptions);
    }
    BOOST_TEST_CONTEXT(
        "Testing FullBilloirVertexFitter with vertex constraint.") {
      fit(billoirFitter, inputTracks, vfOptionsConstr);
    }
    BOOST_TEST_CONTEXT(
        "Testing FullBilloirVertexFitter with custom tracks (no vertex "
        "constraint).") {
      fit(customBilloirFitter, customInputTracks, customVfOptions);
    }
    BOOST_TEST_CONTEXT(
        "Testing FullBilloirVertexFitter with custom tracks (with vertex "
        "constraint).") {
      fit(customBilloirFitter, customInputTracks, customVfOptionsConstr);
    }
    BOOST_TEST_CONTEXT(
        "Testing FullBilloirVertexFitter through the IVertexFitter "
        "interface.") {
      const IVertexFitter& iface = billoirFitter;
      VertexFitInput input{inputTracks, Vector4::Zero(), std::nullopt};

      // Both unconstrained and constrained fits agree with the direct API.
      for (const auto* options : {&vfOptions, &vfOptionsConstr}) {
        input.seedPosition = options->seedingReference().fullPosition();
        input.constraint = options->externalFitConstraint();
        auto result = iface.fit(input, geoContext, field);
        auto direct = billoirFitter.fit(inputTracks, *options, field);
        BOOST_REQUIRE(result.ok());
        BOOST_REQUIRE(direct.ok());
        CHECK_CLOSE_ABS(result->fullPosition(), direct->fullPosition(), 1e-9);
        CHECK_CLOSE_ABS(result->fullCovariance(), direct->fullCovariance(),
                        1e-9);
        BOOST_CHECK_EQUAL(result->tracks().size(), inputTracks.size());
      }

      // A constraint must not replace an explicitly supplied seed.
      std::optional<Vector4> firstLinearizationPoint;
      auto recordLinearization = [&](const BoundTrackParameters& params,
                                     double time, const Surface& surface,
                                     const GeometryContext& gctx,
                                     MagneticFieldQuery& query) {
        if (!firstLinearizationPoint) {
          Vector4 point;
          point.head<3>() = surface.center(gctx);
          point[3] = time;
          firstLinearizationPoint = point;
        }
        return linearizer.linearizeTrack(params, time, surface, gctx, query);
      };
      auto seedConfig = vertexFitterCfg;
      seedConfig.trackLinearizer.connect(recordLinearization);
      VertexFitter seedFitter(seedConfig);
      input.seedPosition = input.constraint->fullPosition();
      input.seedPosition[0] += 0.1;
      input.seedPosition[3] += 0.1;
      auto seeded = seedFitter.fit(input, geoContext, field);
      BOOST_REQUIRE(seeded.ok());
      BOOST_REQUIRE(firstLinearizationPoint.has_value());
      CHECK_CLOSE_ABS(*firstLinearizationPoint, input.seedPosition, 1e-12);
      // The direct API keeps the reference separate from the fit prior too.
      // Reference covariance is not a fit constraint and may be zero.
      VertexingOptions seededOptions(geoContext, magFieldContext);
      seededOptions.seedReference = Vertex(input.seedPosition);
      seededOptions.fitConstraint = input.constraint;
      firstLinearizationPoint.reset();
      auto seededDirect = seedFitter.fit(inputTracks, seededOptions, field);
      BOOST_REQUIRE(seededDirect.ok());
      BOOST_REQUIRE(firstLinearizationPoint.has_value());
      CHECK_CLOSE_ABS(*firstLinearizationPoint, input.seedPosition, 1e-12);
      CHECK_CLOSE_ABS(seededDirect->fullPosition(), seeded->fullPosition(),
                      1e-9);
      CHECK_CLOSE_ABS(seededDirect->fullCovariance(), seeded->fullCovariance(),
                      1e-9);

      // Removing only the prior preserves the starting point and produces
      // the same unconstrained fit as the interface request.
      seededOptions.fitConstraint.reset();
      VertexFitInput referenceOnlyInput = input;
      referenceOnlyInput.constraint.reset();
      firstLinearizationPoint.reset();
      auto referenceOnlyDirect =
          seedFitter.fit(inputTracks, seededOptions, field);
      BOOST_REQUIRE(referenceOnlyDirect.ok());
      BOOST_REQUIRE(firstLinearizationPoint.has_value());
      CHECK_CLOSE_ABS(*firstLinearizationPoint, input.seedPosition, 1e-12);
      auto referenceOnly =
          seedFitter.fit(referenceOnlyInput, geoContext, field);
      BOOST_REQUIRE(referenceOnly.ok());
      CHECK_CLOSE_ABS(referenceOnlyDirect->fullPosition(),
                      referenceOnly->fullPosition(), 1e-9);
      CHECK_CLOSE_ABS(referenceOnlyDirect->fullCovariance(),
                      referenceOnly->fullCovariance(), 1e-9);
      BOOST_CHECK_EQUAL(seededDirect->fitQuality().second,
                        referenceOnlyDirect->fitQuality().second + 3);
      BOOST_CHECK_EQUAL(lookupField->cacheCreations, 1);
      BOOST_CHECK_GT(lookupField->lookups, 0);
      lookupField->failLookups = true;
      auto failed = iface.fit(input, geoContext, field);
      BOOST_REQUIRE(!failed.ok());
      BOOST_CHECK(failed.error() == MagneticFieldError::OutOfBounds);
      lookupField->failLookups = false;
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
