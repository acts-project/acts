// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Direction.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/EventData/MultiTrajectory.hpp"
#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/TrackContainer.hpp"
#include "Acts/EventData/TrackProxy.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/EventData/detail/TestSourceLink.hpp"
#include "Acts/Geometry/CuboidVolumeBuilder.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/Geometry/TrackingGeometryBuilder.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Material/HomogeneousSurfaceMaterial.hpp"
#include "Acts/Material/IMaterialDecorator.hpp"
#include "Acts/Material/ISurfaceMaterial.hpp"
#include "Acts/Material/MaterialSlab.hpp"
#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/MultiStepperLoop.hpp"
#include "Acts/Propagator/Navigator.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/StraightLineStepper.hpp"
#include "Acts/Surfaces/CurvilinearSurface.hpp"
#include "Acts/Surfaces/DiscSurface.hpp"
#include "Acts/Surfaces/RectangleBounds.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/TrackFinding/CkfTrackStateCreatorBase.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilter.hpp"
#include "Acts/TrackFitting/BetheHeitlerApprox.hpp"
#include "Acts/TrackFitting/GainMatrixSmoother.hpp"
#include "Acts/TrackFitting/GainMatrixUpdater.hpp"
#include "Acts/TrackFitting/GsfMixtureReduction.hpp"
#include "Acts/TrackFitting/MbfSmoother.hpp"
#include "Acts/Utilities/CalibrationContext.hpp"
#include "Acts/Utilities/Holders.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"
#include "Acts/Utilities/TrackHelpers.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"
#include "ActsTests/CommonHelpers/CubicTrackingGeometry.hpp"
#include "ActsTests/CommonHelpers/DetectorElementStub.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"
#include "ActsTests/CommonHelpers/MeasurementsCreator.hpp"
#include "ActsTests/CommonHelpers/PredefinedMaterials.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace Acts;
using namespace Acts::detail::Test;
using namespace Acts::UnitLiterals;

namespace ActsTests {

static const auto pion = ParticleHypothesis::pion();

using TrackContainer =
    TrackContainer<VectorTrackContainer, VectorMultiTrajectory,
                   detail::ValueHolder>;
using TrackStateContainerBackend =
    typename TrackContainer::TrackStateContainerBackend;

struct Detector {
  // expected number of measurements for the given detector
  std::size_t numMeasurements = 6u;

  // geometry
  CubicTrackingGeometry store;
  std::shared_ptr<const TrackingGeometry> geometry;

  // resolutions
  MeasurementResolution resPixel = {MeasurementType::eLoc01, {25_um, 50_um}};
  MeasurementResolution resStrip0 = {MeasurementType::eLoc0, {100_um}};
  MeasurementResolution resStrip1 = {MeasurementType::eLoc1, {150_um}};
  MeasurementResolutionMap resolutions = {
      {GeometryIdentifier().withVolume(2), resPixel},
      {GeometryIdentifier().withVolume(3).withLayer(2), resStrip0},
      {GeometryIdentifier().withVolume(3).withLayer(4), resStrip1},
      {GeometryIdentifier().withVolume(3).withLayer(6), resStrip0},
      {GeometryIdentifier().withVolume(3).withLayer(8), resStrip1},
  };

  explicit Detector(const GeometryContext& geoCtx)
      : store(geoCtx), geometry(store()) {}
};

struct Fixture {
  using StraightPropagator = Propagator<StraightLineStepper, Navigator>;
  using ConstantFieldStepper = EigenStepper<>;
  using ConstantFieldPropagator = Propagator<ConstantFieldStepper, Navigator>;

  using KalmanUpdater = GainMatrixUpdater;
  using KalmanSmoother = GainMatrixSmoother;
  using TestCombinatorialKalmanFilter =
      CombinatorialKalmanFilter<ConstantFieldPropagator, TrackContainer>;
  using TestSourceLinkContainer =
      std::unordered_multimap<GeometryIdentifier, TestSourceLink>;
  using TestCombinatorialKalmanFilterOptions =
      CombinatorialKalmanFilterOptions<TrackContainer>;

  KalmanUpdater kfUpdater;
  KalmanSmoother kfSmoother;

  GeometryContext geoCtx = GeometryContext::dangerouslyDefaultConstruct();
  MagneticFieldContext magCtx;
  CalibrationContext calCtx;

  Detector detector;

  // track parameters before and after the detector
  std::vector<BoundTrackParameters> startParameters;
  std::vector<BoundTrackParameters> endParameters;

  // generated measurements
  TestSourceLinkContainer sourceLinks;

  // CKF implementation to be tested
  TestCombinatorialKalmanFilter ckf;
  CombinatorialKalmanFilterExtensions<TrackContainer> getExtensions() const {
    CombinatorialKalmanFilterExtensions<TrackContainer> extensions;
    extensions.updater.template connect<
        &KalmanUpdater::operator()<TrackStateContainerBackend>>(&kfUpdater);
    return extensions;
  }

  std::unique_ptr<const Logger> logger;

  explicit Fixture(double bz)
      : detector(geoCtx),
        ckf(makeConstantFieldPropagator(detector.geometry, bz)),
        logger(getDefaultLogger("CkfTest", Logging::INFO)) {
    // construct initial parameters
    // create common covariance matrix from reasonable standard deviations
    BoundVector stddev;
    stddev[eBoundLoc0] = 100_um;
    stddev[eBoundLoc1] = 100_um;
    stddev[eBoundTime] = 25_ns;
    stddev[eBoundDir0] = 2_degree;
    stddev[eBoundDir1] = 2_degree;
    stddev[eBoundQOverP] = 1 / 100_GeV;
    BoundMatrix cov = stddev.cwiseProduct(stddev).asDiagonal();
    // all tracks close to the transverse plane along the x axis w/ small
    // variations in position, direction.
    Vector4 mStartPos0(-3_m, 0.0, 0.0, 1_ns);
    Vector4 mStartPos1(-3_m, -15_mm, -15_mm, 2_ns);
    Vector4 mStartPos2(-3_m, 15_mm, 15_mm, -1_ns);
    startParameters = {
        BoundTrackParameters::createCurvilinear(mStartPos0, 0_degree, 90_degree,
                                                1_e / 1_GeV, cov, pion),
        BoundTrackParameters::createCurvilinear(
            mStartPos1, -1_degree, 91_degree, 1_e / 1_GeV, cov, pion),
        BoundTrackParameters::createCurvilinear(mStartPos2, 1_degree, 89_degree,
                                                -1_e / 1_GeV, cov, pion),
    };
    Vector4 mEndPos0(3_m, 0.0, 0.0, 1_ns);
    Vector4 mEndPos1(3_m, -100_mm, -100_mm, 2_ns);
    Vector4 mEndPos2(3_m, 100_mm, 100_mm, -1_ns);
    endParameters = {
        BoundTrackParameters::createCurvilinear(mEndPos0, 0_degree, 90_degree,
                                                1_e / 1_GeV, cov * 100, pion),
        BoundTrackParameters::createCurvilinear(mEndPos1, -1_degree, 91_degree,
                                                1_e / 1_GeV, cov * 100, pion),
        BoundTrackParameters::createCurvilinear(mEndPos2, 1_degree, 89_degree,
                                                -1_e / 1_GeV, cov * 100, pion),
    };

    // create some measurements
    auto measPropagator = makeStraightPropagator(detector.geometry);
    std::default_random_engine rng(421235);
    for (std::size_t trackId = 0u; trackId < startParameters.size();
         ++trackId) {
      auto measurements = createMeasurements(
          measPropagator, geoCtx, magCtx, startParameters[trackId],
          detector.resolutions, rng, trackId);
      for (auto& sl : measurements.sourceLinks) {
        sourceLinks.emplace(sl.m_geometryId, std::move(sl));
      }
    }
  }

  // Construct a straight-line propagator.
  static StraightPropagator makeStraightPropagator(
      std::shared_ptr<const TrackingGeometry> geo) {
    Navigator::Config cfg{std::move(geo)};
    cfg.resolvePassive = false;
    cfg.resolveMaterial = true;
    cfg.resolveSensitive = true;
    Navigator navigator{cfg};
    StraightLineStepper stepper;
    return StraightPropagator(stepper, std::move(navigator));
  }

  // Construct a propagator using a constant magnetic field along z.
  static ConstantFieldPropagator makeConstantFieldPropagator(
      std::shared_ptr<const TrackingGeometry> geo, double bz) {
    Navigator::Config cfg{std::move(geo)};
    cfg.resolvePassive = false;
    cfg.resolveMaterial = true;
    cfg.resolveSensitive = true;
    Navigator navigator{cfg};
    auto field = std::make_shared<ConstantBField>(Vector3(0.0, 0.0, bz));
    ConstantFieldStepper stepper(std::move(field));
    return ConstantFieldPropagator(std::move(stepper), std::move(navigator));
  }

  TestCombinatorialKalmanFilterOptions makeCkfOptions() const {
    // leave the accessor empty, this will have to be set before running the CKF
    return CombinatorialKalmanFilterOptions(
        geoCtx, magCtx, calCtx, getExtensions(),
        PropagatorPlainOptions(geoCtx, magCtx));
  }
};

/// The bound parameters measured by a @ref TestSourceLink
std::span<const BoundIndices> subspaceIndicesOf(
    const TestSourceLink& sourceLink) {
  const auto end = std::ranges::find(sourceLink.indices, eBoundSize);
  return {sourceLink.indices.begin(), end};
}

/// A calibrated measurement reading straight out of a @ref TestSourceLink,
/// which stores its values inline in a 2d buffer. Its dimension is only known
/// at runtime.
class CalibratedTestSourceLink {
 public:
  explicit CalibratedTestSourceLink(const TestSourceLink& sourceLink)
      : m_sourceLink(&sourceLink),
        m_size(
            static_cast<Eigen::Index>(subspaceIndicesOf(sourceLink).size())) {}

  Eigen::Map<const DynamicVector> parameters() const {
    return {m_sourceLink->parameters.data(), m_size};
  }

  Eigen::Map<const DynamicMatrix> covariance() const {
    return {m_sourceLink->covariance.data(), m_size, m_size};
  }

 private:
  const TestSourceLink* m_sourceLink{};
  Eigen::Index m_size{};
};

/// Creator for the test source links
struct TestTrackStateCreator final
    : public CkfTrackStateCreatorBase<TrackContainer> {
  using Base = CkfTrackStateCreatorBase<TrackContainer>;
  using State = typename Base::State;

  const Fixture::TestSourceLinkContainer* container = nullptr;
  /// The measurements on these surfaces are hidden
  std::vector<GeometryIdentifier> hiddenSurfaces;
  bool measurementExpected = true;
  /// Leave the holes to the CKF, as the legacy creators do
  bool ckfHoles = false;
  /// The neighbour surfaces of a surface, used unless they are on the branch
  std::unordered_map<GeometryIdentifier, std::vector<const Surface*>>
      neighbours;

  /// Select the best measurements without a chi2 cut
  explicit TestTrackStateCreator(std::size_t maxBranchesPerSurface = 1)
      : Base({.chi2CutOffMeasurement = std::numeric_limits<double>::max(),
              .chi2CutOffOutlier = std::numeric_limits<double>::max(),
              .maxBranchesPerSurface = maxBranchesPerSurface}) {}

  Result<CkfTypes::BranchVector<TrackIndexType>> createTrackStates(
      const Arguments& args, const Logger& logger) const {
    auto result = Base::createTrackStates(args, logger);
    if (!ckfHoles || !result.ok()) {
      return result;
    }
    const auto flags =
        args.trajectory.get().getTrackState(result->front()).typeFlags();
    if (flags.isHole()) {
      return CkfTypes::BranchVector<TrackIndexType>{};
    }
    if (flags.hasNoExpectedHit()) {
      return CombinatorialKalmanFilterError::NoMeasurementExpected;
    }
    return result;
  }

  auto measurementRange(const State& state) const {
    assert(container != nullptr);
    const GeometryIdentifier id = state.surface().geometryId();
    auto [begin, end] = container->equal_range(id);
    if (std::ranges::find(hiddenSurfaces, id) != hiddenSurfaces.end()) {
      begin = end;
    }
    return std::ranges::subrange(begin, end) | std::views::values;
  }

  bool isMeasurementExpected(const State& /*state*/) const {
    return measurementExpected;
  }

  std::vector<const Surface*> neighbourSurfaces(const State& state) const {
    const auto it = neighbours.find(state.surface().geometryId());
    if (it == neighbours.end()) {
      return {};
    }
    std::vector<const Surface*> surfaces = it->second;
    if (state.arguments.prevTip != kTrackIndexInvalid) {
      state.arguments.trajectory.get().visitBackwards(
          state.arguments.prevTip, [&](const auto& trackState) {
            std::erase(surfaces, &trackState.referenceSurface());
          });
    }
    return surfaces;
  }

  SourceLink sourceLink(const State& /*state*/,
                        const TestSourceLink& measurement) const {
    return SourceLink{measurement};
  }

  std::span<const BoundIndices> subspaceIndices(
      const State& /*state*/, const TestSourceLink& measurement) const {
    return subspaceIndicesOf(measurement);
  }

  CalibratedTestSourceLink preCalibrate(
      const State& /*state*/, const TestSourceLink& measurement) const {
    return CalibratedTestSourceLink{measurement};
  }
};

/// Run the CKF for all start parameters
TrackContainer findTracks(Fixture& f,
                          const TestTrackStateCreator& trackStateCreator) {
  auto options = f.makeCkfOptions();
  trackStateCreator.connect(options.extensions.createTrackStates);

  TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  for (const auto& startParameters : f.startParameters) {
    auto res = f.ckf.findTracks(startParameters, options, tc);
    BOOST_REQUIRE(res.ok());
  }
  return tc;
}

/// The track states of both containers must be the same
void checkSameTracks(const TrackContainer& a, const TrackContainer& b) {
  BOOST_REQUIRE_EQUAL(a.size(), b.size());
  for (std::size_t i = 0; i < a.size(); ++i) {
    const auto ta = a.getTrack(i);
    const auto tb = b.getTrack(i);
    BOOST_CHECK_EQUAL(ta.nMeasurements(), tb.nMeasurements());
    BOOST_CHECK_EQUAL(ta.nHoles(), tb.nHoles());
    BOOST_CHECK_EQUAL(ta.chi2(), tb.chi2());
    BOOST_REQUIRE_EQUAL(ta.nTrackStates(), tb.nTrackStates());

    auto itB = tb.trackStatesReversed().begin();
    for (const auto sa : ta.trackStatesReversed()) {
      const auto sb = *itB++;
      BOOST_CHECK_EQUAL(sa.typeFlags().raw(), sb.typeFlags().raw());
      BOOST_CHECK_EQUAL(&sa.referenceSurface(), &sb.referenceSurface());
      BOOST_CHECK_EQUAL(sa.pathLength(), sb.pathLength());
      BOOST_CHECK_EQUAL(sa.predicted(), sb.predicted());
      BOOST_CHECK_EQUAL(sa.predictedCovariance(), sb.predictedCovariance());
      BOOST_CHECK_EQUAL(sa.filtered(), sb.filtered());
      BOOST_CHECK_EQUAL(sa.filteredCovariance(), sb.filteredCovariance());
      BOOST_CHECK_EQUAL(sa.jacobian(), sb.jacobian());
    }
  }
}

/// The surfaces with measurements, in the order the tracks cross them
std::vector<GeometryIdentifier> measurementSurfaces(const Fixture& f) {
  std::vector<GeometryIdentifier> surfaces;
  for (const auto& [id, sourceLink] : f.sourceLinks) {
    if (std::ranges::find(surfaces, id) == surfaces.end()) {
      surfaces.push_back(id);
    }
  }
  std::sort(surfaces.begin(), surfaces.end());
  return surfaces;
}

/// The track state of a track on a surface
std::optional<TrackContainer::ConstTrackStateProxy> stateOnSurface(
    const TrackContainer::ConstTrackProxy& track, GeometryIdentifier id) {
  for (const auto trackState : track.trackStatesReversed()) {
    if (trackState.referenceSurface().geometryId() == id) {
      return trackState;
    }
  }
  return std::nullopt;
}

}  // namespace ActsTests

namespace ActsTests {

BOOST_AUTO_TEST_SUITE(TrackFindingSuite)

BOOST_AUTO_TEST_CASE(ZeroFieldForward) {
  Fixture f(0_T);

  auto options = f.makeCkfOptions();
  // this is the default option. set anyway for consistency
  options.propagatorPlainOptions.direction = Direction::Forward();
  // Construct a plane surface as the target surface
  std::shared_ptr<PlaneSurface> pSurface =
      CurvilinearSurface(Vector3{-3_m, 0., 0.}, Vector3{1., 0., 0})
          .planeSurface();

  TestTrackStateCreator trackStateCreator;
  trackStateCreator.container = &f.sourceLinks;

  trackStateCreator.connect(options.extensions.createTrackStates);

  TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};

  // run the CKF for all initial track states
  for (std::size_t trackId = 0u; trackId < f.startParameters.size();
       ++trackId) {
    auto res = f.ckf.findTracks(f.startParameters.at(trackId), options, tc);
    if (!res.ok()) {
      BOOST_TEST_INFO(res.error() << " " << res.error().message());
    }
    BOOST_REQUIRE(res.ok());
  }

  // There should be three track finding results with three initial track states
  BOOST_CHECK_EQUAL(tc.size(), 3u);

  // check the found tracks
  for (std::size_t trackId = 0u; trackId < f.startParameters.size();
       ++trackId) {
    const auto track = tc.getTrack(trackId);
    const auto& params = f.startParameters[trackId];
    BOOST_TEST_INFO("initial parameters before detector:\n" << params);

    BOOST_CHECK_EQUAL(track.nTrackStates(), f.detector.numMeasurements);

    // check purity of first found track
    // find the number of hits not originating from the right track
    std::size_t numHits = 0u;
    std::size_t nummismatchedHits = 0u;
    for (const auto trackState : track.trackStatesReversed()) {
      numHits += 1u;
      auto sl =
          trackState.getUncalibratedSourceLink().template get<TestSourceLink>();
      if (trackId != sl.sourceId) {
        nummismatchedHits++;
      }
    }

    BOOST_CHECK_EQUAL(numHits, f.detector.numMeasurements);
    BOOST_CHECK_EQUAL(nummismatchedHits, 0u);
  }
}

/// After a branch switch, the stepper counts its path length from zero again.
/// The path length of the track states must still grow along each track.
BOOST_AUTO_TEST_CASE(PathLengthGrowsAfterBranchSwitch) {
  Fixture f(0_T);

  auto options = f.makeCkfOptions();
  // two branches on every surface make about 64 branches
  options.propagatorPlainOptions.maxSteps = 100000;

  TestTrackStateCreator trackStateCreator(2);
  trackStateCreator.container = &f.sourceLinks;

  trackStateCreator.connect(options.extensions.createTrackStates);

  TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto res = f.ckf.findTracks(f.startParameters.front(), options, tc);
  BOOST_REQUIRE(res.ok());
  BOOST_REQUIRE_GT(res->size(), 1u);

  for (const auto& track : *res) {
    BOOST_CHECK_EQUAL(track.nTrackStates(), f.detector.numMeasurements);
    double next = std::numeric_limits<double>::infinity();
    for (const auto trackState : track.trackStatesReversed()) {
      // the closest planes are 2 mm apart along the track
      BOOST_CHECK_LT(trackState.pathLength(), next - 1_mm);
      next = trackState.pathLength();
    }
  }
}

/// Following the unexplored branches one by one must find the same tracks as
/// the exhaustive search
BOOST_AUTO_TEST_CASE(FollowBranchesOneByOne) {
  Fixture f(0_T);

  auto options = f.makeCkfOptions();
  options.propagatorPlainOptions.maxSteps = 100000;

  TestTrackStateCreator trackStateCreator(2);
  trackStateCreator.container = &f.sourceLinks;

  trackStateCreator.connect(options.extensions.createTrackStates);

  TrackContainer tcAll{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto all = f.ckf.findTracks(f.startParameters.front(), options, tcAll);
  BOOST_REQUIRE(all.ok());
  BOOST_REQUIRE_GT(all->size(), 1u);

  TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  std::vector<TrackContainer::TrackProxy> tracks;
  std::vector<TrackContainer::TrackProxy> pending;
  auto path =
      f.ckf.findTrack(f.startParameters.front(), options, tc, tc.makeTrack());
  BOOST_REQUIRE(path.ok());
  // one measurement per surface is left for later
  BOOST_CHECK_EQUAL(path->pendingBranches.size(), f.detector.numMeasurements);

  while (true) {
    BOOST_REQUIRE(path.ok());
    if (path->track.has_value()) {
      tracks.push_back(*path->track);
    }
    pending.insert(pending.end(), path->pendingBranches.begin(),
                   path->pendingBranches.end());
    if (pending.empty()) {
      break;
    }
    const auto branch = pending.back();
    pending.pop_back();
    path = f.ckf.continueBranch(branch, options);
  }

  BOOST_REQUIRE_EQUAL(tracks.size(), all->size());
  for (std::size_t i = 0; i < tracks.size(); ++i) {
    BOOST_CHECK_EQUAL(tracks[i].nMeasurements(), (*all)[i].nMeasurements());
    BOOST_CHECK_EQUAL(tracks[i].chi2(), (*all)[i].chi2());
    BOOST_CHECK_EQUAL(tracks[i].outermostTrackState().filtered(),
                      (*all)[i].outermostTrackState().filtered());
  }
}

/// Creates one hole without the parameters flag, which the CKF cannot process
struct ParameterlessHoleTrackStateCreator {
  Result<CkfTypes::BranchVector<TrackIndexType>> createTrackStates(
      const CkfTypes::TrackStateCreatorArguments<TrackStateContainerBackend>&
          args,
      const Logger& /*logger*/) const {
    const BoundTrackParameters& parameters = args.boundState.get().parameters;
    auto trackState = args.trajectory.get().makeTrackState(
        TrackStatePropMask::Predicted, args.prevTip);
    trackState.setReferenceSurface(
        parameters.referenceSurface().getSharedPtr());
    trackState.predicted() = parameters.parameters();
    trackState.predictedCovariance() = *parameters.covariance();
    trackState.typeFlags().setIsHole();
    return CkfTypes::BranchVector<TrackIndexType>{trackState.index()};
  }
};

BOOST_AUTO_TEST_CASE(UnsupportedTrackStateFails) {
  Fixture f(0_T);

  auto options = f.makeCkfOptions();

  ParameterlessHoleTrackStateCreator trackStateCreator;
  options.extensions.createTrackStates
      .template connect<&ParameterlessHoleTrackStateCreator::createTrackStates>(
          &trackStateCreator);

  TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto res = f.ckf.findTracks(f.startParameters.front(), options, tc);
  BOOST_REQUIRE(!res.ok());
  BOOST_CHECK_EQUAL(res.error(),
                    CombinatorialKalmanFilterError::UnsupportedTrackState);
}

/// A hole or a state with no expected hit from the creator gives the same
/// tracks as one from the CKF.
BOOST_AUTO_TEST_CASE(CreatorHolesMatchCkfHoles) {
  Fixture f(0_T);

  const std::vector<GeometryIdentifier> surfaces = measurementSurfaces(f);
  BOOST_REQUIRE_GE(surfaces.size(), 4u);

  TestTrackStateCreator trackStateCreator;
  trackStateCreator.container = &f.sourceLinks;
  const auto reference = findTracks(f, trackStateCreator);

  trackStateCreator.hiddenSurfaces = {surfaces[1], surfaces[3]};
  for (const bool measurementExpected : {true, false}) {
    trackStateCreator.measurementExpected = measurementExpected;
    trackStateCreator.ckfHoles = false;
    const auto fromCreator = findTracks(f, trackStateCreator);
    trackStateCreator.ckfHoles = true;
    const auto fromCkf = findTracks(f, trackStateCreator);

    // each track crosses the two hidden surfaces
    BOOST_REQUIRE_EQUAL(fromCreator.size(), reference.size());
    for (std::size_t i = 0; i < fromCreator.size(); ++i) {
      BOOST_CHECK_EQUAL(
          fromCreator.getTrack(i).nHoles(),
          measurementExpected ? reference.getTrack(i).nHoles() + 2u : 0u);
      BOOST_CHECK_EQUAL(fromCreator.getTrack(i).nTrackStates(),
                        reference.getTrack(i).nTrackStates());
    }
    checkSameTracks(fromCreator, fromCkf);
  }
}

/// Without measurements on surface A, the creator finds the measurement on
/// its neighbour B and the CKF continues from B. In zero field, the straight
/// line transport to B is exact up to the material.
BOOST_AUTO_TEST_CASE(NeighbourSurfaceJump) {
  Fixture f(0_T);

  const std::vector<GeometryIdentifier> surfaces = measurementSurfaces(f);
  BOOST_REQUIRE_GE(surfaces.size(), 3u);
  const GeometryIdentifier a = surfaces[1];
  const GeometryIdentifier b = surfaces[2];

  TestTrackStateCreator trackStateCreator;
  trackStateCreator.container = &f.sourceLinks;
  trackStateCreator.hiddenSurfaces = {a};
  const TrackContainer reference = findTracks(f, trackStateCreator);
  trackStateCreator.neighbours[a] = {f.detector.geometry->findSurface(b)};
  const TrackContainer jumped = findTracks(f, trackStateCreator);

  BOOST_REQUIRE_GT(reference.size(), 0u);
  BOOST_REQUIRE_EQUAL(jumped.size(), reference.size());
  for (std::size_t i = 0; i < jumped.size(); ++i) {
    const auto track = jumped.getTrack(i);
    const auto referenceTrack = reference.getTrack(i);

    // the reference has a hole on A, the jumped track has no state there
    BOOST_CHECK_EQUAL(track.nMeasurements(), referenceTrack.nMeasurements());
    BOOST_CHECK_EQUAL(track.nHoles() + 1u, referenceTrack.nHoles());
    BOOST_CHECK_EQUAL(track.nTrackStates() + 1u, referenceTrack.nTrackStates());
    BOOST_CHECK(!stateOnSurface(track, a).has_value());

    // the navigator must not visit B again after the jump
    std::vector<GeometryIdentifier> visited;
    double next = std::numeric_limits<double>::infinity();
    for (const auto trackState : track.trackStatesReversed()) {
      const GeometryIdentifier id = trackState.referenceSurface().geometryId();
      BOOST_CHECK(std::ranges::find(visited, id) == visited.end());
      visited.push_back(id);
      BOOST_CHECK_LT(trackState.pathLength(), next);
      next = trackState.pathLength();
    }

    const auto onB = stateOnSurface(track, b);
    const auto referenceOnA = stateOnSurface(referenceTrack, a);
    const auto referenceOnB = stateOnSurface(referenceTrack, b);
    BOOST_REQUIRE(onB.has_value() && referenceOnA.has_value() &&
                  referenceOnB.has_value());
    BOOST_CHECK(onB->typeFlags().isMeasurement());
    BOOST_CHECK_EQUAL(
        onB->getUncalibratedSourceLink().get<TestSourceLink>().sourceId,
        referenceOnB->getUncalibratedSourceLink()
            .get<TestSourceLink>()
            .sourceId);

    BOOST_CHECK_CLOSE(onB->pathLength(), referenceOnB->pathLength(), 1e-9);
    for (const auto index : {eBoundLoc0, eBoundLoc1, eBoundDir0, eBoundDir1}) {
      BOOST_CHECK_SMALL(
          onB->predicted()[index] - referenceOnB->predicted()[index], 1e-9);
    }

    // The jacobian of B starts where the jacobian of A starts. The reference
    // loses energy on A after the update and the jump does not, which changes
    // the derivative of the time by q/p a little.
    const BoundMatrix expectedJacobian =
        referenceOnB->jacobian() * referenceOnA->jacobian();
    BOOST_CHECK(onB->jacobian().isApprox(expectedJacobian, 1e-5));
  }
}

/// The track starts behind surface A, so the navigator does not reach A. The
/// creator finds the measurement on A from the next surface B, and the CKF
/// continues from A and reaches B again.
BOOST_AUTO_TEST_CASE(NeighbourSurfaceBehindJump) {
  Fixture f(0_T);

  const std::vector<GeometryIdentifier> surfaces = measurementSurfaces(f);
  BOOST_REQUIRE_GE(surfaces.size(), 3u);
  const GeometryIdentifier a = surfaces[0];
  const GeometryIdentifier b = surfaces[1];
  const Surface& surfaceA = *f.detector.geometry->findSurface(a);
  const Surface& surfaceB = *f.detector.geometry->findSurface(b);

  TestTrackStateCreator trackStateCreator;
  trackStateCreator.container = &f.sourceLinks;
  trackStateCreator.hiddenSurfaces = {b};
  const TrackContainer reference = findTracks(f, trackStateCreator);

  // start between A and B
  for (BoundTrackParameters& start : f.startParameters) {
    const Vector3 position = start.position(f.geoCtx);
    const Vector3 direction = start.direction();
    const auto pathTo = [&](const Surface& surface) {
      return surface
          .intersect(f.geoCtx, position, direction,
                     BoundaryTolerance::Infinite())
          .closest()
          .pathLength();
    };
    const double path = (pathTo(surfaceA) + pathTo(surfaceB)) / 2;
    start = BoundTrackParameters::createCurvilinear(
        VectorHelpers::makeVector4(position + path * direction, start.time()),
        direction, start.qOverP(), start.covariance(),
        start.particleHypothesis());
  }
  const TrackContainer missed = findTracks(f, trackStateCreator);
  trackStateCreator.neighbours[b] = {&surfaceA};
  const TrackContainer jumped = findTracks(f, trackStateCreator);

  BOOST_REQUIRE_GT(reference.size(), 0u);
  BOOST_REQUIRE_EQUAL(missed.size(), reference.size());
  BOOST_REQUIRE_EQUAL(jumped.size(), reference.size());
  for (std::size_t i = 0; i < jumped.size(); ++i) {
    const auto track = jumped.getTrack(i);
    const auto referenceTrack = reference.getTrack(i);

    BOOST_CHECK(!stateOnSurface(missed.getTrack(i), a).has_value());
    BOOST_CHECK_EQUAL(track.nMeasurements(), referenceTrack.nMeasurements());
    BOOST_CHECK_EQUAL(track.nHoles(), referenceTrack.nHoles());
    BOOST_REQUIRE_EQUAL(track.nTrackStates(), referenceTrack.nTrackStates());

    auto itReference = referenceTrack.trackStatesReversed().begin();
    double next = std::numeric_limits<double>::infinity();
    for (const auto trackState : track.trackStatesReversed()) {
      const auto referenceState = *itReference++;
      BOOST_CHECK_EQUAL(&trackState.referenceSurface(),
                        &referenceState.referenceSurface());
      BOOST_CHECK_LT(trackState.pathLength(), next);
      next = trackState.pathLength();
    }
    // A is behind the start
    BOOST_CHECK_LT(next, 0.);
  }
}

BOOST_AUTO_TEST_CASE(ZeroFieldBackward) {
  Fixture f(0_T);

  auto options = f.makeCkfOptions();
  options.propagatorPlainOptions.direction = Direction::Backward();
  // Construct a plane surface as the target surface
  std::shared_ptr<PlaneSurface> pSurface =
      CurvilinearSurface(Vector3{3_m, 0., 0.}, Vector3{1., 0., 0})
          .planeSurface();

  TestTrackStateCreator trackStateCreator;
  trackStateCreator.container = &f.sourceLinks;

  trackStateCreator.connect(options.extensions.createTrackStates);

  TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};

  // run the CKF for all initial track states
  for (std::size_t trackId = 0u; trackId < f.startParameters.size();
       ++trackId) {
    auto res = f.ckf.findTracks(f.endParameters.at(trackId), options, tc);
    if (!res.ok()) {
      BOOST_TEST_INFO(res.error() << " " << res.error().message());
    }
    BOOST_REQUIRE(res.ok());
  }
  // There should be three found tracks with three initial track states
  BOOST_CHECK_EQUAL(tc.size(), 3u);

  // check the found tracks
  for (std::size_t trackId = 0u; trackId < f.endParameters.size(); ++trackId) {
    const auto track = tc.getTrack(trackId);
    const auto& params = f.endParameters[trackId];
    BOOST_TEST_INFO("initial parameters after detector:\n" << params);

    BOOST_CHECK_EQUAL(track.nTrackStates(), f.detector.numMeasurements);

    // check purity of first found track
    // find the number of hits not originating from the right track
    std::size_t numHits = 0u;
    std::size_t nummismatchedHits = 0u;
    for (const auto trackState : track.trackStatesReversed()) {
      numHits += 1u;
      auto sl =
          trackState.getUncalibratedSourceLink().template get<TestSourceLink>();
      if (trackId != sl.sourceId) {
        nummismatchedHits++;
      }
    }

    BOOST_CHECK_EQUAL(numHits, f.detector.numMeasurements);
    BOOST_CHECK_EQUAL(nummismatchedHits, 0u);
  }
}

BOOST_AUTO_TEST_CASE(MaterialDiscSmoothing) {
  Fixture f(0_T);
  const auto& start = f.startParameters.front();

  // The track follows +x. Tilt the disc to near grazing incidence, with
  // global z tangential to the disc at the crossing (r, phi) = (radius, 0).
  const double radius = 500_mm;
  const Vector3 normal = Vector3(0.05, 1., 0.).normalized();
  auto transform = CurvilinearSurface({-2.5_m, 0., 0.}, normal).transform();
  transform.translate(Vector3(-radius, 0., 0.));
  auto disc = Surface::makeShared<DiscSurface>(transform, 0_mm, 1_m);
  disc->assignSurfaceMaterial(f.detector.store.surfaceMaterial);

  // Offset the first sensor measurement along z to force a backward update.
  const auto surfaces = measurementSurfaces(f);
  BOOST_REQUIRE(!surfaces.empty());
  const auto id = surfaces.front();
  Fixture::TestSourceLinkContainer links;
  links.emplace(id, TestSourceLink{eBoundLoc0, 0.2_mm, 25_um * 25_um, id});
  TestTrackStateCreator creator;
  creator.container = &links;
  auto options = f.makeCkfOptions();
  creator.connect(options.extensions.createTrackStates);
  options.propagatorPlainOptions.navigation.registerAdditionalSurface(*disc);
  options.targetSurface = f.detector.geometry->findSurface(id);

  TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto result = f.ckf.findTracks(start, options, tc);
  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);
  auto track = result->front();
  BOOST_REQUIRE_EQUAL(track.nTrackStates(), 2u);
  const auto hit = track.outermostTrackState();
  BOOST_REQUIRE(hit.typeFlags().isMeasurement());
  const auto material = tc.trackStateContainer().getTrackState(hit.previous());
  BOOST_REQUIRE_EQUAL(&material.referenceSurface(), disc.get());
  BOOST_CHECK(material.typeFlags().isMaterial());
  BOOST_CHECK_CLOSE(material.filtered()[eBoundLoc0], radius, 1e-8);
  BOOST_CHECK_SMALL(material.filtered()[eBoundLoc1], 1e-12);

  // At the disc, dz = r dphi. Check both ends of the Jacobian chain.
  BOOST_CHECK_CLOSE(material.jacobian()(eBoundLoc0, eBoundLoc0),
                    1. / normal.x(), 1e-8);
  BOOST_CHECK_CLOSE(material.jacobian()(eBoundLoc1, eBoundLoc1), 1. / radius,
                    1e-8);
  BOOST_CHECK_CLOSE(hit.jacobian()(eBoundLoc0, eBoundLoc1), radius, 1e-8);
  const auto& cov = *start.covariance();
  const double length = material.pathLength();
  const double varZ = cov(eBoundLoc1, eBoundLoc1) +
                      length * length * cov(eBoundDir1, eBoundDir1);
  BOOST_CHECK_CLOSE(material.filteredCovariance()(eBoundLoc1, eBoundLoc1),
                    varZ / (radius * radius), 1e-8);

  // Extrapolate the measurement update back along the straight track.
  // At theta = pi/2 the derivative of the z slope w.r.t. theta is -1.
  BOOST_REQUIRE(smoothTrack(f.geoCtx, track).ok());
  const BoundVector update = hit.filtered() - hit.predicted();
  const double dz =
      update[eBoundLoc0] + (hit.pathLength() - length) * update[eBoundDir1];
  BOOST_CHECK_GT(dz, 0.05_mm);
  const double dPhi =
      material.smoothed()[eBoundLoc1] - material.filtered()[eBoundLoc1];
  BOOST_CHECK_CLOSE(dPhi, dz / radius, 1e-5);

  // Skipping the disc must fold its transport into the sensor state.
  options.recordMaterialStates = false;
  TrackContainer skipped{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto skippedResult = f.ckf.findTracks(start, options, skipped);
  BOOST_REQUIRE(skippedResult.ok());
  BOOST_REQUIRE_EQUAL(skippedResult->size(), 1u);
  BOOST_REQUIRE_EQUAL(skippedResult->front().nTrackStates(), 1u);
  const auto onlyHit = skippedResult->front().outermostTrackState();
  CHECK_CLOSE_ABS(onlyHit.jacobian(), hit.jacobian() * material.jacobian(),
                  1e-8);
  CHECK_CLOSE_ABS(onlyHit.predictedCovariance(), hit.predictedCovariance(),
                  1e-8);
}

/// Puts material on the layer approach and sensitive surfaces
class ApproachMaterialDecorator final : public IMaterialDecorator {
 public:
  void decorate(Surface& surface) const override {
    const GeometryIdentifier geoId = surface.geometryId();
    if (geoId.approach() == 0 && geoId.sensitive() == 0) {
      return;
    }
    surface.assignSurfaceMaterial(m_material);
  }
  void decorate(TrackingVolume& /*volume*/) const override {}

 private:
  std::shared_ptr<const ISurfaceMaterial> m_material =
      std::make_shared<const HomogeneousSurfaceMaterial>(
          MaterialSlab(makeSilicon(), 5_mm));
};

/// Telescope along x whose layer approach surfaces are material-only surfaces,
/// which `CubicTrackingGeometry` does not have
struct MaterialTelescope {
  static constexpr std::size_t nSensitive = 4u;

  std::shared_ptr<const TrackingGeometry> geometry;

  explicit MaterialTelescope(const GeometryContext& geoCtx) {
    const double halfSize = 1_m;
    auto rBounds = std::make_shared<const RectangleBounds>(halfSize, halfSize);

    // rotate the plane normals onto the x axis
    RotationMatrix3 rotation = RotationMatrix3::Identity();
    rotation.col(0) = Vector3(0., 0., 1.);
    rotation.col(1) = Vector3(0., 1., 0.);
    rotation.col(2) = Vector3(-1., 0., 0.);

    std::vector<CuboidVolumeBuilder::LayerConfig> layerConfigs;
    for (std::size_t i = 1; i <= nSensitive; ++i) {
      CuboidVolumeBuilder::SurfaceConfig sCfg;
      sCfg.position = {i * 1_m, 0., 0.};
      sCfg.rotation = rotation;
      sCfg.rBounds = rBounds;
      sCfg.thickness = 1_um;
      sCfg.detElementConstructor =
          [](const Transform3& trafo,
             const std::shared_ptr<const RectangleBounds>& bounds,
             double thickness) {
            return new DetectorElementStub(trafo, bounds, thickness);
          };

      CuboidVolumeBuilder::LayerConfig lCfg;
      lCfg.surfaceCfg = {sCfg};
      lCfg.active = true;
      lCfg.envelopeX = {-1_mm, 1_mm};
      lCfg.envelopeY = {-0.1_mm, 0.1_mm};
      lCfg.envelopeZ = {-0.1_mm, 0.1_mm};
      layerConfigs.push_back(lCfg);
    }

    const double length = (nSensitive + 1) * 1_m;
    CuboidVolumeBuilder::VolumeConfig vCfg;
    vCfg.length = {length, 2 * halfSize, 2 * halfSize};
    vCfg.position = {length / 2, 0., 0.};
    vCfg.layerCfg = layerConfigs;
    vCfg.name = "MaterialTelescope";

    CuboidVolumeBuilder cvb;
    CuboidVolumeBuilder::Config cfg;
    cfg.length = vCfg.length;
    cfg.position = vCfg.position;
    cfg.volumeCfg = {vCfg};
    cvb.setConfig(cfg);

    TrackingGeometryBuilder::Config tgbCfg;
    tgbCfg.materialDecorator = std::make_shared<ApproachMaterialDecorator>();
    tgbCfg.trackingVolumeBuilders.push_back(
        [=](const auto& context, const auto& inner, const auto&) {
          return cvb.trackingVolume(context, inner, nullptr);
        });
    geometry = TrackingGeometryBuilder(tgbCfg).trackingGeometry(geoCtx);
  }
};

/// Fixture running the CKF over `MaterialTelescope` with a single track
struct MaterialFixture {
  using StraightPropagator = Fixture::StraightPropagator;
  using ConstantFieldStepper = Fixture::ConstantFieldStepper;
  using ConstantFieldPropagator = Fixture::ConstantFieldPropagator;
  using KalmanUpdater = Fixture::KalmanUpdater;
  using TestCombinatorialKalmanFilter = Fixture::TestCombinatorialKalmanFilter;
  using TestSourceLinkContainer = Fixture::TestSourceLinkContainer;
  using BremPropagator =
      Propagator<MultiStepperLoop<ConstantFieldStepper>, Navigator>;
  using BremCombinatorialKalmanFilter =
      CombinatorialKalmanFilter<BremPropagator, TrackContainer>;

  GeometryContext geoCtx = GeometryContext::dangerouslyDefaultConstruct();
  MagneticFieldContext magCtx;
  CalibrationContext calCtx;

  MaterialTelescope detector{geoCtx};

  BoundTrackParameters startParameters =
      BoundTrackParameters::createCurvilinear(
          Vector4(0.1_m, 0., 0., 0.), 0_degree, 90_degree, 1_e / 1_GeV,
          []() {
            BoundVector stddev;
            stddev[eBoundLoc0] = 100_um;
            stddev[eBoundLoc1] = 100_um;
            stddev[eBoundTime] = 25_ns;
            stddev[eBoundDir0] = 2_degree;
            stddev[eBoundDir1] = 2_degree;
            stddev[eBoundQOverP] = 1 / 100_GeV;
            return BoundMatrix(stddev.cwiseProduct(stddev).asDiagonal());
          }(),
          pion);

  TestSourceLinkContainer sourceLinks;

  KalmanUpdater kfUpdater;

  TestCombinatorialKalmanFilter ckf;
  BremCombinatorialKalmanFilter bremCkf;

  static Navigator makeNavigator(std::shared_ptr<const TrackingGeometry> geo) {
    Navigator::Config cfg{std::move(geo)};
    cfg.resolvePassive = false;
    cfg.resolveMaterial = true;
    cfg.resolveSensitive = true;
    return Navigator{cfg};
  }

  static std::shared_ptr<ConstantBField> makeField() {
    return std::make_shared<ConstantBField>(Vector3(0., 0., 0.));
  }

  MaterialFixture()
      : ckf(ConstantFieldPropagator(ConstantFieldStepper(makeField()),
                                    makeNavigator(detector.geometry))),
        bremCkf(BremPropagator(BremPropagator::Stepper(makeField()),
                               makeNavigator(detector.geometry))) {
    MeasurementResolution res = {MeasurementType::eLoc01, {25_um, 50_um}};
    MeasurementResolutionMap resolutions = {{GeometryIdentifier(), res}};

    Navigator::Config navCfg{detector.geometry};
    navCfg.resolvePassive = false;
    navCfg.resolveMaterial = true;
    navCfg.resolveSensitive = true;
    StraightPropagator measPropagator(StraightLineStepper(), Navigator{navCfg});

    std::default_random_engine rng(421235);
    auto measurements = createMeasurements(
        measPropagator, geoCtx, magCtx, startParameters, resolutions, rng, 0);
    for (auto& sl : measurements.sourceLinks) {
      sourceLinks.emplace(sl.m_geometryId, std::move(sl));
    }
  }

  CombinatorialKalmanFilterExtensions<TrackContainer> getExtensions() {
    CombinatorialKalmanFilterExtensions<TrackContainer> extensions;
    extensions.updater.template connect<
        &KalmanUpdater::operator()<TrackStateContainerBackend>>(&kfUpdater);
    return extensions;
  }

  /// Run the CKF once and return the container holding the single found track
  TrackContainer find(bool recordMaterialStates) {
    return find(recordMaterialStates, startParameters, false);
  }

  /// Run the CKF once from the given parameters and return the container
  /// holding the single found track
  TrackContainer find(bool recordMaterialStates,
                      const BoundTrackParameters& parameters,
                      bool skipPrePropagationUpdate) {
    auto options = CombinatorialKalmanFilterOptions(
        geoCtx, magCtx, calCtx, getExtensions(),
        PropagatorPlainOptions(geoCtx, magCtx));
    options.recordMaterialStates = recordMaterialStates;
    options.skipPrePropagationUpdate = skipPrePropagationUpdate;

    // the creator defaults keep one measurement per surface without a chi2
    // cut, which is all this material test needs
    TestTrackStateCreator trackStateCreator;
    trackStateCreator.container = &sourceLinks;
    trackStateCreator.connect(options.extensions.createTrackStates);

    TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
    auto res = ckf.findTracks(parameters, options, tc);
    BOOST_REQUIRE(res.ok());
    BOOST_REQUIRE_EQUAL(tc.size(), 1u);
    return tc;
  }

  /// Run the CKF with bremsstrahlung recovery once and return the container
  /// holding the single found track
  TrackContainer findBrem(bool recordMaterialStates) {
    auto extensions = getExtensions();
    extensions.mixtureReducer.connect<&reduceMixtureWithKLDistance>();

    BremCombinatorialKalmanFilterOptions<TrackContainer> options(
        geoCtx, magCtx, calCtx, extensions,
        PropagatorPlainOptions(geoCtx, magCtx));
    options.recordMaterialStates = recordMaterialStates;
    options.betheHeitlerApprox = std::make_shared<PolynomialBetheHeitlerApprox>(
        makeDefaultBetheHeitlerApprox());

    TestTrackStateCreator trackStateCreator;
    trackStateCreator.container = &sourceLinks;
    trackStateCreator.connect(options.extensions.createTrackStates);

    const BoundTrackParameters electronParameters(
        startParameters.referenceSurface().getSharedPtr(),
        startParameters.parameters(), startParameters.covariance(),
        ParticleHypothesis::electron());

    TrackContainer tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
    auto res = bremCkf.findTracks(electronParameters, options, tc);
    BOOST_REQUIRE(res.ok());
    BOOST_REQUIRE_EQUAL(tc.size(), 1u);
    // the found track must keep the (non-default) start hypothesis
    BOOST_CHECK_EQUAL(tc.getTrack(0).particleHypothesis(),
                      electronParameters.particleHypothesis());
    return tc;
  }
};

/// Product of the stored jacobians up to the last measurement, which is the
/// last surface both runs have in common
static BoundMatrix jacobianToLastMeasurement(const auto& track) {
  std::vector<BoundMatrix> jacobians;
  bool seenMeasurement = false;
  for (const auto state : track.trackStatesReversed()) {
    seenMeasurement = seenMeasurement || state.typeFlags().hasMeasurement();
    if (seenMeasurement) {
      jacobians.emplace_back(state.jacobian());
    }
  }
  std::ranges::reverse(jacobians);

  BoundMatrix product = BoundMatrix::Identity();
  for (const auto& jacobian : jacobians) {
    product = jacobian * product;
  }
  return product;
}

BOOST_AUTO_TEST_CASE(MaterialTelescopeGeometry) {
  MaterialFixture f;
  std::size_t nSensitive = 0;
  std::size_t nMaterialOnly = 0;
  f.detector.geometry->visitSurfaces(
      [&](const Surface* surface) {
        BOOST_TEST_MESSAGE("surface " << surface->geometryId()
                                      << " sensitive=" << surface->isSensitive()
                                      << " material=" << surface->hasMaterial()
                                      << " center="
                                      << surface->center(f.geoCtx).transpose());
        if (surface->isSensitive()) {
          ++nSensitive;
        } else if (surface->hasMaterial()) {
          ++nMaterialOnly;
        }
      },
      /*restrictToSensitives=*/false);
  BOOST_CHECK_EQUAL(nSensitive, MaterialTelescope::nSensitive);
  BOOST_CHECK_GT(nMaterialOnly, 0u);
}

BOOST_AUTO_TEST_CASE(MaterialStatesRecordedByDefault) {
  MaterialFixture f;
  auto tc = f.find(true);
  const auto track = tc.getTrack(0);

  BOOST_CHECK_EQUAL(track.nMeasurements(), MaterialTelescope::nSensitive);

  std::size_t nMaterialOnly = 0;
  for (const auto state : track.trackStatesReversed()) {
    const auto flags = state.typeFlags();
    if (!flags.hasMeasurement()) {
      BOOST_CHECK(flags.isMaterial());
      BOOST_CHECK(!flags.isHole());
      BOOST_CHECK(!flags.isOutlier());
      // The telescope planes all have the same local axes. After the first
      // plane a local displacement must carry over unchanged in zero field.
      if (state.hasPrevious()) {
        BOOST_CHECK(state.jacobian().topLeftCorner(2, 2).isIdentity(1e-10));
      }
      ++nMaterialOnly;
    }
  }
  BOOST_CHECK_GT(nMaterialOnly, 0u);
  BOOST_CHECK_EQUAL(track.nTrackStates(),
                    MaterialTelescope::nSensitive + nMaterialOnly);
}

BOOST_AUTO_TEST_CASE(MaterialStatesSkipped) {
  MaterialFixture f;
  auto tc = f.find(false);
  const auto track = tc.getTrack(0);

  BOOST_CHECK_EQUAL(track.nMeasurements(), MaterialTelescope::nSensitive);
  BOOST_CHECK_EQUAL(track.nTrackStates(), MaterialTelescope::nSensitive);
  BOOST_CHECK_EQUAL(track.nHoles(), 0u);
  BOOST_CHECK_EQUAL(track.nOutliers(), 0u);

  for (const auto state : track.trackStatesReversed()) {
    BOOST_CHECK(state.typeFlags().hasMeasurement());
  }
}

// The transport must be the same whether or not the surfaces in between were
// recorded
BOOST_AUTO_TEST_CASE(MaterialStatesSkippedPreserveJacobianChain) {
  MaterialFixture fRecorded;
  MaterialFixture fSkipped;
  auto tcRecorded = fRecorded.find(true);
  auto tcSkipped = fSkipped.find(false);

  const BoundMatrix recorded =
      jacobianToLastMeasurement(tcRecorded.getTrack(0));
  const BoundMatrix skipped = jacobianToLastMeasurement(tcSkipped.getTrack(0));

  CHECK_CLOSE_ABS(recorded, skipped, 1e-6);
}

// Smoothing at the measurement surfaces must be unaffected
BOOST_AUTO_TEST_CASE(MaterialStatesSkippedSmoothingAgrees) {
  auto check = [](auto smoother) {
    MaterialFixture fRecorded;
    MaterialFixture fSkipped;
    auto tcRecorded = fRecorded.find(true);
    auto tcSkipped = fSkipped.find(false);

    auto trackRecorded = tcRecorded.getTrack(0);
    auto trackSkipped = tcSkipped.getTrack(0);
    BOOST_REQUIRE(smoothTrack(fRecorded.geoCtx, trackRecorded,
                              *getDefaultLogger("smoother", Logging::INFO),
                              smoother)
                      .ok());
    BOOST_REQUIRE(smoothTrack(fSkipped.geoCtx, trackSkipped,
                              *getDefaultLogger("smoother", Logging::INFO),
                              smoother)
                      .ok());

    // only the measurement states exist in both tracks
    struct Smoothed {
      GeometryIdentifier geoId{};
      BoundVector parameters = BoundVector::Zero();
      BoundMatrix covariance = BoundMatrix::Zero();
    };
    auto measurementStates = [](const auto& track) {
      std::vector<Smoothed> states;
      for (const auto state : track.trackStatesReversed()) {
        if (state.typeFlags().hasMeasurement()) {
          states.push_back({state.referenceSurface().geometryId(),
                            state.smoothed(), state.smoothedCovariance()});
        }
      }
      return states;
    };

    const auto statesRecorded = measurementStates(trackRecorded);
    const auto statesSkipped = measurementStates(trackSkipped);
    BOOST_REQUIRE_EQUAL(statesRecorded.size(), statesSkipped.size());
    BOOST_REQUIRE_EQUAL(statesRecorded.size(), MaterialTelescope::nSensitive);

    for (std::size_t i = 0; i < statesRecorded.size(); ++i) {
      BOOST_CHECK_EQUAL(statesRecorded[i].geoId, statesSkipped[i].geoId);
      CHECK_CLOSE_ABS(statesRecorded[i].parameters, statesSkipped[i].parameters,
                      1e-8);
      CHECK_CLOSE_ABS(statesRecorded[i].covariance, statesSkipped[i].covariance,
                      1e-8);
    }
  };

  check(GainMatrixSmoother());
  check(MbfSmoother());
}

// A track which starts from a filtered state must leave the start surface with
// the same material effects as the track the state belongs to
BOOST_AUTO_TEST_CASE(SkippedStartSurfaceKeepsMaterial) {
  MaterialFixture f;
  auto tcFull = f.find(false);

  std::vector<TrackContainer::TrackStateProxy> full;
  for (auto state : tcFull.getTrack(0).trackStatesReversed()) {
    full.push_back(state);
  }
  std::ranges::reverse(full);
  BOOST_REQUIRE_EQUAL(full.size(), MaterialTelescope::nSensitive);
  BOOST_REQUIRE(full.front().referenceSurface().hasMaterial());

  const BoundTrackParameters parameters(
      full.front().referenceSurface().getSharedPtr(), full.front().filtered(),
      full.front().filteredCovariance(), pion);
  auto tcRest = f.find(false, parameters, true);

  std::vector<TrackContainer::TrackStateProxy> rest;
  for (auto state : tcRest.getTrack(0).trackStatesReversed()) {
    rest.push_back(state);
  }
  std::ranges::reverse(rest);
  BOOST_REQUIRE_EQUAL(rest.size(), full.size() - 1);

  for (std::size_t i = 0; i < rest.size(); ++i) {
    CHECK_CLOSE_ABS(rest[i].predicted(), full[i + 1].predicted(), 1e-8);
    CHECK_CLOSE_ABS(rest[i].predictedCovariance(),
                    full[i + 1].predictedCovariance(), 1e-8);
  }
}

// With bremsstrahlung recovery, every state carries the transport jacobian of
// the dominant component
BOOST_AUTO_TEST_CASE(BremStatesCarryJacobian) {
  MaterialFixture f;
  auto tc = f.findBrem(true);
  const auto track = tc.getTrack(0);

  BOOST_CHECK_EQUAL(track.nMeasurements(), MaterialTelescope::nSensitive);
  for (const auto state : track.trackStatesReversed()) {
    BOOST_CHECK(!state.jacobian().isZero());
  }
}

BOOST_AUTO_TEST_CASE(BremMaterialStatesSkippedPreserveJacobianChain) {
  MaterialFixture fRecorded;
  MaterialFixture fSkipped;
  auto tcRecorded = fRecorded.findBrem(true);
  auto tcSkipped = fSkipped.findBrem(false);

  const auto trackSkipped = tcSkipped.getTrack(0);
  BOOST_CHECK_EQUAL(trackSkipped.nMeasurements(),
                    MaterialTelescope::nSensitive);
  BOOST_CHECK_EQUAL(trackSkipped.nTrackStates(), MaterialTelescope::nSensitive);

  const BoundMatrix recorded =
      jacobianToLastMeasurement(tcRecorded.getTrack(0));
  const BoundMatrix skipped = jacobianToLastMeasurement(trackSkipped);

  CHECK_CLOSE_ABS(recorded, skipped, 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
