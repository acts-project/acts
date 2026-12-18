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
#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/TrackContainer.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/StraightLineStepper.hpp"
#include "Acts/Surfaces/CurvilinearSurface.hpp"
#include "Acts/Surfaces/CylinderSurface.hpp"
#include "Acts/Surfaces/PlaneSurface.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/TrackFinding/CkfTrackStateCreatorBase.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilterError.hpp"
#include "Acts/TrackFinding/MeasurementSelector.hpp"
#include "Acts/TrackFinding/TrackStateCreator.hpp"
#include "Acts/Utilities/CalibrationContext.hpp"
#include "Acts/Utilities/Holders.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/TrackHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

using namespace Acts;

namespace ActsTests {

using TrackContainer =
    TrackContainer<VectorTrackContainer, VectorMultiTrajectory,
                   detail::ValueHolder>;

/// A 1d measurement on `eBoundLoc0` with an identity-scaled variance.
struct TestMeasurement {
  double value{};
  double variance{1.};
  std::size_t id{};
};

/// The calibrated form of a @ref TestMeasurement, with the dimension known at
/// compile time
struct CalibratedTestMeasurement {
  Vector<1> params;
  SquareMatrix<1> cov;

  const Vector<1>& parameters() const { return params; }
  const SquareMatrix<1>& covariance() const { return cov; }
};

/// Minimal creator over a flat list of `TestMeasurement`.
struct TestCreator final : public CkfTrackStateCreatorBase<TrackContainer> {
  using Base = CkfTrackStateCreatorBase<TrackContainer>;
  using State = typename Base::State;
  using Base::Base;

  std::vector<TestMeasurement> measurements;
  /// If set, a neighbour of every other surface
  const Surface* neighbour = nullptr;
  std::vector<TestMeasurement> neighbourMeasurements;
  /// If set, only the measurement with this id is passed to the selection
  std::optional<std::size_t> preselected;

  /// If set, the selection fails with this error
  std::optional<CombinatorialKalmanFilterError> selectionError;
  /// If set, the selection uses this variance instead of the calibrated one
  std::optional<double> selectionVariance;
  /// If set, the selection uses these cuts instead of the configured ones
  std::optional<Base::Cuts> surfaceCuts;
  /// If set, the final calibration changes the chi2 to this value
  std::optional<double> postCalibrationChi2;
  bool measurementExpected = true;

  /// Ids of the measurements which were calibrated, in order. Note that a
  /// selected measurement is calibrated twice by default, once to get its
  /// chi2 and once to fill the track state.
  mutable std::vector<std::size_t> calibrated;

  auto measurementRange(const State& state) const {
    const auto& range =
        &state.surface() == neighbour ? neighbourMeasurements : measurements;
    return std::ranges::subrange(range.begin(), range.end());
  }

  std::span<const Surface* const> neighbourSurfaces(const State& state) const {
    if (neighbour == nullptr || &state.surface() == neighbour) {
      return {};
    }
    return {&neighbour, 1};
  }

  SourceLink sourceLink(const State& /*state*/,
                        const TestMeasurement& measurement) const {
    return SourceLink{measurement.id};
  }

  std::array<std::uint8_t, 1> subspaceIndices(
      const State& /*state*/, const TestMeasurement& /*measurement*/) const {
    return {eBoundLoc0};
  }

  CalibratedTestMeasurement preCalibrate(
      const State& /*state*/, const TestMeasurement& measurement) const {
    calibrated.push_back(measurement.id);
    return CalibratedTestMeasurement{
        Vector<1>{measurement.value},
        SquareMatrix<1>{SquareMatrix<1>::Constant(
            selectionVariance.value_or(measurement.variance))}};
  }

  void postCalibrate(const State& state, const TestMeasurement& measurement,
                     TrackContainer::TrackStateProxy trackState) const {
    Base::postCalibrate(state, measurement, trackState);
    trackState.template calibratedCovariance<1>()(0, 0) = measurement.variance;
    if (postCalibrationChi2.has_value()) {
      trackState.chi2() = *postCalibrationChi2;
      trackState.typeFlags().setIsOutlier(*postCalibrationChi2 > 15);
    }
  }

  Base::Cuts selectionCuts(const State& state, const Surface& surface,
                           std::size_t dimension) const {
    return surfaceCuts.value_or(Base::selectionCuts(state, surface, dimension));
  }

  bool isMeasurementExpected(const State& /*state*/) const {
    return measurementExpected;
  }

  template <typename range_t>
  Result<Base::Candidates<range_t>> selectMeasurements(const State& state,
                                                       range_t&& range) const {
    if (selectionError.has_value()) {
      return *selectionError;
    }
    if (preselected.has_value()) {
      return Base::selectMeasurements(
          state, range | std::views::filter([this](const TestMeasurement& m) {
                   return m.id == *preselected;
                 }));
    }
    return Base::selectMeasurements(state, range);
  }
};

/// A calibrated measurement with unit covariance whose dimension is only known
/// at runtime. The storage has the maximum size, because the runtime dispatch
/// instantiates every dimension.
struct DynamicMeasurement {
  std::size_t dimension{};
  BoundVector values = BoundVector::Zero();
  BoundMatrix variances = BoundMatrix::Identity();

  auto parameters() const {
    return values.head(static_cast<Eigen::Index>(dimension));
  }
  auto covariance() const {
    return variances.topLeftCorner(static_cast<Eigen::Index>(dimension),
                                   static_cast<Eigen::Index>(dimension));
  }
};

/// Creator for @ref DynamicMeasurement
struct DynamicCreator final : public CkfTrackStateCreatorBase<TrackContainer> {
  using CkfTrackStateCreatorBase::CkfTrackStateCreatorBase;

  std::vector<DynamicMeasurement> measurements;

  auto measurementRange(const State& /*state*/) const {
    return std::ranges::subrange(measurements.begin(), measurements.end());
  }
  SourceLink sourceLink(const State& /*state*/,
                        const DynamicMeasurement& measurement) const {
    return SourceLink{measurement.dimension};
  }
  std::span<const std::uint8_t> subspaceIndices(
      const State& /*state*/, const DynamicMeasurement& measurement) const {
    static constexpr std::array<std::uint8_t, eBoundSize> indices{0, 1, 2,
                                                                  3, 4, 5};
    return {indices.data(), measurement.dimension};
  }
  DynamicMeasurement preCalibrate(const State& /*state*/,
                                  const DynamicMeasurement& measurement) const {
    return measurement;
  }
};

/// @ref TestMeasurement as the legacy @ref TrackStateCreator sees it, i.e.
/// through source links and a calibrator which fills the track state.
struct LegacyInput {
  std::vector<SourceLink> sourceLinks;

  std::pair<std::vector<SourceLink>::const_iterator,
            std::vector<SourceLink>::const_iterator>
  range(const Surface& /*surface*/) const {
    return {sourceLinks.begin(), sourceLinks.end()};
  }

  static void calibrate(const GeometryContext& /*gctx*/,
                        const CalibrationContext& /*cctx*/,
                        const SourceLink& sourceLink,
                        VectorMultiTrajectory::TrackStateProxy trackState) {
    const auto& measurement = sourceLink.get<TestMeasurement>();
    trackState.allocateCalibrated(
        Vector<1>{measurement.value},
        SquareMatrix<1>{SquareMatrix<1>::Constant(measurement.variance)});
    trackState.setProjectorSubspaceIndices(
        std::array<std::uint8_t, 1>{eBoundLoc0});
    trackState.setUncalibratedSourceLink(SourceLink{measurement.id});
  }
};

struct Fixture {
  GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();
  CalibrationContext cctx;
  std::unique_ptr<const Logger> logger =
      getDefaultLogger("CkfTrackStateCreatorTests", Logging::INFO);

  std::shared_ptr<const Surface> surface =
      CurvilinearSurface(Vector3::Zero(), Vector3::UnitZ()).planeSurface();

  VectorMultiTrajectory trajectory;
  TestCreator creator;

  /// Predicted parameters at loc0 = 0 with unit variance, so the chi2 of a
  /// measurement at `value` with variance `v` is `value^2 / (1 + v)`.
  CkfTypes::BoundState boundState{
      BoundTrackParameters(surface, BoundVector::Zero(),
                           BoundMatrix(BoundMatrix::Identity()),
                           ParticleHypothesis::pion()),
      BoundMatrix::Identity(), 1.5};

  Fixture(std::size_t numMeasurements, double chi2Measurement,
          double chi2Outlier)
      : creator({.chi2CutOffMeasurement = chi2Measurement,
                 .chi2CutOffOutlier = chi2Outlier,
                 .maxBranchesPerSurface = numMeasurements}) {}

  CkfTypes::TrackStateCreatorArguments<
      TrackContainer::TrackStateContainerBackend>
  arguments() {
    return {.geoContext = gctx,
            .calibrationContext = cctx,
            .boundState = boundState,
            .prevTip = kTrackIndexInvalid,
            .trajectory = trajectory};
  }

  Result<CkfTypes::BranchVector<TrackIndexType>> run() {
    return creator.createTrackStates(arguments(), *logger);
  }

  /// Predict along x instead, since the transport of the covariance is
  /// singular along z
  void predictAlongX() {
    surface =
        CurvilinearSurface(Vector3::Zero(), Vector3::UnitX()).planeSurface();
    BoundVector parameters = BoundVector::Zero();
    parameters[eBoundDir1] = std::numbers::pi / 2;
    parameters[eBoundQOverP] = 1;
    boundState.parameters =
        BoundTrackParameters(surface, parameters, BoundMatrix::Identity(),
                             ParticleHypothesis::pion());
  }

  /// The result must be the only track state, without a measurement and with
  /// the prediction, flagged as a hole or with no expected hit
  void checkHole(const Result<CkfTypes::BranchVector<TrackIndexType>>& result,
                 bool isHole = true) const {
    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE_EQUAL(result->size(), 1u);

    const auto trackState = trajectory.getTrackState(result->front());
    BOOST_CHECK_EQUAL(trackState.typeFlags().isHole(), isHole);
    BOOST_CHECK_EQUAL(trackState.typeFlags().hasNoExpectedHit(), !isHole);
    BOOST_CHECK(trackState.typeFlags().hasParameters());
    BOOST_CHECK(!trackState.typeFlags().hasMeasurement());
    BOOST_CHECK(!trackState.hasCalibrated());
    BOOST_CHECK(!trackState.hasFiltered());
    BOOST_CHECK_EQUAL(trackState.predicted(),
                      boundState.parameters.parameters());
    BOOST_CHECK_EQUAL(trackState.jacobian(), boundState.jacobian);
    BOOST_CHECK_EQUAL(trackState.pathLength(), boundState.pathLength);
    BOOST_CHECK_EQUAL(&trackState.referenceSurface(), surface.get());
  }
};

BOOST_AUTO_TEST_SUITE(TrackFindingSuite)

/// A surface without measurements is a hole and never a selection error, even
/// if the configuration allows no branch.
BOOST_AUTO_TEST_CASE(NoMeasurementsCreatesHole) {
  Fixture f(0u, 10., 100.);

  f.checkHole(f.run());
  BOOST_CHECK_EQUAL(f.trajectory.size(), 1u);
}

/// If no measurement is expected, a surface without a selected one must not
/// count as a hole.
BOOST_AUTO_TEST_CASE(NoMeasurementExpected) {
  Fixture f(1u, 5., 6.);
  f.creator.measurementExpected = false;

  // no measurement on the surface
  f.checkHole(f.run(), false);

  // no compatible measurement
  f.creator.measurements = {{4., 1., 0u}};
  f.checkHole(f.run(), false);

  // a compatible measurement is used anyway
  f.creator.measurements = {{1., 1., 0u}};
  const auto result = f.run();
  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);
  BOOST_CHECK(
      f.trajectory.getTrackState(result->front()).typeFlags().isMeasurement());
}

/// A non-finite chi2 is never selected, neither as a measurement nor as an
/// outlier, and does not get in the way of a finite one.
BOOST_AUTO_TEST_CASE(NonFiniteChi2IsRejected) {
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();

  {
    Fixture f(1u, 15., std::numeric_limits<double>::infinity());
    f.creator.measurements = {{nan, 1., 0u}};
    f.checkHole(f.run());
  }

  // chi2 = 2 is a measurement, chi2 = 18 an outlier
  Fixture f(1u, 15., 25.);
  for (const double value : {2., 6.}) {
    f.creator.measurements = {{nan, 1., 0u}, {value, 1., 1u}};
    const auto result = f.run();
    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE_EQUAL(result->size(), 1u);
    const auto trackState = f.trajectory.getTrackState(result->front());
    BOOST_CHECK_EQUAL(trackState.typeFlags().isOutlier(), value == 6.);
    BOOST_CHECK_CLOSE(trackState.chi2(), value * value / 2., 1e-9);
  }
}

/// The chi2 cut depends on the measurement dimension.
BOOST_AUTO_TEST_CASE(Chi2CutPerDimension) {
  Fixture f(1u, 15., 25.);

  // the cut is 15 in 1D and about 18.3 in 2D
  const double value = std::sqrt(35.);  // chi2 = 17.5
  for (const std::size_t dimension : {1u, 2u}) {
    for (const bool perDimension : {true, false}) {
      DynamicCreator creator({.chi2CutOffMeasurement = 15.,
                              .chi2CutOffOutlier = 25.,
                              .chi2CutPerDimension = perDimension});
      creator.measurements = {{dimension, value * BoundVector::Unit(0)}};
      const auto result = creator.createTrackStates(f.arguments(), *f.logger);

      BOOST_REQUIRE(result.ok());
      BOOST_REQUIRE_EQUAL(result->size(), 1u);
      const auto trackState = f.trajectory.getTrackState(result->front());
      BOOST_CHECK_EQUAL(trackState.typeFlags().isOutlier(),
                        !(perDimension && dimension == 2u));
      BOOST_CHECK_EQUAL(trackState.calibratedSize(), dimension);
    }
  }
}

/// A creator can choose the cuts for each surface.
BOOST_AUTO_TEST_CASE(SelectionCutsPerSurface) {
  Fixture f(1u, 5., 5.);
  // chi2 = 8
  f.creator.measurements = {{4., 1., 0u}};

  f.checkHole(f.run());

  f.creator.surfaceCuts = {.chi2Measurement = 10., .maxBranches = 1u};
  const auto result = f.run();
  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);
  BOOST_CHECK(
      f.trajectory.getTrackState(result->front()).typeFlags().isMeasurement());
}

/// The selection can use another calibration than the track state.
BOOST_AUTO_TEST_CASE(SelectionUsesItsOwnCalibration) {
  Fixture f(1u, 5., 5.);
  // chi2 = 8 with the final calibration, 16 / 10 = 1.6 in the selection
  f.creator.measurements = {{4., 1., 0u}};
  f.creator.selectionVariance = 9.;

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);
  const auto trackState = f.trajectory.getTrackState(result->front());
  BOOST_CHECK(!trackState.typeFlags().isOutlier());
  BOOST_CHECK_EQUAL(trackState.effectiveCalibratedCovariance()(0, 0), 1.);
}

/// The final calibration has the last word on the chi2 and the outlier flag
BOOST_AUTO_TEST_CASE(PostCalibrationUpdatesOutlierFlag) {
  for (const double chi2 : {5., 20.}) {
    Fixture f(1u, 15., 25.);
    f.creator.measurements = {{1., 1., 0u}};
    f.creator.postCalibrationChi2 = chi2;

    auto result = f.run();
    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE_EQUAL(result->size(), 1u);
    const auto trackState = f.trajectory.getTrackState(result->front());
    BOOST_CHECK_EQUAL(trackState.chi2(), static_cast<float>(chi2));
    BOOST_CHECK_EQUAL(trackState.typeFlags().isOutlier(), chi2 > 15);
  }
}

/// The legacy creator with the @ref MeasurementSelector creates the same track
/// states, except for the hole, which it leaves to the CKF.
BOOST_AUTO_TEST_CASE(SameTrackStatesAsLegacyCreator) {
  const std::vector<std::vector<TestMeasurement>> surfaces = {
      {},
      // measurements only, more than allowed, and in a mixed order
      {{3., 1., 0u}, {1., 2., 1u}, {2., 1., 2u}, {1.5, 1., 3u}},
      // measurements next to incompatible ones
      {{9., 1., 0u}, {1., 1., 1u}, {5., 1., 2u}},
      // an outlier
      {{8., 1., 0u}, {6., 1., 1u}},
      // a hole
      {{20., 1., 0u}, {30., 1., 1u}}};

  for (const auto& measurements : surfaces) {
    Fixture f(2u, 10., 50.);
    f.creator.measurements = measurements;

    LegacyInput input;
    for (const TestMeasurement& measurement : measurements) {
      input.sourceLinks.emplace_back(measurement);
    }
    const MeasurementSelector selector{
        MeasurementSelectorCuts{.chi2CutOff = {10.},
                                .numMeasurementsCutOff = {2u},
                                .chi2CutOffOutlier = {50.}}};
    TrackStateCreator<std::vector<SourceLink>::const_iterator, TrackContainer>
        legacy;
    legacy.sourceLinkAccessor.connect<&LegacyInput::range>(&input);
    legacy.calibrator.connect<&LegacyInput::calibrate>();
    legacy.measurementSelector
        .connect<&MeasurementSelector::select<VectorMultiTrajectory>>(
            &selector);

    const auto result = f.run();
    const auto expected = legacy.createTrackStates(f.arguments(), *f.logger);

    BOOST_REQUIRE(expected.ok());
    if (expected->empty()) {
      f.checkHole(result);
      continue;
    }
    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE_EQUAL(result->size(), expected->size());
    for (std::size_t i = 0; i < result->size(); ++i) {
      const auto a = f.trajectory.getTrackState(result->at(i));
      const auto b = f.trajectory.getTrackState(expected->at(i));
      BOOST_CHECK_EQUAL(a.getUncalibratedSourceLink().get<std::size_t>(),
                        b.getUncalibratedSourceLink().get<std::size_t>());
      BOOST_CHECK_EQUAL(a.typeFlags().isOutlier(), b.typeFlags().isOutlier());
      BOOST_CHECK_EQUAL(a.chi2(), b.chi2());
      BOOST_CHECK_EQUAL(a.pathLength(), b.pathLength());
      BOOST_CHECK_EQUAL(a.predicted(), b.predicted());
      BOOST_CHECK_EQUAL(a.effectiveCalibrated(), b.effectiveCalibrated());
    }
  }
}

/// A selection which cannot make up its mind must abort the track finding
/// rather than silently turn the surface into a hole.
BOOST_AUTO_TEST_CASE(SelectionErrorIsPropagated) {
  Fixture f(1u, 10., 100.);
  f.creator.measurements = {{0., 1., 0u}};
  f.creator.selectionError =
      CombinatorialKalmanFilterError::MeasurementSelectionFailed;

  auto result = f.run();

  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(),
                    CombinatorialKalmanFilterError::MeasurementSelectionFailed);
}

BOOST_AUTO_TEST_CASE(ZeroNumMeasurementsFails) {
  Fixture f(0u, 10., 100.);
  f.creator.measurements = {{0., 1., 0u}};

  auto result = f.run();

  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(),
                    CombinatorialKalmanFilterError::MeasurementSelectionFailed);
}

/// Nothing passes the measurement cut but the best candidate is within the
/// outlier cut: exactly one outlier state, never a mix of the two.
BOOST_AUTO_TEST_CASE(BestCandidateBecomesSingleOutlier) {
  Fixture f(3u, 5., 20.);
  // chi2 = value^2 / 2 -> 8, 18, 32
  f.creator.measurements = {{4., 1., 0u}, {6., 1., 1u}, {8., 1., 2u}};

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);

  const auto trackState = f.trajectory.getTrackState(result->front());
  BOOST_CHECK(trackState.typeFlags().isOutlier());
  BOOST_CHECK(!trackState.typeFlags().isHole());
  BOOST_CHECK_CLOSE(trackState.chi2(), 8., 1e-9);
  BOOST_CHECK_EQUAL(trackState.getUncalibratedSourceLink().get<std::size_t>(),
                    0u);
  BOOST_CHECK_EQUAL(f.trajectory.size(), 1u);
}

/// Nothing passes either cut: a single hole and no measurement track state.
BOOST_AUTO_TEST_CASE(NothingCompatibleCreatesHole) {
  Fixture f(3u, 5., 6.);
  f.creator.measurements = {{4., 1., 0u}, {6., 1., 1u}};

  f.checkHole(f.run());
  BOOST_CHECK_EQUAL(f.trajectory.size(), 1u);
}

BOOST_AUTO_TEST_CASE(SinglePassingCandidateIsPicked) {
  Fixture f(3u, 5., 100.);
  // only the last one passes, so it must be found even though it is not first
  f.creator.measurements = {{4., 1., 0u}, {6., 1., 1u}, {1., 1., 2u}};

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);

  const auto trackState = f.trajectory.getTrackState(result->front());
  BOOST_CHECK(!trackState.typeFlags().isOutlier());
  BOOST_CHECK(trackState.typeFlags().isMeasurement());
  BOOST_CHECK_EQUAL(trackState.getUncalibratedSourceLink().get<std::size_t>(),
                    2u);
}

/// More candidates pass than are allowed: the best ones survive and they come
/// out ordered by ascending chi2, which is what the CKF branching relies on.
BOOST_AUTO_TEST_CASE(SelectedAreTruncatedAndOrderedByChi2) {
  Fixture f(3u, 10., 100.);
  // chi2 = value^2 / 2 -> 4.5, 0.5, 2, 8
  f.creator.measurements = {
      {3., 1., 0u}, {1., 1., 1u}, {2., 1., 2u}, {4., 1., 3u}};

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 3u);

  std::vector<std::size_t> ids;
  double previousChi2 = -1.;
  for (const TrackIndexType index : *result) {
    const auto trackState = f.trajectory.getTrackState(index);
    BOOST_CHECK_GT(trackState.chi2(), previousChi2);
    previousChi2 = trackState.chi2();
    ids.push_back(trackState.getUncalibratedSourceLink().get<std::size_t>());
  }
  const std::vector<std::size_t> expected = {1u, 2u, 0u};
  BOOST_CHECK_EQUAL_COLLECTIONS(ids.begin(), ids.end(), expected.begin(),
                                expected.end());
}

/// The first track state on a surface owns the predicted parameters and the
/// jacobian, all further ones share them.
BOOST_AUTO_TEST_CASE(TrackStatesShareTheirPrediction) {
  Fixture f(2u, 10., 100.);
  f.creator.measurements = {{1., 1., 0u}, {2., 1., 1u}};

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 2u);

  const auto first = f.trajectory.getTrackState(result->at(0));
  const auto second = f.trajectory.getTrackState(result->at(1));

  BOOST_CHECK_EQUAL(first.predicted().data(), second.predicted().data());
  BOOST_CHECK_EQUAL(first.jacobian().data(), second.jacobian().data());
  BOOST_CHECK_NE(first.effectiveCalibrated().data(),
                 second.effectiveCalibrated().data());
}

/// Everything the combinatorial Kalman filter reads off a new track state.
BOOST_AUTO_TEST_CASE(TrackStateIsFullyPopulated) {
  Fixture f(1u, 10., 100.);
  f.creator.measurements = {{1., 2., 7u}};

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);

  const auto trackState = f.trajectory.getTrackState(result->front());

  BOOST_CHECK(trackState.typeFlags().hasParameters());
  BOOST_CHECK(trackState.typeFlags().isMeasurement());
  BOOST_CHECK(!trackState.typeFlags().isOutlier());
  BOOST_CHECK(!trackState.typeFlags().isHole());

  BOOST_CHECK_EQUAL(trackState.pathLength(), 1.5);
  // chi2 = 1^2 / (1 + 2), stored as float
  BOOST_CHECK_EQUAL(trackState.chi2(), static_cast<float>(1. / 3.));
  BOOST_CHECK_EQUAL(&trackState.referenceSurface(), f.surface.get());
  BOOST_CHECK_EQUAL(trackState.predicted(), BoundVector::Zero());
  BOOST_CHECK_EQUAL(trackState.predictedCovariance(), BoundMatrix::Identity());
  BOOST_CHECK_EQUAL(trackState.jacobian(), BoundMatrix::Identity());

  // the filtered parameters must not be allocated, the caller allocates them
  // right before the Kalman update writes them
  BOOST_CHECK(!trackState.hasFiltered());
  BOOST_CHECK(!trackState.hasSmoothed());

  BOOST_REQUIRE_EQUAL(trackState.calibratedSize(), 1u);
  BOOST_CHECK_EQUAL(trackState.effectiveCalibrated()[0], 1.);
  BOOST_CHECK_EQUAL(trackState.effectiveCalibratedCovariance()(0, 0), 2.);
  // the projector is serialized including its unused slots, which the
  // calibrators leave at zero
  const BoundSubspaceIndices expectedIndices = {eBoundLoc0, 0, 0, 0, 0, 0};
  BOOST_CHECK(trackState.projectorSubspaceIndices() == expectedIndices);

  BOOST_CHECK_EQUAL(trackState.getUncalibratedSourceLink().get<std::size_t>(),
                    7u);
}

/// The selection runs on the neighbour surface as on the current one. The
/// track states share the prediction only on the same surface.
BOOST_AUTO_TEST_CASE(NeighbourSurfaceTrackStates) {
  Fixture f(2u, 10., 100.);
  f.predictAlongX();
  const auto neighbour =
      CurvilinearSurface(Vector3{10., 0., 0.}, Vector3::UnitX()).planeSurface();
  f.creator.neighbour = neighbour.get();
  f.creator.measurements = {{1., 1., 0u}, {2., 1., 1u}};
  f.creator.neighbourMeasurements = {{1., 1., 2u}, {2., 1., 3u}};

  const auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 4u);
  std::vector<VectorMultiTrajectory::TrackStateProxy> trackStates;
  for (const TrackIndexType index : *result) {
    trackStates.push_back(f.trajectory.getTrackState(index));
    BOOST_CHECK_EQUAL(
        trackStates.back().getUncalibratedSourceLink().get<std::size_t>(),
        trackStates.size() - 1);
  }
  BOOST_CHECK_EQUAL(&trackStates[0].referenceSurface(), f.surface.get());
  BOOST_CHECK_EQUAL(&trackStates[2].referenceSurface(), neighbour.get());
  BOOST_CHECK_EQUAL(&trackStates[3].referenceSurface(), neighbour.get());
  BOOST_CHECK_CLOSE(trackStates[2].pathLength(), 11.5, 1e-9);
  BOOST_CHECK_EQUAL(trackStates[0].predicted().data(),
                    trackStates[1].predicted().data());
  BOOST_CHECK_EQUAL(trackStates[2].predicted().data(),
                    trackStates[3].predicted().data());
  BOOST_CHECK_NE(trackStates[0].predicted().data(),
                 trackStates[2].predicted().data());

  // nothing on either surface makes a hole on the current one
  f.creator.measurements.clear();
  f.creator.neighbourMeasurements.clear();
  f.checkHole(f.run());
}

/// A neighbour behind the current surface is searched as well.
BOOST_AUTO_TEST_CASE(NeighbourSurfaceBehind) {
  Fixture f(1u, 10., 100.);
  f.predictAlongX();
  const auto neighbour =
      CurvilinearSurface(Vector3{-10., 0., 0.}, Vector3::UnitX())
          .planeSurface();
  f.creator.neighbour = neighbour.get();
  f.creator.neighbourMeasurements = {{1., 1., 0u}};

  const auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);
  const auto trackState = f.trajectory.getTrackState(result->front());
  BOOST_CHECK(trackState.typeFlags().isMeasurement());
  BOOST_CHECK_EQUAL(&trackState.referenceSurface(), neighbour.get());
  BOOST_CHECK_CLOSE(trackState.pathLength(), -8.5, 1e-9);
}

/// The straight line transport agrees with the propagation through zero field,
/// ahead and behind. It uses the closer of two crossings.
BOOST_AUTO_TEST_CASE(StraightLineTransport) {
  const GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();
  const MagneticFieldContext mctx;
  const Propagator<StraightLineStepper> propagator{StraightLineStepper{}};

  const auto tiltedPlane = [](double x) -> std::shared_ptr<const Surface> {
    return CurvilinearSurface(Vector3{x, 5., 10.},
                              Vector3{1., -0.4, 0.2}.normalized())
        .planeSurface();
  };
  const std::shared_ptr<const Surface> cylinder =
      Surface::makeShared<CylinderSurface>(Transform3::Identity(), 120., 1e4);

  const auto check = [&](double startX, const Surface& surface,
                         Direction direction) {
    const auto start = CurvilinearSurface(Vector3{startX, 3., 7.},
                                          Vector3{1., 0.3, 0.4}.normalized())
                           .planeSurface();
    BoundVector parameters;
    parameters << 1., 2., 0.35, 1.1, -1. / 0.7, 5.;
    BoundMatrix covariance = BoundMatrix::Constant(0.1);
    covariance += BoundMatrix::Identity();
    const CkfTypes::BoundState boundState{
        BoundTrackParameters(start, parameters, covariance,
                             ParticleHypothesis::pion()),
        BoundMatrix::Identity(), 100.};

    const auto transported =
        detail::transportBoundStateStraightLine(gctx, boundState, surface);
    BOOST_REQUIRE(transported.ok());

    Propagator<StraightLineStepper>::Options<> options(gctx, mctx);
    options.direction = direction;
    const auto propagated =
        propagator.propagate(boundState.parameters, surface, options);
    BOOST_REQUIRE(propagated.ok());
    BOOST_REQUIRE(propagated->endParameters.has_value());

    BOOST_CHECK_EQUAL(&transported->parameters.referenceSurface(), &surface);
    BOOST_CHECK_CLOSE(transported->pathLength, 100. + propagated->pathLength,
                      1e-9);
    BOOST_CHECK(transported->parameters.parameters().isApprox(
        propagated->endParameters->parameters(), 1e-9));
    BOOST_CHECK(transported->parameters.covariance()->isApprox(
        *propagated->endParameters->covariance(), 1e-9));
    BOOST_CHECK(
        transported->jacobian.isApprox(*propagated->transportJacobian, 1e-9));
  };

  check(50., *tiltedPlane(80.), Direction::Forward());
  check(50., *tiltedPlane(20.), Direction::Backward());
  // inside of the cylinder, with the closer crossing on either side
  check(50., *cylinder, Direction::Forward());
  check(-50., *cylinder, Direction::Backward());
  // both crossings are behind
  check(200., *cylinder, Direction::Backward());
}

/// An override can run the default selection on a part of the measurements.
BOOST_AUTO_TEST_CASE(PreselectionSkipsMeasurements) {
  Fixture f(3u, 100., 200.);
  f.creator.measurements = {{1., 1., 0u}, {2., 1., 1u}, {3., 1., 2u}};
  f.creator.preselected = 2u;

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);
  BOOST_CHECK_EQUAL(f.trajectory.getTrackState(result->front())
                        .getUncalibratedSourceLink()
                        .get<std::size_t>(),
                    2u);
  // the rejected measurements are never calibrated at all
  BOOST_CHECK(std::ranges::all_of(f.creator.calibrated,
                                  [](std::size_t id) { return id == 2u; }));
}

/// The chi2 the creator selects on has to be the same quantity that is
/// computed from a filled track state, otherwise the selection silently
/// drifts away from the rest of the track EDM.
BOOST_AUTO_TEST_CASE(Chi2MatchesTrackStateBasedCalculation) {
  Fixture f(1u, 100., 200.);
  // deliberately a value whose chi2 is not exactly representable
  f.creator.measurements = {{1.3, 2.7, 0u}};

  auto result = f.run();
  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);
  const auto trackState = f.trajectory.getTrackState(result->front());

  // build the equivalent track state by hand and run the independent track
  // state based implementation on it
  VectorMultiTrajectory reference;
  auto referenceState = reference.makeTrackState(
      TrackStatePropMask::Predicted | TrackStatePropMask::Calibrated);
  referenceState.predicted() = BoundVector::Zero();
  referenceState.predictedCovariance() = BoundMatrix::Identity();
  referenceState.allocateCalibrated(
      Vector<1>{1.3}, SquareMatrix<1>{SquareMatrix<1>::Constant(2.7)});
  referenceState.setProjectorSubspaceIndices(
      std::array<std::uint8_t, 1>{eBoundLoc0});

  const double expected = Acts::calculatePredictedChi2(referenceState);

  // `chi2` is stored as float, so this is the exact round trip
  BOOST_CHECK_EQUAL(trackState.chi2(), static_cast<float>(expected));
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
