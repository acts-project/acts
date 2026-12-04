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
#include "Acts/Surfaces/CurvilinearSurface.hpp"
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

namespace {

/// A 1d measurement on `eBoundLoc0` with an identity-scaled variance.
struct TestMeasurement {
  double value{};
  double variance{1.};
  std::size_t id{};
};

/// The calibrated form of a @ref TestMeasurement, i.e. about the smallest
/// thing satisfying @c Acts::detail::CalibratedMeasurementConcept. Its dimension is known at
/// compile time, so the creator never dispatches on it at runtime.
struct CalibratedTestMeasurement {
  Vector<1> params;
  SquareMatrix<1> cov;
  std::array<std::uint8_t, 1> indices{eBoundLoc0};

  static constexpr std::size_t size() { return 1; }
  const std::array<std::uint8_t, 1>& subspaceIndices() const { return indices; }
  const Vector<1>& parameters() const { return params; }
  const SquareMatrix<1>& covariance() const { return cov; }
};

static_assert(
    Acts::detail::StaticCalibratedMeasurementConcept<CalibratedTestMeasurement>,
    "The test measurement should be usable without a runtime "
    "dispatch on its dimension");

/// Minimal creator over a flat list of `TestMeasurement`.
struct TestCreator final
    : public CkfTrackStateCreatorBase<TestCreator, TrackContainer> {
  using Base = CkfTrackStateCreatorBase<TestCreator, TrackContainer>;
  using State = typename Base::State;

  std::vector<TestMeasurement> measurements;
  /// Only measurements with these ids pass the preselection
  std::vector<std::size_t> preselected;

  /// If set, the selection fails with this error
  std::optional<CombinatorialKalmanFilterError> selectionError;
  /// If set, the selection uses this variance instead of the calibrated one
  std::optional<double> selectionVariance;
  bool measurementExpected = true;

  mutable std::size_t nSelectMeasurements{0};
  /// Ids of the measurements which were calibrated, in order. Note that a
  /// selected measurement is calibrated twice by default, once to get its
  /// chi2 and once to fill the track state.
  mutable std::vector<std::size_t> calibrated;

  auto measurementRange(const State& /*state*/) const {
    return std::ranges::subrange(measurements.begin(), measurements.end());
  }

  bool hasMeasurementPreselection(const State& /*state*/) const {
    return !preselected.empty();
  }

  bool preselectMeasurement(const State& /*state*/,
                            const TestMeasurement& measurement) const {
    return std::ranges::find(preselected, measurement.id) != preselected.end();
  }

  SourceLink sourceLink(const State& /*state*/,
                        const TestMeasurement& measurement) const {
    return SourceLink{measurement.id};
  }

  CalibratedTestMeasurement calibrate(
      const State& /*state*/, const TestMeasurement& measurement) const {
    calibrated.push_back(measurement.id);
    return CalibratedTestMeasurement{
        Vector<1>{measurement.value},
        SquareMatrix<1>{SquareMatrix<1>::Constant(measurement.variance)},
        {static_cast<std::uint8_t>(eBoundLoc0)}};
  }

  CalibratedTestMeasurement calibrateForSelection(
      const State& state, const TestMeasurement& measurement) const {
    CalibratedTestMeasurement result = calibrate(state, measurement);
    if (selectionVariance.has_value()) {
      result.cov(0, 0) = *selectionVariance;
    }
    return result;
  }

  bool isMeasurementExpected(const State& /*state*/) const {
    return measurementExpected;
  }

  template <typename range_t, typename candidates_t>
  Result<void> selectMeasurements(const State& state, range_t&& range,
                                  candidates_t& candidates) const {
    ++nSelectMeasurements;

    if (selectionError.has_value()) {
      return *selectionError;
    }
    return Base::selectMeasurements(state, range, candidates);
  }
};

/// A calibrated measurement of dimension 1 or 2 with unit covariance
struct MixedMeasurement {
  std::size_t dimension{};
  std::array<double, 2> values{};
  std::array<double, 4> variances{1., 0., 0., 1.};
  std::array<std::uint8_t, 2> indices{eBoundLoc0, eBoundLoc1};

  std::size_t size() const { return dimension; }
  std::span<const std::uint8_t> subspaceIndices() const {
    return {indices.data(), dimension};
  }
  Eigen::Map<const Eigen::VectorXd> parameters() const {
    return {values.data(), static_cast<Eigen::Index>(dimension)};
  }
  Eigen::Map<const Eigen::MatrixXd> covariance() const {
    return {variances.data(), static_cast<Eigen::Index>(dimension),
            static_cast<Eigen::Index>(dimension)};
  }
};

/// Creator for measurements of different dimension on the same surface
struct MixedCreator final
    : public CkfTrackStateCreatorBase<MixedCreator, TrackContainer> {
  std::vector<MixedMeasurement> measurements;

  auto measurementRange(const State& /*state*/) const {
    return std::ranges::subrange(measurements.begin(), measurements.end());
  }
  SourceLink sourceLink(const State& /*state*/,
                        const MixedMeasurement& measurement) const {
    return SourceLink{measurement.dimension};
  }
  MixedMeasurement calibrate(const State& /*state*/,
                             const MixedMeasurement& measurement) const {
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

  void setCuts(std::size_t numMeasurements, double chi2Measurement,
               double chi2Outlier) {
    creator.setCuts({.chi2CutOffMeasurement = chi2Measurement,
                     .chi2CutOffOutlier = chi2Outlier,
                     .maxBranchesPerSurface = numMeasurements});
  }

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
};

}  // namespace

BOOST_AUTO_TEST_SUITE(TrackFindingSuite)

/// A surface without measurements must not even run the selection.
/// Otherwise an ordinary hole could turn into a selection error.
BOOST_AUTO_TEST_CASE(NoMeasurementsCreatesNothing) {
  Fixture f;
  f.setCuts(1u, 10., 100.);

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_CHECK(result->empty());
  BOOST_CHECK_EQUAL(f.trajectory.size(), 0u);
  BOOST_CHECK_EQUAL(f.creator.nSelectMeasurements, 0u);
}

/// If no measurement is expected, a surface without a selected one must not
/// count as a hole.
BOOST_AUTO_TEST_CASE(NoMeasurementExpected) {
  Fixture f;
  f.setCuts(1u, 5., 6.);
  f.creator.measurementExpected = false;

  // no measurement on the surface
  auto result = f.run();
  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(),
                    CombinatorialKalmanFilterError::NoMeasurementExpected);

  // no compatible measurement
  f.creator.measurements = {{4., 1., 0u}};
  result = f.run();
  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(),
                    CombinatorialKalmanFilterError::NoMeasurementExpected);

  // a compatible measurement is used anyway
  f.creator.measurements = {{1., 1., 0u}};
  result = f.run();
  BOOST_REQUIRE(result.ok());
  BOOST_CHECK_EQUAL(result->size(), 1u);
}

/// A non-finite chi2 is never selected, neither as a measurement nor as an
/// outlier, and does not get in the way of a finite one.
BOOST_AUTO_TEST_CASE(NonFiniteChi2IsRejected) {
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();

  Fixture f;
  f.setCuts(1u, 15., std::numeric_limits<double>::infinity());
  f.creator.measurements = {{nan, 1., 0u}};
  auto result = f.run();
  BOOST_REQUIRE(result.ok());
  BOOST_CHECK(result->empty());

  // chi2 = 2 is a measurement, chi2 = 18 an outlier
  f.setCuts(1u, 15., 25.);
  for (const double value : {2., 6.}) {
    f.creator.measurements = {{nan, 1., 0u}, {value, 1., 1u}};
    result = f.run();
    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE_EQUAL(result->size(), 1u);
    const auto trackState = f.trajectory.getTrackState(result->front());
    BOOST_CHECK_EQUAL(trackState.typeFlags().isOutlier(), value == 6.);
    BOOST_CHECK_CLOSE(trackState.chi2(), value * value / 2., 1e-9);
  }
}

/// With a chi2 cut per dimension, the candidate which passes is not always the
/// one with the smallest chi2.
BOOST_AUTO_TEST_CASE(PassingCandidateIsNotTheOneWithMinimumChi2) {
  Fixture f;
  MixedCreator creator;
  // the cut is 15 in 1D and about 18.3 in 2D
  creator.setCuts({.chi2CutOffMeasurement = 15.,
                   .chi2CutOffOutlier = 25.,
                   .chi2CutPerDimension = true});

  // chi2 = 17.5 in 2D passes, chi2 = 16 in 1D does not
  const MixedMeasurement passing{2u, {std::sqrt(35.), 0.}};
  const MixedMeasurement failing{1u, {std::sqrt(32.), 0.}};
  for (const auto& measurements :
       {std::vector{passing, failing}, std::vector{failing, passing}}) {
    creator.measurements = measurements;
    const auto result = creator.createTrackStates(f.arguments(), *f.logger);

    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE_EQUAL(result->size(), 1u);
    const auto trackState = f.trajectory.getTrackState(result->front());
    BOOST_CHECK(!trackState.typeFlags().isOutlier());
    BOOST_CHECK_EQUAL(trackState.calibratedSize(), 2u);
  }
}

/// The selection can use another calibration than the track state.
BOOST_AUTO_TEST_CASE(SelectionUsesItsOwnCalibration) {
  Fixture f;
  // chi2 = 8 with the final calibration, 16 / 10 = 1.6 in the selection
  f.creator.measurements = {{4., 1., 0u}};
  f.creator.selectionVariance = 9.;
  f.setCuts(1u, 5., 5.);

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_REQUIRE_EQUAL(result->size(), 1u);
  const auto trackState = f.trajectory.getTrackState(result->front());
  BOOST_CHECK(!trackState.typeFlags().isOutlier());
  BOOST_CHECK_EQUAL(trackState.effectiveCalibratedCovariance()(0, 0), 1.);
}

/// The legacy creator with the @ref MeasurementSelector creates the same track
/// states.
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
    Fixture f;
    f.setCuts(2u, 10., 50.);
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

    BOOST_REQUIRE(result.ok());
    BOOST_REQUIRE(expected.ok());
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
  Fixture f;
  f.creator.measurements = {{0., 1., 0u}};
  f.creator.selectionError =
      CombinatorialKalmanFilterError::MeasurementSelectionFailed;

  auto result = f.run();

  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(),
                    CombinatorialKalmanFilterError::MeasurementSelectionFailed);
}

BOOST_AUTO_TEST_CASE(ZeroNumMeasurementsFails) {
  Fixture f;
  f.creator.measurements = {{0., 1., 0u}};
  f.setCuts(0u, 10., 100.);

  auto result = f.run();

  BOOST_REQUIRE(!result.ok());
  BOOST_CHECK_EQUAL(result.error(),
                    CombinatorialKalmanFilterError::MeasurementSelectionFailed);
}

/// Nothing passes the measurement cut but the best candidate is within the
/// outlier cut: exactly one outlier state, never a mix of the two.
BOOST_AUTO_TEST_CASE(BestCandidateBecomesSingleOutlier) {
  Fixture f;
  // chi2 = value^2 / 2 -> 8, 18, 32
  f.creator.measurements = {{4., 1., 0u}, {6., 1., 1u}, {8., 1., 2u}};
  f.setCuts(3u, 5., 20.);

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

/// Nothing passes either cut: no track state at all, the caller creates the
/// hole. Creating one here would make the CKF produce two states.
BOOST_AUTO_TEST_CASE(NothingCompatibleCreatesNoTrackState) {
  Fixture f;
  f.creator.measurements = {{4., 1., 0u}, {6., 1., 1u}};
  f.setCuts(3u, 5., 6.);

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_CHECK(result->empty());
  BOOST_CHECK_EQUAL(f.trajectory.size(), 0u);
}

BOOST_AUTO_TEST_CASE(SinglePassingCandidateIsPicked) {
  Fixture f;
  // only the last one passes, so it must be found even though it is not first
  f.creator.measurements = {{4., 1., 0u}, {6., 1., 1u}, {1., 1., 2u}};
  f.setCuts(3u, 5., 100.);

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
  Fixture f;
  // chi2 = value^2 / 2 -> 4.5, 0.5, 2, 8
  f.creator.measurements = {
      {3., 1., 0u}, {1., 1., 1u}, {2., 1., 2u}, {4., 1., 3u}};
  f.setCuts(3u, 10., 100.);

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
  Fixture f;
  f.creator.measurements = {{1., 1., 0u}, {2., 1., 1u}};
  f.setCuts(2u, 10., 100.);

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
  Fixture f;
  f.creator.measurements = {{1., 2., 7u}};
  f.setCuts(1u, 10., 100.);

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

BOOST_AUTO_TEST_CASE(PreselectionSkipsMeasurements) {
  Fixture f;
  f.creator.measurements = {{1., 1., 0u}, {2., 1., 1u}, {3., 1., 2u}};
  f.creator.preselected = {2u};
  f.setCuts(3u, 100., 200.);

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

/// If the preselection rejects everything it is ignored, matching the "stay on
/// seed" behaviour of only restricting surfaces the seed actually touches.
BOOST_AUTO_TEST_CASE(PreselectionRejectingAllFallsBackToAll) {
  Fixture f;
  f.creator.measurements = {{1., 1., 0u}, {2., 1., 1u}};
  f.creator.preselected = {42u};
  f.setCuts(3u, 100., 200.);

  auto result = f.run();

  BOOST_REQUIRE(result.ok());
  BOOST_CHECK_EQUAL(result->size(), 2u);
  // both measurements were considered despite matching no preselection
  BOOST_CHECK(std::ranges::find(f.creator.calibrated, 0u) !=
              f.creator.calibrated.end());
  BOOST_CHECK(std::ranges::find(f.creator.calibrated, 1u) !=
              f.creator.calibrated.end());
}

/// The chi2 the creator selects on has to be the same quantity that is
/// computed from a filled track state, otherwise the selection silently
/// drifts away from the rest of the track EDM.
BOOST_AUTO_TEST_CASE(Chi2MatchesTrackStateBasedCalculation) {
  Fixture f;
  // deliberately a value whose chi2 is not exactly representable
  f.creator.measurements = {{1.3, 2.7, 0u}};
  f.setCuts(1u, 100., 200.);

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
