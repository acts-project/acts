// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/EventData/MeasurementHelpers.hpp"
#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/SubspaceHelpers.hpp"
#include "Acts/EventData/TrackStatePropMask.hpp"
#include "Acts/EventData/Types.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilterError.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilterExtensions.hpp"
#include "Acts/TrackFinding/MeasurementSelector.hpp"
#include "Acts/Utilities/CalibrationContext.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <ranges>
#include <type_traits>
#include <utility>

#include <boost/container/small_vector.hpp>

namespace Acts {

namespace detail {

/// The parameter vector type of a measurement like type
/// @tparam T the measurement like type
template <typename T>
using MeasurementParametersType =
    std::decay_t<decltype(std::declval<const T&>().parameters())>;

/// The covariance matrix type of a measurement like type
/// @tparam T the measurement like type
template <typename T>
using MeasurementCovarianceType =
    std::decay_t<decltype(std::declval<const T&>().covariance())>;

/// Requirements on a calibrated measurement in a subspace of the bound
/// parameter space.
///
/// The track state creator uses such a value as is: it computes the chi2 from
/// it and writes it to the calibrated slot of the track state. The concept only
/// checks the shape, so it cannot tell a calibrated measurement from an
/// uncalibrated one. Calibration is the responsibility of `calibrate` in the
/// derived creator.
///
/// The dimension may be known at compile time or only at runtime, see
/// @c StaticCalibratedMeasurementConcept.
///
/// @tparam T the measurement like type
template <typename T>
concept CalibratedMeasurementConcept = requires(const T& measurement) {
  /// The measurement dimension
  { measurement.size() } -> std::integral;
  /// The bound parameters the measurement constrains, exactly `size()` of
  /// them
  { measurement.subspaceIndices() } -> std::ranges::sized_range;
  /// The measured values
  { measurement.parameters() };
  /// The covariance of the measured values
  { measurement.covariance() };

  requires std::convertible_to<
      std::ranges::range_value_t<decltype(measurement.subspaceIndices())>,
      std::uint8_t>;
  // Eigen types, so that they can be evaluated and passed to the Eigen math
  requires std::derived_from<
      detail::MeasurementParametersType<T>,
      Eigen::MatrixBase<detail::MeasurementParametersType<T>>>;
  requires std::derived_from<
      detail::MeasurementCovarianceType<T>,
      Eigen::MatrixBase<detail::MeasurementCovarianceType<T>>>;
  requires detail::MeasurementParametersType<T>::ColsAtCompileTime == 1;
  requires detail::MeasurementParametersType<T>::RowsAtCompileTime ==
               detail::MeasurementCovarianceType<T>::RowsAtCompileTime;
};

/// A calibrated measurement whose dimension is known at compile time.
///
/// Algorithms can use this to skip the runtime dispatch over the measurement
/// dimension.
///
/// @tparam measurement_t the measurement type
template <typename measurement_t>
concept StaticCalibratedMeasurementConcept =
    CalibratedMeasurementConcept<measurement_t> &&
    (MeasurementParametersType<measurement_t>::RowsAtCompileTime !=
     Eigen::Dynamic);

}  // namespace detail

/// @addtogroup track_finding
/// @{

/// Write a calibrated measurement into a track state.
///
/// @note The projector is serialized including its unused slots, so the
///       subspace indices have to be exactly `size()` and not padded.
///
/// @tparam measurement_t the calibrated measurement type
/// @tparam track_state_proxy_t the track state proxy type
///
/// @param measurement the calibrated measurement
/// @param trackState the track state to write to
template <detail::CalibratedMeasurementConcept measurement_t,
          typename track_state_proxy_t>
void fillTrackStateCalibrated(const measurement_t& measurement,
                              track_state_proxy_t trackState) {
  if constexpr (detail::StaticCalibratedMeasurementConcept<measurement_t>) {
    trackState.allocateCalibrated(measurement.parameters().eval(),
                                  measurement.covariance().eval());
  } else {
    visit_measurement(
        measurement.parameters(), measurement.covariance(), measurement.size(),
        [&trackState](const auto& parameters, const auto& covariance) {
          trackState.allocateCalibrated(parameters.eval(), covariance.eval());
        });
  }
  trackState.setProjectorSubspaceIndices(measurement.subspaceIndices());
}

/// Everything a @ref CkfTrackStateCreatorBase customization point needs to know
/// about the surface it is currently working on.
///
/// These are the arguments from the CKF, see
/// @ref CkfTypes::TrackStateCreatorArguments, together with the logger and the
/// scratch data of the creator. It does not depend on the concrete creator
/// type, so that customization points can be plain, non-template member
/// functions.
///
/// @tparam track_container_t the track container used by the track finder
template <typename track_container_t>
struct CkfTrackStateCreatorState
    : public CkfTypes::TrackStateCreatorArguments<
          typename track_container_t::TrackStateContainerBackend> {
  /// Type alias for the arguments from the CKF
  using Arguments = CkfTypes::TrackStateCreatorArguments<
      typename track_container_t::TrackStateContainerBackend>;
  /// Type alias for the track state proxy
  using TrackStateProxy = typename track_container_t::TrackStateProxy;

  /// Make the state for one surface from the arguments of the CKF
  /// @param args the arguments from the CKF
  /// @param logger_ the logger from the CKF
  CkfTrackStateCreatorState(const Arguments& args, const Logger& logger_)
      : Arguments(args), logger(logger_) {}

  /// A logger for messages
  std::reference_wrapper<const Logger> logger;

  /// The track state on this surface which owns the predicted parameters and
  /// the jacobian. All further track states on the same surface share them.
  std::optional<TrackStateProxy> firstTrackState{};

  /// The predicted bound parameters on the surface
  /// @return the bound track parameters
  const BoundTrackParameters& boundParameters() const {
    return this->boundState.get().parameters;
  }
  /// The surface the trajectory is extended onto
  /// @return the reference surface of the predicted parameters
  const Surface& surface() const {
    return boundParameters().referenceSurface();
  }
  /// The predicted parameter vector
  /// @return the predicted parameters
  const BoundVector& predicted() const {
    return boundParameters().parameters();
  }
  /// The predicted parameter covariance
  /// @return the predicted covariance
  const BoundMatrix& predictedCovariance() const {
    assert(boundParameters().covariance().has_value() &&
           "Track state creation requires a predicted covariance");
    return *boundParameters().covariance();
  }
  /// The jacobian from the previous surface to this one
  /// @return the jacobian
  const BoundMatrix& jacobian() const {
    return this->boundState.get().jacobian;
  }
  /// The path length accumulated up to this surface
  /// @return the path length
  double pathLength() const { return this->boundState.get().pathLength; }
};

/// A measurement which was selected to become a track state on a surface.
///
/// @tparam measurement_t whatever the creator calls a measurement
template <typename measurement_t>
struct CkfTrackStateCandidate {
  /// The selected measurement
  measurement_t measurement;
  /// Its compatibility with the predicted parameters, written to the track
  /// state as is. Zero if the selection does not compute one.
  double chi2{};
  /// Whether the track state is to be flagged as an outlier
  bool isOutlier{false};
};

/// Cuts applied when extending a track onto a surface.
struct CkfTrackStateSelectionCuts {
  /// Maximum local chi2 contribution to accept a measurement
  double chi2CutOffMeasurement = 15;
  /// Maximum local chi2 contribution to accept an outlier. Below the
  /// measurement cut this has no effect, since a compatible measurement is
  /// always preferred over an outlier.
  double chi2CutOffOutlier = 25;
  /// Maximum number of branches created on a single surface
  std::size_t maxBranchesPerSurface = 1;
  /// If true, the chi2 cuts are the cuts for one-dimensional measurements. A
  /// measurement of dimension D uses the chi2 value with the same p-value for D
  /// degrees of freedom, see @ref MeasurementSelectorCuts.
  bool chi2CutPerDimension = false;
};

/// CRTP base for the creation of track states in the combinatorial Kalman
/// filter.
///
/// The selection runs on whatever the derived class calls a measurement, and
/// only the selected ones are materialized as track states, so measurements
/// never have to pass through the track EDM just to be selected on.
///
/// The default selection cuts on the local chi2 with respect to the predicted
/// parameters, see @ref CkfTrackStateSelectionCuts. The derived class has to
/// provide
/// - `measurementRange(state)`: the measurements associated to
///   `state.surface()`
/// - `sourceLink(state, measurement)`: the uncalibrated source link
/// - `calibrate(state, measurement)`: the calibrated measurement, see
///   @c detail::CalibratedMeasurementConcept
///
/// and may override any of the defaulted customization points below.
///
/// @note This is expected to be connected to
///       @ref CombinatorialKalmanFilterExtensions::createTrackStates.
/// @note The API is not stable yet and is expected to grow further
///       customization points.
///
/// @tparam derived_t the concrete creator, see CRTP
/// @tparam track_container_t the track container used by the track finder
template <typename derived_t, typename track_container_t>
class CkfTrackStateCreatorBase {
 public:
  /// Type alias for the track state container backend
  using TrackStateContainerBackend =
      typename track_container_t::TrackStateContainerBackend;
  /// Type alias for the track state proxy
  using TrackStateProxy = typename track_container_t::TrackStateProxy;
  /// Type alias for the per surface state object
  using State = CkfTrackStateCreatorState<track_container_t>;
  /// Type alias for the result of the track state creation
  using TrackStatesResult = Result<CkfTypes::BranchVector<TrackIndexType>>;

  /// Number of candidates the buffer holds without a heap allocation. This is
  /// not a limit: more candidates on a surface only cost an allocation.
  static constexpr std::size_t kInlineCandidatesPerSurface = 16;

  /// The buffer a selection fills with the measurements it selected
  /// @tparam measurement_t whatever the creator calls a measurement
  template <typename measurement_t>
  using Candidates =
      boost::container::small_vector<CkfTrackStateCandidate<measurement_t>,
                                     kInlineCandidatesPerSurface>;

  /// Type alias for the arguments from the CKF
  using Arguments =
      CkfTypes::TrackStateCreatorArguments<TrackStateContainerBackend>;

  /// Construct with the default selection cuts
  CkfTrackStateCreatorBase() { setCuts({}); }

  /// Set the cuts of the default selection
  /// @param cuts the selection cuts
  void setCuts(const CkfTrackStateSelectionCuts& cuts) {
    m_cuts = cuts;
    m_chi2CutMeasurement = detail::chi2CutPerDimension(
        cuts.chi2CutOffMeasurement, cuts.chi2CutPerDimension);
    m_chi2CutOutlier = detail::chi2CutPerDimension(cuts.chi2CutOffOutlier,
                                                   cuts.chi2CutPerDimension);
  }

  /// The cuts of the default selection
  /// @return the selection cuts
  const CkfTrackStateSelectionCuts& cuts() const { return m_cuts; }

  /// Extend the trajectory onto the surface of the predicted state.
  ///
  /// This is the function to connect to
  /// @ref CombinatorialKalmanFilterExtensions::createTrackStates.
  ///
  /// @param args the predicted bound state, the trajectory to extend, and the
  ///        contexts
  /// @param logger a logger for messages
  ///
  /// @return the indices of the newly created track states, in the order the
  ///         selection produced them, or an error. An empty list means that no
  ///         compatible measurement was found and the caller is expected to
  ///         create a hole. If no measurement is expected either, the error is
  ///         @ref CombinatorialKalmanFilterError::NoMeasurementExpected.
  TrackStatesResult createTrackStates(const Arguments& args,
                                      const Logger& logger) const {
    State state(args, logger);

    auto range = derived().measurementRange(state);
    // Bail out before the selection is consulted, so that an ordinary surface
    // without measurements can never turn into a selection error.
    if (std::ranges::empty(range)) {
      ACTS_VERBOSE("No measurements on surface "
                   << state.surface().geometryId());
      return noTrackStates(state);
    }

    using Measurement = std::ranges::range_value_t<decltype(range)>;
    Candidates<Measurement> candidates;

    if (Result<void> selection =
            derived().selectMeasurements(state, range, candidates);
        !selection.ok()) {
      return selection.error();
    }
    if (candidates.empty()) {
      return noTrackStates(state);
    }

    CkfTypes::BranchVector<TrackIndexType> trackStates;
    trackStates.reserve(candidates.size());
    for (const CkfTrackStateCandidate<Measurement>& candidate : candidates) {
      trackStates.push_back(derived().createTrackState(state, candidate));
    }
    return trackStates;
  }

  /// Whether a measurement is expected on this surface if the selection keeps
  /// none, e.g. false for a dead module or a prediction outside of the active
  /// area.
  ///
  /// @param state the state of the current surface
  ///
  /// @return true, i.e. a missing measurement is a hole
  bool isMeasurementExpected(const State& state) const {
    static_cast<void>(state);

    return true;
  }

  /// Whether @ref preselectMeasurement should be consulted on this surface.
  ///
  /// @param state the state of the current surface
  ///
  /// @return false, i.e. no preselection
  bool hasMeasurementPreselection(const State& state) const {
    static_cast<void>(state);

    return false;
  }

  /// Cheap filter applied before any measurement is calibrated.
  ///
  /// @note If this rejects every measurement on the surface it is ignored and
  ///       all measurements are considered.
  ///
  /// @tparam measurement_t whatever the creator calls a measurement
  ///
  /// @param state the state of the current surface
  /// @param measurement the measurement to check
  ///
  /// @return true, i.e. accept everything
  template <typename measurement_t>
  bool preselectMeasurement(const State& state,
                            const measurement_t& measurement) const {
    static_cast<void>(state);
    static_cast<void>(measurement);

    return true;
  }

  /// The calibrated measurement the selection computes the chi2 from.
  ///
  /// Override this to select on something else than the final calibration,
  /// e.g. because that is too expensive to run on every measurement, or to
  /// select with an inflated covariance. The track state is always filled from
  /// `calibrate`.
  ///
  /// @tparam measurement_t whatever the creator calls a measurement
  ///
  /// @param state the state of the current surface
  /// @param measurement the measurement to calibrate
  ///
  /// @return the result of `calibrate`
  template <typename measurement_t>
  decltype(auto) calibrateForSelection(const State& state,
                                       const measurement_t& measurement) const {
    return derived().calibrate(state, measurement);
  }

  /// Pick the measurements which are to become track states on this surface.
  ///
  /// This is the main customization point. Implementations append to
  /// @p candidates in the order the track states are to be created in, which
  /// for the combinatorial Kalman filter should be the most compatible one
  /// first. An empty result means that no track state is created.
  ///
  /// The default selects the measurements which satisfy the chi2 measurement
  /// cut, up to the maximum number of branches. If there are none, the best one
  /// is selected as an outlier if it satisfies the outlier cut. Measurements
  /// and outliers are never mixed. A measurement with a non-finite chi2 is
  /// never selected.
  ///
  /// @note This is only called when the surface has measurements.
  ///
  /// @tparam range_t the measurement range type
  /// @tparam candidates_t the candidate buffer type
  ///
  /// @param state the state of the current surface
  /// @param range the measurements on the current surface
  /// @param candidates the buffer to append the selected measurements to
  ///
  /// @return success, or an error if the cuts allow no branch at all
  template <typename range_t, typename candidates_t>
  Result<void> selectMeasurements(const State& state, range_t&& range,
                                  candidates_t& candidates) const {
    const Logger& logger = state.logger;

    if (m_cuts.maxBranchesPerSurface == 0ul) {
      return CombinatorialKalmanFilterError::MeasurementSelectionFailed;
    }

    if (derived().hasMeasurementPreselection(state)) {
      for (const auto& measurement : range) {
        if (derived().preselectMeasurement(state, measurement)) {
          candidates.push_back({measurement, 0., false});
        }
      }
    }
    // If the preselection is inactive, or rejected every measurement on this
    // surface, fall back to considering all of them.
    if (candidates.empty()) {
      for (const auto& measurement : range) {
        candidates.push_back({measurement, 0., false});
      }
    }

    // Compute the chi2 of every candidate and sort those which do not satisfy
    // the chi2 cut to the back. When done `passedCandidates` is the number of
    // candidates at the front which do satisfy it.
    double minChi2 = std::numeric_limits<double>::max();
    std::size_t minIndex = std::numeric_limits<std::size_t>::max();
    std::size_t minSize = 0ul;
    std::size_t passedCandidates = 0ul;
    for (std::size_t i = 0ul; i < candidates.size(); ++i) {
      const auto& calibrated =
          derived().calibrateForSelection(state, candidates[i].measurement);
      const std::size_t size = calibrated.size();
      const double chi2 = derived().calculatePredictedChi2(state, calibrated);
      candidates[i].chi2 = chi2;

      // A diverging prediction can give a non-finite chi2. Every comparison
      // with NaN is false, so such a candidate would pass the cut without
      // becoming the minimum, and would break the sort below.
      if (!std::isfinite(chi2)) {
        ACTS_VERBOSE("Non-finite chi2 " << chi2
                                        << ", rejecting measurement candidate");
        continue;
      }

      if (chi2 < minChi2) {
        minChi2 = chi2;
        minIndex = i;
        minSize = size;
      }

      if (chi2 >= m_chi2CutMeasurement[size]) {
        continue;
      }

      if (passedCandidates != i) {
        std::swap(candidates[passedCandidates], candidates[i]);
      }
      ++passedCandidates;
    }

    if (passedCandidates == 0ul) {
      // minIndex stays unset if every candidate is rejected above. It is valid
      // otherwise, because no candidate was moved.
      if (minIndex < candidates.size() && minChi2 < m_chi2CutOutlier[minSize]) {
        ACTS_VERBOSE(
            "No measurement candidate. Create an outlier measurement chi2="
            << minChi2);
        candidates[minIndex].isOutlier = true;
        candidates.front() = candidates[minIndex];
        candidates.erase(candidates.begin() + 1, candidates.end());
      } else {
        ACTS_VERBOSE("No measurement candidate. Create none chi2=" << minChi2);
        candidates.clear();
      }
      return Result<void>::success();
    }

    std::sort(candidates.begin(), candidates.begin() + passedCandidates,
              [](const auto& a, const auto& b) { return a.chi2 < b.chi2; });

    ACTS_VERBOSE("Number of selected measurements: "
                 << passedCandidates
                 << ", max: " << m_cuts.maxBranchesPerSurface);

    candidates.erase(candidates.begin() + std::min(m_cuts.maxBranchesPerSurface,
                                                   passedCandidates),
                     candidates.end());
    return Result<void>::success();
  }

  /// Local chi2 contribution of a calibrated measurement with respect to the
  /// predicted bound parameters on this surface.
  ///
  /// This is what a selection is expected to cut on. It is a customization
  /// point so that a derived class which knows more about its measurements can
  /// compute the compatibility differently, e.g. accounting for a non Gaussian
  /// measurement model.
  ///
  /// The default reads the measurement in place, dispatching a dimension which
  /// is only known at runtime onto a statically sized instantiation, so that
  /// nothing is copied and Eigen never allocates.
  ///
  /// @tparam measurement_t the calibrated measurement type
  ///
  /// @param state the state of the current surface
  /// @param measurement the calibrated measurement
  ///
  /// @return the local chi2 contribution
  template <detail::CalibratedMeasurementConcept measurement_t>
  double calculatePredictedChi2(const State& state,
                                const measurement_t& measurement) const {
    if constexpr (detail::StaticCalibratedMeasurementConcept<measurement_t>) {
      return predictedChi2(measurement.parameters(), measurement.covariance(),
                           measurement.subspaceIndices(), state.predicted(),
                           state.predictedCovariance());
    } else {
      return visit_measurement(
          measurement.parameters(), measurement.covariance(),
          measurement.size(),
          [&measurement, &state](const auto& calibrated,
                                 const auto& calibratedCovariance) {
            return predictedChi2(
                calibrated, calibratedCovariance, measurement.subspaceIndices(),
                state.predicted(), state.predictedCovariance());
          });
    }
  }

  /// Write the calibrated measurement into a selected track state.
  ///
  /// @tparam measurement_t whatever the creator calls a measurement
  ///
  /// @param state the state of the current surface
  /// @param measurement the selected measurement
  /// @param trackState the track state to fill
  template <typename measurement_t>
  void fillCalibrated(const State& state, const measurement_t& measurement,
                      TrackStateProxy trackState) const {
    fillTrackStateCalibrated(derived().calibrate(state, measurement),
                             trackState);
  }

  /// Create and fill a single track state for a selected measurement.
  ///
  /// @tparam measurement_t whatever the creator calls a measurement
  ///
  /// @param state the state of the current surface
  /// @param candidate the selected measurement
  ///
  /// @return the index of the new track state
  template <typename measurement_t>
  TrackIndexType createTrackState(
      State& state,
      const CkfTrackStateCandidate<measurement_t>& candidate) const {
    using PM = TrackStatePropMask;

    const bool isFirst = !state.firstTrackState.has_value();

    // The filtered parameters are deliberately left unallocated. Outliers
    // never get their own, and the caller allocates them right before the
    // Kalman update writes them.
    PM mask = PM::Calibrated;
    if (isFirst) {
      mask |= PM::Predicted | PM::Jacobian;
    }

    TrackStateProxy trackState =
        state.trajectory.get().makeTrackState(mask, state.prevTip);

    if (isFirst) {
      trackState.predicted() = state.predicted();
      trackState.predictedCovariance() = state.predictedCovariance();
      trackState.jacobian() = state.jacobian();
      state.firstTrackState = trackState;
    } else {
      // subsequent track states share these with the first one
      trackState.shareFrom(*state.firstTrackState, PM::Predicted);
      trackState.shareFrom(*state.firstTrackState, PM::Jacobian);
    }

    trackState.pathLength() = state.pathLength();
    trackState.chi2() = candidate.chi2;
    trackState.setReferenceSurface(
        state.boundParameters().referenceSurface().getSharedPtr());
    trackState.setUncalibratedSourceLink(
        derived().sourceLink(state, candidate.measurement));
    derived().fillCalibrated(state, candidate.measurement, trackState);

    auto typeFlags = trackState.typeFlags();
    typeFlags.setHasParameters();
    typeFlags.setHasMeasurement();
    if (trackState.referenceSurface().hasMaterial()) {
      typeFlags.setHasMaterial();
    }
    if (candidate.isOutlier) {
      typeFlags.setIsOutlier();
    }

    return trackState.index();
  }

 protected:
  /// Access to the concrete creator
  /// @return the concrete creator
  const derived_t& derived() const {
    return static_cast<const derived_t&>(*this);
  }

  /// The Eigen math behind @ref calculatePredictedChi2, with the measurement
  /// dimension known at compile time.
  ///
  /// Exposed so that an override of @ref calculatePredictedChi2 can still
  /// reuse it after unpacking its measurement differently.
  ///
  /// @tparam calibrated_t the measured values type
  /// @tparam calibrated_covariance_t the measurement covariance type
  /// @tparam index_range_t the subspace index range type
  ///
  /// @param calibrated the measured values
  /// @param calibratedCovariance the covariance of the measured values
  /// @param subspaceIndices the bound indices the measurement constrains,
  ///        exactly as many as the measurement dimension
  /// @param predicted the predicted bound parameters
  /// @param predictedCovariance the predicted bound parameters covariance
  ///
  /// @return the local chi2 contribution
  template <typename calibrated_t, typename calibrated_covariance_t,
            std::ranges::sized_range index_range_t>
  static double predictedChi2(
      const Eigen::MatrixBase<calibrated_t>& calibrated,
      const Eigen::MatrixBase<calibrated_covariance_t>& calibratedCovariance,
      const index_range_t& subspaceIndices,
      const Eigen::Ref<const BoundVector>& predicted,
      const Eigen::Ref<const BoundMatrix>& predictedCovariance) {
    constexpr int kMeasurementSize = calibrated_t::RowsAtCompileTime;
    static_assert(kMeasurementSize != Eigen::Dynamic,
                  "Measurement dimension must be known at compile time");

    const FixedBoundSubspaceHelper<kMeasurementSize> subspaceHelper(
        subspaceIndices);

    const Vector<kMeasurementSize> residuals =
        calibrated - subspaceHelper.projectVector(predicted);

    return (residuals.transpose() *
            (calibratedCovariance +
             subspaceHelper.projectMatrix(predictedCovariance))
                .inverse() *
            residuals)
        .eval()(0, 0);
  }

 private:
  /// Chi2 cut for each measurement dimension, index 0 is not used
  using Chi2CutPerDimension = std::array<double, kMeasurementSizeMax + 1>;

  CkfTrackStateSelectionCuts m_cuts;
  Chi2CutPerDimension m_chi2CutMeasurement{};
  Chi2CutPerDimension m_chi2CutOutlier{};

  /// The result for a surface without a selected measurement.
  TrackStatesResult noTrackStates(const State& state) const {
    if (!derived().isMeasurementExpected(state)) {
      return CombinatorialKalmanFilterError::NoMeasurementExpected;
    }
    return CkfTypes::BranchVector<TrackIndexType>{};
  }
};

/// @}

}  // namespace Acts
