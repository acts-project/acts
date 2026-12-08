// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/EventData/SubspaceHelpers.hpp"
#include "Acts/EventData/TrackStatePropMask.hpp"
#include "Acts/EventData/Types.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilterError.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilterExtensions.hpp"
#include "Acts/TrackFinding/detail/CalibratedMeasurement.hpp"
#include "Acts/TrackFinding/detail/Chi2CutPerDimension.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <ranges>
#include <type_traits>

namespace Acts {

/// @addtogroup track_finding
/// @{

/// Configuration of @ref CkfTrackStateCreatorBase
struct CkfTrackStateCreatorConfig {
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
  /// degrees of freedom.
  bool chi2CutPerDimension = true;
};

/// Base for the creation of track states in the combinatorial Kalman filter,
/// see @ref CombinatorialKalmanFilterExtensions::createTrackStates. Connect a
/// derived creator with `creator.connect(extensions.createTrackStates)`.
///
/// The selection runs on whatever the derived class calls a measurement, and
/// only the selected ones become track states. If it selects none, the creator
/// makes one track state without a measurement: a hole, or a state with no
/// expected hit if `isMeasurementExpected` is false.
///
/// The derived class has to provide
/// - `measurementRange(state)`: the measurements on `state.surface()`
/// - `sourceLink(state, measurement)`: the uncalibrated source link
/// - `subspaceIndices(state, measurement)`: the bound parameters which are
///   measured on the surface, as a sized range
/// - `preCalibrate(state, measurement)`: the measurement as the selection sees
///   it, with `parameters()` and `covariance()` as Eigen types
///
/// and may override `isMeasurementExpected`, `selectionCuts`,
/// `postCalibrate`, `calculatePredictedChi2` and `selectMeasurements`. All
/// measurements on a surface have to share the same subspace.
///
/// The base calls these through the type of the object it is called on, so
/// call it on the derived creator, not through a reference to a base.
///
/// @tparam track_container_t the track container used by the track finder
template <typename track_container_t>
class CkfTrackStateCreatorBase {
 public:
  /// Type alias for the configuration
  using Config = CkfTrackStateCreatorConfig;
  /// Type alias for the arguments from the CKF
  using Arguments = CkfTypes::TrackStateCreatorArguments<
      typename track_container_t::TrackStateContainerBackend>;

  /// What the customization points know about the current surface
  struct State {
    /// The arguments from the CKF
    const Arguments& arguments;
    /// A logger for messages
    const Logger& logger;

    /// The predicted bound parameters on the surface
    /// @return the bound track parameters
    const BoundTrackParameters& boundParameters() const {
      return arguments.boundState.get().parameters;
    }
    /// The surface the trajectory is extended onto
    /// @return the surface
    const Surface& surface() const {
      return boundParameters().referenceSurface();
    }
  };

  /// A measurement which was selected to become a track state
  /// @tparam measurement_t whatever the creator calls a measurement
  template <typename measurement_t>
  struct Candidate {
    /// The selected measurement
    measurement_t measurement;
    /// Its chi2, written to the track state as is
    double chi2{};
    /// Whether the track state is to be flagged as an outlier
    bool isOutlier{false};
  };

  /// The selected measurements of a measurement range
  /// @tparam range_t the measurement range type
  template <typename range_t>
  using Candidates =
      CkfTypes::BranchVector<Candidate<std::ranges::range_value_t<range_t>>>;

  /// The cuts of the measurement selection on a surface
  struct Cuts {
    /// Maximum local chi2 contribution to accept a measurement
    double chi2Measurement{};
    /// Maximum local chi2 contribution to accept an outlier
    double chi2Outlier{};
    /// Maximum number of branches
    std::size_t maxBranches{};
  };

  /// Construct from a configuration
  /// @param config the configuration
  explicit CkfTrackStateCreatorBase(const Config& config) : m_cfg(config) {
    if (config.chi2CutPerDimension) {
      m_chi2CutMeasurement =
          detail::chi2CutPerDimension(config.chi2CutOffMeasurement);
      m_chi2CutOutlier = detail::chi2CutPerDimension(config.chi2CutOffOutlier);
    } else {
      m_chi2CutMeasurement.fill(config.chi2CutOffMeasurement);
      m_chi2CutOutlier.fill(config.chi2CutOffOutlier);
    }
  }

  /// Extend the trajectory onto the surface of the predicted state.
  ///
  /// @param args the predicted bound state, the trajectory to extend, and the
  ///        contexts
  /// @param logger a logger for messages
  ///
  /// @return the indices of the new track states in the order of the selection,
  ///         or an error, see
  ///         @ref CombinatorialKalmanFilterExtensions::createTrackStates
  Result<CkfTypes::BranchVector<TrackIndexType>> createTrackStates(
      this const auto& self, const Arguments& args, const Logger& logger) {
    const State state{args, logger};
    return self.createTrackStatesFromRange(state, self.measurementRange(state));
  }

  /// Connect this creator to a track state creator delegate, e.g.
  /// @ref CombinatorialKalmanFilterExtensions::createTrackStates. The creator
  /// has to outlive the delegate.
  ///
  /// @param delegate the delegate to connect
  template <typename Self>
  void connect(this const Self& self,
               typename CombinatorialKalmanFilterExtensions<
                   track_container_t>::TrackStateCreator& delegate) {
    delegate.connect(
        [](const void* creator, const Arguments& args, const Logger& logger)
            -> Result<CkfTypes::BranchVector<TrackIndexType>> {
          return static_cast<const Self*>(creator)->createTrackStates(args,
                                                                      logger);
        },
        &self);
  }

  /// Same as @ref createTrackStates for a given range of measurements. A creator
  /// with its own `createTrackStates` can call this, e.g. if the measurement
  /// type depends on the surface.
  ///
  /// @tparam range_t the measurement range type
  ///
  /// @param state the state of the current surface
  /// @param range the measurements on the surface
  ///
  /// @return see @ref createTrackStates
  template <typename range_t>
  Result<CkfTypes::BranchVector<TrackIndexType>> createTrackStatesFromRange(
      this const auto& self, const State& state, range_t&& range) {
    const auto candidates = self.selectMeasurements(state, range);
    if (!candidates.ok()) {
      return candidates.error();
    }

    CkfTypes::BranchVector<TrackIndexType> trackStates;
    if (candidates->empty()) {
      trackStates.push_back(
          createHoleTrackState(state, self.isMeasurementExpected(state)));
      return trackStates;
    }

    trackStates.reserve(candidates->size());
    for (const auto& candidate : *candidates) {
      trackStates.push_back(
          self.createTrackState(state, candidate, trackStates));
    }
    return trackStates;
  }

  /// Whether a measurement is expected on this surface if none is selected,
  /// e.g. false for a dead module or a prediction outside of the active area.
  /// Without one, the track state on the surface is a hole if this is true and
  /// a state with no expected hit otherwise.
  ///
  /// @return true, i.e. a missing measurement is a hole
  bool isMeasurementExpected(const State& /*state*/) const { return true; }

  /// The selection cuts on a surface.
  ///
  /// Override this e.g. for cuts which depend on the detector region or the
  /// track direction.
  ///
  /// @param dimension the measurement dimension on the surface
  ///
  /// @return the cuts from the configuration
  Cuts selectionCuts(const State& /*state*/, const Surface& /*surface*/,
                     std::size_t dimension) const {
    return {m_chi2CutMeasurement[dimension], m_chi2CutOutlier[dimension],
            m_cfg.maxBranchesPerSurface};
  }

  /// Write the final calibration of a selected measurement to its track state.
  ///
  /// Override this if the final calibration is too expensive to run on every
  /// measurement, or if it needs the track state. This is the last step, so an
  /// override can also update the chi2 and the outlier flag.
  ///
  /// The default writes the result of `preCalibrate`.
  ///
  /// @tparam measurement_t whatever the creator calls a measurement
  ///
  /// @param state the state of the current surface
  /// @param measurement the selected measurement
  /// @param trackState the track state, complete up to the calibration
  template <typename measurement_t>
  void postCalibrate(this const auto& self, const State& state,
                     const measurement_t& measurement,
                     typename track_container_t::TrackStateProxy trackState) {
    detail::fillTrackStateCalibrated(self.preCalibrate(state, measurement),
                                     self.subspaceIndices(state, measurement),
                                     trackState);
  }

  /// Local chi2 contribution the selection cuts on.
  ///
  /// Override this e.g. for a non Gaussian measurement model.
  ///
  /// @tparam kSize the measurement dimension
  /// @tparam calibrated_t the calibrated measurement type
  ///
  /// @param calibrated the result of `preCalibrate`
  /// @param parametrization the interpretation of the predicted state
  /// @param indices the bound indices measured on this surface
  /// @param predicted the predicted bound parameters
  /// @param predictedCovariance the predicted covariance projected into the measurement subspace
  ///
  /// @return the local chi2 contribution
  template <std::size_t kSize, typename calibrated_t, typename indices_t>
  double calculatePredictedChi2(
      const calibrated_t& calibrated,
      const BoundParametrization& parametrization, const indices_t& indices,
      const BoundVector& predicted,
      const SquareMatrix<kSize>& predictedCovariance) const {
    const auto measured = calibrated.parameters().template head<kSize>();
    for (std::size_t i = 0; i < kSize; ++i) {
      if (!std::isfinite(measured[i] - predicted[indices[i]])) {
        return std::numeric_limits<double>::quiet_NaN();
      }
    }
    const Vector<kSize> residuals =
        parametrization.subspaceDifference(measured, predicted, indices);
    return (residuals.transpose() *
            (calibrated.covariance().template topLeftCorner<kSize, kSize>() +
             predictedCovariance)
                .inverse() *
            residuals)
        .eval()(0, 0);
  }

  /// Pick the measurements which are to become track states on this surface.
  ///
  /// The default selects the measurements which satisfy the chi2 measurement
  /// cut, ordered by chi2 and up to the maximum number of branches. If there
  /// are none, it selects the best one which satisfies the outlier cut as an
  /// outlier. An override can call this with a part of the range.
  ///
  /// @tparam range_t the measurement range type
  ///
  /// @param state the state of the current surface
  /// @param range the measurements on the current surface
  ///
  /// @return the selected measurements, or an error if the configuration allows
  ///         no branch at all
  template <typename range_t>
  Result<Candidates<range_t>> selectMeasurements(this const auto& self,
                                                 const State& state,
                                                 range_t&& range) {
    const Logger& logger = state.logger;

    Candidates<range_t> candidates;

    // A surface without measurements must not turn into a selection error
    if (std::ranges::empty(range)) {
      return candidates;
    }

    const BoundTrackParameters& parameters = state.boundParameters();
    assert(parameters.covariance().has_value() &&
           "Track state creation requires a predicted covariance");

    const auto& first = *std::ranges::begin(range);
    const auto& subspaceIndices = self.subspaceIndices(state, first);
    const Cuts cuts =
        self.selectionCuts(state, state.surface(), subspaceIndices.size());
    if (cuts.maxBranches == 0) {
      return CombinatorialKalmanFilterError::MeasurementSelectionFailed;
    }

    using Calibrated = std::decay_t<decltype(self.preCalibrate(state, first))>;

    std::optional<typename Candidates<range_t>::value_type> outlier;
    const auto select =
        [&]<std::size_t kSize>(std::integral_constant<std::size_t, kSize>) {
          const FixedBoundSubspaceHelper<kSize> subspace(subspaceIndices);
          const auto parametrization =
              state.surface().boundParametrization(state.arguments.geoContext);
          const SquareMatrix<kSize> predictedCovariance =
              subspace.projectMatrix(*parameters.covariance());

          for (const auto& measurement : range) {
            const double chi2 = self.template calculatePredictedChi2<kSize>(
                self.preCalibrate(state, measurement), parametrization,
                subspaceIndices, parameters.parameters(), predictedCovariance);

            // A diverging prediction can give a non-finite chi2. Check this
            // first, because a comparison with NaN raises an FPE.
            if (!std::isfinite(chi2)) {
              ACTS_VERBOSE("Reject measurement with non-finite chi2 " << chi2);
              continue;
            }

            if (chi2 < cuts.chi2Measurement) {
              candidates.push_back({measurement, chi2, false});
            } else if (candidates.empty() && chi2 < cuts.chi2Outlier &&
                       (!outlier.has_value() || chi2 < outlier->chi2)) {
              outlier = {measurement, chi2, true};
            }
          }
        };
    detail::visitMeasurementDimension<Calibrated>(subspaceIndices.size(),
                                                  select);

    if (candidates.empty() && outlier.has_value()) {
      candidates.push_back(*outlier);
    }
    ACTS_VERBOSE("Selected " << candidates.size() << " measurements, max "
                             << cuts.maxBranches);

    std::ranges::sort(candidates, {},
                      [](const auto& candidate) { return candidate.chi2; });
    if (candidates.size() > cuts.maxBranches) {
      candidates.erase(candidates.begin() + cuts.maxBranches, candidates.end());
    }
    return candidates;
  }

 private:
  /// Chi2 cut for each measurement dimension, index 0 is not used
  using Chi2Cuts = std::array<double, kMeasurementSizeMax + 1>;

  Config m_cfg;
  Chi2Cuts m_chi2CutMeasurement{};
  Chi2Cuts m_chi2CutOutlier{};

  /// Make a track state on the surface with the prediction, the path length,
  /// and the flags which do not depend on a measurement. The first track state
  /// on the surface owns the predicted parameters and the jacobian, the
  /// @p previous ones on this surface share them. The caller sets the flags
  /// which match the allocated @p mask, e.g. `setHasMeasurement()` for
  /// `TrackStatePropMask::Calibrated`.
  static auto makeTrackState(
      const State& state, TrackStatePropMask mask,
      const CkfTypes::BranchVector<TrackIndexType>& previous) {
    using PM = TrackStatePropMask;

    const auto& [parameters, jacobian, pathLength] =
        state.arguments.boundState.get();
    auto& trajectory = state.arguments.trajectory.get();

    // The filtered parameters are deliberately left unallocated. The caller
    // allocates them right before the Kalman update writes them, or shares
    // the predicted ones.
    if (previous.empty()) {
      mask |= PM::Predicted | PM::Jacobian;
    }
    auto trackState = trajectory.makeTrackState(mask, state.arguments.prevTip);

    if (previous.empty()) {
      assert(parameters.covariance().has_value() &&
             "Track state creation requires a predicted covariance");
      trackState.predicted() = parameters.parameters();
      trackState.predictedCovariance() = *parameters.covariance();
      trackState.jacobian() = jacobian;
    } else {
      const auto first = trajectory.getTrackState(previous.front());
      trackState.shareFrom(first, PM::Predicted);
      trackState.shareFrom(first, PM::Jacobian);
    }

    trackState.pathLength() = pathLength;
    trackState.setReferenceSurface(state.surface().getSharedPtr());

    auto typeFlags = trackState.typeFlags();
    typeFlags.setHasParameters();
    if (state.surface().hasMaterial()) {
      typeFlags.setHasMaterial();
    }

    return trackState;
  }

  /// Create the track state for a selected measurement
  template <typename measurement_t>
  TrackIndexType createTrackState(
      this const auto& self, const State& state,
      const Candidate<measurement_t>& candidate,
      const CkfTypes::BranchVector<TrackIndexType>& previous) {
    auto trackState =
        makeTrackState(state, TrackStatePropMask::Calibrated, previous);

    trackState.chi2() = candidate.chi2;
    trackState.setUncalibratedSourceLink(
        self.sourceLink(state, candidate.measurement));

    auto typeFlags = trackState.typeFlags();
    typeFlags.setHasMeasurement();
    if (candidate.isOutlier) {
      typeFlags.setIsOutlier();
    }

    self.postCalibrate(state, candidate.measurement, trackState);

    return trackState.index();
  }

  /// Create a track state without a measurement: a hole, or a state with no
  /// expected hit. Only used if the selection keeps no measurement on the
  /// surface.
  static TrackIndexType createHoleTrackState(const State& state,
                                             bool isMeasurementExpected) {
    auto trackState = makeTrackState(state, TrackStatePropMask::None, {});

    auto typeFlags = trackState.typeFlags();
    if (isMeasurementExpected) {
      typeFlags.setIsHole();
    } else {
      typeFlags.setHasNoExpectedHit();
    }

    return trackState.index();
  }
};

/// @}

}  // namespace Acts
