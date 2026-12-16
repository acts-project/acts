// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Common.hpp"
#include "Acts/EventData/MultiTrajectory.hpp"
#include "Acts/EventData/MultiTrajectoryHelpers.hpp"
#include "Acts/EventData/TrackStatePropMask.hpp"
#include "Acts/EventData/TransformationHelpers.hpp"
#include "Acts/EventData/Types.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Propagator/ActorList.hpp"
#include "Acts/Propagator/ConstrainedStep.hpp"
#include "Acts/Propagator/PropagatorState.hpp"
#include "Acts/Propagator/StepperConcept.hpp"
#include "Acts/Propagator/detail/AbortConditions.hpp"
#include "Acts/Propagator/detail/LoopProtection.hpp"
#include "Acts/Propagator/detail/PointwiseMaterialInteraction.hpp"
#include "Acts/Surfaces/PlaneSurface.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilterError.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilterExtensions.hpp"
#include "Acts/TrackFitting/BetheHeitlerApprox.hpp"
#include "Acts/TrackFitting/GsfOptions.hpp"
#include "Acts/TrackFitting/detail/GsfComponentMerging.hpp"
#include "Acts/TrackFitting/detail/GsfUtils.hpp"
#include "Acts/Utilities/CalibrationContext.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"

#include <cassert>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <type_traits>

namespace Acts {

namespace detail {

/// Transport to a CKF material-only surface. On entry chart describes the
/// surface. On success it describes the covariance used for pre/post material.
template <typename Stepper, typename State>
Result<BoundMatrix> transportToCkfMaterialSurface(
    const Stepper& stepper, State& state, const GeometryContext& gctx,
    const Surface& surface, bool recordMaterialStates, bool energyLoss,
    BoundParametrization& chart) {
  const auto incident = curvilinearParametrization(state);
  if ((chart.isGlobalSpherical() && incident.isGlobalSpherical()) ||
      (!recordMaterialStates && !energyLoss)) {
    chart = incident;
    return stepper.transportToCurvilinear(state);
  }
  // Recording a state requires the physical surface basis. Energy loss also
  // needs its intersection constraint: a perturbed trajectory changes speed at
  // a different path length on a tilted slab than on a curvilinear plane.
  auto transport = stepper.transportToBound(state, surface);
  if (transport.ok() ||
      transport.error() != BoundParametrizationError::SingularDirection ||
      recordMaterialStates || surface.type() != Surface::Plane ||
      chart == incident) {
    return transport;
  }
  // A skipped plane only constrains the intersection. At its own pole, keep
  // its position axes and use the incident direction chart. The failed inverse
  // projection has left the incoming covariance untouched.
  const auto anchor = Surface::makeShared<PlaneSurface>(
      surface.localToGlobalTransform(gctx), nullptr, incident);
  chart = incident;
  return stepper.transportToBound(state, *anchor);
}

}  // namespace detail

/// @addtogroup track_finding
/// @{

/// Combined options for the combinatorial Kalman filter.
///
/// @tparam source_link_iterator_t Type of the source link iterator
/// @tparam track_container_t Type of the track container
template <typename track_container_t>
struct CombinatorialKalmanFilterOptions {
  /// Type alias for track state container backend
  using TrackStateContainerBackend =
      typename track_container_t::TrackStateContainerBackend;
  /// Type alias for track state proxy from the container
  using TrackStateProxy = typename track_container_t::TrackStateProxy;

  /// PropagatorOptions with context
  ///
  /// @param gctx The geometry context for this track finding/fitting
  /// @param mctx The magnetic context for this track finding/fitting
  /// @param cctx The calibration context for this track finding/fitting
  /// @param extensions_ The extension struct
  /// @param pOptions The plain propagator options
  /// @param mScattering Whether to include multiple scattering
  /// @param eLoss Whether to include energy loss
  CombinatorialKalmanFilterOptions(
      const GeometryContext& gctx, const MagneticFieldContext& mctx,
      std::reference_wrapper<const CalibrationContext> cctx,
      CombinatorialKalmanFilterExtensions<track_container_t> extensions_,
      const PropagatorPlainOptions& pOptions, bool mScattering = true,
      bool eLoss = true)
      : geoContext(gctx),
        magFieldContext(mctx),
        calibrationContext(cctx),
        extensions(extensions_),
        propagatorPlainOptions(pOptions),
        multipleScattering(mScattering),
        energyLoss(eLoss) {}

  /// Contexts are required and the options must not be default-constructible.
  CombinatorialKalmanFilterOptions() = delete;

  /// Context object for the geometry
  std::reference_wrapper<const GeometryContext> geoContext;
  /// Context object for the magnetic field
  std::reference_wrapper<const MagneticFieldContext> magFieldContext;
  /// context object for the calibration
  std::reference_wrapper<const CalibrationContext> calibrationContext;

  /// The filter extensions
  CombinatorialKalmanFilterExtensions<track_container_t> extensions;

  /// The trivial propagator options
  PropagatorPlainOptions propagatorPlainOptions;

  /// The target surface
  /// @note This is useful if the filtering should be terminated at a
  ///       certain surface
  const Surface* targetSurface = nullptr;

  /// Whether to consider multiple scattering.
  bool multipleScattering = true;

  /// Whether to consider energy loss.
  bool energyLoss = true;

  /// Skip the filter step on the start surface. The material effects of leaving
  /// the start surface are still applied.
  /// @note This is useful if the start parameters hold the measurement on the start surface, e.g. in a second reverse pass
  bool skipPrePropagationUpdate = false;

  /// Whether to record track states on material-only (non-sensitive) surfaces.
  /// Material effects are applied either way, only the record is dropped.
  /// @note Keep enabled if the surfaces themselves are needed, e.g. for a refit
  ///       with the `DirectNavigator`.
  bool recordMaterialStates = true;
};

/// Options for the combinatorial Kalman filter with bremsstrahlung recovery.
///
/// These extend the plain options with the parameters that are only meaningful
/// when the filter runs with a multi-component (GSF-like) stepper. Keeping them
/// in a dedicated type means the single-component configuration cannot even
/// name them.
///
/// @tparam track_container_t Type of the track container
template <typename track_container_t>
struct BremCombinatorialKalmanFilterOptions
    : public CombinatorialKalmanFilterOptions<track_container_t> {
  /// Reuse the base-class constructors.
  using CombinatorialKalmanFilterOptions<
      track_container_t>::CombinatorialKalmanFilterOptions;

  /// Maximum number of components which the GSF should handle
  std::size_t maxComponents = 12;

  /// When to discard components
  double weightCutoff = 1e-4;

  /// How to reduce the states that are stored in the multi trajectory
  ComponentMergeMethod mergeMethod = ComponentMergeMethod::eMaxWeight;

  /// The Bethe-Heitler approximation for bremsstrahlung energy loss
  std::shared_ptr<const BetheHeitlerApprox> betheHeitlerApprox;
};

/// Result of following a single path through the detector.
///
/// @tparam track_container_t Type of the track container storing results
template <typename track_container_t>
struct CombinatorialKalmanFilterPath {
  /// Track proxy type
  using TrackProxy = typename track_container_t::TrackProxy;

  /// The found track, or nothing if the branch stopper dropped it
  std::optional<TrackProxy> track;

  /// The branches the path left unexplored, ordered by surface along the path
  /// and with the best branch of each surface last. Their last state is
  /// filtered.
  /// @note They share track states with the found track. Copy the track before
  ///       modifying its states if a branch is continued later.
  /// @note They stay in the track container, also if they are never continued
  std::vector<TrackProxy> pendingBranches;
};

/// Result container for the combinatorial Kalman filter actor.
///
/// @tparam track_container_t Type of the track container storing results
/// @deprecated Not used by the CKF anymore
template <typename track_container_t>
struct [[deprecated("Not used by the CKF anymore")]]
CombinatorialKalmanFilterResult {
  /// Track state container backend type
  using TrackStateContainerBackend =
      typename track_container_t::TrackStateContainerBackend;
  /// Track proxy type
  using TrackProxy = typename track_container_t::TrackProxy;
  /// Track state proxy type
  using TrackStateProxy = typename track_container_t::TrackStateProxy;

  /// The track container to store the found tracks
  track_container_t* tracks{nullptr};

  /// Fitted states that the actor has handled.
  TrackStateContainerBackend* trackStates{nullptr};

  /// Indices into `tracks` which mark active branches
  std::vector<TrackProxy> activeBranches;

  /// Indices into `tracks` which mark active branches
  std::vector<TrackProxy> collectedTracks;

  /// Transport jacobians of skipped material surfaces, folded into the next
  /// recorded track state to keep the jacobian chain intact
  BoundMatrix accumulatedJacobian = BoundMatrix::Identity();

  /// Path length of the branch tip at the last restart of the stepper. The
  /// stepper counts its path length from zero after a restart.
  double pathLengthOffset = 0;

  /// Indicator if track finding has been done
  bool finished = false;

  /// Signed path limit of the loop protection
  double pathLimit = std::numeric_limits<double>::max();
};

/// Combinatorial Kalman filter to find tracks.
///
/// @tparam propagator_t Type of the propagator
///
/// The CombinatorialKalmanFilter contains an Actor and a Sequencer sub-class.
/// The Sequencer has to be part of the Navigator of the Propagator in order to
/// initialize and provide the measurement surfaces.
///
/// The Actor is part of the Propagation call and does the Kalman update.
/// Updater and Calibrator are given to the Actor for further use:
/// - The Updater is the implemented kalman updater formalism, it
///   runs via a visitor pattern through the measurements.
///
/// Measurements are not required to be ordered for the
/// CombinatorialKalmanFilter, measurement ordering needs to be figured out by
/// the navigation of the propagator.
///
/// The void components are provided mainly for unit testing.
///
template <typename propagator_t, typename track_container_t>
class CombinatorialKalmanFilter {
 public:
  /// Constructor with propagator and logging level
  /// @param pPropagator The propagator used for the track finding
  /// @param _logger The logger for messages
  explicit CombinatorialKalmanFilter(propagator_t pPropagator,
                                     std::unique_ptr<const Logger> _logger =
                                         getDefaultLogger("CKF", Logging::INFO))
      : m_propagator(std::move(pPropagator)),
        m_logger(std::move(_logger)),
        m_actorLogger{m_logger->cloneWithSuffix("Actor")},
        m_updaterLogger{m_logger->cloneWithSuffix("Updater")} {}

 private:
  using BoundState = CkfTypes::BoundState;
  using TrackStateContainerBackend =
      typename track_container_t::TrackStateContainerBackend;
  using TrackProxy = typename track_container_t::TrackProxy;
  using TrackStateProxy = typename track_container_t::TrackStateProxy;
  using Path = CombinatorialKalmanFilterPath<track_container_t>;

  static constexpr bool IsMultiStepper =
      Concepts::MultiStepper<typename propagator_t::Stepper>;
  using TemporaryStates = detail::Gsf::TemporaryStates<VectorMultiTrajectory>;

  /// The propagator for the transport and material update
  propagator_t m_propagator;

  std::unique_ptr<const Logger> m_logger;
  std::shared_ptr<const Logger> m_actorLogger;
  std::shared_ptr<const Logger> m_updaterLogger;

  const Logger& logger() const { return *m_logger; }

  /// @brief Propagator Actor plugin for the CombinatorialKalmanFilter
  ///
  /// The CombinatorialKalmanFilter Actor does not rely on the measurements to
  /// be sorted along the track.
  class Actor {
   public:
    /// Empty stand-in for the single-component stepper.
    struct NoBremState {};

    /// Buffers reused across surfaces during the multi-component update
    struct BremBuffers {
      /// Component states of the last Kalman update
      TemporaryStates temporaryStates;
      /// Bethe-Heitler approximation components cache
      std::vector<BetheHeitlerApprox::Component> betheHeitlerCache;
      /// GsfComponent cache for the multi-component update
      std::vector<GsfComponent> componentCache;
    };

    /// State of the actor while it follows a path
    struct State {
      /// Fitted states that the actor has handled.
      TrackStateContainerBackend* trackStates{nullptr};

      /// The branch the path follows
      std::optional<TrackProxy> currentBranch;

      /// The branches left unexplored, the next one to follow is last
      std::vector<TrackProxy> pendingBranches;

      /// Transport jacobians of skipped material surfaces, folded into the next
      /// recorded track state to keep the jacobian chain intact
      BoundMatrix accumulatedJacobian = BoundMatrix::Identity();

      /// Path length of the branch at the start of the path. The stepper counts
      /// its path length from zero on every path.
      double pathLengthOffset = 0;

      /// Whether the path continues a branch, so its start surface is filtered
      bool continuesBranch = false;

      /// Whether the path has ended
      bool finished = false;

      /// Whether to keep the track of the finished path
      bool keepTrack = false;

      /// Signed path limit of the loop protection
      double pathLimit = std::numeric_limits<double>::max();

      /// Bremsstrahlung-only buffers
      [[no_unique_address]] std::conditional_t<IsMultiStepper, BremBuffers,
                                               NoBremState> brem;
    };

    using BranchStopperResult = CombinatorialKalmanFilterBranchStopperResult;

    /// The surface to stop at, or nullptr for none
    const Surface* targetSurface = nullptr;

    /// Whether to consider multiple scattering.
    bool multipleScattering = true;

    /// Whether to consider energy loss.
    bool energyLoss = true;

    /// Skip the filter step on the start surface
    bool skipPrePropagationUpdate = false;

    /// @see CombinatorialKalmanFilterOptions::recordMaterialStates
    bool recordMaterialStates = true;

    /// Calibration context for the finding run
    const CalibrationContext* calibrationContextPtr{nullptr};

    CombinatorialKalmanFilterExtensions<track_container_t> extensions;

    /// State that is only meaningful when the filter runs with a
    /// multi-component stepper (bremsstrahlung recovery).
    struct BremState {
      /// Maximum number of components which the GSF should handle
      std::size_t maxComponents = 12;
      /// When to discard components
      double weightCutoff = 1e-4;
      /// How to reduce the states that are stored in the multi trajectory
      ComponentMergeMethod mergeMethod = ComponentMergeMethod::eMaxWeight;
      /// The Bethe-Heitler approximation for bremsstrahlung energy loss
      const BetheHeitlerApprox* betheHeitlerApprox{nullptr};
    };

    /// Bremsstrahlung-only state, gated on the stepper type so it adds no
    /// storage in the single-component case.
    [[no_unique_address]] std::conditional_t<IsMultiStepper, BremState,
                                             NoBremState> brem;

    /// Actor logger instance
    const Logger* actorLogger{nullptr};
    /// Updater logger instance
    const Logger* updaterLogger{nullptr};

    const Logger& logger() const { return *actorLogger; }

    /// @brief CombinatorialKalmanFilter actor operation
    ///
    /// @tparam propagator_state_t Type of the Propagator state
    /// @tparam stepper_t Type of the stepper
    ///
    /// @param state is the mutable propagator state object
    /// @param stepper is the stepper in use
    /// @param navigator is the navigator in use
    /// @param result is the mutable result state object
    template <typename propagator_state_t, typename stepper_t,
              typename navigator_t>
    Result<void> act(propagator_state_t& state, const stepper_t& stepper,
                     const navigator_t& navigator, State& result,
                     const Logger& /*logger*/) const {
      ACTS_VERBOSE("CKF Actor called");

      assert(result.trackStates && "No MultiTrajectory set");

      if (state.stage == PropagatorStage::prePropagation) {
        detail::setupLoopProtection(state, stepper, result.pathLimit, true,
                                    logger());
        if (result.continuesBranch || skipPrePropagationUpdate) {
          ACTS_VERBOSE("Skip the filter step on the start surface");
          return leaveStartSurface(state, stepper, navigator, result);
        }
      }
      if (state.stage == PropagatorStage::postPropagation) {
        ACTS_VERBOSE("Skip post-propagation action");
        return Result<void>::success();
      }

      ACTS_VERBOSE("CombinatorialKalmanFilter step");

      assert(result.currentBranch.has_value() && "No current branch");
      assert(!result.finished && "Should never reach this when finished");

      // Update:
      // - Waiting for a current surface
      if (const Surface* surface = navigator.currentSurface(state.navigation);
          surface != nullptr) {
        // There are three scenarios:
        // 1) The surface is in the measurement map
        // -> Select source links
        // -> Perform the kalman update for selected non-outlier source links
        // -> Add track states in multitrajectory. Multiple states mean branch
        // splitting.
        // -> Call branch stopper to justify each branch
        // -> If there is non-outlier state, update stepper information
        // 2) The surface is not in the measurement map but with material or is
        // an active surface
        // -> Add a hole or passive material state in multitrajectory
        // -> Call branch stopper to justify the branch
        // 3) The surface is neither in the measurement map nor with material
        // -> Do nothing
        ACTS_VERBOSE("Perform filter step");
        auto res = filter(*surface, state, stepper, navigator, result);
        if (!res.ok()) {
          ACTS_DEBUG("Error in filter: " << res.error().message());
          return res.error();
        }

        if (result.finished) {
          ACTS_VERBOSE("CKF Actor returns after filter step");
          return Result<void>::success();
        }
      }

      const bool isEndOfWorldReached =
          detail::endOfWorldReached(state, navigator);
      const bool isVolumeConstraintReached =
          detail::volumeConstraintReached(state, navigator, logger());
      const bool isPathLimitReached =
          detail::pathLimitReached(state, stepper, result.pathLimit, logger());
      const bool isTargetReached =
          detail::surfaceReached(state, navigator, targetSurface, logger());
      if (isEndOfWorldReached || isVolumeConstraintReached ||
          isPathLimitReached || isTargetReached) {
        if (isEndOfWorldReached) {
          ACTS_VERBOSE("End of world reached");
        } else if (isVolumeConstraintReached) {
          ACTS_VERBOSE("Volume constraint reached");
        } else if (isPathLimitReached) {
          ACTS_VERBOSE("Path limit reached");
        } else if (isTargetReached) {
          ACTS_VERBOSE("Target surface reached");

          // Bind the parameter to the target surface
          auto transportRes =
              stepper.transportToBound(state.stepping, *targetSurface);
          if (!transportRes.ok()) {
            ACTS_DEBUG("Error while transporting to the target surface: "
                       << transportRes.error() << " "
                       << transportRes.error().message());
            return transportRes.error();
          }
          auto res = stepper.boundParameters(state.stepping, *targetSurface);
          if (!res.ok()) {
            ACTS_DEBUG("Error while binding to the target surface: "
                       << res.error() << " " << res.error().message());
            return res.error();
          }

          const auto& boundParams = *res;
          TrackProxy currentBranch = *result.currentBranch;
          // Assign the fitted parameters
          if constexpr (!IsMultiStepper) {
            currentBranch.parameters() = boundParams.parameters();
            currentBranch.covariance() = *boundParams.covariance();
          } else {
            const auto singleParams =
                boundParams.merge(state.options.geoContext, brem.mergeMethod);
            currentBranch.parameters() = singleParams.parameters();
            currentBranch.covariance() = *singleParams.covariance();
          }
          currentBranch.setReferenceSurface(
              boundParams.referenceSurface().getSharedPtr());
        }

        finishPath(result, BranchStopperResult::StopAndKeep);
      }

      return Result<void>::success();
    }

    template <typename propagator_state_t, typename stepper_t,
              typename navigator_t>
    bool checkAbort(propagator_state_t& /*state*/, const stepper_t& /*stepper*/,
                    const navigator_t& /*navigator*/, const State& result,
                    const Logger& /*logger*/) const {
      return result.finished;
    }

    /// End the path with the verdict of the branch stopper
    void finishPath(State& result, BranchStopperResult stopResult) const {
      const TrackProxy& currentBranch = *result.currentBranch;

      result.finished = true;
      result.keepTrack = stopResult == BranchStopperResult::StopAndKeep;

      ACTS_VERBOSE((result.keepTrack ? "Keep" : "Drop")
                   << " track " << currentBranch.index() << " with tip index "
                   << currentBranch.tipIndex()
                   << ". nMeasurements = " << currentBranch.nMeasurements()
                   << ", nOutliers = " << currentBranch.nOutliers()
                   << ", nHoles = " << currentBranch.nHoles());
    }

    /// @brief CombinatorialKalmanFilter actor operation:
    /// - filtering for all measurement(s) on surface
    /// - store selected track states in multiTrajectory
    /// - update propagator state to the (last) selected track state
    ///
    /// @tparam propagator_state_t Type of the Propagator state
    /// @tparam stepper_t Type of the stepper
    /// @tparam navigator_t Type of the navigator
    ///
    /// @param surface The surface where the update happens
    /// @param state The mutable propagator state object
    /// @param stepper The stepper in use
    /// @param navigator The navigator in use
    /// @param result The mutable result state object
    template <typename propagator_state_t, typename stepper_t,
              typename navigator_t>
    Result<void> filter(const Surface& surface, propagator_state_t& state,
                        const stepper_t& stepper, const navigator_t& navigator,
                        State& result) const {
      using PM = TrackStatePropMask;

      const bool isSensitive = surface.isSensitive();
      const bool hasMaterial = surface.hasMaterial();
      const bool isMaterialOnly = hasMaterial && !isSensitive;
      bool expectMeasurements = isSensitive;

      if (isSensitive) {
        ACTS_VERBOSE("Measurement surface " << surface.geometryId()
                                            << " detected.");
      } else if (isMaterialOnly) {
        ACTS_VERBOSE("Material surface " << surface.geometryId()
                                         << " detected.");
      } else {
        ACTS_VERBOSE("Passive surface " << surface.geometryId()
                                        << " detected.");
        return Result<void>::success();
      }

      auto covarianceParametrization =
          surface.boundParametrization(state.options.geoContext);
      auto transport = [&]() -> Result<BoundMatrix> {
        if constexpr (!IsMultiStepper) {
          if (isMaterialOnly) {
            return detail::transportToCkfMaterialSurface(
                stepper, state.stepping, state.options.geoContext, surface,
                recordMaterialStates, energyLoss, covarianceParametrization);
          }
        }
        // Brem handling needs bound components and surface path derivatives.
        return stepper.transportToBound(state.stepping, surface);
      }();
      if (!transport.ok()) {
        return transport.error();
      }
      BoundMatrix jacobian = *transport;

      // Update state and stepper with pre material effects
      const Result<void> materialPreRes = performMaterialInteraction(
          state, stepper, surface, covarianceParametrization,
          detail::determineMaterialUpdateMode(state, navigator,
                                              MaterialUpdateMode::PreUpdate));
      if (!materialPreRes.ok()) {
        ACTS_DEBUG("Material interaction failed during reset: "
                   << materialPreRes.error().message());
        return materialPreRes.error();
      }

      if (isMaterialOnly && !recordMaterialStates) {
        ACTS_VERBOSE("Skip material track state on surface "
                     << surface.geometryId());

        // keep the jacobian segment the transport above just closed
        result.accumulatedJacobian = jacobian * result.accumulatedJacobian;

        // apply the post material effects and return early, skipping the
        // track state creation below
        const Result<void> materialPostRes = performMaterialInteraction(
            state, stepper, surface, covarianceParametrization,
            detail::determineMaterialUpdateMode(
                state, navigator, MaterialUpdateMode::PostUpdate));
        if (!materialPostRes.ok()) {
          ACTS_DEBUG("Material interaction failed during post-update: "
                     << materialPostRes.error().message());
        }
        return materialPostRes;
      }

      // Bind the transported state to the current surface
      auto boundStateRes = [&]() -> Result<BoundState> {
        if constexpr (!IsMultiStepper) {
          auto res = stepper.boundParameters(state.stepping, surface);
          if (!res.ok()) {
            return res.error();
          }
          return Result<BoundState>::success(
              {std::move(*res), jacobian,
               result.pathLengthOffset + stepper.pathLength(state.stepping)});
        } else {
          auto res = stepper.boundParameters(state.stepping, surface);
          if (!res.ok()) {
            return res.error();
          }
          const auto singleParams =
              res->merge(state.options.geoContext, brem.mergeMethod);
          return Result<BoundState>::success(
              {singleParams, jacobian,
               result.pathLengthOffset + stepper.pathLength(state.stepping)});
        }
      }();
      if (!boundStateRes.ok()) {
        return boundStateRes.error();
      }
      auto& boundState = *boundStateRes;

      if (!recordMaterialStates) {
        // prepend the jacobians of the surfaces skipped since the last state
        boundState.jacobian = boundState.jacobian * result.accumulatedJacobian;
        result.accumulatedJacobian = BoundMatrix::Identity();
      }

      TrackProxy currentBranch = *result.currentBranch;
      const TrackIndexType prevTip = currentBranch.tipIndex();

      using TrackStatesResult = Result<CkfTypes::BranchVector<TrackIndexType>>;
      TrackStatesResult tsRes = TrackStatesResult::success({});
      if (isSensitive) {
        // extend trajectory with measurements associated to the current surface
        // which may create extra trajectory branches if more than one
        // measurement is selected.
        const CkfTypes::TrackStateCreatorArguments<TrackStateContainerBackend>
            args{.geoContext = state.geoContext,
                 .calibrationContext = *calibrationContextPtr,
                 .boundState = boundState,
                 .prevTip = prevTip,
                 .trajectory = *result.trackStates};
        tsRes = extensions.createTrackStates(args, logger());
      }

      if (tsRes.ok() && !(*tsRes).empty()) {
        const CkfTypes::BranchVector<TrackIndexType>& newTrackStateList =
            *tsRes;
        // Track states are only created on sensitive surfaces, which are never
        // material-only, so the covariance is anchored on this surface.
        assert(isSensitive && !isMaterialOnly);
        const Result<void> procRes =
            processNewTrackStates(state, stepper, newTrackStateList,
                                  covarianceParametrization, result);
        if (!procRes.ok()) {
          ACTS_DEBUG("Processing of selected track states failed: "
                     << procRes.error().message());
          return procRes.error();
        }
      } else {
        if (!tsRes.ok()) {
          if (static_cast<CombinatorialKalmanFilterError>(
                  tsRes.error().value()) ==
              CombinatorialKalmanFilterError::NoMeasurementExpected) {
            // recoverable error returned by track state creator
            expectMeasurements = false;
          } else {
            ACTS_DEBUG("Track state creation failed on surface "
                       << surface.geometryId() << ": " << tsRes.error());
            return tsRes.error();
          }
        }

        if (expectMeasurements) {
          ACTS_VERBOSE("Detected hole after measurement selection on surface "
                       << surface.geometryId());
        }

        const auto stateMask = PM::Predicted | PM::Jacobian;

        // Add a hole or material track state to the multitrajectory
        TrackIndexType currentTip =
            addNonSourcelinkState(stateMask, boundState, result, isSensitive,
                                  expectMeasurements, prevTip);
        currentBranch.tipIndex() = currentTip;
        if (expectMeasurements) {
          currentBranch.nHoles()++;
        }
      }

      auto currentState = currentBranch.outermostTrackState();

      const BranchStopperResult branchStopperResult =
          extensions.branchStopper(currentBranch, currentState);
      if (branchStopperResult != BranchStopperResult::Continue) {
        ACTS_VERBOSE("Branch on surface " << surface.geometryId()
                                          << " has been stopped");
        finishPath(result, branchStopperResult);
        return Result<void>::success();
      }

      if (currentState.typeFlags().isOutlier()) {
        // We don't need to update the stepper given an outlier state
        ACTS_VERBOSE("Outlier state detected on surface "
                     << surface.geometryId());
      } else if (currentState.typeFlags().isMeasurement()) {
        // If there are measurement track states on this surface
        // Update stepping state using filtered parameters of last track
        // state on this surface
        updateStepper(state, stepper, currentState);
        // Measurements only exist on sensitive surfaces, whose covariance is
        // already anchored on the surface parametrization.
        assert(isSensitive && !isMaterialOnly);
        ACTS_VERBOSE("Stepping state is updated with filtered parameter:");
        ACTS_VERBOSE("-> " << currentState.filtered().transpose()
                           << " of track state with tip = "
                           << currentState.index());
      }

      // Update state and stepper with post material effects
      const Result<void> materialPostRes = performMaterialInteraction(
          state, stepper, surface, covarianceParametrization,
          detail::determineMaterialUpdateMode(state, navigator,
                                              MaterialUpdateMode::PostUpdate));
      if (!materialPostRes.ok()) {
        ACTS_DEBUG("Material interaction failed during post-update: "
                   << materialPostRes.error().message());
        return materialPostRes.error();
      }

      return Result<void>::success();
    }

    /// Process new, incomplete track states and set the filtered state
    ///
    /// @note will process the given list of new states, run the updater
    ///     for measurements or share the predicted state for outliers, holes
    ///     and states without an expected hit.
    ///     The current branch takes the first state, which is the best one. The
    ///     other states fork branches which are left for later.
    ///
    /// @tparam propagator_state_t Type of the Propagator state
    /// @tparam stepper_t Type of the stepper
    /// @param state The mutable propagator state object
    /// @param stepper The stepper in use
    /// @param newTrackStateList index list of new track states
    /// @param parametrization Bound parametrization of the current surface
    /// @param result which contains among others the new states, and the pending branches
    /// @return success or an error
    template <typename propagator_state_t, typename stepper_t>
    Result<void> processNewTrackStates(
        propagator_state_t& state, const stepper_t& stepper,
        const CkfTypes::BranchVector<TrackIndexType>& newTrackStateList,
        const BoundParametrization& parametrization, State& result) const {
      TrackProxy currentBranch = *result.currentBranch;

      // The current branch comes last, since the forks copy it and since the
      // multi-component stepper continues with the last updated state
      for (std::size_t i = newTrackStateList.size() - 1; i > 0; --i) {
        TrackProxy fork = currentBranch.container().makeTrack();
        fork.copyFromShallow(currentBranch);
        fork.tipIndex() = newTrackStateList[i];

        const Result<void> updateRes =
            updateBranch(state, stepper, parametrization, fork);
        if (!updateRes.ok()) {
          return updateRes.error();
        }
        result.pendingBranches.push_back(fork);
      }

      currentBranch.tipIndex() = newTrackStateList.front();
      return updateBranch(state, stepper, parametrization, currentBranch);
    }

    /// Set the filtered state of a new track state at the tip of a branch and
    /// count it on the branch
    template <typename propagator_state_t, typename stepper_t>
    Result<void> updateBranch(propagator_state_t& state,
                              const stepper_t& stepper,
                              const BoundParametrization& parametrization,
                              TrackProxy& branch) const {
      using PM = TrackStatePropMask;

      auto trackState = branch.outermostTrackState();
      TrackStateTypeMap typeFlags = trackState.typeFlags();

      if (typeFlags.isOutlier()) {
        // No Kalman update for outlier
        // Set the filtered parameter index to be the same with predicted
        // parameter
        trackState.shareFrom(PM::Predicted, PM::Filtered);
        // Increment number of outliers
        branch.nOutliers()++;
      } else if (typeFlags.isMeasurement()) {
        // Allocate the filtered parameters right before they are written
        trackState.addComponents(PM::Filtered);
        // Kalman update
        const auto updateRes =
            kalmanUpdate(state, stepper, parametrization, trackState);
        if (!updateRes.ok()) {
          ACTS_DEBUG("Update step failed: " << updateRes.error().message());
          return updateRes.error();
        }
        ACTS_VERBOSE("Appended measurement track state with tip = "
                     << branch.tipIndex());
        // Increment number of measurements
        branch.nMeasurements()++;
        branch.nDoF() += trackState.calibratedSize();
        branch.chi2() += trackState.chi2();
      } else if (typeFlags.hasParameters() &&
                 (typeFlags.isHole() || typeFlags.hasNoExpectedHit())) {
        // No Kalman update, as for an outlier
        trackState.shareFrom(PM::Predicted, PM::Filtered);
        if (typeFlags.isHole()) {
          branch.nHoles()++;
        }
        ACTS_VERBOSE("Appended track state without measurement with tip = "
                     << branch.tipIndex());
      } else {
        ACTS_DEBUG("Track state " << trackState.index() << " with flags "
                                  << typeFlags
                                  << " is neither a measurement, an outlier "
                                     "nor a hole");
        return CombinatorialKalmanFilterError::UnsupportedTrackState;
      }

      return Result<void>::success();
    }

    /// @brief CombinatorialKalmanFilter actor operation: add a hole or material track state
    ///
    /// @param stateMask The bitmask that instructs which components to allocate
    /// @param boundState The bound state on current surface
    /// @param result is the mutable result state object and which to leave invalid
    /// @param isSensitive The surface is sensitive or passive
    /// @param expectMeasurements True if measurements where expected for this surface
    /// @param prevTip The index of the previous state
    ///
    /// @return The tip of added state
    TrackIndexType addNonSourcelinkState(TrackStatePropMask stateMask,
                                         const BoundState& boundState,
                                         State& result, bool isSensitive,
                                         bool expectMeasurements,
                                         TrackIndexType prevTip) const {
      using PM = TrackStatePropMask;

      // Add a track state
      auto trackStateProxy =
          result.trackStates->makeTrackState(stateMask, prevTip);
      ACTS_VERBOSE("Create "
                   << (isSensitive
                           ? (expectMeasurements ? "Hole"
                                                 : "noMeasurementExpected")
                           : "Material")
                   << " output track state #" << trackStateProxy.index()
                   << " with mask: " << stateMask);

      // Fill the track state
      trackStateProxy.predicted() = boundState.parameters.parameters();
      trackStateProxy.predictedCovariance() =
          boundState.parameters.covariance().value();
      trackStateProxy.jacobian() = boundState.jacobian;
      trackStateProxy.pathLength() = boundState.pathLength;
      // Set the surface
      trackStateProxy.setReferenceSurface(
          boundState.parameters.referenceSurface().getSharedPtr());

      // Set the track state flags
      auto typeFlags = trackStateProxy.typeFlags();
      if (trackStateProxy.referenceSurface().hasMaterial()) {
        typeFlags.setHasMaterial();
      }
      typeFlags.setHasParameters();
      if (isSensitive) {
        if (expectMeasurements) {
          typeFlags.setIsHole();
        } else {
          typeFlags.setHasNoExpectedHit();
        }
      }

      // Set the filtered parameter index to be the same with predicted
      // parameter
      trackStateProxy.shareFrom(PM::Predicted, PM::Filtered);

      return trackStateProxy.index();
    }

    /// Apply the material effects of leaving the start surface if the filter
    /// step on it is skipped
    template <typename propagator_state_t, typename stepper_t,
              typename navigator_t>
    Result<void> leaveStartSurface(propagator_state_t& state,
                                   const stepper_t& stepper,
                                   const navigator_t& navigator,
                                   [[maybe_unused]] const State& result) const {
      const Surface* surface = navigator.currentSurface(state.navigation);
      if (surface == nullptr || !surface->hasMaterial()) {
        return Result<void>::success();
      }

      const MaterialUpdateMode updateMode = detail::determineMaterialUpdateMode(
          state, navigator, MaterialUpdateMode::PostUpdate);
      const auto parametrization =
          surface->boundParametrization(state.geoContext);
      if constexpr (IsMultiStepper) {
        // The previous pass applied the full bremsstrahlung of this surface
        if (!result.continuesBranch) {
          return detail::Gsf::applyMultipleScattering(
              state, stepper, *surface, parametrization, updateMode, logger());
        }
      }
      return performMaterialInteraction(state, stepper, *surface,
                                        parametrization, updateMode);
    }

    template <typename propagator_state_t, typename stepper_t>
    Result<void> performMaterialInteraction(
        propagator_state_t& state, const stepper_t& stepper,
        const Surface& surface, BoundParametrization covarianceParametrization,
        MaterialUpdateMode updateMode) const {
      if (!surface.hasMaterial()) {
        return Result<void>::success();
      }

      if constexpr (!IsMultiStepper) {
        const Result<detail::PointwiseMaterialEffects> materialInteractionRes =
            detail::performMaterialInteraction(
                state, stepper, surface, covarianceParametrization, updateMode,
                NoiseUpdateMode::addNoise, multipleScattering, energyLoss,
                logger());
        if (!materialInteractionRes.ok()) {
          ACTS_DEBUG("Material interaction failed during reset: "
                     << materialInteractionRes.error().message());
          return materialInteractionRes.error();
        }

        return Result<void>::success();
      } else {
        if (ACTS_CHECK_BIT(updateMode, MaterialUpdateMode::PostUpdate)) {
          BremBuffers& buffers = state.actor.brem;
          buffers.betheHeitlerCache.clear();
          buffers.componentCache.clear();
          std::size_t nInvalidBetheHeitler = 0;
          double maxPathXOverX0 = 0;

          for (auto cmp : stepper.componentIterable(state.stepping)) {
            const auto boundParamsRes =
                cmp.singleStepper(stepper).boundParameters(cmp.state(),
                                                           surface);
            if (!boundParamsRes.ok()) {
              ACTS_DEBUG(
                  "Failed to transform free to bound parameters for "
                  "Bethe-Heitler approximation: "
                  << boundParamsRes.error());
              continue;
            }

            const BoundTrackParameters& bound = *boundParamsRes;

            detail::Gsf::applyBetheHeitler(
                state.options.geoContext, surface, state.options.direction,
                bound, cmp.weight(), *brem.betheHeitlerApprox,
                buffers.betheHeitlerCache, brem.weightCutoff,
                buffers.componentCache, nInvalidBetheHeitler, maxPathXOverX0,
                logger());
          }

          if (buffers.componentCache.empty()) {
            ACTS_WARNING(
                "No components left after applying energy loss. "
                "Is the weight cutoff "
                << brem.weightCutoff << " too high?");
            ACTS_WARNING("Return to propagator without applying energy loss");
            return Result<void>::success();
          }

          // reduce component number
          const auto finalCmpNumber =
              std::min(static_cast<std::size_t>(stepper.maxComponents),
                       brem.maxComponents);
          extensions.mixtureReducer(state.options.geoContext,
                                    buffers.componentCache, finalCmpNumber,
                                    surface);

          detail::Gsf::removeLowWeightComponents(buffers.componentCache,
                                                 brem.weightCutoff);

          detail::Gsf::updateStepper(state, stepper, surface,
                                     buffers.componentCache);
          covarianceParametrization =
              surface.boundParametrization(state.options.geoContext);
        }

        return detail::Gsf::applyMultipleScattering(state, stepper, surface,
                                                    covarianceParametrization,
                                                    updateMode, logger());
      }
    }

    template <typename propagator_state_t, typename stepper_t>
    Result<void> kalmanUpdate(propagator_state_t& state,
                              const stepper_t& stepper,
                              const BoundParametrization& parametrization,
                              TrackStateProxy& trackState) const {
      if constexpr (!IsMultiStepper) {
        return extensions.updater(state.geoContext, parametrization, trackState,
                                  *updaterLogger);
      } else {
        using PrtProjector = detail::Gsf::MultiTrajectoryProjector<
            detail::Gsf::StatesType::ePredicted, TrackStateContainerBackend>;
        using FltProjector = detail::Gsf::MultiTrajectoryProjector<
            detail::Gsf::StatesType::eFiltered, TrackStateContainerBackend>;

        const auto& surface = trackState.referenceSurface();

        TemporaryStates& temporaryStates = state.actor.brem.temporaryStates;
        temporaryStates.clear();

        for (auto cmp : stepper.componentIterable(state.stepping)) {
          auto& singleState = cmp.singleState(state).stepping;
          const auto& singleStepper = cmp.singleStepper(stepper);

          TrackStatePropMask mask = TrackStatePropMask::Predicted |
                                    TrackStatePropMask::Jacobian |
                                    TrackStatePropMask::Calibrated;
          TrackStateProxy trackStateProxy =
              temporaryStates.traj.makeTrackState(mask, kTrackIndexInvalid);

          // TODO call calibrator again?

          trackStateProxy.setReferenceSurface(surface.getSharedPtr());
          // Bind the transported state to the current surface
          auto transportRes =
              singleStepper.transportToBound(singleState, surface);
          if (!transportRes.ok()) {
            ACTS_ERROR("Transport to surface "
                       << surface.geometryId()
                       << " failed: " << transportRes.error());
            return transportRes.error();
          }
          auto res = singleStepper.boundParameters(singleState, surface);
          if (!res.ok()) {
            ACTS_ERROR("Bind to surface " << surface.geometryId()
                                          << " failed: " << res.error());
            return res.error();
          }
          const auto& boundParams = *res;

          // Fill the track state
          trackStateProxy.predicted() = boundParams.parameters();
          trackStateProxy.predictedCovariance() = *boundParams.covariance();
          trackStateProxy.allocateCalibrated(trackState.calibratedSize());
          trackStateProxy.setProjectorSubspaceIndices(
              trackState.projectorSubspaceIndices());
          trackStateProxy.effectiveCalibrated() =
              trackState.effectiveCalibrated();
          trackStateProxy.effectiveCalibratedCovariance() =
              trackState.effectiveCalibratedCovariance();

          // Allocate the filtered parameters right before they are written
          trackStateProxy.addComponents(TrackStatePropMask::Filtered);

          const auto updateRes =
              extensions.updater(state.geoContext, parametrization,
                                 trackStateProxy, *updaterLogger);
          if (!updateRes.ok()) {
            return updateRes.error();
          }

          temporaryStates.tips.push_back(trackStateProxy.index());
          temporaryStates.weights[trackStateProxy.index()] = cmp.weight();
        }

        detail::Gsf::computePosteriorWeights(temporaryStates.traj,
                                             temporaryStates.tips,
                                             temporaryStates.weights);

        detail::Gsf::normalizeWeights(temporaryStates.tips,
                                      [&](auto idx) -> double& {
                                        return temporaryStates.weights.at(idx);
                                      });

        const auto [prtMean, prtCov] = detail::Gsf::mergeGaussianMixture(
            state.geoContext, temporaryStates.tips,
            PrtProjector{temporaryStates.traj, temporaryStates.weights},
            surface, brem.mergeMethod);
        trackState.predicted() = prtMean;
        trackState.predictedCovariance() = prtCov;

        const auto [fltMean, fltCov] = detail::Gsf::mergeGaussianMixture(
            state.geoContext, temporaryStates.tips,
            FltProjector{temporaryStates.traj, temporaryStates.weights},
            surface, brem.mergeMethod);
        trackState.filtered() = fltMean;
        trackState.filteredCovariance() = fltCov;

        return Result<void>::success();
      }
    }

    template <typename propagator_state_t, typename stepper_t>
    void updateStepper(propagator_state_t& state, const stepper_t& stepper,
                       const TrackStateProxy& currentState) const {
      if constexpr (!IsMultiStepper) {
        stepper.update(state.stepping,
                       MultiTrajectoryHelpers::freeFiltered(
                           state.options.geoContext, currentState),
                       currentState.filtered(),
                       currentState.filteredCovariance(),
                       currentState.referenceSurface());
      } else {
        // Conincidentially the temporaryStates correspond to the currentState
        // but it seems fragile to rely on that. It would be better to store the
        // multi bound parameters on the track state and recover them here. This
        // would also behave better in case of branching.
        // TODO revisit this
        detail::Gsf::updateStepper(state, stepper,
                                   state.actor.brem.temporaryStates,
                                   brem.weightCutoff);
      }
    }
  };

 public:
  /// Options for this filter instantiation, selected by the stepper: the plain
  /// @ref CombinatorialKalmanFilterOptions for a single-component stepper, and
  /// @ref BremCombinatorialKalmanFilterOptions (bremsstrahlung recovery) for a
  /// multi-component stepper.
  using Options = std::conditional_t<
      IsMultiStepper, BremCombinatorialKalmanFilterOptions<track_container_t>,
      CombinatorialKalmanFilterOptions<track_container_t>>;

  /// Follow the best branch on every surface and leave the others unexplored
  ///
  /// @param initialParameters The initial track parameters
  /// @param tfOptions CombinatorialKalmanFilterOptions steering the track
  ///                  finding
  /// @param trackContainer Track container in which to store the results
  /// @param rootBranch The track to be used as the root branch
  ///
  /// @note The maximum number of propagation steps limits this call only
  ///
  /// @return The found track and the unexplored branches
  Result<Path> findTrack(const BoundTrackParameters& initialParameters,
                         const Options& tfOptions,
                         track_container_t& trackContainer,
                         TrackProxy rootBranch) const {
    auto propState = makeState(tfOptions, trackContainer);
    return startPath(propState, initialParameters, tfOptions, rootBranch)
        .transform([&] { return takePath(propState.actor); });
  }

  /// Continue one of the unexplored branches of an earlier path
  ///
  /// @param branch The branch to continue, which is extended in place
  /// @param tfOptions The options the branch was found with
  ///
  /// @note Continue a branch only once
  /// @note The maximum number of propagation steps limits this call only
  ///
  /// @return The found track and the new unexplored branches
  Result<Path> continueBranch(TrackProxy branch,
                              const Options& tfOptions) const {
    auto propState = makeState(tfOptions, branch.container());
    return continuePath(propState, tfOptions, branch).transform([&] {
      return takePath(propState.actor);
    });
  }

  /// Find all tracks by following all branches, depth first
  ///
  /// @param initialParameters The initial track parameters
  /// @param tfOptions CombinatorialKalmanFilterOptions steering the track
  ///                  finding
  /// @param trackContainer Track container in which to store the results
  /// @param rootBranch The track to be used as the root branch
  ///
  /// @note The input measurements are given in the form of @c SourceLinks.
  ///       It's @c calibrator_t's job to turn them into calibrated measurements
  ///       used in the track finding.
  /// @note The maximum number of propagation steps limits all branches together
  ///
  /// @return a container of track finding result for all the initial track
  /// parameters
  Result<std::vector<TrackProxy>> findTracks(
      const BoundTrackParameters& initialParameters, const Options& tfOptions,
      track_container_t& trackContainer, TrackProxy rootBranch) const {
    auto propState = makeState(tfOptions, trackContainer);
    auto& pathState = propState.actor;

    std::vector<TrackProxy> tracks;

    Result<void> res =
        startPath(propState, initialParameters, tfOptions, rootBranch);
    while (res.ok()) {
      if (pathState.keepTrack) {
        tracks.push_back(*pathState.currentBranch);
      }

      if (pathState.pendingBranches.empty()) {
        ACTS_VERBOSE("Stop CKF with " << tracks.size() << " found tracks");
        return tracks;
      }

      const TrackProxy branch = pathState.pendingBranches.back();
      pathState.pendingBranches.pop_back();
      res = continuePath(propState, tfOptions, branch);
    }

    return res.error();
  }

  /// Combinatorial Kalman Filter implementation, calls the Kalman filter
  ///
  /// @param initialParameters The initial track parameters
  /// @param tfOptions CombinatorialKalmanFilterOptions steering the track
  ///                  finding
  /// @param trackContainer Track container in which to store the results
  /// @note The input measurements are given in the form of @c SourceLinks.
  ///       It's @c calibrator_t's job to turn them into calibrated measurements
  ///       used in the track finding.
  ///
  /// @return a container of track finding result for all the initial track
  /// parameters
  Result<std::vector<TrackProxy>> findTracks(
      const BoundTrackParameters& initialParameters, const Options& tfOptions,
      track_container_t& trackContainer) const {
    auto rootBranch = trackContainer.makeTrack();
    return findTracks(initialParameters, tfOptions, trackContainer, rootBranch);
  }

 private:
  /// Make the propagator state, which can follow several paths in turn
  auto makeState(const Options& tfOptions,
                 track_container_t& trackContainer) const {
    // The actor stops the propagation itself, including at the path limit
    using PropagatorOptions = typename propagator_t::template Options<Actor>;
    PropagatorOptions propOptions(tfOptions.geoContext,
                                  tfOptions.magFieldContext);

    // Set the trivial propagator options
    propOptions.setPlainOptions(tfOptions.propagatorPlainOptions);

    // Catch the actor
    auto& combKalmanActor = propOptions.actor;
    combKalmanActor.targetSurface = tfOptions.targetSurface;
    combKalmanActor.multipleScattering = tfOptions.multipleScattering;
    combKalmanActor.energyLoss = tfOptions.energyLoss;
    combKalmanActor.skipPrePropagationUpdate =
        tfOptions.skipPrePropagationUpdate;
    combKalmanActor.recordMaterialStates = tfOptions.recordMaterialStates;
    combKalmanActor.actorLogger = m_actorLogger.get();
    combKalmanActor.updaterLogger = m_updaterLogger.get();
    combKalmanActor.calibrationContextPtr = &tfOptions.calibrationContext.get();

    // copy delegates to calibrator, updater, branch stopper
    combKalmanActor.extensions = tfOptions.extensions;

    // The bremsstrahlung parameters only exist on the multi-component options.
    if constexpr (IsMultiStepper) {
      combKalmanActor.brem.maxComponents = tfOptions.maxComponents;
      combKalmanActor.brem.weightCutoff = tfOptions.weightCutoff;
      combKalmanActor.brem.mergeMethod = tfOptions.mergeMethod;
      combKalmanActor.brem.betheHeitlerApprox =
          tfOptions.betheHeitlerApprox.get();
    }

    auto propState = m_propagator.makeState(propOptions);
    propState.actor.trackStates = &trackContainer.trackStateContainer();
    return propState;
  }

  /// Follow a path from initial parameters
  template <typename propagator_state_t>
  Result<void> startPath(propagator_state_t& propState,
                         const BoundTrackParameters& initialParameters,
                         const Options& tfOptions,
                         TrackProxy rootBranch) const {
    // make sure the right particle hypothesis is set on the root branch
    rootBranch.setParticleHypothesis(initialParameters.particleHypothesis());

    propState.actor.currentBranch = rootBranch;
    return followPath(propState, initialParameters, tfOptions);
  }

  /// Follow a path from the filtered state at the tip of a branch
  template <typename propagator_state_t>
  Result<void> continuePath(propagator_state_t& propState,
                            const Options& tfOptions, TrackProxy branch) const {
    const auto tip = branch.outermostTrackState();

    auto& pathState = propState.actor;
    pathState.currentBranch = branch;
    pathState.accumulatedJacobian = BoundMatrix::Identity();
    pathState.pathLengthOffset = tip.pathLength();
    pathState.continuesBranch = true;
    pathState.finished = false;

    const auto stopResult = tfOptions.extensions.branchStopper(branch, tip);
    if (stopResult != CombinatorialKalmanFilterBranchStopperResult::Continue) {
      propState.options.actor.finishPath(pathState, stopResult);
      return Result<void>::success();
    }

    return followPath(
        propState,
        BoundTrackParameters(tip.referenceSurface().getSharedPtr(),
                             tip.filtered(), tip.filteredCovariance(),
                             branch.particleHypothesis()),
        tfOptions);
  }

  template <typename propagator_state_t>
  Result<void> followPath(propagator_state_t& propState,
                          const BoundTrackParameters& parameters,
                          const Options& tfOptions) const {
    // The step limit holds for all paths of the propagator state together
    const auto steps = propState.steps;
    const Result<void> initResult = [&]() {
      if constexpr (!IsMultiStepper) {
        return m_propagator.initialize(propState, parameters,
                                       tfOptions.targetSurface);
      } else {
        const MultiComponentBoundTrackParameters multiParameters(
            parameters.referenceSurface().getSharedPtr(),
            parameters.parameters(), parameters.covariance(),
            parameters.particleHypothesis());
        return m_propagator.initialize(propState, multiParameters,
                                       tfOptions.targetSurface);
      }
    }();
    if (!initResult.ok()) {
      ACTS_DEBUG("Propagation initialization failed: " << initResult.error());
      return initResult.error();
    }
    propState.steps = steps;

    const Result<void> propagationResult = m_propagator.propagate(propState);
    if (!propagationResult.ok()) {
      ACTS_DEBUG("Propagation failed: " << propagationResult.error() << " "
                                        << propagationResult.error().message()
                                        << " with the parameters: \n"
                                        << parameters.parameters());
      return propagationResult.error();
    }

    return Result<void>::success();
  }

  /// Take the result of a finished path
  static Path takePath(typename Actor::State& pathState) {
    Path path;
    if (pathState.keepTrack) {
      path.track = pathState.currentBranch;
    }
    path.pendingBranches = std::move(pathState.pendingBranches);
    return path;
  }
};

/// @}

}  // namespace Acts
