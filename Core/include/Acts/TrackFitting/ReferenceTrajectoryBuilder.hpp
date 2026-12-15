// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Common.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/EventData/MultiTrajectory.hpp"
#include "Acts/EventData/TrackContainerFrontendConcept.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/detail/CorrectedTransformationFreeToBound.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Propagator/DirectNavigator.hpp"
#include "Acts/Propagator/Propagation.hpp"
#include "Acts/Propagator/PropagatorOptions.hpp"
#include "Acts/Propagator/detail/AbortConditions.hpp"
#include "Acts/Propagator/detail/PointwiseMaterialInteraction.hpp"
#include "Acts/Utilities/CalibrationContext.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"

#include <memory>
#include <utility>
#include <vector>

namespace Acts::Experimental {

/// @tparam traj_t The trajectory type
template <typename traj_t>
struct ReferenceTrajectoryBuilderOptions {
  /// PropagatorOptions with context.
  ///
  /// @param gctx The geometry context
  /// @param mctx The magnetic context
  /// @param pOptions The plain propagator options
  /// @param tSurface The target surface for the fit
  /// @param mScattering Whether to include multiple scattering
  /// @param eLoss Whether to include energy loss
  /// @param freeToBoundCorrection_ Correction for non-linearity effect during transform from free to bound
  ReferenceTrajectoryBuilderOptions(
      const GeometryContext& gctx, const MagneticFieldContext& mctx,
      const PropagatorPlainOptions& pOptions, const Surface* tSurface = nullptr,
      bool mScattering = true, bool eLoss = true,
      const FreeToBoundCorrection& freeToBoundCorrection_ =
          FreeToBoundCorrection(false))
      : geoContext(gctx),
        magFieldContext(mctx),
        propagatorPlainOptions(pOptions),
        referenceSurface(tSurface),
        multipleScattering(mScattering),
        energyLoss(eLoss),
        freeToBoundCorrection(freeToBoundCorrection_) {}

  /// Context object for the geometry
  std::reference_wrapper<const GeometryContext> geoContext;
  /// Context object for the magnetic field
  std::reference_wrapper<const MagneticFieldContext> magFieldContext;

  /// The trivial propagator options
  PropagatorPlainOptions propagatorPlainOptions;

  /// The reference surface
  const Surface* referenceSurface = nullptr;

  /// Whether to consider multiple scattering
  bool multipleScattering = true;

  /// Whether to consider energy loss
  bool energyLoss = true;

  /// Whether to include non-linear correction during global to local
  /// transformation
  FreeToBoundCorrection freeToBoundCorrection;
};

/// The result struct for the reference trajectory builder actor
template <typename traj_t>
struct ReferenceTrajectoryBuilderResult {
  /// The trajectory being built
  traj_t* trajectory{nullptr};

  /// The index of the last track state added to the trajectory
  std::size_t lastTrackStateIndex = kTrackIndexInvalid;

  /// The track parameters at the target surface if the target surface is
  /// reached
  std::optional<BoundTrackParameters> referenceParameters;

  /// Whether the reference trajectory building is finished
  bool finished = false;
};

/// Reference trajectory implementation.
template <typename propagator_t, typename traj_t>
class ReferenceTrajectoryBuilder {
  /// The navigator type
  using NavigatorType = typename propagator_t::Navigator;

  /// The navigator has DirectNavigator type or not
  static constexpr bool isDirectNavigator =
      std::is_same_v<NavigatorType, DirectNavigator>;

  /// The result type of the actor
  using ResultType = ReferenceTrajectoryBuilderResult<traj_t>;

 public:
  /// The options struct for the reference trajectory builder
  using Options = ReferenceTrajectoryBuilderOptions<traj_t>;

  /// Type alias for track state proxy from trajectory
  using TrackStateProxy = typename traj_t::TrackStateProxy;

  /// Type alias for const track state proxy from trajectory
  using ConstTrackStateProxy = typename traj_t::ConstTrackStateProxy;

  /// Constructor with propagator and logger
  /// @param pPropagator Propagator instance for track propagation
  /// @param _logger Logger for diagnostic output
  explicit ReferenceTrajectoryBuilder(
      propagator_t pPropagator,
      std::unique_ptr<const Logger> _logger =
          getDefaultLogger("ReferenceTrajectoryBuilder", Logging::INFO))
      : m_propagator(std::move(pPropagator)),
        m_logger{std::move(_logger)},
        m_actorLogger{m_logger->cloneWithSuffix("Actor")} {}

 private:
  /// The propagator for the transport and material update
  propagator_t m_propagator;

  /// The logger instance
  std::unique_ptr<const Logger> m_logger;
  /// The logger instance for the actor
  std::unique_ptr<const Logger> m_actorLogger;

  /// The propagation that the caller of the actor drives
  using Propagation = Acts::Propagation<typename propagator_t::Stepper,
                                        typename propagator_t::Navigator>;

  /// Logger helper
  const Logger& logger() const { return *m_logger; }

  class Actor {
   public:
    /// Type alias for the actor state
    using State = ResultType;

    /// The surface to stop at, or nullptr for none
    const Surface* targetSurface = nullptr;

    /// Whether to consider multiple scattering.
    bool multipleScattering = true;

    /// Whether to consider energy loss.
    bool energyLoss = true;

    /// Whether to include non-linear correction during global to local
    /// transformation
    FreeToBoundCorrection freeToBoundCorrection;

    /// The logger instance
    const Logger* actorLogger{nullptr};

    /// Logger helper
    const Logger& logger() const { return *actorLogger; }

    /// @brief Finish the trajectory where the propagation ended
    ///
    /// Binds the parameters to the target surface if the propagation ended
    /// there.
    ///
    /// @param propagation The propagation, on its last surface
    /// @param result is the mutable result state object
    /// @return Failure of the transport to the target surface
    Result<void> finish(Propagation& propagation, State& result) const {
      auto& state = propagation.state();
      const auto& stepper = propagation.stepper();
      const auto& navigator = propagation.navigator();

      if (detail::surfaceReached(state, navigator, targetSurface, logger())) {
        ACTS_VERBOSE("Setting parameters at target surface");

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
        result.referenceParameters = std::move(*res);
      }

      result.finished = true;
      return Result<void>::success();
    }

    /// @brief Record the reference state on a surface
    ///
    /// @param surface The surface
    /// @param propagation The propagation, which is on the surface
    /// @param result is the mutable result state object
    /// @return Failure of the transport or the material handling
    Result<void> handleSurface(const Surface& surface, Propagation& propagation,
                               State& result) const {
      auto& state = propagation.state();
      const auto& stepper = propagation.stepper();
      const auto& navigator = propagation.navigator();

      auto transportRes = stepper.transportToBound(state.stepping, surface,
                                                   freeToBoundCorrection);
      if (!transportRes.ok()) {
        return transportRes.error();
      }

      const Result<detail::PointwiseMaterialEffects> materialInteractionPreRes =
          detail::performMaterialInteraction(
              state, stepper, surface,
              detail::determineMaterialUpdateMode(
                  state, navigator, MaterialUpdateMode::PreUpdate),
              NoiseUpdateMode::addNoise, multipleScattering, energyLoss,
              logger());
      if (!materialInteractionPreRes.ok()) {
        ACTS_DEBUG("Error during pre-update material interaction: "
                   << materialInteractionPreRes.error());
        return materialInteractionPreRes.error();
      }

      TrackStatePropMask mask =
          TrackStatePropMask::Predicted | TrackStatePropMask::Jacobian;
      TrackStateProxy trackStateProxy =
          result.trajectory->makeTrackState(mask, result.lastTrackStateIndex);

      ConstTrackStateProxy trackStateProxyConst{trackStateProxy};

      trackStateProxy.setReferenceSurface(surface.getSharedPtr());
      auto res = stepper.boundParameters(state.stepping, surface);
      if (!res.ok()) {
        ACTS_DEBUG("Propagate to surface " << surface.geometryId()
                                           << " failed: " << res.error());
        return res.error();
      }

      trackStateProxy.predicted() = res->parameters();
      trackStateProxy.predictedCovariance() =
          stepper.covariance(state.stepping).value();
      trackStateProxy.jacobian() = *transportRes;
      trackStateProxy.pathLength() = stepper.pathLength(state.stepping);

      auto typeFlags = trackStateProxy.typeFlags();
      typeFlags.setHasParameters();
      if (surface.hasMaterial()) {
        typeFlags.setHasMaterial();
      }

      result.lastTrackStateIndex = trackStateProxy.index();

      const Result<detail::PointwiseMaterialEffects>
          materialInteractionPostRes = detail::performMaterialInteraction(
              state, stepper, surface,
              detail::determineMaterialUpdateMode(
                  state, navigator, MaterialUpdateMode::PostUpdate),
              NoiseUpdateMode::addNoise, multipleScattering, energyLoss,
              logger());
      if (!materialInteractionPostRes.ok()) {
        ACTS_DEBUG("Error during post-update material interaction: "
                   << materialInteractionPostRes.error());
        return materialInteractionPostRes.error();
      }

      return Result<void>::success();
    }
  };

 public:
  /// Build the reference trajectory and return a track proxy to the built
  /// trajectory
  /// @tparam track_container_t The type of the track container frontend
  /// @param sParameters The starting track parameters for the reference trajectory building
  /// @param actorOptions The options for the reference trajectory builder actor
  /// @param trackContainer The track container to hold the built trajectory
  /// @return A Result containing the track proxy to the built trajectory or an error if the building failed
  template <TrackContainerFrontend track_container_t>
  Result<typename track_container_t::TrackProxy> build(
      const BoundTrackParameters& sParameters, const Options& actorOptions,
      track_container_t& trackContainer) const {
    auto propagatorOptions = makePropagatorOptions(
        actorOptions, nullptr, actorOptions.referenceSurface);
    return buildImpl(sParameters, propagatorOptions,
                     actorOptions.referenceSurface, trackContainer);
  }

  /// Build the reference trajectory with a given surface sequence and return a
  /// track proxy to the built trajectory. This is only available for
  /// DirectNavigator.
  /// @tparam track_container_t The type of the track container frontend
  /// @param sParameters The starting track parameters for the reference trajectory building
  /// @param actorOptions The options for the reference trajectory builder actor
  /// @param sSequence The surface sequence for the DirectNavigator
  /// @param trackContainer The track container to hold the built trajectory
  /// @return A Result containing the track proxy to the built trajectory or an error if the building failed
  template <TrackContainerFrontend track_container_t>
  Result<typename track_container_t::TrackProxy> build(
      const BoundTrackParameters& sParameters, const Options& actorOptions,
      const std::vector<const Surface*>& sSequence,
      track_container_t& trackContainer) const
    requires isDirectNavigator
  {
    auto propagatorOptions = makePropagatorOptions(
        actorOptions, &sSequence, actorOptions.referenceSurface);
    return buildImpl(sParameters, propagatorOptions,
                     actorOptions.referenceSurface, trackContainer);
  }

  /// Attach source links to the track states in the trajectory based on the
  /// reference surfaces and the provided source link range. Mark track states
  /// as holes if no matching source link is found for their reference surface.
  /// @tparam track_proxy_t The type of the track proxy
  /// @tparam source_link_range_t The type of the source link range, which should be a range of SourceLink objects
  /// @param trackProxy The track proxy to which the source links will be attached
  /// @param sourceLinkRange The range of source links to be attached to the track states
  /// @param surfaceAccessor A function or functor that takes a SourceLink and returns a pointer to the corresponding Surface object
  template <typename track_proxy_t, typename source_link_range_t>
  void attachSourceLinks(
      track_proxy_t trackProxy, const source_link_range_t& sourceLinkRange,
      const SourceLinkSurfaceAccessor& surfaceAccessor) const {
    const std::size_t nMeasurements = std::ranges::distance(sourceLinkRange);

    ACTS_VERBOSE("Preparing " << nMeasurements << " input measurements");
    std::unordered_map<const Surface*, SourceLink> inputMeasurements;
    for (const SourceLink& sourceLink : sourceLinkRange) {
      const Surface* surface = surfaceAccessor(sourceLink);
      inputMeasurements.try_emplace(surface, sourceLink);
    }

    for (auto trackState : trackProxy.trackStates()) {
      if (!trackState.hasReferenceSurface()) {
        continue;
      }
      const Surface& surface = trackState.referenceSurface();

      if (!surface.isSensitive()) {
        continue;
      }

      auto typeFlagsMap = trackState.typeFlags();

      if (const auto it = inputMeasurements.find(&surface);
          it == inputMeasurements.end()) {
        typeFlagsMap.setIsHole();
      } else {
        SourceLink sourceLink = it->second;

        trackState.setUncalibratedSourceLink(std::move(sourceLink));
        typeFlagsMap.setHasMeasurement();
      }
    }
  }

  /// Calibrator interface
  using Calibrator =
      Delegate<void(const GeometryContext&, const CalibrationContext&,
                    const SourceLink&, TrackStateProxy)>;

  /// Calibrate the measurements in the track states using the provided
  /// calibrator. The calibrator is called for each track state that has a
  /// measurement.
  /// @tparam track_proxy_t The type of the track proxy
  /// @param geoContext The geometry context to be passed to the calibrator
  /// @param calibrationContext The calibration context to be passed to the calibrator
  /// @param trackProxy The track proxy whose track states will be calibrated
  /// @param calibrator The calibrator to be called for each track state with a measurement
  template <typename track_proxy_t>
  void calibrateMeasurements(const GeometryContext& geoContext,
                             const CalibrationContext& calibrationContext,
                             track_proxy_t trackProxy,
                             const Calibrator& calibrator) const {
    for (auto trackState : trackProxy.trackStates()) {
      if (!trackState.typeFlags().hasMeasurement()) {
        continue;
      }

      trackState.addComponents(TrackStatePropMask::Calibrated);

      const SourceLink& sourceLink = trackState.getUncalibratedSourceLink();
      calibrator(geoContext, calibrationContext, sourceLink, trackState);
    }
  }

  /// Filter interface
  using Updater = Delegate<Result<void>(const GeometryContext&, TrackStateProxy,
                                        const Logger&)>;

  /// Update the track states in the trajectory using the provided updater. The
  /// updater is called for each track state that has a measurement.
  /// @tparam track_proxy_t The type of the track proxy
  /// @param geoContext The geometry context to be passed to the updater
  /// @param trackProxy The track proxy whose track states will be updated
  /// @param updater The updater to be called for each track state with a measurement
  /// @return A Result indicating success or failure of the update process
  template <typename track_proxy_t>
  Result<void> filter(const GeometryContext& geoContext,
                      track_proxy_t trackProxy, const Updater& updater) const {
    std::optional<TrackStateProxy> lastTrackState;
    BoundVector accumulatedBoundDeltas = BoundVector::Zero();
    BoundMatrix predictedCovariance = BoundMatrix::Zero();

    for (auto trackState : trackProxy.trackStates()) {
      if (lastTrackState.has_value()) {
        // Transport the last delta to the current surface using the Jacobian of
        // the track state

        accumulatedBoundDeltas = trackState.jacobian() * accumulatedBoundDeltas;
        trackState.predicted() += accumulatedBoundDeltas;

        predictedCovariance = trackState.jacobian() * predictedCovariance *
                              trackState.jacobian().transpose();

        {
          const FreeVector freeParams = transformBoundToFreeParameters(
              trackState.referenceSurface(), geoContext,
              trackState.predicted());

          const Result<MaterialSlab> materialSlabRes =
              detail::evaluateMaterialSlab(
                  geoContext, trackState.referenceSurface(),
                  Direction::Forward(), freeParams.segment<3>(eFreePos0),
                  freeParams.segment<3>(eFreeDir0),
                  MaterialUpdateMode::PreUpdate);
          if (!materialSlabRes.ok()) {
            ACTS_DEBUG(
                "Error evaluating material slab: " << materialSlabRes.error());
            return materialSlabRes.error();
          }
          const MaterialSlab materialSlab = materialSlabRes.value();

          const detail::PointwiseMaterialEffects materialEffects =
              detail::computeMaterialEffects(
                  materialSlab, trackProxy.particleHypothesis(),
                  freeParams.segment<3>(eFreeDir0), freeParams[eFreeQOverP],
                  true, true, true);

          predictedCovariance(eBoundDir0, eBoundDir0) +=
              materialEffects.variancePhi;
          predictedCovariance(eBoundDir1, eBoundDir1) +=
              materialEffects.varianceTheta;
          predictedCovariance(eBoundQOverP, eBoundQOverP) +=
              materialEffects.varianceQoverP;
        }

        trackState.predictedCovariance() = predictedCovariance;
      }

      if (!trackState.typeFlags().hasMeasurement()) {
        trackState.shareFrom(trackState, TrackStatePropMask::Predicted,
                             TrackStatePropMask::Filtered);
      } else {
        trackState.addComponents(TrackStatePropMask::Filtered);

        const Result<void> updateResult =
            updater(geoContext, trackState, logger());
        if (!updateResult.ok()) {
          ACTS_DEBUG("Error in filter: " << updateResult.error());
          return updateResult.error();
        }
      }

      lastTrackState = trackState;
      accumulatedBoundDeltas += trackState.filtered() - trackState.predicted();
      predictedCovariance = trackState.filteredCovariance();

      {
        const FreeVector freeParams = transformBoundToFreeParameters(
            trackState.referenceSurface(), geoContext, trackState.filtered());

        const Result<MaterialSlab> materialSlabRes =
            detail::evaluateMaterialSlab(
                geoContext, trackState.referenceSurface(), Direction::Forward(),
                freeParams.segment<3>(eFreePos0),
                freeParams.segment<3>(eFreeDir0),
                MaterialUpdateMode::PostUpdate);
        if (!materialSlabRes.ok()) {
          ACTS_DEBUG(
              "Error evaluating material slab: " << materialSlabRes.error());
          return materialSlabRes.error();
        }
        const MaterialSlab materialSlab = materialSlabRes.value();

        const detail::PointwiseMaterialEffects materialEffects =
            detail::computeMaterialEffects(
                materialSlab, trackProxy.particleHypothesis(),
                freeParams.segment<3>(eFreeDir0), freeParams[eFreeQOverP], true,
                true, true);

        predictedCovariance(eBoundDir0, eBoundDir0) +=
            materialEffects.variancePhi;
        predictedCovariance(eBoundDir1, eBoundDir1) +=
            materialEffects.varianceTheta;
        predictedCovariance(eBoundQOverP, eBoundQOverP) +=
            materialEffects.varianceQoverP;
      }
    }

    return Result<void>::success();
  }

 private:
  auto makePropagatorOptions(const Options& actorOptions,
                             const std::vector<const Surface*>* sSequence,
                             const Surface* targetSurface) const {
    using PropagatorOptions = typename propagator_t::template Options<>;

    PropagatorOptions propagatorOptions(actorOptions.geoContext,
                                        actorOptions.magFieldContext);
    propagatorOptions.setPlainOptions(actorOptions.propagatorPlainOptions);
    // The trajectory ends at the end of the world, whatever the options say
    propagatorOptions.stopAtEndOfWorld = true;

    if constexpr (!isDirectNavigator) {
      if (sSequence != nullptr) {
        for (const Surface* surface : *sSequence) {
          propagatorOptions.navigation.registerMeasurementSurface(*surface);
        }
      }
    } else {
      assert(sSequence != nullptr &&
             "DirectNavigator requires a surface sequence for "
             "ReferenceTrajectory");
      propagatorOptions.navigation.surfaceSequence = *sSequence;
    }

    Actor actor;
    actor.targetSurface = targetSurface;
    actor.multipleScattering = actorOptions.multipleScattering;
    actor.energyLoss = actorOptions.energyLoss;
    actor.freeToBoundCorrection = actorOptions.freeToBoundCorrection;
    actor.actorLogger = m_actorLogger.get();

    return std::pair{std::move(propagatorOptions), std::move(actor)};
  }

  template <typename propagator_options_t,
            TrackContainerFrontend track_container_t>
  auto buildImpl(const BoundTrackParameters& sParameters,
                 const std::pair<propagator_options_t, Actor>& setup,
                 const Surface* targetSurface,
                 track_container_t& trackContainer) const
      -> Result<typename track_container_t::TrackProxy> {
    const auto& [propagatorOptions, actor] = setup;

    Propagation propagation(m_propagator, propagatorOptions);
    if (auto init = propagation.initialize(sParameters, targetSurface);
        !init.ok()) {
      ACTS_DEBUG("Propagation initialization failed: " << init.error());
      return init.error();
    }

    ResultType actorResult;
    actorResult.trajectory = &trackContainer.trackStateContainer();

    // Record the reference states on the start surface and on every surface
    // after it until the propagation stops
    auto handleSurface = [&](const Surface& surface) -> Result<void> {
      ACTS_VERBOSE("Handle Surface " << surface.geometryId() << " "
                                     << propagatorOptions.direction);
      auto res = actor.handleSurface(surface, propagation, actorResult);
      if (!res.ok()) {
        ACTS_DEBUG("Error in " << propagatorOptions.direction
                               << " filter: " << res.error());
      }
      return res;
    };
    if (auto res = handleSurface(sParameters.referenceSurface()); !res.ok()) {
      return res.error();
    }
    while (true) {
      if (auto res = propagation.advanceToNextSurface(); !res.ok()) {
        ACTS_DEBUG("Propagation failed: " << res.error());
        return res.error();
      }
      if (propagation.stopReason().has_value()) {
        break;
      }
      if (auto res = handleSurface(*propagation.currentSurface()); !res.ok()) {
        return res.error();
      }
    }
    if (auto res = actor.finish(propagation, actorResult); !res.ok()) {
      return res.error();
    }

    auto track = trackContainer.makeTrack();
    track.tipIndex() = actorResult.lastTrackStateIndex;
    track.setParticleHypothesis(sParameters.particleHypothesis());
    if (actorResult.referenceParameters.has_value()) {
      const auto& params = *actorResult.referenceParameters;
      track.parameters() = params.parameters();
      track.covariance() = params.covariance().value();
      track.setReferenceSurface(params.referenceSurface().getSharedPtr());
    }

    track.linkForward();

    return track;
  }
};

}  // namespace Acts::Experimental
