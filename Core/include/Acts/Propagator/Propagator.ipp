// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Propagator/Propagator.hpp"

#include "Acts/EventData/TrackParametersConcept.hpp"
#include "Acts/Propagator/ConstrainedStep.hpp"
#include "Acts/Propagator/NavigationTarget.hpp"
#include "Acts/Propagator/PropagatorError.hpp"
#include "Acts/Propagator/detail/ActorCalls.hpp"
#include "Acts/Propagator/detail/SteppingHelper.hpp"
#include "Acts/Utilities/Intersection.hpp"

namespace Acts {

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<void> Propagator<S, N>::updateNavigationState(
    propagator_state_t& state) const {
  state.position = m_stepper.position(state.stepping);
  const Vector3 tangent = m_stepper.direction(state.stepping);
  state.direction = state.options.direction * tangent;
  state.curvature.setZero();
  const auto curvature = detail::getCurvature(m_stepper, state.stepping);
  if (!curvature.ok()) {
    return curvature.error();
  }
  state.curvature = *curvature;
  return Result<void>::success();
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<NavigationTarget> Propagator<S, N>::getNextTarget(
    propagator_state_t& state) const {
  for (unsigned int i = 0; i < state.options.maxTargetSkipping; ++i) {
    NavigationTarget nextTarget = m_navigator.nextTarget(
        state.navigation, state.position, state.direction, state.curvature);
    if (nextTarget.isNone()) {
      return NavigationTarget::None();
    }
    const auto preStepSurfaceResult = detail::updateSurfaceStatusWithCurvature(
        m_stepper, state.stepping, nextTarget.surface(),
        nextTarget.intersectionIndex(), state.options.direction,
        nextTarget.boundaryTolerance(), state.options.surfaceTolerance,
        ConstrainedStep::Type::Navigator, logger());
    if (!preStepSurfaceResult.ok()) {
      return preStepSurfaceResult.error();
    }
    // A target the propagation is on already, e.g. at a geometry overlap,
    // is reached by a step of (almost) zero length
    if (*preStepSurfaceResult != IntersectionStatus::unreachable) {
      return nextTarget;
    }
  }

  ACTS_DEBUG("getNextTarget failed to find a valid target surface after "
             << state.options.maxTargetSkipping << " attempts.");
  return Result<NavigationTarget>::failure(
      PropagatorError::NextTargetLimitReached);
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<void> Propagator<S, N>::prepareStep(propagator_state_t& state) const {
  // The caller may have changed direction or momentum (and hence curvature).
  if (auto update = updateNavigationState(state); !update.ok()) {
    return update.error();
  }

  // Before the first step there is no navigator constraint to release
  const bool firstStep = state.stage == PropagatorStage::prePropagation;
  state.stage = PropagatorStage::preStep;

  if (!state.nextTarget.isNone() &&
      !m_navigator.checkTargetValid(state.navigation, state.position,
                                    state.direction, state.curvature)) {
    ACTS_VERBOSE("Target is not valid anymore.");
    state.nextTarget = NavigationTarget::None();
  }

  if (state.nextTarget.isNone()) {
    if (!firstStep) {
      // navigator step constraint is not valid anymore
      m_stepper.releaseStepSize(state.stepping,
                                ConstrainedStep::Type::Navigator);
    }

    Result<NavigationTarget> nextTargetResult = getNextTarget(state);
    if (!nextTargetResult.ok()) {
      ACTS_DEBUG("Failed to get next target: "
                 << nextTargetResult.error() << ": "
                 << nextTargetResult.error().message());
      return nextTargetResult.error();
    }
    state.nextTarget = *nextTargetResult;
  }

  if (state.steps >= state.options.maxSteps) {
    ACTS_DEBUG("Propagation reached the step count limit of "
               << state.options.maxSteps << " (did " << state.steps
               << " steps)");
    return PropagatorError::StepCountLimitReached;
  }

  return Result<void>::success();
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<void> Propagator<S, N>::performStep(propagator_state_t& state) const {
  // Perform a step
  Result<double> res =
      m_stepper.step(state.stepping, state.options.direction,
                     m_navigator.currentVolumeMaterial(state.navigation));
  if (!res.ok()) {
    ACTS_DEBUG("Step failed with " << res.error() << ": "
                                   << res.error().message());
    return res.error();
  }
  // Accumulate the path length
  state.pathLength += *res;
  // Update the position and direction
  state.position = m_stepper.position(state.stepping);
  state.direction =
      state.options.direction * m_stepper.direction(state.stepping);

  ACTS_VERBOSE("Step with size " << *res << " performed. We are now at "
                                 << state.position.transpose()
                                 << " with direction "
                                 << state.direction.transpose());

  // release actor and aborter constrains after step was performed
  m_stepper.releaseStepSize(state.stepping, ConstrainedStep::Type::Navigator);
  m_stepper.releaseStepSize(state.stepping, ConstrainedStep::Type::Actor);

  // Post-stepping: check target status
  state.stage = PropagatorStage::postStep;

  if (state.nextTarget.isNone()) {
    return Result<void>::success();
  }

  const NavigationTarget& nextTarget = state.nextTarget;
  const auto postStepSurfaceResult = detail::updateSurfaceStatusWithCurvature(
      m_stepper, state.stepping, nextTarget.surface(),
      nextTarget.intersectionIndex(), state.options.direction,
      nextTarget.boundaryTolerance(), state.options.surfaceTolerance,
      ConstrainedStep::Type::Navigator, logger());
  if (!postStepSurfaceResult.ok()) {
    return postStepSurfaceResult.error();
  }
  const IntersectionStatus postStepSurfaceStatus = *postStepSurfaceResult;
  if (postStepSurfaceStatus == IntersectionStatus::onSurface) {
    // A portal transition can create a policy state before actors run.
    if (auto update = updateNavigationState(state); !update.ok()) {
      return update.error();
    }
    m_navigator.handleSurfaceReached(state.navigation, state.position,
                                     state.direction, nextTarget.surface(),
                                     state.curvature);
  }
  if (postStepSurfaceStatus != IntersectionStatus::reachable) {
    state.nextTarget = NavigationTarget::None();
  }

  return Result<void>::success();
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<void> Propagator<S, N>::propagate(propagator_state_t& state) const {
  ACTS_VERBOSE("Entering propagation.");

  state.stage = PropagatorStage::prePropagation;

  // Pre-Propagation: call to the actor, abort condition check
  if (Result<void> preActResult =
          detail::callActorAct(state.options.actor, state.actor, state,
                               m_stepper, m_navigator, logger());
      !preActResult.ok()) {
    ACTS_DEBUG("Pre-propagation actor call failed: "
               << preActResult.error() << ": "
               << preActResult.error().message());
    return preActResult.error();
  }

  if (detail::callActorCheckAbort(state.options.actor, state.actor, state,
                                  m_stepper, m_navigator, logger())) {
    ACTS_VERBOSE("Propagation terminated without going into stepping loop.");

    state.stage = PropagatorStage::postPropagation;

    return detail::callActorAct(state.options.actor, state.actor, state,
                                m_stepper, m_navigator, logger());
  }

  ACTS_VERBOSE("Starting stepping loop.");

  state.nextTarget = NavigationTarget::None();

  // Stepping loop, ended by the actor
  while (true) {
    if (auto prepared = prepareStep(state); !prepared.ok()) {
      return prepared.error();
    }

    if (auto stepped = performStep(state); !stepped.ok()) {
      return stepped.error();
    }

    Result<void> actResult =
        detail::callActorAct(state.options.actor, state.actor, state, m_stepper,
                             m_navigator, logger());
    if (!actResult.ok()) {
      ACTS_DEBUG("Actor call failed: " << actResult.error() << ": "
                                       << actResult.error().message());
      return actResult.error();
    }

    if (detail::callActorCheckAbort(state.options.actor, state.actor, state,
                                    m_stepper, m_navigator, logger())) {
      break;
    }

    ++state.steps;
  }

  ACTS_VERBOSE("Stepping loop done.");

  state.stage = PropagatorStage::postPropagation;

  // Post-stepping call to the actor
  if (auto postPropagationResult =
          detail::callActorAct(state.options.actor, state.actor, state,
                               m_stepper, m_navigator, logger());
      !postPropagationResult.ok()) {
    ACTS_DEBUG("Post-propagation actor call failed: "
               << postPropagationResult.error() << ": "
               << postPropagationResult.error().message());
    return postPropagationResult.error();
  }
  return Result<void>::success();
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<void> Propagator<S, N>::begin(propagator_state_t& state) const {
  state.stage = PropagatorStage::prePropagation;
  state.nextTarget = NavigationTarget::None();
  state.actor.stopReason.reset();
  return DefaultActor{}.act(state, m_stepper, m_navigator, state.actor,
                            logger());
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<void> Propagator<S, N>::advance(propagator_state_t& state) const {
  state.actor.stopReason = DefaultActor{}.stopCondition(
      state, m_stepper, m_navigator, state.actor, logger());
  if (state.actor.stopReason.has_value()) {
    ACTS_VERBOSE("Propagation stopped: " << *state.actor.stopReason);
    state.stage = PropagatorStage::postPropagation;
    return Result<void>::success();
  }

  // The step count of the previous step is closed only now, as in the actor
  // loop of propagate(state)
  if (state.stage == PropagatorStage::postStep) {
    ++state.steps;
  }

  if (auto prepared = prepareStep(state); !prepared.ok()) {
    return prepared.error();
  }
  return performStep(state);
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<void> Propagator<S, N>::advanceToNextSurface(
    propagator_state_t& state) const {
  while (true) {
    if (auto res = advance(state); !res.ok()) {
      return res.error();
    }
    if (state.actor.stopReason.has_value() ||
        m_navigator.currentSurface(state.navigation) != nullptr) {
      return Result<void>::success();
    }
  }
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_options_t>
auto Propagator<S, N>::propagate(const BoundParameters& start,
                                 const propagator_options_t& options,
                                 bool createFinalParameters) const
    -> Result<ResultType> {
  auto state = makeState(options);
  return propagate(state, start, nullptr, createFinalParameters);
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_options_t>
auto Propagator<S, N>::propagate(const BoundParameters& start,
                                 const Surface& target,
                                 const propagator_options_t& options) const
    -> Result<ResultType> {
  auto state = makeState(options);
  return propagate(state, start, &target, true);
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
auto Propagator<S, N>::propagate(propagator_state_t& state,
                                 const BoundParameters& start,
                                 const Surface* target,
                                 bool createFinalParameters) const
    -> Result<ResultType> {
  auto initRes = initialize(state, start, target);
  if (!initRes.ok()) {
    ACTS_DEBUG("Initialization failed: " << initRes.error() << ": "
                                         << initRes.error().message());
    return initRes.error();
  }

  // Perform the actual propagation
  auto propagationResult = propagate(state);

  return makeResult(state, propagationResult, createFinalParameters, target);
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_options_t>
auto Propagator<S, N>::makeState(const propagator_options_t& options) const
    -> State<propagator_options_t> {
  return State<propagator_options_t>{options,
                                     m_stepper.makeState(options.stepping),
                                     m_navigator.makeState(options.navigation)};
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
Result<void> Propagator<S, N>::initialize(propagator_state_t& state,
                                          const BoundParameters& start,
                                          const Surface* target) const {
  state.steps = 0;
  state.pathLength = 0.;
  state.nextTarget = NavigationTarget::None();

  m_stepper.initialize(state.stepping, start);

  if (auto update = updateNavigationState(state); !update.ok()) {
    return update.error();
  }

  // Navigator initialize state call
  auto navInitRes = m_navigator.initialize(
      state.navigation, {.position = state.position,
                         .direction = state.direction,
                         .curvature = state.curvature,
                         .propagationDirection = state.options.direction,
                         .startSurface = &start.referenceSurface(),
                         .targetSurface = target});
  if (!navInitRes.ok()) {
    ACTS_DEBUG("Navigator initialization failed: "
               << navInitRes.error() << ": " << navInitRes.error().message());
    return navInitRes.error();
  }

  return Result<void>::success();
}

template <StepperConcept S, NavigatorConcept N>
template <typename propagator_state_t>
auto Propagator<S, N>::makeResult(propagator_state_t& state,
                                  Result<void> propagationResult,
                                  bool createFinalParameters,
                                  const Surface* target) const
    -> Result<ResultType> {
  if (!propagationResult.ok()) {
    ACTS_DEBUG("Propagation failed: " << propagationResult.error() << ": "
                                      << propagationResult.error().message());
    return propagationResult.error();
  }

  ResultType result{};
  result.steps = state.steps;
  result.pathLength = state.pathLength;
  result.statistics.stepping = m_stepper.statistics(state.stepping);
  result.statistics.navigation = state.navigation.statistics;

  if (target != nullptr &&
      m_navigator.currentSurface(state.navigation) != target) {
    ACTS_DEBUG("Propagation stopped before the target surface.");
    return PropagatorError::TargetNotReached;
  }

  if (createFinalParameters) {
    if (target == nullptr) {
      target = m_navigator.currentSurface(state.navigation);
    }

    if (target != nullptr) {
      // We are at a surface, so we need to compute the bound state
      const auto jacobian = m_stepper.transportToBound(state.stepping, *target);
      if (!jacobian.ok()) {
        ACTS_DEBUG("Failed to transport to current surface: "
                   << jacobian.error() << ": " << jacobian.error().message());
        return jacobian.error();
      }
      auto parameters = m_stepper.boundParameters(state.stepping, *target);
      if (!parameters.ok()) {
        ACTS_DEBUG("Failed to get bound parameters at current surface: "
                   << parameters.error() << ": "
                   << parameters.error().message());
        return parameters.error();
      }
      result.endParameters = std::move(*parameters);
      if (m_stepper.hasCovariance(state.stepping)) {
        result.transportJacobian = *jacobian;
      }
    } else {
      if (!m_stepper.prepareCurvilinearState(state.stepping)) {
        ACTS_DEBUG("Failed to prepare curvilinear state.");
        return PropagatorError::Failure;
      }
      const auto jacobian = m_stepper.transportToCurvilinear(state.stepping);
      result.endParameters = m_stepper.curvilinearParameters(state.stepping);
      if (m_stepper.hasCovariance(state.stepping)) {
        result.transportJacobian = jacobian;
      }
    }
  }

  return Result<ResultType>::success(std::move(result));
}

template <typename derived_t>
Result<BoundTrackParameters>
detail::BasePropagatorHelper<derived_t>::propagateToSurface(
    const BoundTrackParameters& start, const Surface& target,
    const Options& options) const {
  using DerivedOptions = typename derived_t::template Options<>;

  DerivedOptions derivedOptions(options);

  auto res = static_cast<const derived_t*>(this)->propagate(start, target,
                                                            derivedOptions);

  if (!res.ok()) {
    return res.error();
  }

  // Without errors we can expect a valid endParameters when propagating to a
  // target surface
  assert((*res).endParameters);
  return std::move((*res).endParameters.value());
}

}  // namespace Acts
