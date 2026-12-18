// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Propagator/PropagationStop.hpp"
#include "Acts/Propagator/PropagatorState.hpp"
#include "Acts/Propagator/detail/AbortConditions.hpp"
#include "Acts/Propagator/detail/LoopProtection.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"

#include <limits>
#include <optional>

namespace Acts {

/// @brief Actor that stops the propagation where the configuration says
///
/// The propagator runs this actor if the options give no other actor. It stops
/// the propagation
/// - at the target surface of the propagation, if there is one,
/// - at the path limit of the options, lowered by the loop protection,
/// - outside the volumes that the options allow,
/// - at the end of the world, unless the options switch this off.
///
/// An actor of your own replaces this actor. To keep these conditions and act
/// during the propagation, drive a @c Propagation instead.
struct DefaultActor {
  /// State of the actor
  struct State {
    /// Signed path limit, set at the start of the propagation
    double pathLimit = std::numeric_limits<double>::max();

    /// Why the propagation stopped, if it did. Only set if the caller drives
    /// the propagation, see @c Propagation.
    std::optional<PropagationStop> stopReason;
  };

  /// Set the path limit at the start of the propagation
  ///
  /// @param [in,out] state The propagation state
  /// @param [in] stepper Stepper used for the propagation
  /// @param [in] navigator Navigator used for the propagation
  /// @param [in,out] actorState The state of this actor, which is
  ///        @c state.actor only if the actor is not part of an @c ActorList
  /// @param [in] logger A logger instance
  /// @return Always success
  template <typename propagator_state_t, typename stepper_t,
            typename navigator_t>
  Result<void> act(propagator_state_t& state, const stepper_t& stepper,
                   const navigator_t& navigator, State& actorState,
                   const Logger& logger) const {
    static_cast<void>(navigator);
    if (state.stage == PropagatorStage::prePropagation) {
      actorState.pathLimit = state.options.pathLimit;
      detail::setupLoopProtection(state, stepper, actorState.pathLimit, false,
                                  logger);
    }
    return Result<void>::success();
  }

  /// Find the stop condition that holds
  ///
  /// The conditions are checked in the order of @ref PropagationStop. The path
  /// limit check constrains the next step to the remaining distance.
  ///
  /// @param [in,out] state The propagation state
  /// @param [in] stepper Stepper used for the propagation
  /// @param [in] navigator Navigator used for the propagation
  /// @param [in] actorState The state of this actor
  /// @param [in] logger A logger instance
  /// @return The stop condition that holds, if any
  template <typename propagator_state_t, typename stepper_t,
            typename navigator_t>
  std::optional<PropagationStop> stopCondition(propagator_state_t& state,
                                               const stepper_t& stepper,
                                               const navigator_t& navigator,
                                               const State& actorState,
                                               const Logger& logger) const {
    if (state.options.stopAtEndOfWorld &&
        detail::endOfWorldReached(state, navigator)) {
      return PropagationStop::endOfWorld;
    }
    if (detail::volumeConstraintReached(state, navigator, logger)) {
      return PropagationStop::volumeConstraint;
    }
    if (detail::surfaceReached(state, navigator,
                               navigator.targetSurface(state.navigation),
                               logger)) {
      return PropagationStop::target;
    }
    if (detail::pathLimitReached(state, stepper, actorState.pathLimit,
                                 logger)) {
      return PropagationStop::pathLimit;
    }
    return std::nullopt;
  }

  /// Check the abort conditions
  ///
  /// @param [in,out] state The propagation state
  /// @param [in] stepper Stepper used for the propagation
  /// @param [in] navigator Navigator used for the propagation
  /// @param [in] actorState The state of this actor, which is @c state.actor
  ///        only if the actor is not part of an @c ActorList
  /// @param [in] logger A logger instance
  /// @return True if the propagation should stop
  template <typename propagator_state_t, typename stepper_t,
            typename navigator_t>
  bool checkAbort(propagator_state_t& state, const stepper_t& stepper,
                  const navigator_t& navigator, const State& actorState,
                  const Logger& logger) const {
    return stopCondition(state, stepper, navigator, actorState, logger)
        .has_value();
  }
};

}  // namespace Acts
