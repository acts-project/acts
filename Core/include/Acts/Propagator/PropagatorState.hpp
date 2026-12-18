// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Propagator/ActorConcepts.hpp"
#include "Acts/Propagator/NavigationTarget.hpp"

#include <functional>

namespace Acts {

/// @brief Different stages during propagation
enum class PropagatorStage {
  invalid,          ///< Invalid stage
  prePropagation,   ///< Before the propagation
  postPropagation,  ///< After the propagation
  preStep,          ///< Before a step
  postStep,         ///< After a step
};

/// @brief private Propagator state for navigation and debugging
///
/// @tparam propagator_options_t Type of the Objections object
///
/// This struct holds the common state information for propagating
/// which is independent of the actual stepper implementation.
template <typename propagator_options_t, typename stepper_state_t,
          typename navigator_state_t>
struct PropagatorState {
  /// Type alias for propagator options
  using options_type = propagator_options_t;
  /// Type alias for stepper state
  using stepper_state_type = stepper_state_t;
  /// Type alias for navigator state
  using navigator_state_type = navigator_state_t;

  /// Create the propagator state from the options
  ///
  /// @tparam propagator_options_t the type of the propagator options
  ///
  /// @param topts The options handed over by the propagate call
  /// @param steppingIn Stepper state instance to begin with
  /// @param navigationIn Navigator state instance to begin with
  PropagatorState(const propagator_options_t& topts, stepper_state_t steppingIn,
                  navigator_state_t navigationIn)
      : geoContext(topts.geoContext),
        options(topts),
        stepping{std::move(steppingIn)},
        navigation{std::move(navigationIn)} {}

  /// Context object for the geometry
  std::reference_wrapper<const GeometryContext> geoContext;

  /// These are the options - provided for each propagation step
  propagator_options_t options;

  /// Propagation stage
  PropagatorStage stage = PropagatorStage::invalid;

  /// The position of the propagation
  Vector3 position = Vector3::Zero();

  /// The direction of the propagation
  Vector3 direction = Vector3::Zero();

  /// Global geometric curvature last prepared for navigation, in inverse length
  /// units. Refreshed before navigation calls, including after actor updates.
  /// Unchanged by reversing the propagation direction.
  Vector3 curvature = Vector3::Zero();

  /// Stepper state - internal state of the Stepper
  stepper_state_t stepping;

  /// Navigation state - internal state of the Navigator
  navigator_state_t navigation;

  /// Target of the next step, chosen by the propagator before the step
  NavigationTarget nextTarget = NavigationTarget::None();

  /// State of the actor of the propagation
  ActorStateType<typename propagator_options_t::actor_type> actor;

  /// Number of propagation steps that were carried out
  std::size_t steps = 0;

  /// Signed distance over which the parameters were propagated
  double pathLength = 0.;
};

}  // namespace Acts
