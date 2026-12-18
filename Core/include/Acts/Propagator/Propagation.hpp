// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Propagator/PropagationStop.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"

#include <concepts>
#include <memory>
#include <optional>

namespace Acts {

/// @brief A propagation that the caller drives from surface to surface
///
/// The caller owns the loop. What an actor did becomes a statement in the
/// loop, and what an aborter did becomes a @c break:
///
/// @code
/// Propagation propagation(propagator, options);
/// if (auto res = propagation.initialize(start, &target); !res.ok()) {
///   return res.error();
/// }
/// // act on the start surface
/// while (!done) {
///   if (auto res = propagation.advanceToNextSurface(); !res.ok()) {
///     return res.error();
///   }
///   if (propagation.stopReason().has_value()) {
///     break;
///   }
///   // act on *propagation.currentSurface()
/// }
/// auto result = propagation.finalize();
/// @endcode
///
/// The propagation holds all state, including the current surface and the
/// reason of a stop. The caller may change it between two calls, e.g. with a
/// filter update.
///
/// The stop conditions of the @c DefaultActor stay inside the propagation,
/// because the path limit must limit the step size: the target surface, the
/// path limit with the loop protection, the volume constraints and the end of
/// the world.
///
/// The propagation owns its state and refers to the propagator, which must
/// outlive it.
///
/// @tparam stepper_t Type of the stepper
/// @tparam navigator_t Type of the navigator
template <StepperConcept stepper_t, NavigatorConcept navigator_t>
class Propagation {
 public:
  /// Type of the propagator
  using Propagator = Acts::Propagator<stepper_t, navigator_t>;
  /// Type of the stepper
  using Stepper = stepper_t;
  /// Type of the navigator
  using Navigator = navigator_t;
  /// Type of the propagation options
  using Options = typename Propagator::template Options<>;
  /// Type of the propagation state
  using State = typename Propagator::template State<Options>;
  /// Type of the start and end parameters
  using BoundParameters = typename stepper_t::BoundParameters;
  /// Type of the result of @ref finalize
  using ResultType = typename Propagator::ResultType;

  /// @param propagator The propagator, which must outlive the propagation
  /// @param options The propagation options
  Propagation(const Propagator& propagator, const Options& options)
      : m_propagator(&propagator), m_state(propagator.makeState(options)) {}

  /// The propagator must outlive the propagation
  Propagation(const Propagator&& propagator, const Options& options) = delete;

  /// @brief Set the start parameters and the optional target
  ///
  /// Initializes stepper and navigator and sets the path limit. The caller may
  /// act on the start surface afterwards, before the first step. The
  /// propagation keeps the start surface alive, so @p start may be a temporary.
  ///
  /// @param start The start parameters
  /// @param target The target surface, which must outlive the propagation, or
  ///        nullptr
  /// @return Failure if the stepper, navigator or path limit setup fails
  Result<void> initialize(const BoundParameters& start,
                          const Surface* target = nullptr) {
    m_startSurface = start.referenceSurface().getSharedPtr();
    m_target = target;
    m_state.actor.stopReason.reset();
    if (auto init = m_propagator->initialize(m_state, start, target);
        !init.ok()) {
      return init.error();
    }
    return m_propagator->begin(m_state);
  }

  /// @brief Check the stop conditions, then perform one step
  ///
  /// Does not step if a stop condition holds, see @ref stopReason.
  ///
  /// @return Failure if the step fails
  Result<void> advance() { return m_propagator->advance(m_state); }

  /// @brief Advance until a surface is reached or a stop condition holds
  ///
  /// Afterwards either @ref stopReason is set or @ref currentSurface is the
  /// reached surface.
  ///
  /// @return Failure if a step fails
  Result<void> advanceToNextSurface() {
    return m_propagator->advanceToNextSurface(m_state);
  }

  /// @brief Why the propagation stopped
  ///
  /// A stop is found by the call after the step that caused it, so the caller
  /// acts on every reached surface first, including the target surface. To go
  /// on after a stop or after @ref finalize, start again with @ref initialize.
  ///
  /// @return The stop condition the last call found, or nothing if the
  ///         propagation can go on, e.g. because the caller ended the loop
  std::optional<PropagationStop> stopReason() const {
    return m_state.actor.stopReason;
  }

  /// @brief Build the result at the end of the propagation
  ///
  /// Fails if a target is set and the propagation did not reach it.
  ///
  /// @param createFinalParameters Whether to transport to the target, the
  ///        current surface or a curvilinear surface for the end parameters
  /// @return The propagation result
  Result<ResultType> finalize(bool createFinalParameters = true) {
    m_state.stage = PropagatorStage::postPropagation;
    return m_propagator->makeResult(m_state, Result<void>::success(),
                                    createFinalParameters, m_target);
  }

  /// @brief Step to a stop and observe every step
  ///
  /// For callers that only observe or adjust the state, such as a material
  /// interaction or a step logger. @p afterStep is called before the first
  /// step, after every step and once more after the stop.
  ///
  /// @tparam after_step_t Callable as @c Result<void>(Propagation&)
  /// @param afterStep The observer
  /// @param createFinalParameters Passed to @ref finalize
  /// @return The propagation result
  template <std::invocable<Propagation&> after_step_t>
  Result<ResultType> run(after_step_t&& afterStep,
                         bool createFinalParameters = true) {
    auto observe = [&]() {
      Result<void> res = afterStep(*this);
      if (!res.ok()) {
        ACTS_DEBUG("Observer failed: " << res.error());
      }
      return res;
    };
    if (auto res = observe(); !res.ok()) {
      return res.error();
    }
    while (true) {
      if (auto res = advance(); !res.ok()) {
        return res.error();
      }
      if (auto res = observe(); !res.ok()) {
        return res.error();
      }
      if (stopReason().has_value()) {
        break;
      }
    }
    return finalize(createFinalParameters);
  }

  /// @return The propagator
  const Propagator& propagator() const { return *m_propagator; }
  /// @return The logger of the propagator
  const Logger& logger() const { return m_propagator->logger(); }
  /// @return The stepper
  const Stepper& stepper() const { return m_propagator->stepper(); }
  /// @return The navigator
  const Navigator& navigator() const { return m_propagator->navigator(); }

  /// @return The propagation state
  State& state() { return m_state; }
  /// @return The propagation state
  const State& state() const { return m_state; }

  /// The start surface after @ref initialize, except with the
  /// @c VoidNavigator, which starts on no surface. After a stop it is still the
  /// surface of the last step, if any, e.g. the target surface.
  ///
  /// @return The surface the navigator is on, or nullptr
  const Surface* currentSurface() const {
    return navigator().currentSurface(m_state.navigation);
  }
  /// @return The volume the navigator is in, or nullptr
  const TrackingVolume* currentVolume() const {
    return navigator().currentVolume(m_state.navigation);
  }

  /// @return The global position
  Vector3 position() const { return stepper().position(m_state.stepping); }
  /// @return The unit direction of the track
  Vector3 direction() const { return stepper().direction(m_state.stepping); }
  /// @return The momentum vector
  Vector3 momentum() const { return stepper().momentum(m_state.stepping); }
  /// @return The absolute momentum
  double absoluteMomentum() const {
    return stepper().absoluteMomentum(m_state.stepping);
  }
  /// @return The charge over momentum
  double qOverP() const { return stepper().qOverP(m_state.stepping); }
  /// @return The time
  double time() const { return stepper().time(m_state.stepping); }
  /// @return The path length of the stepper
  double pathLength() const { return stepper().pathLength(m_state.stepping); }

 private:
  const Propagator* m_propagator;
  State m_state;
  /// The navigator holds only a pointer to the start surface, and nobody else
  /// may own a curvilinear one
  std::shared_ptr<const Surface> m_startSurface;
  const Surface* m_target = nullptr;
};

}  // namespace Acts
