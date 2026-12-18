// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Propagator/Propagation.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"
#include "ActsFatras/EventData/Particle.hpp"
#include "ActsFatras/Kernel/SingleParticleSimulationResult.hpp"
#include "ActsFatras/Kernel/detail/SimulationActor.hpp"

#include <algorithm>
#include <cassert>
#include <memory>

namespace ActsFatras {

/// Single particle simulation with fixed propagator, interactions, and decay.
///
/// @tparam generator_t random number generator
/// @tparam interactions_t interaction list
/// @tparam hit_surface_selector_t selector for hit surfaces
/// @tparam decay_t decay module
template <typename propagator_t, typename interactions_t,
          typename hit_surface_selector_t, typename decay_t>
struct SingleParticleSimulation {
  /// How and within which geometry to propagate the particle.
  propagator_t propagator;
  /// Absolute maximum step size
  double maxStepSize = std::numeric_limits<double>::max();
  /// Absolute maximum path length
  double pathLimit = std::numeric_limits<double>::max();
  /// Decay module.
  decay_t decay;
  /// Interaction list containing the simulated interactions.
  interactions_t interactions;
  /// Selector for surfaces that should generate hits.
  hit_surface_selector_t selectHitSurface;
  /// Logger for debug output.
  std::unique_ptr<const Acts::Logger> logger;

  /// Alternatively construct the simulator with an external logger.
  /// @param propagator_ Propagator to use for particle simulation
  /// @param _logger Logger instance for debug output
  SingleParticleSimulation(propagator_t &&propagator_,
                           std::unique_ptr<const Acts::Logger> _logger)
      : propagator(propagator_), logger(std::move(_logger)) {}

  /// Simulate a single particle without secondaries.
  ///
  /// @tparam generator_t is the type of the random number generator
  ///
  /// @param geoCtx is the geometry context to access surface geometries
  /// @param magCtx is the magnetic field context to access field values
  /// @param generator is the random number generator
  /// @param particle is the initial particle state
  /// @returns Simulated particle state, hits, and generated particles.
  template <typename generator_t>
  Acts::Result<SingleParticleSimulationResult> simulate(
      const Acts::GeometryContext &geoCtx,
      const Acts::MagneticFieldContext &magCtx, generator_t &generator,
      const Particle &particle) const {
    using Simulator =
        detail::SimulationActor<generator_t, decay_t, interactions_t,
                                hit_surface_selector_t>;
    using Propagation = Acts::Propagation<typename propagator_t::Stepper,
                                          typename propagator_t::Navigator>;

    // Construct per-call options.
    typename Propagation::Options options(geoCtx, magCtx);
    options.stepping.maxStepSize = maxStepSize;
    options.pathLimit = pathLimit;

    Simulator simulator;
    simulator.generator = &generator;
    simulator.decay = decay;
    simulator.interactions = interactions;
    simulator.selectHitSurface = selectHitSurface;
    simulator.initialParticle = particle;

    Propagation propagation(propagator, options);
    auto init =
        particle.hasReferenceSurface()
            ? propagation.initialize(particle.boundParameters(geoCtx).value())
            : propagation.initialize(particle.curvilinearParameters());
    if (!init.ok()) {
      return init.error();
    }

    auto &state = propagation.state();
    const auto &stepper = propagation.stepper();
    const auto &navigator = propagation.navigator();
    SingleParticleSimulationResult result;
    simulator.start(state, stepper, navigator, result);

    // The particle is simulated after every step, until it is not alive
    while (result.isAlive) {
      if (auto advanced = propagation.advance(); !advanced.ok()) {
        return advanced.error();
      }
      if (propagation.stopReason().has_value()) {
        simulator.finish(state, stepper, navigator, result);
        break;
      }
      simulator.afterStep(state, stepper, navigator, result);
    }

    if (auto end = propagation.finalize(); !end.ok()) {
      return end.error();
    }
    return result;
  }
};

}  // namespace ActsFatras
