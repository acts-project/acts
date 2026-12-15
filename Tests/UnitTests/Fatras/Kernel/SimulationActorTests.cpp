// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/PdgParticle.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/TrackingVolume.hpp"
#include "Acts/Material/HomogeneousSurfaceMaterial.hpp"
#include "Acts/Material/Material.hpp"
#include "Acts/Material/MaterialSlab.hpp"
#include "Acts/Propagator/ConstrainedStep.hpp"
#include "Acts/Surfaces/CurvilinearSurface.hpp"
#include "Acts/Surfaces/PlaneSurface.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsFatras/EventData/Barcode.hpp"
#include "ActsFatras/EventData/GenerationProcess.hpp"
#include "ActsFatras/EventData/Particle.hpp"
#include "ActsFatras/Kernel/detail/SimulationActor.hpp"
#include "ActsFatras/Selectors/SurfaceSelectors.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"
#include "ActsTests/CommonHelpers/PredefinedMaterials.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <random>
#include <utility>
#include <vector>

using namespace Acts;
using namespace Acts::UnitLiterals;
using namespace ActsFatras;

namespace ActsTests {

constexpr auto tol = 4 * std::numeric_limits<double>::epsilon();
constexpr auto inf = std::numeric_limits<double>::infinity();

struct MockDecay {
  double properTimeLimit = inf;

  template <typename generator_t>
  constexpr double generateProperTimeLimit(generator_t & /*generator*/,
                                           const Particle &particle) const {
    return particle.properTime() + properTimeLimit;
  }
  template <typename generator_t>
  constexpr std::array<Particle, 0> run(generator_t & /*generator*/,
                                        const Particle & /*particle*/) const {
    return {};
  }
};

struct MockInteractionList {
  struct Selection {
    double x0Limit = std::numeric_limits<double>::infinity();
    double l0Limit = std::numeric_limits<double>::infinity();
    std::size_t x0Process = std::numeric_limits<std::size_t>::max();
    std::size_t l0Process = std::numeric_limits<std::size_t>::max();
  };

  double energyLoss = 0;
  Selection selection;

  template <typename generator_t>
  bool runContinuous(generator_t & /*generator*/, const MaterialSlab & /*slab*/,
                     Particle &particle,
                     std::vector<Particle> &generated) const {
    generated.push_back(particle);
    particle.loseEnergy(energyLoss);
    // break if particle is not alive anymore
    return !particle.isAlive();
  }

  template <typename generator_t>
  Selection armPointLike(generator_t & /*generator*/,
                         const Particle & /*particle*/) const {
    return selection;
  }

  template <typename generator_t>
  bool runPointLike(generator_t & /*generator*/, std::size_t /*processIndex*/,
                    Particle & /*particle*/,
                    std::vector<Particle> & /*generated*/) const {
    return false;
  }
};

struct MockStepperState {
  Vector3 pos = Vector3::Zero();
  double time = 0;
  Vector3 dir = Vector3::Zero();
  double p = 0;
};

struct MockStepper {
  using State = MockStepperState;

  auto position(const State &state) const { return state.pos; }
  auto time(const State &state) const { return state.time; }
  auto direction(const State &state) const { return state.dir; }
  auto absoluteMomentum(const State &state) const { return state.p; }
  void update(State &state, const Vector3 &pos, const Vector3 &dir, double qop,
              double time) {
    state.pos = pos;
    state.time = time;
    state.dir = dir;
    state.p = 1 / qop;
  }
  void updateStepSize(State & /*state*/, double /*stepSize*/,
                      ConstrainedStep::Type /*stype*/) const {}
  void releaseStepSize(State & /*state*/,
                       ConstrainedStep::Type /*stype*/) const {}
};

struct MockNavigatorState {
  Surface *startSurface = nullptr;
  Surface *currentSurface = nullptr;
};

struct MockNavigator {
  const Surface *startSurface(const MockNavigatorState &state) const {
    return state.startSurface;
  }

  const Surface *currentSurface(const MockNavigatorState &state) const {
    return state.currentSurface;
  }

  const TrackingVolume *currentVolume(
      const MockNavigatorState & /*state*/) const {
    return nullptr;
  }

  bool endOfWorldReached(const MockNavigatorState & /*state*/) const {
    return false;
  }
};

struct MockPropagatorState {
  MockNavigatorState navigation;
  MockStepperState stepping;
  GeometryContext geoContext = GeometryContext::dangerouslyDefaultConstruct();
  PropagatorStage stage = PropagatorStage::invalid;

  struct {
    std::vector<std::uint32_t> constrainToVolumeIds;
  } options;
};

template <typename SurfaceSelector>
struct Fixture {
  using Generator = std::ranlux48;
  using Actor = typename ActsFatras::detail::SimulationActor<
      Generator, MockDecay, MockInteractionList, SurfaceSelector>;
  using Result = typename Actor::State;

  // reference information for initial particle
  Barcode pid = Barcode().withVertexPrimary(12u).withParticle(3u);
  GenerationProcess proc = GenerationProcess::eUndefined;
  PdgParticle pdg = PdgParticle::eProton;
  double q = 1_e;
  double m = 1_GeV;
  double p = 1_GeV;
  double e;
  Generator generator;
  std::shared_ptr<Surface> surface;
  Actor actor;
  Result result;
  MockPropagatorState state;
  MockStepper stepper;
  MockNavigator navigator;

  Fixture(double energyLoss, std::shared_ptr<Surface> surface_)
      : e(std::hypot(m, p)), generator(42), surface(std::move(surface_)) {
    const auto particle = Particle(pid, pdg, q, m)
                              .setProcess(proc)
                              .setPosition4(1_mm, 2_mm, 3_mm, 4_ns)
                              .setDirection(1, 0, 0)
                              .setAbsoluteMomentum(p);
    actor.generator = &generator;
    actor.interactions.energyLoss = energyLoss;
    actor.initialParticle = particle;
    state.stage = PropagatorStage::postStep;
    state.navigation.currentSurface = surface.get();
    state.stepping.pos = particle.position();
    state.stepping.time = particle.time();
    state.stepping.dir = particle.direction();
    state.stepping.p = particle.absoluteMomentum();
  }
};

// make a surface without material.
std::shared_ptr<Surface> makeEmptySurface() {
  std::shared_ptr<PlaneSurface> surface =
      CurvilinearSurface(Vector3(1, 2, 3), Vector3(1, 0, 0)).planeSurface();
  return surface;
}

// make a surface with 1% X0/L0 material.
std::shared_ptr<Surface> makeMaterialSurface() {
  auto surface = makeEmptySurface();
  auto slab = makeUnitSlab();
  surface->assignSurfaceMaterial(
      std::make_shared<HomogeneousSurfaceMaterial>(slab));
  return surface;
}

// make a surface with 0.5 X0 and 0.25 L0 material.
std::shared_ptr<Surface> makeAsymmetricMaterialSurface() {
  auto surface = makeEmptySurface();
  const MaterialSlab slab(
      Material::fromMolarDensity(2_mm, 4_mm, 1., 1., 1_mol / 1_cm3), 1_mm);
  surface->assignSurfaceMaterial(
      std::make_shared<HomogeneousSurfaceMaterial>(slab));
  return surface;
}

BOOST_AUTO_TEST_SUITE(KernelSuite)

BOOST_AUTO_TEST_CASE(HitsOnEmptySurface) {
  Fixture<EverySurface> f(125_MeV, makeEmptySurface());

  // input reference check
  BOOST_CHECK_EQUAL(f.actor.initialParticle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.mass(), f.m);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.absoluteMomentum(), f.p);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.energy(), f.e);

  // call.actor: pre propagation
  f.state.stage = PropagatorStage::prePropagation;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());

  // call.actor: surface selection -> one hit, no material -> no secondary
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e, tol);
  BOOST_CHECK_EQUAL(f.result.generatedParticles.size(), 0u);
  BOOST_CHECK_EQUAL(f.result.hits.size(), 1u);
  BOOST_CHECK_EQUAL(f.result.hits[0].index(), 0u);
  // proper time must be non-NaN, but is zero since no time has passed
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0);
  // empty surfaces adds no material
  BOOST_CHECK_EQUAL(f.result.particle.pathInX0(), 0);
  BOOST_CHECK_EQUAL(f.result.particle.pathInL0(), 0);
  // no processes are configured, so none can be selected
  BOOST_CHECK_EQUAL(f.result.x0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.x0Process,
                    std::numeric_limits<std::size_t>::max());
  BOOST_CHECK_EQUAL(f.result.l0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.l0Process,
                    std::numeric_limits<std::size_t>::max());
  // check consistency between particle and stepper state
  BOOST_CHECK_EQUAL(f.state.stepping.pos, f.result.particle.position());
  BOOST_CHECK_EQUAL(f.state.stepping.time, f.result.particle.time());
  BOOST_CHECK_EQUAL(f.state.stepping.dir, f.result.particle.direction());
  BOOST_CHECK_EQUAL(f.state.stepping.p, f.result.particle.absoluteMomentum());

  // call.actor again: one more hit, still no secondary
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e, tol);
  BOOST_CHECK_EQUAL(f.result.generatedParticles.size(), 0u);
  BOOST_CHECK_EQUAL(f.result.hits.size(), 2u);
  BOOST_CHECK_EQUAL(f.result.hits[0].index(), 0u);
  BOOST_CHECK_EQUAL(f.result.hits[1].index(), 1u);
  // proper time must be non-NaN, but is zero since no time
  // has passed
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0);
  // empty surfaces adds no material
  BOOST_CHECK_EQUAL(f.result.particle.pathInX0(), 0);
  BOOST_CHECK_EQUAL(f.result.particle.pathInL0(), 0);
  // no processes are configured, so none can be selected
  BOOST_CHECK_EQUAL(f.result.x0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.x0Process,
                    std::numeric_limits<std::size_t>::max());
  BOOST_CHECK_EQUAL(f.result.l0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.l0Process,
                    std::numeric_limits<std::size_t>::max());
  // check consistency between particle and stepper state
  BOOST_CHECK_EQUAL(f.state.stepping.pos, f.result.particle.position());
  BOOST_CHECK_EQUAL(f.state.stepping.time, f.result.particle.time());
  BOOST_CHECK_EQUAL(f.state.stepping.dir, f.result.particle.direction());
  BOOST_CHECK_EQUAL(f.state.stepping.p, f.result.particle.absoluteMomentum());

  // particle identity should be the same as the initial input
  BOOST_CHECK_EQUAL(f.result.particle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.result.particle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.result.particle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.result.particle.charge(), f.q);
  BOOST_CHECK_EQUAL(f.result.particle.mass(), f.m);
}

BOOST_AUTO_TEST_CASE(HitsOnMaterialSurface) {
  Fixture<EverySurface> f(125_MeV, makeMaterialSurface());

  // input reference check
  BOOST_CHECK_EQUAL(f.actor.initialParticle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.mass(), f.m);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.absoluteMomentum(), f.p);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.energy(), f.e);

  // call.actor: pre propagation
  f.state.stage = PropagatorStage::prePropagation;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());

  // call.actor: surface selection -> one hit, material -> one secondary
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e - 125_MeV, tol);
  BOOST_CHECK_EQUAL(f.result.generatedParticles.size(), 1u);
  BOOST_CHECK_EQUAL(f.result.hits.size(), 1u);
  BOOST_CHECK_EQUAL(f.result.hits[0].index(), 0u);
  // proper time must be non-NaN, but is zero since no time
  // has passed
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0);
  // test material is a unit slab
  BOOST_CHECK_EQUAL(f.result.particle.pathInX0(), 1);
  BOOST_CHECK_EQUAL(f.result.particle.pathInL0(), 1);
  // no processes are configured, so none can be selected
  BOOST_CHECK_EQUAL(f.result.x0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.x0Process,
                    std::numeric_limits<std::size_t>::max());
  BOOST_CHECK_EQUAL(f.result.l0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.l0Process,
                    std::numeric_limits<std::size_t>::max());
  // check consistency between particle and stepper state
  BOOST_CHECK_EQUAL(f.state.stepping.pos, f.result.particle.position());
  BOOST_CHECK_EQUAL(f.state.stepping.time, f.result.particle.time());
  BOOST_CHECK_EQUAL(f.state.stepping.dir, f.result.particle.direction());
  CHECK_CLOSE_REL(f.state.stepping.p, f.result.particle.absoluteMomentum(),
                  tol);

  // call.actor again: one more hit, one more secondary
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e - 250_MeV, tol);
  BOOST_CHECK_EQUAL(f.result.generatedParticles.size(), 2u);
  BOOST_CHECK_EQUAL(f.result.hits.size(), 2u);
  BOOST_CHECK_EQUAL(f.result.hits[0].index(), 0u);
  BOOST_CHECK_EQUAL(f.result.hits[1].index(), 1u);
  // proper time must be non-NaN, but is zero since no time
  // has passed
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0);
  // test material is a unit slab that was passed twice
  BOOST_CHECK_EQUAL(f.result.particle.pathInX0(), 2);
  BOOST_CHECK_EQUAL(f.result.particle.pathInL0(), 2);
  // no processes are configured, so none can be selected
  BOOST_CHECK_EQUAL(f.result.x0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.x0Process,
                    std::numeric_limits<std::size_t>::max());
  BOOST_CHECK_EQUAL(f.result.l0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.l0Process,
                    std::numeric_limits<std::size_t>::max());
  // check consistency between particle and stepper state
  BOOST_CHECK_EQUAL(f.state.stepping.pos, f.result.particle.position());
  BOOST_CHECK_EQUAL(f.state.stepping.time, f.result.particle.time());
  BOOST_CHECK_EQUAL(f.state.stepping.dir, f.result.particle.direction());
  BOOST_CHECK_EQUAL(f.state.stepping.p, f.result.particle.absoluteMomentum());

  // particle identity should be the same as the initial input
  BOOST_CHECK_EQUAL(f.result.particle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.result.particle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.result.particle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.result.particle.charge(), f.q);
  BOOST_CHECK_EQUAL(f.result.particle.mass(), f.m);
}

BOOST_AUTO_TEST_CASE(NoHitsEmptySurface) {
  Fixture<NoSurface> f(125_MeV, makeEmptySurface());

  // input reference check
  BOOST_CHECK_EQUAL(f.actor.initialParticle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.mass(), f.m);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.absoluteMomentum(), f.p);
  BOOST_CHECK_EQUAL(f.actor.initialParticle.energy(), f.e);

  // call.actor: pre propagation
  f.state.stage = PropagatorStage::prePropagation;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());

  // call.actor: no surface sel. -> no hit, no material -> no secondary
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e, tol);
  BOOST_CHECK_EQUAL(f.result.generatedParticles.size(), 0u);
  BOOST_CHECK_EQUAL(f.result.hits.size(), 0u);
  // proper time must be non-NaN, but is zero since no time
  // has passed
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0);
  // empty surfaces adds no material
  BOOST_CHECK_EQUAL(f.result.particle.pathInX0(), 0);
  BOOST_CHECK_EQUAL(f.result.particle.pathInL0(), 0);
  // no processes are configured, so none can be selected
  BOOST_CHECK_EQUAL(f.result.x0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.x0Process,
                    std::numeric_limits<std::size_t>::max());
  BOOST_CHECK_EQUAL(f.result.l0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.l0Process,
                    std::numeric_limits<std::size_t>::max());
  // check consistency between particle and stepper state
  BOOST_CHECK_EQUAL(f.state.stepping.pos, f.result.particle.position());
  BOOST_CHECK_EQUAL(f.state.stepping.time, f.result.particle.time());
  BOOST_CHECK_EQUAL(f.state.stepping.dir, f.result.particle.direction());
  BOOST_CHECK_EQUAL(f.state.stepping.p, f.result.particle.absoluteMomentum());

  // call.actor again: no hit, still no secondary
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e, tol);
  BOOST_CHECK_EQUAL(f.result.generatedParticles.size(), 0u);
  BOOST_CHECK_EQUAL(f.result.hits.size(), 0u);
  // proper time must be non-NaN, but is zero since no time
  // has passed
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0);
  // empty surfaces adds no material
  BOOST_CHECK_EQUAL(f.result.particle.pathInX0(), 0);
  BOOST_CHECK_EQUAL(f.result.particle.pathInL0(), 0);
  // no processes are configured, so none can be selected
  BOOST_CHECK_EQUAL(f.result.x0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.x0Process,
                    std::numeric_limits<std::size_t>::max());
  BOOST_CHECK_EQUAL(f.result.l0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.l0Process,
                    std::numeric_limits<std::size_t>::max());
  // check consistency between particle and stepper state
  BOOST_CHECK_EQUAL(f.state.stepping.pos, f.result.particle.position());
  BOOST_CHECK_EQUAL(f.state.stepping.time, f.result.particle.time());
  BOOST_CHECK_EQUAL(f.state.stepping.dir, f.result.particle.direction());
  BOOST_CHECK_EQUAL(f.state.stepping.p, f.result.particle.absoluteMomentum());

  // particle identity should be the same as the initial input
  BOOST_CHECK_EQUAL(f.result.particle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.result.particle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.result.particle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.result.particle.charge(), f.q);
  BOOST_CHECK_EQUAL(f.result.particle.mass(), f.m);
}

BOOST_AUTO_TEST_CASE(NoHitsMaterialSurface) {
  Fixture<NoSurface> f(125_MeV, makeMaterialSurface());

  // call.actor: pre propagation
  f.state.stage = PropagatorStage::prePropagation;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());

  // call.actor: no surface sel. -> no hit, material -> one secondary
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e - 125_MeV, tol);
  BOOST_CHECK_EQUAL(f.result.generatedParticles.size(), 1u);
  BOOST_CHECK_EQUAL(f.result.hits.size(), 0u);
  // proper time must be non-NaN, but is zero since no time
  // has passed
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0);
  // test material is a unit slab
  BOOST_CHECK_EQUAL(f.result.particle.pathInX0(), 1);
  BOOST_CHECK_EQUAL(f.result.particle.pathInL0(), 1);
  // no processes are configured, so none can be selected
  BOOST_CHECK_EQUAL(f.result.x0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.x0Process,
                    std::numeric_limits<std::size_t>::max());
  BOOST_CHECK_EQUAL(f.result.l0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.l0Process,
                    std::numeric_limits<std::size_t>::max());
  // check consistency between particle and stepper state
  BOOST_CHECK_EQUAL(f.state.stepping.pos, f.result.particle.position());
  BOOST_CHECK_EQUAL(f.state.stepping.time, f.result.particle.time());
  BOOST_CHECK_EQUAL(f.state.stepping.dir, f.result.particle.direction());
  CHECK_CLOSE_REL(f.state.stepping.p, f.result.particle.absoluteMomentum(),
                  tol);

  // call.actor again: still no hit, one more secondary
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e - 250_MeV, tol);
  BOOST_CHECK_EQUAL(f.result.generatedParticles.size(), 2u);
  BOOST_CHECK_EQUAL(f.result.hits.size(), 0u);
  // proper time must be non-NaN, but is zero since no time
  // has passed
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0);
  // test material is a unit slab that was passed twice
  BOOST_CHECK_EQUAL(f.result.particle.pathInX0(), 2);
  BOOST_CHECK_EQUAL(f.result.particle.pathInL0(), 2);
  // no processes are configured, so none can be selected
  BOOST_CHECK_EQUAL(f.result.x0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.x0Process,
                    std::numeric_limits<std::size_t>::max());
  BOOST_CHECK_EQUAL(f.result.l0Limit, inf);
  BOOST_CHECK_EQUAL(f.result.l0Process,
                    std::numeric_limits<std::size_t>::max());
  // check consistency between particle and stepper state
  BOOST_CHECK_EQUAL(f.state.stepping.pos, f.result.particle.position());
  BOOST_CHECK_EQUAL(f.state.stepping.time, f.result.particle.time());
  BOOST_CHECK_EQUAL(f.state.stepping.dir, f.result.particle.direction());
  BOOST_CHECK_EQUAL(f.state.stepping.p, f.result.particle.absoluteMomentum());

  // particle identity should be the same as the initial input
  BOOST_CHECK_EQUAL(f.result.particle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.result.particle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.result.particle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.result.particle.charge(), f.q);
  BOOST_CHECK_EQUAL(f.result.particle.mass(), f.m);
}

BOOST_AUTO_TEST_CASE(AccumulatedMaterial) {
  Fixture<NoSurface> f(0, makeAsymmetricMaterialSurface());

  f.state.stage = PropagatorStage::prePropagation;
  BOOST_REQUIRE(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());

  f.state.stage = PropagatorStage::postStep;
  for (int i = 1; i <= 3; ++i) {
    BOOST_REQUIRE(
        f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
            .ok());
    // X0 and L0 must accumulate independently
    CHECK_CLOSE_REL(f.result.particle.pathInX0(), i * 0.5, 1e-6);
    CHECK_CLOSE_REL(f.result.particle.pathInL0(), i * 0.25, 1e-6);
  }
}

BOOST_AUTO_TEST_CASE(RearmPointLikeInteraction) {
  Fixture<NoSurface> f(0, makeAsymmetricMaterialSurface());
  f.actor.interactions.selection.x0Limit = 10;
  f.actor.interactions.selection.l0Limit = 0.375;

  f.state.stage = PropagatorStage::prePropagation;
  BOOST_REQUIRE(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());

  // first surface: the limit is not reached
  f.state.stage = PropagatorStage::postStep;
  BOOST_REQUIRE(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  CHECK_CLOSE_REL(f.result.x0Limit, 10, 1e-6);
  CHECK_CLOSE_REL(f.result.l0Limit, 0.375, 1e-6);

  // second surface: interaction occurs within the slab. the new limits start
  // from the material that was passed so far.
  BOOST_REQUIRE(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  CHECK_CLOSE_REL(f.result.particle.pathInX0(), 1, 1e-6);
  CHECK_CLOSE_REL(f.result.particle.pathInL0(), 0.5, 1e-6);
  CHECK_CLOSE_REL(f.result.x0Limit, 1 + 10, 1e-6);
  CHECK_CLOSE_REL(f.result.l0Limit, 0.5 + 0.375, 1e-6);
}

BOOST_AUTO_TEST_CASE(Decay) {
  // configure no energy loss for the decay tests
  Fixture<NoSurface> f(0_GeV, makeEmptySurface());

  // inverse Lorentz factor for proper time dilation: 1/gamma = m/E
  const auto gammaInv = f.m / f.e;

  // call.actor: pre propagation
  f.state.stage = PropagatorStage::prePropagation;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());

  // first step w/ defaults leaves particle alive
  f.state.stage = PropagatorStage::postStep;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  BOOST_CHECK_EQUAL(f.result.particle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.result.particle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.result.particle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.result.particle.charge(), f.q);
  BOOST_CHECK_EQUAL(f.result.particle.mass(), f.m);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e, tol);
  BOOST_CHECK_EQUAL(f.result.particle.properTime(), 0_ns);

  // second step w/ defaults increases proper time
  f.state.stage = PropagatorStage::postStep;
  f.state.stepping.time += 1_ns;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(f.result.isAlive);
  BOOST_CHECK_EQUAL(f.result.particle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.result.particle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.result.particle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.result.particle.charge(), f.q);
  BOOST_CHECK_EQUAL(f.result.particle.mass(), f.m);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e, tol);
  CHECK_CLOSE_REL(f.result.particle.properTime(), gammaInv * 1_ns, tol);

  // third step w/ proper time limit decays the particle
  f.state.stage = PropagatorStage::postStep;
  f.state.stepping.time += 1_ns;
  f.result.properTimeLimit = f.result.particle.properTime() + gammaInv * 0.5_ns;
  BOOST_CHECK(
      f.actor.act(f.state, f.stepper, f.navigator, f.result, getDummyLogger())
          .ok());
  BOOST_CHECK(!f.result.isAlive);
  BOOST_CHECK_EQUAL(f.result.particle.particleId(), f.pid);
  BOOST_CHECK_EQUAL(f.result.particle.process(), f.proc);
  BOOST_CHECK_EQUAL(f.result.particle.pdg(), f.pdg);
  BOOST_CHECK_EQUAL(f.result.particle.charge(), f.q);
  BOOST_CHECK_EQUAL(f.result.particle.mass(), f.m);
  CHECK_CLOSE_REL(f.result.particle.energy(), f.e, tol);
  CHECK_CLOSE_REL(f.result.particle.properTime(), gammaInv * 2_ns, tol);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
