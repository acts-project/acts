// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Propagator/SympyStepper.hpp"

#include "Acts/Material/IVolumeMaterial.hpp"
#include "Acts/Propagator/EigenStepperError.hpp"
#include "Acts/Propagator/detail/CovarianceEngine.hpp"
#include "Acts/Propagator/detail/SympyBoundToFreeScaling.hpp"
#include "Acts/Propagator/detail/SympyCovarianceEngine.hpp"
#include "Acts/Propagator/detail/SympyJacobianEngine.hpp"
#include "Acts/Surfaces/BoundaryTolerance.hpp"
#include "Acts/Surfaces/SurfaceError.hpp"

#include <cmath>
#include <span>

#include "detail/SympyStepperStep.hpp"

namespace Acts {

namespace {
/// The q/p column of the bound-to-free jacobian that the sympy kernel keeps
/// scaled by q/p, see SympyBoundToFreeScaling.hpp.
using ScaledBoundToFreeColumn = Vector<eFreeQOverP>;
}  // namespace

SympyStepper::SympyStepper(std::shared_ptr<const MagneticFieldProvider> bField)
    : m_bField(std::move(bField)) {}

SympyStepper::SympyStepper(const Config& config) : m_bField(config.bField) {}

SympyStepper::State SympyStepper::makeState(const Options& options) const {
  State state{options, m_bField->makeCache(options.magFieldContext)};
  return state;
}

void SympyStepper::initialize(State& state, const BoundParameters& par) const {
  return initialize(state, par.parameters(), par.covariance(),
                    par.particleHypothesis(), par.referenceSurface());
}

void SympyStepper::initialize(State& state, const BoundVector& boundParams,
                              const std::optional<BoundMatrix>& cov,
                              const ParticleHypothesis& particleHypothesis,
                              const Surface& surface) const {
  FreeVector freeParams = transformBoundToFreeParameters(
      surface, state.options.geoContext, boundParams);

  state.particleHypothesis = particleHypothesis;

  state.pathAccumulated = 0;
  state.nSteps = 0;
  state.stepSize = ConstrainedStep();
  state.stepSize.setAccuracy(state.options.initialStepSize);
  state.stepSize.setUser(state.options.maxStepSize);
  state.previousStepSize = 0;
  state.statistics = StepperStatistics();

  state.anchorParametrization =
      surface.boundParametrization(state.options.geoContext);
  state.pars = freeParams;
  state.field.reset();
  state.dtds = detail::sympyDtds(state);

  // Init the jacobian matrix if needed
  state.cov = cov;
  if (state.cov.has_value()) {
    state.jacToGlobal = surface.boundToFreeJacobian(
        state.options.geoContext, freeParams.segment<3>(eFreePos0),
        freeParams.segment<3>(eFreeDir0));
    detail::sympy::toScaledBoundToFree(state.jacToGlobal,
                                       freeParams[eFreeQOverP]);
    state.derivative = FreeVector::Zero();
  }
}

Result<SympyStepper::BoundParameters> SympyStepper::boundParameters(
    const State& state, const Surface& surface) const {
  return detail::boundParameters(state.options.geoContext, surface, state.pars,
                                 state.cov, state.particleHypothesis);
}

bool SympyStepper::prepareCurvilinearState(State& state) const {
  // TODO implement like in EigenStepper
  static_cast<void>(state);
  return true;
}

SympyStepper::BoundParameters SympyStepper::curvilinearParameters(
    const State& state) const {
  return detail::curvilinearParameters(state.pars, state.cov,
                                       state.particleHypothesis,
                                       state.anchorParametrization);
}

void SympyStepper::update(State& state, const FreeVector& freeParams,
                          const BoundVector& /*boundParams*/,
                          const Covariance& covariance,
                          const Surface& surface) const {
  state.anchorParametrization =
      surface.boundParametrization(state.options.geoContext);
  state.pars = freeParams;
  state.field.reset();
  state.dtds = detail::sympyDtds(state);
  if (state.cov.has_value()) {
    state.cov = covariance;
    state.jacToGlobal = surface.boundToFreeJacobian(
        state.options.geoContext, freeParams.template segment<3>(eFreePos0),
        freeParams.template segment<3>(eFreeDir0));
    detail::sympy::toScaledBoundToFree(state.jacToGlobal,
                                       freeParams[eFreeQOverP]);
    state.derivative = FreeVector::Zero();
  }
  state.materialEffectsAccumulator.reset();
}

void SympyStepper::update(State& state, const Vector3& uposition,
                          const Vector3& udirection, double qOverP,
                          double time) const {
  if (state.cov.has_value()) {
    detail::sympy::rescaleBoundToFree(state.jacToGlobal,
                                      state.pars[eFreeQOverP], qOverP);
  }
  state.pars.template segment<3>(eFreePos0) = uposition;
  state.pars.template segment<3>(eFreeDir0) = udirection;
  state.pars[eFreeTime] = time;
  state.pars[eFreeQOverP] = qOverP;
  state.dtds = detail::sympyDtds(state);
  state.field.reset();
}

Result<SympyStepper::Jacobian> SympyStepper::transportToCurvilinear(
    State& state) const {
  Jacobian jacobian = Jacobian::Identity();
  if (!state.cov.has_value()) {
    state.materialEffectsAccumulator.reset();
    return Result<Jacobian>::success(jacobian);
  }
  const std::optional<FreeMatrix> additionalFreeCovariance =
      state.materialEffectsAccumulator.computeAdditionalFreeCovariance(
          direction(state));
  // The transport leaves its outputs untouched on failure. Only the unscaling
  // of the q/p column needs to be undone, so save just that column.
  const ScaledBoundToFreeColumn scaledColumn =
      state.jacToGlobal.block<eFreeQOverP, 1>(0, eBoundQOverP);
  detail::sympy::fromScaledBoundToFree(state.jacToGlobal, qOverP(state));
  const auto transportResult = detail::sympy::transportCovarianceToCurvilinear(
      *state.cov, jacobian, state.derivative, state.jacToGlobal,
      additionalFreeCovariance, state.pars.template segment<3>(eFreeDir0),
      state.anchorParametrization);
  if (!transportResult.ok()) {
    state.jacToGlobal.block<eFreeQOverP, 1>(0, eBoundQOverP) = scaledColumn;
    return Result<Jacobian>::failure(transportResult.error());
  }
  detail::sympy::toScaledBoundToFree(state.jacToGlobal, qOverP(state));
  state.materialEffectsAccumulator.reset();
  return Result<Jacobian>::success(jacobian);
}

Result<SympyStepper::Jacobian> SympyStepper::transportToBound(
    State& state, const Surface& surface,
    const FreeToBoundCorrection& freeToBoundCorrection) const {
  if (!surface.isOnSurface(state.options.geoContext, position(state),
                           direction(state), BoundaryTolerance::Infinite())) {
    return Result<Jacobian>::failure(SurfaceError::GlobalPositionNotOnSurface);
  }

  Jacobian jacobian = Jacobian::Identity();
  if (!state.cov.has_value()) {
    state.materialEffectsAccumulator.reset();
    state.anchorParametrization =
        surface.boundParametrization(state.options.geoContext);
    return Result<Jacobian>::success(jacobian);
  }
  const std::optional<FreeMatrix> additionalFreeCovariance =
      state.materialEffectsAccumulator.computeAdditionalFreeCovariance(
          direction(state));
  // See transportToCurvilinear for why saving the q/p column is sufficient.
  const ScaledBoundToFreeColumn scaledColumn =
      state.jacToGlobal.block<eFreeQOverP, 1>(0, eBoundQOverP);
  detail::sympy::fromScaledBoundToFree(state.jacToGlobal, qOverP(state));
  const auto transportResult = detail::sympy::transportCovarianceToBound(
      state.options.geoContext, surface, *state.cov, jacobian, state.derivative,
      state.jacToGlobal, additionalFreeCovariance, state.pars,
      freeToBoundCorrection);
  if (!transportResult.ok()) {
    state.jacToGlobal.block<eFreeQOverP, 1>(0, eBoundQOverP) = scaledColumn;
    return Result<Jacobian>::failure(transportResult.error());
  }
  detail::sympy::toScaledBoundToFree(state.jacToGlobal, qOverP(state));
  state.materialEffectsAccumulator.reset();
  state.anchorParametrization =
      surface.boundParametrization(state.options.geoContext);
  return Result<Jacobian>::success(jacobian);
}

Result<double> SympyStepper::step(State& state, Direction propDir,
                                  const IVolumeMaterial* material) const {
  if (state.options.doDense &&
      (material != nullptr || !state.materialEffectsAccumulator.isVacuum())) {
    if (state.cov.has_value()) {
      return detail::sympyStep<detail::SympyStepMode::Dense, true>(
          *this, state, propDir, material);
    }
    return detail::sympyStep<detail::SympyStepMode::Dense, false>(
        *this, state, propDir, material);
  }
  if (state.cov.has_value()) {
    return detail::sympyStep<detail::SympyStepMode::Vacuum, true>(
        *this, state, propDir, nullptr);
  }
  return detail::sympyStep<detail::SympyStepMode::Vacuum, false>(
      *this, state, propDir, nullptr);
}

}  // namespace Acts
