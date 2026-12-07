// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/Propagator/ConstrainedStep.hpp"
#include "Acts/Surfaces/Surface.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace Acts {

/// Configuration for stepper-agnostic coupling of the integration step
/// tolerance (`StepperPlainOptions::stepTolerance`) to the current trajectory
/// spatial uncertainty.
///
/// The effective step tolerance is computed from the smallest transverse
/// spatial standard deviation `sigma_perp_min` of the current track covariance:
///
///   effectiveTolerance = clamp(uncertaintyFactor * sigma_perp_min,
///                              baseStepTolerance, maxStepTolerance)
///
/// Using the minimum transverse eigenvalue preserves precision along tightly
/// constrained coordinates (e.g. the precision axis of strip sensors) while
/// relaxing stepping accuracy whenever the trajectory uncertainty overshadows
/// the nominal RK tolerance.
struct AdaptiveStepToleranceConfig {
  /// Enable dynamic uncertainty-coupled step tolerance
  bool enabled = false;

  /// Fraction of the minimum transverse spatial uncertainty used as target
  /// local step tolerance
  double uncertaintyFactor = 0.05;

  /// Upper cap on the dynamically computed step tolerance
  double maxStepTolerance = 1.0 * UnitConstants::mm;

  /// Rescale the stepper's accuracy step-size hint when `stepTolerance`
  /// changes so steppers adapt immediately on tolerance tightening/relaxation
  bool rescaleStepSizeAccuracy = true;

  /// Optional lookahead fraction of the remaining navigation distance to the
  /// next target surface when evaluating uncertainty growth mid-gap
  /// (0.0 evaluates strictly at the current position)
  double lookaheadFraction = 0.0;
};

namespace detail {

/// Lightweight cached anchor state (4 scalars) for stepper-agnostic propagation
/// of the minimum transverse spatial uncertainty between surface updates.
struct AdaptiveStepToleranceState {
  /// Baseline step tolerance from the initial stepper options (used as floor)
  double baseStepTolerance = 1e-4;
  /// Path length at the last anchor surface update
  double anchorPathLength = 0.0;
  /// Minimum transverse spatial variance (length^2) at the anchor surface
  double anchorSpatialVarMin = 0.0;
  /// Minimum transverse angular variance (rad^2) at the anchor surface
  double anchorAngularVarMin = 0.0;
  /// Whether an anchor surface has been initialized
  bool anchorValid = false;
};

/// Compute the smallest transverse spatial standard deviation (in length units)
/// at arc-length offset `ds` from the cached anchor surface.
inline double estimateMinTransverseUncertainty(
    const AdaptiveStepToleranceState& tolState, double ds) {
  if (!tolState.anchorValid) {
    return 0.0;
  }
  const double var =
      tolState.anchorSpatialVarMin + (ds * ds) * tolState.anchorAngularVarMin;
  if (var <= 0.0 || !std::isfinite(var)) {
    return 0.0;
  }
  return std::sqrt(var);
}

/// Extract minimum transverse spatial and angular variances directly from a
/// bound covariance matrix on `surface` in O(1) scalar operations (no Jacobian
/// construction or field lookups).
inline void setAdaptiveStepToleranceAnchor(
    AdaptiveStepToleranceState& tolState, const Surface& surface,
    const GeometryContext& gctx, const Vector3& pos, const Vector3& dir,
    const BoundMatrix& cov, double pathLength) {
  const double sinThetaSq = std::max(0.0, 1.0 - dir.z() * dir.z());

  // Scale factor converting bound loc1 into length units transverse to track:
  // - Perigee/Straw: loc1 = z0 -> transverse projection is z0 * sin(theta)
  // - Disc: loc1 = phi (rad) -> arc length is r_local * phi
  // - Plane/Cylinder/Cone/Curvilinear: both loc0 and loc1 are in length units
  double scale1 = 1.0;
  const Surface::SurfaceType sType = surface.type();
  if (sType == Surface::Perigee || sType == Surface::Straw) {
    scale1 = std::sqrt(sinThetaSq);
  } else if (sType == Surface::Disc) {
    const Vector3 posLoc = surface.localToGlobalTransform(gctx).inverse() * pos;
    scale1 = std::hypot(posLoc.x(), posLoc.y());
  }

  const double a = cov(eBoundLoc0, eBoundLoc0);
  const double d = (scale1 * scale1) * cov(eBoundLoc1, eBoundLoc1);
  const double b = scale1 * cov(eBoundLoc0, eBoundLoc1);
  const double diff = a - d;
  const double lambdaMin =
      0.5 * ((a + d) - std::sqrt(diff * diff + 4.0 * b * b));

  tolState.anchorSpatialVarMin =
      (lambdaMin > 0.0 && std::isfinite(lambdaMin)) ? lambdaMin : 0.0;

  const double angVarMin = std::min(sinThetaSq * cov(eBoundDir0, eBoundDir0),
                                    cov(eBoundDir1, eBoundDir1));
  tolState.anchorAngularVarMin =
      (angVarMin > 0.0 && std::isfinite(angVarMin)) ? angVarMin : 0.0;

  tolState.anchorPathLength = pathLength;
  tolState.anchorValid = true;
}

/// Refresh the cached anchor variances whenever the stepper covariance is
/// anchored to `surface` (at initialization, transportToBound, or filter
/// update).
template <typename propagator_state_t, typename stepper_t>
void updateAdaptiveStepToleranceAnchor(AdaptiveStepToleranceState& tolState,
                                       const Surface* surface,
                                       propagator_state_t& state,
                                       const stepper_t& stepper) {
  if (surface == nullptr || !stepper.hasCovariance(state.stepping)) {
    tolState.anchorValid = false;
    return;
  }
  const auto& covOpt = stepper.covariance(state.stepping);
  if (!covOpt.has_value()) {
    tolState.anchorValid = false;
    return;
  }

  setAdaptiveStepToleranceAnchor(tolState, *surface, state.options.geoContext,
                                 stepper.position(state.stepping),
                                 stepper.direction(state.stepping), *covOpt,
                                 stepper.pathLength(state.stepping));
}

/// Compute the uncertainty-coupled step tolerance and apply it to any stepper
/// whose state options derive from `StepperPlainOptions`.
template <typename propagator_state_t, typename stepper_t>
double updateAdaptiveStepTolerance(const AdaptiveStepToleranceConfig& config,
                                   AdaptiveStepToleranceState& tolState,
                                   propagator_state_t& state,
                                   const stepper_t& stepper) {
  if (!config.enabled) {
    return state.stepping.options.stepTolerance;
  }

  const double baseTol = tolState.baseStepTolerance;
  const double maxTol = std::max(baseTol, config.maxStepTolerance);
  double effectiveTol = baseTol;

  if (tolState.anchorValid && config.uncertaintyFactor > 0.0) {
    double ds = stepper.pathLength(state.stepping) - tolState.anchorPathLength;
    if (config.lookaheadFraction > 0.0) {
      const double navStep =
          stepper.getStepSize(state.stepping, ConstrainedStep::Type::Navigator);
      if (std::isfinite(navStep) &&
          std::abs(navStep) < 0.5 * std::numeric_limits<double>::max()) {
        ds += config.lookaheadFraction * navStep * state.options.direction;
      }
    }

    const double sigmaMin = estimateMinTransverseUncertainty(tolState, ds);
    if (std::isfinite(sigmaMin)) {
      effectiveTol =
          std::clamp(config.uncertaintyFactor * sigmaMin, baseTol, maxTol);
    }
  }

  const double oldTol = state.stepping.options.stepTolerance;
  state.stepping.options.stepTolerance = effectiveTol;

  if (config.rescaleStepSizeAccuracy && oldTol > 0.0 &&
      std::abs(effectiveTol - oldTol) > 0.01 * oldTol) {
    if constexpr (requires {
                    state.stepping.stepSize.accuracy();
                    state.stepping.stepSize.setAccuracy(0.0);
                  }) {
      const double curAcc = state.stepping.stepSize.accuracy();
      const double maxAcc = std::min(state.stepping.options.initialStepSize,
                                     state.stepping.options.maxStepSize);
      const double minAcc =
          std::max(std::abs(state.stepping.options.stepSizeCutOff), 1e-6);
      if (std::isfinite(curAcc) && curAcc > 0.0 &&
          curAcc < std::numeric_limits<double>::max() && maxAcc >= minAcc) {
        // Fourth-order RK local error scales as h^4 => h scales as tol^(1/4).
        const double scale = std::sqrt(std::sqrt(effectiveTol / oldTol));
        const double nextAcc = std::clamp(curAcc * scale, minAcc, maxAcc);
        state.stepping.stepSize.setAccuracy(nextAcc);
      }
    }
  }

  return effectiveTol;
}

}  // namespace detail
}  // namespace Acts
