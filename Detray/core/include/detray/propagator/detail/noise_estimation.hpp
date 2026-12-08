// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s)
#include "detray/definitions/algebra.hpp"
#include "detray/definitions/detail/qualifiers.hpp"
#include "detray/definitions/math.hpp"
#include "detray/definitions/units.hpp"
#include "detray/tracks/bound_track_parameters.hpp"
#include "detray/utils/logging.hpp"

namespace detray::detail {

/// Estimate the mask tolerance that is needed for the navigation to include
/// the next surface, if the track direction is uncertain (e.g. after
/// multiple scattering in material).
///
/// Parameterization: The angular uncertainty times the distance to the next
/// candidate, plus a noise term that scales with the path length. The
/// uncertainty of the position on the current surface is not included: Large
/// position corrections are handled by the track finding (re-navigation after
/// the Kalman update).
///
/// @param bound_params the track parameters on the current surface
/// @param propagation the propagation state
/// @param n_stddev number of standard deviations for the tolerance
/// @param accumulated_error fraction of the path length to add as noise
/// @param max_tol upper limit of the estimated tolerance
template <concepts::algebra algebra_t, typename propagator_state_t>
DETRAY_HOST_DEVICE constexpr void estimate_external_mask_tolerance(
    const bound_track_parameters<algebra_t>& bound_params,
    propagator_state_t& propagation, const dscalar<algebra_t> n_stddev,
    const dscalar<algebra_t> accumulated_error = 0.f,
    const dscalar<algebra_t> max_tol = 5.f * unit<dscalar<algebra_t>>::mm) {
  DETRAY_VERBOSE_HOST_DEVICE("Estimate noise due to scattering...");

  using scalar_t = dscalar<algebra_t>;

  auto& navigation = propagation.navigation();
  const auto& stepping = propagation.stepping();

  // Set the noise to be expected by the navigator after all of the actors
  // are done and the covariance is up to date
  const auto& cov = bound_params.covariance();

  // Angular uncertainty of the track direction (small angle approximation:
  // phi is scaled by sin(theta) on the unit sphere)
  const scalar_t sin_theta{math::sin(bound_params.theta())};
  const scalar_t var_angle{getter::element(cov, e_bound_phi, e_bound_phi) *
                               sin_theta * sin_theta +
                           getter::element(cov, e_bound_theta, e_bound_theta)};

  // Guess the portal envelope distance if there is no next target
  constexpr auto envelope{5.f * unit<scalar_t>::mm};
  const scalar_t path{
      navigation.cache_exhausted()
          ? envelope
          : math::fabs(std::as_const(navigation).target().path())};

  // Displacement of the track at the next candidate
  const scalar_t displ{n_stddev * math::sqrt(var_angle) * path};

  DETRAY_DEBUG_HOST_DEVICE("-> estimated displacement: %f", displ);

  // Parametrized noise component that scales with the path length
  // Accounts for material/interaction mismodelling
  const scalar_t q{stepping.particle_hypothesis().charge()};
  const scalar_t accumulated_noise{1.f * unit<scalar_t>::GeV / stepping().p(q) *
                                   accumulated_error * stepping.path_length()};

  DETRAY_DEBUG_HOST_DEVICE("-> accumulated noise: %f", accumulated_noise);

  const scalar_t ext_tol{
      math::sqrt(displ * displ + accumulated_noise * accumulated_noise)};

  // Clip if the covariances are very large
  navigation.set_external_tol(ext_tol > max_tol ? max_tol : ext_tol);

  assert(std::isfinite(navigation.external_tol()));

  DETRAY_DEBUG_HOST_DEVICE("=> scattering noise: %f",
                           navigation.external_tol());
}

}  // namespace detray::detail
