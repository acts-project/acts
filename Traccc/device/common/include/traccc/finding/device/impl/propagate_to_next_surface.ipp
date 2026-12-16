// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// @TODO: Remove this once alpaka compiles without warning.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic warning "-Wmaybe-uninitialized"
#endif

// Project include(s).
#include "traccc/finding/details/combinatorial_kalman_filter_types.hpp"
#include "traccc/utils/logging.hpp"
#include "traccc/utils/particle.hpp"
#include "traccc/utils/propagation.hpp"

// Detray include(s).
#include <detray/utils/tuple_helpers.hpp>

namespace traccc::device {

template <typename propagator_t, typename bfield_t>
TRACCC_HOST_DEVICE inline void propagate_to_next_surface(
    const global_index_t globalIndex, const finding_config& cfg,
    const typename propagator_t::detector_type* const det_data_ptr,
    const bfield_t& field_data,
    const propagate_to_next_surface_payload& payload) {
  using algebra_t = typename propagator_t::detector_type::algebra_type;
  using scalar_t = detray::dscalar<algebra_t>;

  if (globalIndex >= payload.n_in_params) {
    return;
  }

  // Sorting permutes condensed IDs. Resolve the original find_tracks slot
  // for reads, and use the sorted position for all next-step outputs.
  vecmem::device_vector<const unsigned int> param_ids(payload.param_ids_view);

  const vecmem::device_vector<const unsigned int> condensed_param_map(
      payload.condensed_param_map_view);
  const unsigned int condensed_param_id = param_ids.at(globalIndex);
  const unsigned int in_param_id = condensed_param_map.at(condensed_param_id);
  const unsigned int out_param_id = globalIndex;

  // Links
  const vecmem::device_vector<const candidate_link> in_links(
      payload.in_links_view);
  vecmem::device_vector<candidate_link> links(payload.links_view);
  bound_track_parameters_collection_types::device link_predicted_parameters(
      payload.link_predicted_parameter_view);

  const unsigned int link_idx = payload.curr_links_idx + out_param_id;
  const candidate_link link = in_links.at(in_param_id);
  assert(link.step == payload.step);
  const unsigned int n_cands = link.step + 1 - link.n_skipped;

  // Parameter liveness
  const vecmem::device_vector<const unsigned int> in_params_liveness(
      payload.in_params_liveness_view);
  vecmem::device_vector<unsigned int> out_params_liveness(
      payload.out_params_liveness_view);

  // tips
  vecmem::device_vector<unsigned int> tips(payload.tips_view);
  vecmem::device_vector<unsigned int> tip_lengths(payload.tip_lengths_view);

  // Parameters
  const bound_track_parameters_collection_types::const_device in_params(
      payload.in_params_view);
  bound_track_parameters_collection_types::device out_params(
      payload.out_params_view);

  // Finalize the current step even for candidates killed by duplicate removal.
  links.at(link_idx) = link;
  bound_track_parameters_collection_types::device link_filtered_parameters(
      payload.link_filtered_parameter_view);
  if (link_filtered_parameters.capacity() > 0) {
    link_filtered_parameters.at(link_idx) = in_params.at(in_param_id);
  }

  out_params_liveness[out_param_id] = 0u;

  if (in_params_liveness.at(condensed_param_id) == 0u) {
    return;
  }

  // Input bound track parameter
  const bound_track_parameters<> in_par = in_params.at(in_param_id);

  // Create propagator
  propagator_t propagator(cfg.propagation);

  // Create propagator state
  typename propagator_t::state propagation(in_par, field_data, *det_data_ptr);
  propagation.set_particle(
      traccc::detail::correct_particle_hypothesis(cfg.ptc_hypothesis, in_par));
  propagation.stepping()
      .template set_constraint<detray::step::constraint::e_accuracy>(
          cfg.propagation.stepping.step_constraint);

  // Actor states
  // Pathlimit aborter
  typename detray::actor::pathlimit_aborter<scalar_t>::state aborter_state{};
  // Parameter updater
  typename detray::actor::parameter_updater_mbf_state<algebra_t> updater_state{
      cfg.propagation, in_par};
  // CKF-interactor
  traccc::details::ckf_interactor_t::state interactor_state;
  // Momentum aborter
  typename detray::actor::momentum_aborter<scalar_t>::state
      momentum_aborter_state{};
  // CKF aborter
  typename ckf_aborter::state ckf_aborter_state{};

  /*
   * If we are running the MBF smoother, we need to accumulate the Jacobians
   * between the two sensitives multiplicatively. To this end, we ask the
   * parameter transporter to multiply the Jacobians into this matrix, which
   * is set to the multiplicative identity.
   */
  if (cfg.run_smoother == smoother_type::e_mbf) {
    vecmem::device_vector<bound_matrix<default_algebra>> jacobians(
        payload.jacobian_view);
    jacobians.at(link_idx) = matrix::identity<bound_matrix<default_algebra>>();
    updater_state.set_full_jacobian(&(jacobians.at(link_idx)));
  }

  // Notify the KF and material interaction only at the first propagation
  // initialization. For all subsequent initializations, they will have run
  // already on the previous step
  updater_state.notify_on_initial(link.step == 0);
  momentum_aborter_state.min_pT(static_cast<scalar_t>(cfg.min_pT));
  momentum_aborter_state.min_p(static_cast<scalar_t>(cfg.min_p));
  ckf_aborter_state.min_step_length = cfg.min_step_length_for_next_surface;
  ckf_aborter_state.max_count = cfg.max_step_counts_for_next_surface;

  // Propagate to the next surface
  propagator.propagate(
      propagation, detray::tie(aborter_state, updater_state, interactor_state,
                               momentum_aborter_state, ckf_aborter_state));

  unsigned int new_liveness = 1u;

  // If a surface found, add the parameter for the next step
  if (ckf_aborter_state.success) {
    const auto& new_parameters = updater_state.bound_params();
    assert(propagation.navigation().is_on_sensitive());
    assert(!updater_state.bound_params().is_invalid());

    out_params[out_param_id] = new_parameters;
    if (link_predicted_parameters.capacity() > 0) {
      link_predicted_parameters.at(link_idx) = updater_state.bound_params();
    }

    const scalar theta = new_parameters.theta();
    if (theta <= 0.f || theta >= 2.f * constant<traccc::scalar>::pi) {
      TRACCC_ERROR_DEVICE("Theta is zero after propagation");
      new_liveness = 0u;
    }

    if (!std::isfinite(new_parameters.phi())) {
      TRACCC_ERROR_DEVICE(
          "Phi is infinite after propagation (Matrix inversion)");
      new_liveness = 0u;
    }

    if (math::fabs(new_parameters.qop()) == 0.f) {
      TRACCC_ERROR_DEVICE("q/p is zero after propagation");
      new_liveness = 0u;
    }
  } else {
    new_liveness = 0u;
  }

  out_params_liveness[out_param_id] = new_liveness;

  if (new_liveness == 0 && n_cands >= cfg.min_track_candidates_per_track) {
    TRACCC_VERBOSE_DEVICE("Create tip: No next sensitive found");
    auto tip_pos = tips.push_back(link_idx);
    tip_lengths.at(tip_pos) = n_cands;
  }
}

}  // namespace traccc::device
