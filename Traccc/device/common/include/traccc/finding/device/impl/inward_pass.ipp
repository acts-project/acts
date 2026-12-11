// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/edm/measurement_helpers.hpp"
#include "traccc/edm/track_state_helpers.hpp"
#include "traccc/utils/matrix_helpers.hpp"
#include "traccc/utils/prob.hpp"

// System include(s).
#include <cassert>
#include <limits>

namespace traccc::device {

namespace details {

/// Kalman gain of a measurement state, computed from the predicted
/// parameters, as in the MBF smoother of @c traccc::device::build_tracks
struct inward_pass_gain {
  using algebra_t = default_algebra;

  detray::dmatrix<algebra_t, 2, e_bound_size> H;
  detray::dmatrix<algebra_t, 2, 2> S_inv;
  detray::dmatrix<algebra_t, e_bound_size, 2> K;

  /// @param meas the measurement of the state
  /// @param predicted the predicted parameters of the state
  /// @param calib_cfg the measurement calibration configuration
  template <typename measurement_t>
  TRACCC_HOST_DEVICE inward_pass_gain(
      const measurement_t& meas,
      const bound_track_parameters<algebra_t>& predicted,
      const measurement_selector::config& calib_cfg) {
    // TODO: Does not work for line surfaces!
    H = measurement_selector::observation_model<algebra_t, 2>(meas, predicted,
                                                              false);
    const detray::dmatrix<algebra_t, 2, 2> V =
        measurement_selector::calibrated_measurement_covariance<algebra_t, 2>(
            meas, calib_cfg);
    const bound_matrix<algebra_t>& P = predicted.covariance();
    S_inv = masked_inverse<algebra_t>(H * P * matrix::transpose(H) + V,
                                      meas.dimensions());
    K = P * matrix::transpose(H) * S_inv;
  }
};

/// The predicted parameters on the surface of a link
///
/// The predicted parameters departing from a link are stored at the index of
/// that link; at step 0 the prediction is the seed.
TRACCC_HOST_DEVICE inline const bound_track_parameters<default_algebra>&
inward_pass_predicted(
    const vecmem::device_vector<const candidate_link>& links,
    const bound_track_parameters_collection_types::const_device& seeds,
    const bound_track_parameters_collection_types::const_device& link_predicted,
    const unsigned int link_idx) {
  const candidate_link& L = links.at(link_idx);
  return L.step == 0u ? seeds.at(L.seed_idx)
                      : link_predicted.at(L.previous_candidate_idx);
}

/// Transport Jacobian between two links of the same branch
///
/// The Jacobian departing from a link is stored at the index of that link.
///
/// @param links the links of the branch
/// @param jacobians the Jacobian per link (to the next surface)
/// @param link_idx the later link
/// @param prev_link_idx the earlier link
///
/// @returns the Jacobian from @c prev_link_idx to @c link_idx
TRACCC_HOST_DEVICE inline bound_matrix<default_algebra> inward_pass_jacobian(
    const vecmem::device_vector<const candidate_link>& links,
    const vecmem::device_vector<const bound_matrix<default_algebra>>& jacobians,
    const unsigned int link_idx, const unsigned int prev_link_idx) {
  unsigned int idx = links.at(link_idx).previous_candidate_idx;
  bound_matrix<default_algebra> J = jacobians.at(idx);
  while (idx != prev_link_idx) {
    idx = links.at(idx).previous_candidate_idx;
    J = J * jacobians.at(idx);
  }
  return J;
}

/// Symmetrize a covariance matrix
TRACCC_HOST_DEVICE inline bound_matrix<default_algebra> inward_pass_symmetric(
    const bound_matrix<default_algebra>& C) {
  return 0.5f * (C + matrix::transpose(C));
}

}  // namespace details

TRACCC_HOST_DEVICE inline void prepare_inward_pass(
    const global_index_t globalIndex,
    const prepare_inward_pass_payload& payload) {
  const edm::track_collection<default_algebra>::const_device tracks(
      payload.tracks_view.tracks);

  if (globalIndex >= tracks.size()) {
    return;
  }

  const edm::track_state_collection<default_algebra>::const_device states(
      payload.tracks_view.states);
  vecmem::device_vector<candidate_link> links(payload.links_view);
  bound_track_parameters_collection_types::device params(payload.params_view);

  const auto track = tracks.at(globalIndex);
  assert(!track.constituent_links().empty());
  const edm::track_constituent_link& first = track.constituent_links().at(0);
  assert(first.type == edm::track_constituent_link::track_state);

  // The start link has no measurement: The shared measurement is part of the
  // start parameters already
  const unsigned int link_idx = links.push_back(
      {.step = 0u,
       .previous_candidate_idx = std::numeric_limits<unsigned int>::max(),
       .meas_idx = std::numeric_limits<unsigned int>::max(),
       .seed_idx = globalIndex,
       .n_skipped = 0u,
       .n_consecutive_skipped = 0u,
       .chi2 = 0.f,
       .chi2_sum = 0.f,
       .ndf_sum = 0u});

  // At step 0 the parameter index is the link index
  params.at(link_idx) = states.at(first.index).smoothed_params();
}

TRACCC_HOST_DEVICE inline void join_inward_tracks(
    const global_index_t globalIndex,
    const measurement_selector::config& calib_cfg,
    const join_inward_tracks_payload& payload) {
  using algebra_t = default_algebra;
  using matrix_t = bound_matrix<algebra_t>;
  using vector_t = bound_vector<algebra_t>;

  const edm::track_collection<algebra_t>::const_device in_tracks(
      payload.outward_tracks_view.tracks);

  if (globalIndex >= in_tracks.size()) {
    return;
  }

  const vecmem::device_vector<const unsigned int> out_index(
      payload.out_index_view);
  const unsigned int out_idx = out_index.at(globalIndex);
  if (out_idx == std::numeric_limits<unsigned int>::max()) {
    return;
  }

  const edm::track_state_collection<algebra_t>::const_device in_states(
      payload.outward_tracks_view.states);
  const edm::measurement_collection::const_device measurements(
      payload.outward_tracks_view.measurements);
  const bound_track_parameters_collection_types::const_device seeds(
      payload.seeds_view);
  const vecmem::device_vector<const unsigned int> state_links(
      payload.state_link_view);
  const vecmem::device_vector<const candidate_link> links(payload.links_view);
  const vecmem::device_vector<const matrix_t> jacobians(payload.jacobian_view);
  const bound_track_parameters_collection_types::const_device link_predicted(
      payload.link_predicted_parameter_view);
  const edm::track_collection<algebra_t>::const_device inward_tracks(
      payload.inward_tracks_view.tracks);
  const edm::track_state_collection<algebra_t>::const_device inward_states(
      payload.inward_tracks_view.states);
  const vecmem::device_vector<const unsigned int> inward_track(
      payload.inward_track_view);
  vecmem::device_vector<matrix_t> sensitivities(payload.sensitivity_view);
  edm::track_collection<algebra_t>::device out_tracks(
      payload.out_tracks_view.tracks);
  edm::track_state_collection<algebra_t>::device out_states(
      payload.out_tracks_view.states);

  const auto in_track = in_tracks.at(globalIndex);
  auto out_track = out_tracks.at(out_idx);

  const auto& in_constituents = in_track.constituent_links();
  auto& out_constituents = out_track.constituent_links();
  const unsigned int n_outward = in_constituents.size();
  assert(n_outward > 0u);

  const unsigned int inward_idx = inward_track.at(globalIndex);
  const bool has_inward =
      (inward_idx != std::numeric_limits<unsigned int>::max());
  const unsigned int n_inner =
      has_inward ? inward_tracks.at(inward_idx).constituent_links().size() : 0u;
  const bool has_inner = (n_inner > 0u);
  assert(out_constituents.size() == n_inner + n_outward);

  /*
   * The inward states, innermost first. The inward segment is built from its
   * tip, so its first constituent is next to the shared state.
   */
  if (has_inner) {
    const auto inward = inward_tracks.at(inward_idx);
    const auto& inward_constituents = inward.constituent_links();
    for (unsigned int pos = 0u; pos < n_inner; ++pos) {
      const auto in_state =
          inward_states.at(inward_constituents.at(n_inner - 1u - pos).index);
      const unsigned int state_idx =
          out_states.push_back(edm::make_track_state<algebra_t>(
              measurements, in_state.measurement_index()));
      auto state = out_states.at(state_idx);
      state.set_hole(in_state.is_hole());
      state.set_smoothed(in_state.is_smoothed());
      state.filtered_chi2() = in_state.filtered_chi2();
      state.smoothed_chi2() = in_state.smoothed_chi2();
      state.backward_chi2() = in_state.backward_chi2();
      state.filtered_params() = in_state.filtered_params();
      state.smoothed_params() = in_state.smoothed_params();
      out_constituents.at(pos) = {edm::track_constituent_link::track_state,
                                  state_idx};
    }
  }

  /*
   * 1. Update of the shared state with the adjoint of the inward segment.
   */
  const vecmem::device_vector<const vector_t> start_small_lambda(
      payload.start_small_lambda_view);
  const vecmem::device_vector<const matrix_t> start_big_lambda(
      payload.start_big_lambda_view);
  const vector_t small_lambda_0 =
      has_inner ? start_small_lambda.at(inward_idx) : matrix::zero<vector_t>();
  const matrix_t big_lambda_0 =
      has_inner ? start_big_lambda.at(inward_idx) : matrix::zero<matrix_t>();

  const unsigned int shared_idx = in_constituents.at(0).index;
  const matrix_t P_shared =
      in_states.at(shared_idx).smoothed_params().covariance();
  const matrix_t P_pred_shared =
      details::inward_pass_predicted(links, seeds, link_predicted,
                                     state_links.at(shared_idx))
          .covariance();

  // Conditioning terms of the outward segment
  const vector_t u = -1.f * P_pred_shared * small_lambda_0;
  const matrix_t w = -1.f * P_pred_shared * big_lambda_0 * P_pred_shared;

  /*
   * 2. Conditioning of the outward segment on the shared state.
   *
   * Forward sweep: sensitivity of the filtered state to the prior mean,
   * Df_k = (I - K H) Dp_k with Dp_k = J_k Df_{k-1} and Dp_0 = I.
   */
  if (has_inner) {
    matrix_t df = matrix::identity<matrix_t>();
    for (unsigned int k = 0u; k < n_outward; ++k) {
      const unsigned int idx = in_constituents.at(k).index;
      const unsigned int link_idx = state_links.at(idx);

      matrix_t dp = matrix::identity<matrix_t>();
      if (k > 0u) {
        const unsigned int prev_link_idx =
            state_links.at(in_constituents.at(k - 1u).index);
        dp = details::inward_pass_jacobian(links, jacobians, link_idx,
                                           prev_link_idx) *
             df;
      }

      const edm::measurement meas =
          measurements.at(in_states.at(idx).measurement_index());
      const details::inward_pass_gain gain(
          meas,
          details::inward_pass_predicted(links, seeds, link_predicted,
                                         link_idx),
          calib_cfg);
      df = dp - gain.K * (gain.H * dp);
      sensitivities.at(idx) = df;
    }
  }

  /*
   * Backward sweep: T_k = Df_k - Pf_k Psi^, x_k' = x_k + T_k u,
   * P_k' = P_k + T_k w T_k^T, then transport the adjoint sensitivity.
   */
  matrix_t psi_hat = matrix::zero<matrix_t>();
  for (unsigned int k = n_outward; k-- > 0u;) {
    const unsigned int idx = in_constituents.at(k).index;
    const auto in_state = in_states.at(idx);

    bound_track_parameters<algebra_t> smoothed = in_state.smoothed_params();

    if (has_inner && k == 0u) {
      // The shared state gets the estimate of the inward smoother
      smoothed.set_vector(smoothed.vector() - P_shared * small_lambda_0);
      smoothed.set_covariance(details::inward_pass_symmetric(
          P_shared - P_shared * big_lambda_0 * P_shared));
    } else if (has_inner) {
      const unsigned int link_idx = state_links.at(idx);
      const unsigned int prev_link_idx =
          state_links.at(in_constituents.at(k - 1u).index);
      const matrix_t J = details::inward_pass_jacobian(links, jacobians,
                                                       link_idx, prev_link_idx);

      const matrix_t dp =
          J * sensitivities.at(in_constituents.at(k - 1u).index);
      const matrix_t& df = sensitivities.at(idx);

      const bound_track_parameters<algebra_t>& predicted =
          details::inward_pass_predicted(links, seeds, link_predicted,
                                         link_idx);
      const edm::measurement meas =
          measurements.at(in_state.measurement_index());
      const details::inward_pass_gain gain(meas, predicted, calib_cfg);
      const matrix_t& P_pred = predicted.covariance();
      const matrix_t P_filt = P_pred - gain.K * (gain.H * P_pred);

      const matrix_t T = df - P_filt * psi_hat;
      smoothed.set_vector(smoothed.vector() + T * u);
      smoothed.set_covariance(details::inward_pass_symmetric(
          smoothed.covariance() + T * w * matrix::transpose(T)));

      // Psi~ = H^T S^-1 H Dp + (I - K H)^T Psi^, transported to k - 1
      const matrix_t psi_tilde =
          matrix::transpose(gain.H) * (gain.S_inv * (gain.H * dp)) + psi_hat -
          matrix::transpose(gain.H) * (matrix::transpose(gain.K) * psi_hat);
      psi_hat = matrix::transpose(J) * psi_tilde;
    }

    const unsigned int state_idx =
        out_states.push_back(edm::make_track_state<algebra_t>(
            measurements, in_state.measurement_index()));
    auto state = out_states.at(state_idx);

    state.set_hole(in_state.is_hole());
    state.set_smoothed(in_state.is_smoothed());
    state.filtered_chi2() = in_state.filtered_chi2();
    state.smoothed_chi2() = in_state.smoothed_chi2();
    state.backward_chi2() = in_state.backward_chi2();
    state.filtered_params() = in_state.filtered_params();
    state.smoothed_params() = smoothed;

    out_constituents.at(n_inner + k) = {
        edm::track_constituent_link::track_state, state_idx};
  }

  // Track summary. The ndf of the inward segment does not subtract the track
  // parameters, which the outward segment counts already.
  out_track.fit_outcome() = in_track.fit_outcome();
  out_track.params() =
      out_states.at(out_constituents.at(0).index).smoothed_params();
  out_track.chi2() = in_track.chi2();
  out_track.ndf() = in_track.ndf();
  out_track.nholes() = in_track.nholes();
  if (has_inner) {
    const auto inward = inward_tracks.at(inward_idx);
    out_track.chi2() += inward.chi2();
    out_track.ndf() += inward.ndf() + 5.f;
    out_track.nholes() += inward.nholes();
  }
  out_track.pval() = prob(out_track.chi2(), out_track.ndf());
}

}  // namespace traccc::device
