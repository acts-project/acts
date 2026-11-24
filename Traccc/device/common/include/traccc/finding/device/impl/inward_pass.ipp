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

/// Transport Jacobian between two links of the same branch
///
/// @param links the links of the branch
/// @param jacobians the Jacobian per link (from the previous link)
/// @param link_idx the later link
/// @param prev_link_idx the earlier link
///
/// @returns the Jacobian from @c prev_link_idx to @c link_idx
TRACCC_HOST_DEVICE inline bound_matrix<default_algebra> inward_pass_jacobian(
    const vecmem::device_vector<const candidate_link>& links,
    const vecmem::device_vector<const bound_matrix<default_algebra>>& jacobians,
    unsigned int link_idx, const unsigned int prev_link_idx) {
  bound_matrix<default_algebra> J = jacobians.at(link_idx);
  link_idx = links.at(link_idx).previous_candidate_idx;
  while (link_idx != prev_link_idx) {
    J = J * jacobians.at(link_idx);
    link_idx = links.at(link_idx).previous_candidate_idx;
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
  bound_track_parameters_collection_types::device predicted(
      payload.link_predicted_parameter_view);
  bound_track_parameters_collection_types::device filtered(
      payload.link_filtered_parameter_view);

  const auto track = tracks.at(globalIndex);
  assert(!track.constituent_links().empty());
  const edm::track_constituent_link& first = track.constituent_links().at(0);
  assert(first.type == edm::track_constituent_link::track_state);

  // The smoothed first state holds all information of the outward pass
  const bound_track_parameters<default_algebra> start_params =
      states.at(first.index).smoothed_params();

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

  params.at(link_idx) = start_params;
  predicted.at(link_idx) = start_params;
  filtered.at(link_idx) = start_params;
}

TRACCC_HOST_DEVICE inline void map_inward_tips(
    const global_index_t globalIndex, const map_inward_tips_payload& payload) {
  const vecmem::device_vector<const unsigned int> tips(payload.tips_view);

  if (globalIndex >= tips.size()) {
    return;
  }

  const vecmem::device_vector<const candidate_link> links(payload.links_view);
  const vecmem::device_vector<const unsigned int> tip_lengths(
      payload.tip_lengths_view);
  vecmem::device_vector<unsigned int> n_inner(payload.n_inner_view);
  vecmem::device_vector<unsigned int> inward_tip(payload.inward_tip_view);

  const unsigned int tip = tips.at(globalIndex);
  const unsigned int track_idx = links.at(tip).seed_idx;

  // The inward pass has one branch per track, so it has one tip per track.
  assert(inward_tip.at(track_idx) == std::numeric_limits<unsigned int>::max());

  // The start link does not hold a measurement
  assert(tip_lengths.at(globalIndex) >= 1u);
  n_inner.at(track_idx) = tip_lengths.at(globalIndex) - 1u;
  inward_tip.at(track_idx) = tip;
}

TRACCC_HOST_DEVICE inline void join_inward_tracks(
    const global_index_t globalIndex,
    const measurement_selector::config& calib_cfg,
    const join_inward_tracks_payload& payload) {
  using algebra_t = default_algebra;
  using matrix_t = bound_matrix<algebra_t>;
  using vector_t = bound_vector<algebra_t>;

  const edm::track_collection<algebra_t>::const_device in_tracks(
      payload.in_tracks_view.tracks);

  if (globalIndex >= in_tracks.size()) {
    return;
  }

  const edm::track_state_collection<algebra_t>::const_device in_states(
      payload.in_tracks_view.states);
  const edm::measurement_collection::const_device measurements(
      payload.in_tracks_view.measurements);
  const vecmem::device_vector<const unsigned int> state_links(
      payload.state_link_view);
  const vecmem::device_vector<const candidate_link> out_links(
      payload.outward_links_view);
  const vecmem::device_vector<const matrix_t> out_jacobians(
      payload.outward_jacobian_view);
  const bound_track_parameters_collection_types::const_device out_predicted(
      payload.outward_predicted_view);
  const vecmem::device_vector<const candidate_link> in_links(
      payload.inward_links_view);
  const vecmem::device_vector<const matrix_t> in_jacobians(
      payload.inward_jacobian_view);
  const bound_track_parameters_collection_types::const_device in_predicted(
      payload.inward_predicted_view);
  const bound_track_parameters_collection_types::const_device in_filtered(
      payload.inward_filtered_view);
  const vecmem::device_vector<const unsigned int> inward_tips(
      payload.inward_tip_view);
  vecmem::device_vector<matrix_t> sensitivities(payload.sensitivity_view);
  edm::track_collection<algebra_t>::device out_tracks(
      payload.out_tracks_view.tracks);
  edm::track_state_collection<algebra_t>::device out_states(
      payload.out_tracks_view.states);

  const auto in_track = in_tracks.at(globalIndex);
  auto out_track = out_tracks.at(globalIndex);

  const auto& in_constituents = in_track.constituent_links();
  auto& out_constituents = out_track.constituent_links();
  const unsigned int n_outward = in_constituents.size();
  assert(out_constituents.size() >= n_outward);
  const unsigned int n_inner = out_constituents.size() - n_outward;
  const unsigned int n_meas = measurements.size();

  /*
   * 1. MBF smoothing of the inward segment, from the innermost state to the
   * shared state. The outward segment is not part of this smoother.
   */
  vector_t small_lambda_tilde = matrix::zero<vector_t>();
  matrix_t big_lambda_tilde = matrix::zero<matrix_t>();
  matrix_t accumulated_jacobian = matrix::identity<matrix_t>();

  scalar chi2_inner = 0.f;
  scalar ndf_inner = 0.f;
  unsigned int n_holes_inner = 0u;

  const unsigned int tip = inward_tips.at(globalIndex);
  if (tip != std::numeric_limits<unsigned int>::max()) {
    unsigned int link_idx = tip;
    candidate_link L = in_links.at(link_idx);
    n_holes_inner = L.n_skipped;

    for (unsigned int pos = 0u; pos < n_inner; ++pos) {
      // Skip the holes
      while (L.meas_idx >= n_meas) {
        assert(L.step != 0u);
        accumulated_jacobian = accumulated_jacobian * in_jacobians.at(link_idx);
        link_idx = L.previous_candidate_idx;
        L = in_links.at(link_idx);
      }

      const bound_track_parameters<algebra_t>& predicted =
          in_predicted.at(link_idx);
      const matrix_t& P = predicted.covariance();

      // The innermost state has no later information
      vector_t small_lambda_hat = matrix::zero<vector_t>();
      matrix_t big_lambda_hat = matrix::zero<matrix_t>();
      if (pos > 0u) {
        small_lambda_hat =
            matrix::transpose(accumulated_jacobian) * small_lambda_tilde;
        big_lambda_hat = matrix::transpose(accumulated_jacobian) *
                         big_lambda_tilde * accumulated_jacobian;
      }

      const edm::measurement meas = measurements.at(L.meas_idx);
      const details::inward_pass_gain gain(meas, predicted, calib_cfg);
      const detray::dmatrix<algebra_t, 2, 1> meas_local =
          measurement_selector::calibrated_measurement_position<algebra_t, 2>(
              meas, calib_cfg);

      const matrix_t C_hat = matrix::identity<matrix_t>() - gain.K * gain.H;
      const auto y = meas_local - gain.H * predicted.vector();

      small_lambda_tilde = -1.f * matrix::transpose(gain.H) * gain.S_inv * y +
                           matrix::transpose(C_hat) * small_lambda_hat;
      big_lambda_tilde = matrix::transpose(gain.H) * gain.S_inv * gain.H +
                         matrix::transpose(C_hat) * big_lambda_hat * C_hat;

      const unsigned int state_idx = out_states.push_back(
          edm::make_track_state<algebra_t>(measurements, L.meas_idx));
      auto state = out_states.at(state_idx);

      state.set_hole(false);
      state.set_smoothed(true);
      state.filtered_chi2() = L.chi2;
      state.smoothed_chi2() = L.chi2;
      state.backward_chi2() = L.chi2;
      state.filtered_params() = in_filtered.at(link_idx);
      state.smoothed_params().set_vector(predicted.vector() -
                                         P * small_lambda_tilde);
      state.smoothed_params().set_covariance(
          details::inward_pass_symmetric(P - P * big_lambda_tilde * P));

      // The innermost state is the first constituent
      out_constituents.at(pos) = {edm::track_constituent_link::track_state,
                                  state_idx};

      chi2_inner += L.chi2;
      ndf_inner += static_cast<scalar>(meas.dimensions());

      accumulated_jacobian = in_jacobians.at(link_idx);
      link_idx = L.previous_candidate_idx;
      L = in_links.at(link_idx);
    }

    // Transport to the start link (the shared state)
    while (L.step != 0u) {
      assert(L.meas_idx >= n_meas);
      accumulated_jacobian = accumulated_jacobian * in_jacobians.at(link_idx);
      link_idx = L.previous_candidate_idx;
      L = in_links.at(link_idx);
    }
  }

  /*
   * 2. Update of the shared state with the adjoint of the inward segment.
   */
  const bool has_inner = (n_inner > 0u);
  const vector_t small_lambda_0 =
      has_inner ? vector_t(matrix::transpose(accumulated_jacobian) *
                           small_lambda_tilde)
                : matrix::zero<vector_t>();
  const matrix_t big_lambda_0 =
      has_inner ? matrix_t(matrix::transpose(accumulated_jacobian) *
                           big_lambda_tilde * accumulated_jacobian)
                : matrix::zero<matrix_t>();

  assert(n_outward > 0u);
  const unsigned int shared_idx = in_constituents.at(0).index;
  const matrix_t P_shared =
      in_states.at(shared_idx).smoothed_params().covariance();
  const matrix_t P_pred_shared =
      out_predicted.at(state_links.at(shared_idx)).covariance();

  // Conditioning terms of the outward segment
  const vector_t u = -1.f * P_pred_shared * small_lambda_0;
  const matrix_t w = -1.f * P_pred_shared * big_lambda_0 * P_pred_shared;

  /*
   * 3. Conditioning of the outward segment on the shared state.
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
        dp = details::inward_pass_jacobian(out_links, out_jacobians, link_idx,
                                           prev_link_idx) *
             df;
      }

      const edm::measurement meas =
          measurements.at(in_states.at(idx).measurement_index());
      const details::inward_pass_gain gain(meas, out_predicted.at(link_idx),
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
      const matrix_t J = details::inward_pass_jacobian(out_links, out_jacobians,
                                                       link_idx, prev_link_idx);

      const matrix_t dp =
          J * sensitivities.at(in_constituents.at(k - 1u).index);
      const matrix_t& df = sensitivities.at(idx);

      const bound_track_parameters<algebra_t>& predicted =
          out_predicted.at(link_idx);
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

  // Track summary
  out_track.fit_outcome() = in_track.fit_outcome();
  out_track.params() =
      out_states.at(out_constituents.at(0).index).smoothed_params();
  out_track.ndf() = in_track.ndf() + ndf_inner;
  out_track.chi2() = in_track.chi2() + chi2_inner;
  out_track.pval() = prob(out_track.chi2(), out_track.ndf());
  out_track.nholes() = in_track.nholes() + n_holes_inner;
}

}  // namespace traccc::device
