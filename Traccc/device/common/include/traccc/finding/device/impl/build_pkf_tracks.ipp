// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/track_constituent_link.hpp"
#include "traccc/edm/track_container.hpp"
#include "traccc/edm/track_state_helpers.hpp"
#include "traccc/finding/actors/measurement_kalman_updater.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/finding/track_state_candidate.hpp"
#include "traccc/fitting/details/check_covariance.hpp"
#include "traccc/utils/logging.hpp"
#include "traccc/utils/matrix_helpers.hpp"
#include "traccc/utils/prob.hpp"

namespace traccc::device {

namespace details {

/// Convert a matrix element-wise into a matrix of another algebra
///
/// @tparam dst_algebra_t the algebra of the result
/// @tparam ROWS the number of rows
/// @tparam COLS the number of columns
/// @param m the matrix to convert
///
/// @returns the converted matrix
template <detray::concepts::algebra dst_algebra_t, std::size_t ROWS,
          std::size_t COLS, typename matrix_t>
TRACCC_HOST_DEVICE inline detray::dmatrix<dst_algebra_t, ROWS, COLS>
convert_matrix(const matrix_t& m) {
  detray::dmatrix<dst_algebra_t, ROWS, COLS> result;
  for (std::size_t i = 0u; i < ROWS; ++i) {
    for (std::size_t j = 0u; j < COLS; ++j) {
      getter::element(result, i, j) =
          static_cast<detray::dscalar<dst_algebra_t>>(getter::element(m, i, j));
    }
  }
  return result;
}

}  // namespace details

/// Run the Modified Bryson-Frazier (MBF) smoother backwards over the track
/// state candidates of a seed and add the smoothed track states to the track
///
/// Formulated with the filtered parameters (P_s = F - F Lambda_hat F). The
/// backward pass runs in double precision: With a wide (uninformative) seed
/// covariance, the smoothed covariance on the first surfaces is the result
/// of a large cancellation, which single precision cannot resolve
///
/// @param cands         The track state candidates of the seed (filtered
///                      parameters, Jacobian from the previous measurement
///                      surface, predicted residual terms)
/// @param n_states      The number of track state candidates
/// @param calib_cfg     The measurement calibration configuration
/// @param measurements  The measurement collection
/// @param track         The output track (constituent links already sized)
/// @param states_view   The output track state collection
///
/// @returns false if a smoothed covariance has invalid variances
template <detray::concepts::algebra algebra_t, typename track_t>
TRACCC_HOST_DEVICE inline bool smooth_pkf_track_mbf(
    const full_track_state_candidate<algebra_t>* cands,
    const unsigned int n_states, const measurement_selector::config& calib_cfg,
    const edm::measurement_collection::const_device& measurements,
    track_t track,
    typename edm::track_state_collection<algebra_t>::view states_view) {
  // Algebra of the backward pass
  using algebra_d = detray::array<double>;
  using matrix_d = bound_matrix<algebra_d>;
  using vector_d = bound_vector<algebra_d>;
  constexpr std::size_t N{e_bound_size};

  typename edm::track_state_collection<algebra_t>::device track_states(
      states_view);

  vector_d small_lambda_tilde = matrix::zero<vector_d>();
  matrix_d big_lambda_tilde = matrix::zero<matrix_d>();
  bool success{true};

  for (unsigned int i = n_states; i-- > 0u;) {
    const full_track_state_candidate<algebra_t>& cand = cands[i];
    assert(cand.measurement_index < measurements.size());

    const unsigned int track_state_index = track_states.push_back(
        edm::make_track_state<algebra_t>(measurements, cand.measurement_index));
    auto track_state = track_states.at(track_state_index);

    track_state.set_hole(false);
    track_state.set_smoothed(true);
    track_state.filtered_chi2() = cand.filtered_chi2;
    track_state.smoothed_chi2() = cand.filtered_chi2;
    track_state.backward_chi2() = cand.filtered_chi2;
    track_state.filtered_params() = cand.filtered_params;

    // Transport the smoothing information from the next measurement surface
    // (the Jacobian of the next candidate starts on this surface)
    vector_d small_lambda_hat = matrix::zero<vector_d>();
    matrix_d big_lambda_hat = matrix::zero<matrix_d>();
    if (i + 1u < n_states) {
      const auto jac =
          details::convert_matrix<algebra_d, N, N>(cands[i + 1u].jacobian);
      small_lambda_hat = matrix::transpose(jac) * small_lambda_tilde;
      big_lambda_hat = matrix::transpose(jac) * big_lambda_tilde * jac;
    }

    // Smoothed parameters from the filtered parameters
    const bound_track_parameters<algebra_t>& filtered = cand.filtered_params;
    const auto filtered_vec =
        details::convert_matrix<algebra_d, N, 1u>(filtered.vector());
    const auto filtered_cov =
        details::convert_matrix<algebra_d, N, N>(filtered.covariance());

    track_state.smoothed_params().vector() =
        details::convert_matrix<algebra_t, N, 1u>(
            filtered_vec - filtered_cov * small_lambda_hat);
    track_state.smoothed_params().covariance() =
        details::convert_matrix<algebra_t, N, N>(
            filtered_cov - (filtered_cov * big_lambda_hat * filtered_cov));
    success = success && traccc::details::has_valid_variances<algebra_t>(
                             track_state.smoothed_params().covariance());

    // The first state needs no smoothing information for a previous state
    // (also, no Kalman update was done on the seed surface)
    if (i > 0u) {
      const edm::measurement meas = measurements.at(cand.measurement_index);

      const auto V = details::convert_matrix<algebra_d, 2u, 2u>(
          measurement_selector::calibrated_measurement_covariance<algebra_t, 2>(
              meas, calib_cfg));

      // TODO: Does not work for line surfaces (same as in the CKF)!
      const auto H = details::convert_matrix<algebra_d, 2u, N>(
          measurement_selector::observation_model<algebra_t, 2>(meas, filtered,
                                                                false));
      const auto H_T = matrix::transpose(H);

      // Kalman gain from the filtered covariance: K = F H^T V^-1. The
      // predicted residual terms S^-1 and S^-1 y come from the forward pass
      const auto K =
          filtered_cov * H_T * masked_inverse<algebra_d>(V, meas.dimensions());
      const auto C_hat = matrix::identity<matrix_d>() - K * H;

      small_lambda_tilde = -1. * H_T *
                               details::convert_matrix<algebra_d, 2u, 1u>(
                                   cand.weighted_residual) +
                           matrix::transpose(C_hat) * small_lambda_hat;
      big_lambda_tilde = H_T *
                             details::convert_matrix<algebra_d, 2u, 2u>(
                                 cand.inv_residual_cov) *
                             H +
                         matrix::transpose(C_hat) * big_lambda_hat * C_hat;
    }

    track.constituent_links().at(i) = {edm::track_constituent_link::track_state,
                                       track_state_index};

    // The track parameters are the smoothed parameters on the first surface
    if (i == 0u) {
      track.params() = track_state.smoothed_params();
    }
  }

  return success;
}

/// Run the Kalman smoother in information form backwards over the track
/// state candidates of a seed and add the smoothed track states to the track
///
/// A backward information filter runs on the stored transport (full Jacobian,
/// process noise and predicted parameters between the measurements), instead
/// of propagating the track again. The backward information is combined with
/// the forward filter as a sum of information matrices:
/// C_s = (F^-1 + Y)^-1, x_s = x_f + C_s y. This avoids the cancellation of the
/// MBF smoother and is stable in single precision
///
/// @param cands         The track state candidates of the seed (filtered
///                      parameters, transport from the previous measurement
///                      surface, predicted parameters)
/// @param n_states      The number of track state candidates
/// @param calib_cfg     The measurement calibration configuration
/// @param measurements  The measurement collection
/// @param track         The output track (constituent links already sized)
/// @param states_view   The output track state collection
///
/// @returns false if the smoothing failed on a track state or a smoothed
///          covariance has invalid variances
template <detray::concepts::algebra algebra_t, typename track_t>
TRACCC_HOST_DEVICE inline bool smooth_pkf_track_info(
    const info_track_state_candidate<algebra_t>* cands,
    const unsigned int n_states, const measurement_selector::config& calib_cfg,
    const edm::measurement_collection::const_device& measurements,
    track_t track,
    typename edm::track_state_collection<algebra_t>::view states_view) {
  using scalar_t = detray::dscalar<algebra_t>;
  using matrix_t = bound_matrix<algebra_t>;
  using vector_t = bound_vector<algebra_t>;
  constexpr std::size_t N{e_bound_size};
  constexpr scalar_t pi{constant<scalar_t>::pi};

  typename edm::track_state_collection<algebra_t>::device track_states(
      states_view);

  // Backward information (measurements after the current state), relative
  // to the filtered parameters on the current surface
  matrix_t info_mat = matrix::zero<matrix_t>();
  vector_t info_vec = matrix::zero<vector_t>();

  bool success{true};
  for (unsigned int i = n_states; i-- > 0u;) {
    const info_track_state_candidate<algebra_t>& cand = cands[i];
    assert(cand.measurement_index < measurements.size());

    const unsigned int track_state_index = track_states.push_back(
        edm::make_track_state<algebra_t>(measurements, cand.measurement_index));
    auto track_state = track_states.at(track_state_index);

    track_state.set_hole(false);
    track_state.filtered_chi2() = cand.filtered_chi2;
    track_state.smoothed_chi2() = cand.filtered_chi2;
    track_state.backward_chi2() = cand.filtered_chi2;
    track_state.filtered_params() = cand.filtered_params;

    const bound_track_parameters<algebra_t>& filtered = cand.filtered_params;
    const vector_t& filtered_vec = filtered.vector();

    // Combine the forward filter with the backward information
    matrix_t filtered_cov_inv;
    matrix_t smoothed_cov;
    if (cholesky_inverse<algebra_t, N>(filtered.covariance(),
                                       filtered_cov_inv) &&
        cholesky_inverse<algebra_t, N>(filtered_cov_inv + info_mat,
                                       smoothed_cov)) {
      vector_t smoothed_vec = filtered_vec + smoothed_cov * info_vec;
      normalize_angles<algebra_t>(smoothed_vec);
      track_state.smoothed_params().vector() = smoothed_vec;
      track_state.smoothed_params().covariance() = smoothed_cov;
      track_state.set_smoothed(true);
      success = success &&
                traccc::details::has_valid_variances<algebra_t>(smoothed_cov);
    } else {
      track_state.smoothed_params() = filtered;
      track_state.set_smoothed(false);
      success = false;
    }

    track.constituent_links().at(i) = {edm::track_constituent_link::track_state,
                                       track_state_index};

    // The track parameters are the smoothed parameters on the first surface
    // (no Kalman update was done on the seed surface)
    if (i == 0u) {
      track.params() = track_state.smoothed_params();
      break;
    }

    // Add the measurement on this surface
    const edm::measurement meas = measurements.at(cand.measurement_index);
    const auto V =
        measurement_selector::calibrated_measurement_covariance<algebra_t, 2>(
            meas, calib_cfg);
    const auto m =
        measurement_selector::calibrated_measurement_position<algebra_t, 2>(
            meas, calib_cfg);
    // TODO: Does not work for line surfaces (same as in the CKF)!
    const auto H = measurement_selector::observation_model<algebra_t, 2>(
        meas, filtered, false);
    const auto HT_V_inv =
        matrix::transpose(H) * masked_inverse<algebra_t>(V, meas.dimensions());

    info_mat = info_mat + HT_V_inv * H;
    info_vec = info_vec + HT_V_inv * (m - H * filtered_vec);

    // Relative to the predicted parameters on this surface
    const bound_track_parameters<algebra_t>& predicted = cand.predicted_params;
    vector_t delta = filtered_vec - predicted.vector();
    scalar_t& d_phi = getter::element(delta, e_bound_phi, 0u);
    d_phi = (d_phi > pi) ? d_phi - 2.f * pi
                         : ((d_phi < -pi) ? d_phi + 2.f * pi : d_phi);
    info_vec = info_vec + info_mat * delta;

    // Remove the process noise since the previous measurement:
    // Q = P_pred - J F_prev J^T and (Y^-1 + Q)^-1 = (I + Y Q)^-1 Y, where
    // I + Y Q is well conditioned
    const matrix_t& jac = cand.jacobian;
    const matrix_t transported_cov =
        jac * cands[i - 1u].filtered_params.covariance() *
        matrix::transpose(jac);
    const matrix_t noise = predicted.covariance() - transported_cov;
    const matrix_t noise_inv =
        matrix::inverse(matrix::identity<matrix_t>() +
                        info_mat * (0.5f * (noise + matrix::transpose(noise))));
    info_mat = noise_inv * info_mat;
    info_vec = noise_inv * info_vec;

    // Transport to the previous measurement surface
    info_mat = matrix::transpose(jac) * info_mat * jac;
    info_vec = matrix::transpose(jac) * info_vec;
  }

  return success;
}

TRACCC_HOST_DEVICE inline void build_pkf_tracks(
    const global_index_t globalIndex, const finding_config& cfg,
    const progressive_kalman_filter_payload& payload) {
  using algebra_t = progressive_kalman_filter_payload::algebra_t;
  using scalar_t = progressive_kalman_filter_payload::scalar_t;

  if (globalIndex >= payload.seeds_view.size()) {
    return;
  }

  const auto seed_idx{static_cast<unsigned int>(globalIndex)};

  // Results of the progressive Kalman filter for this seed
  const vecmem::device_vector<const track_stats<scalar_t>> track_stats_vec(
      payload.track_stats_view);
  const track_stats<scalar_t> trk_stats = track_stats_vec.at(seed_idx);

  const bound_track_parameters_collection_types::const_device seeds(
      payload.seeds_view);
  const typename edm::measurement_collection::const_device measurements(
      payload.measurements_view);

  // Set the data pointer to the beginning of the range of the track
  const auto cand_offset{
      static_cast<unsigned int>(seed_idx * cfg.max_track_candidates_per_track)};

  const track_state_candidate_data<algebra_t> candidate_data(
      cfg.run_smoother, cand_offset, payload.track_cand_view,
      payload.filtered_track_cand_view, payload.full_track_cand_view,
      payload.info_track_cand_view);

  // Output tracks
  typename edm::track_collection<algebra_t>::device track_candidates(
      payload.tracks_view.tracks);

  assert(seed_idx < track_candidates.size());

  // Check track stats and build the new track object
  const unsigned int n_track_states{trk_stats.n_track_states};
  const int ndf_sum{static_cast<int>(trk_stats.ndf_sum) - 5};

  // Link the new states to the final track
  edm::track track = track_candidates.at(seed_idx);

  track.params() = seeds.at(seed_idx);
  track.ndf() = static_cast<scalar_t>(ndf_sum);
  track.chi2() = trk_stats.chi2_sum;
  track.pval() = prob(static_cast<scalar_t>(trk_stats.chi2_sum),
                      static_cast<scalar_t>(ndf_sum));
  track.nholes() = static_cast<unsigned int>(trk_stats.n_holes);
  track.constituent_links().resize(n_track_states);

  if (n_track_states == 0u) {
    track.fit_outcome() = track_fit_outcome::FAILURE_FITTER;
    return;
  }

  track.fit_outcome() = (cfg.run_smoother != smoother_type::e_none)
                            ? track_fit_outcome::SUCCESS
                            : track_fit_outcome::UNKNOWN;

  if (cfg.run_smoother == smoother_type::e_kalman_info) {
    if (!smooth_pkf_track_info(
            static_cast<const info_track_state_candidate<algebra_t>*>(
                candidate_data.ptr()),
            n_track_states, cfg.meas_calibration, measurements, track,
            payload.tracks_view.states)) {
      track.fit_outcome() = track_fit_outcome::FAILURE_SMOOTHER;
    }
    return;
  }

  if (cfg.run_smoother == smoother_type::e_mbf) {
    if (!smooth_pkf_track_mbf(
            static_cast<const full_track_state_candidate<algebra_t>*>(
                candidate_data.ptr()),
            n_track_states, cfg.meas_calibration, measurements, track,
            payload.tracks_view.states)) {
      track.fit_outcome() = track_fit_outcome::FAILURE_SMOOTHER;
    }
    return;
  }

  for (unsigned int link_idx = 0u; link_idx < n_track_states; ++link_idx) {
    TRACCC_DEBUG_DEVICE("Adding track state (local idx %d, global idx %d)",
                        link_idx, cand_offset + link_idx);

    traccc::track_state_from_candidate<algebra_t>(
        candidate_data.ptr(), cfg.run_smoother, link_idx, measurements, track,
        payload.tracks_view.states);
  }

  TRACCC_INFO_DEVICE(
      "Added track %d to track container (offset %d, #states %d, #tracks %d)",
      seed_idx, cand_offset, n_track_states, track_candidates.size());
}

}  // namespace traccc::device
