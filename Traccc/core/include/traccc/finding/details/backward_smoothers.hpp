// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/common.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/definitions/track_parametrization.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/edm/track_state_helpers.hpp"
#include "traccc/finding/finding_config.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/fitting/details/check_covariance.hpp"
#include "traccc/utils/matrix_helpers.hpp"

namespace traccc::details {

/// Predicted residual terms of a Kalman update
template <detray::concepts::algebra algebra_t>
struct predicted_residual {
  /// Inverse of the predicted residual covariance S^-1 = (H P H^T + V)^-1
  detray::dmatrix<algebra_t, 2, 2> inv_cov{};
  /// Predicted residual weighted by its inverse covariance S^-1 (m - H x)
  detray::dmatrix<algebra_t, 2, 1> weighted{};
};

/// Calculate the predicted residual terms of a Kalman update
///
/// @tparam algebra_t the algebra type
/// @tparam measurement_t the measurement proxy type
///
/// @param meas the measurement on the surface
/// @param predicted the predicted track parameters on the surface
/// @param calib_cfg the measurement calibration configuration
/// @param is_line whether the surface is a line surface
///
/// @returns the inverse predicted residual covariance and the weighted
///          predicted residual
template <detray::concepts::algebra algebra_t, typename measurement_t>
TRACCC_HOST_DEVICE inline predicted_residual<algebra_t>
predicted_residual_terms(const measurement_t& meas,
                         const bound_track_parameters<algebra_t>& predicted,
                         const measurement_selector::config& calib_cfg,
                         const bool is_line) {
  const auto H = measurement_selector::observation_model<algebra_t, 2>(
      meas, predicted, is_line);
  const auto V =
      measurement_selector::calibrated_measurement_covariance<algebra_t, 2>(
          meas, calib_cfg);
  const auto m =
      measurement_selector::calibrated_measurement_position<algebra_t, 2>(
          meas, calib_cfg);

  predicted_residual<algebra_t> res;
  res.inv_cov = masked_inverse<algebra_t>(
      H * predicted.covariance() * matrix::transpose(H) + V, meas.dimensions());
  res.weighted = res.inv_cov * (m - H * predicted.vector());

  return res;
}

/// Number of measurement surfaces at the start of the track, on which the
/// MBF smoother result is replaced by @c smooth_from_next_state. There, the
/// filtered covariance can still be the wide seed covariance, and the MBF
/// smoother loses the precision in single precision (cancellation)
inline constexpr unsigned int n_mbf_rts_states{2u};

/// Calculate the smoothed parameters on a measurement surface from the
/// smoothed parameters on the next measurement surface
///
/// Rauch-Tung-Striebel step with G = F J^T P^-1 and Q = P - J F J^T:
/// x_s = x_f + G (x_s' - x_p') and
/// P_s = (I - G J) F (I - G J)^T + G (Q + P_s') G^T.
/// The covariance is a sum of positive semi-definite terms, which avoids the
/// cancellation of the MBF smoother on the first surfaces, where the filtered
/// covariance can still be the wide seed covariance
///
/// @tparam algebra_t the algebra type
///
/// @param filtered the filtered parameters on the current surface
/// @param jac the full Jacobian from the current to the next surface
/// @param next_predicted the predicted parameters on the next surface
/// @param next_smoothed the smoothed parameters on the next surface
/// @param[out] smoothed the smoothed parameters on the current surface (vector
///                      and covariance), not changed if the step fails
///
/// @returns false if the predicted covariance could not be inverted
template <detray::concepts::algebra algebra_t>
TRACCC_HOST_DEVICE inline bool smooth_from_next_state(
    const bound_track_parameters<algebra_t>& filtered,
    const bound_matrix<algebra_t>& jac,
    const bound_track_parameters<algebra_t>& next_predicted,
    const bound_track_parameters<algebra_t>& next_smoothed,
    bound_track_parameters<algebra_t>& smoothed) {
  using scalar_t = detray::dscalar<algebra_t>;
  using matrix_t = bound_matrix<algebra_t>;
  using vector_t = bound_vector<algebra_t>;
  constexpr scalar_t pi{constant<scalar_t>::pi};

  const matrix_t& F = filtered.covariance();
  const matrix_t& P = next_predicted.covariance();

  // With a wide seed covariance, the predicted covariance can be numerically
  // singular (strong correlations): retry with a small regularization of
  // the diagonal, relative to the diagonal elements
  matrix_t P_inv;
  bool inverted{cholesky_inverse<algebra_t, e_bound_size>(P, P_inv)};
  for (scalar_t reg = 1e-6f; !inverted && reg < 2e-4f; reg *= 10.f) {
    matrix_t P_reg = P;
    for (unsigned int i = 0u; i < e_bound_size; ++i) {
      getter::element(P_reg, i, i) *= (1.f + reg);
    }
    inverted = cholesky_inverse<algebra_t, e_bound_size>(P_reg, P_inv);
  }
  if (!inverted) {
    return false;
  }

  const matrix_t jac_T = matrix::transpose(jac);
  const matrix_t G = F * jac_T * P_inv;
  const matrix_t A = matrix::identity<matrix_t>() - G * jac;
  matrix_t Q = P - jac * F * jac_T;
  symmetrize<algebra_t, e_bound_size>(Q);

  vector_t delta = next_smoothed.vector() - next_predicted.vector();
  scalar_t& d_phi = getter::element(delta, e_bound_phi, 0u);
  d_phi = (d_phi > pi) ? d_phi - 2.f * pi
                       : ((d_phi < -pi) ? d_phi + 2.f * pi : d_phi);

  vector_t smoothed_vec = filtered.vector() + G * delta;
  normalize_angles<algebra_t>(smoothed_vec);
  smoothed.vector() = smoothed_vec;
  smoothed.covariance() =
      A * F * matrix::transpose(A) +
      G * (Q + next_smoothed.covariance()) * matrix::transpose(G);
  symmetrize<algebra_t, e_bound_size>(smoothed.covariance());

  return true;
}

/// Backward pass of the Modified Bryson-Frazier (MBF) smoother
///
/// Formulated with the filtered parameters: x_s = x_f - F lambda_hat and
/// P_s = F - F Lambda_hat F. The matrices Lambda and P_s are symmetrized
/// after every update, to limit the effect of rounding errors in single
/// precision. Call @c smooth and then @c add_measurement for
/// every measurement, from the last to the first measurement of the track.
///
/// @tparam algebra_t the algebra type
template <detray::concepts::algebra algebra_t>
class mbf_smoother {
  using matrix_t = bound_matrix<algebra_t>;
  using vector_t = bound_vector<algebra_t>;

 public:
  /// Calculate the smoothed parameters on the current measurement surface
  ///
  /// @param filtered the filtered parameters on the current surface
  /// @param jac_to_next the full Jacobian from the current to the next
  ///                    measurement surface (nullptr for the last measurement)
  /// @param[out] smoothed the smoothed parameters (vector and covariance)
  TRACCC_HOST_DEVICE inline void smooth(
      const bound_track_parameters<algebra_t>& filtered,
      const matrix_t* jac_to_next,
      bound_track_parameters<algebra_t>& smoothed) {
    transport(jac_to_next);

    const matrix_t& filtered_cov = filtered.covariance();

    smoothed.vector() = filtered.vector() - filtered_cov * m_small_lambda_hat;
    smoothed.covariance() =
        filtered_cov - (filtered_cov * m_big_lambda_hat * filtered_cov);
    symmetrize<algebra_t, e_bound_size>(smoothed.covariance());
  }

  /// Add the measurement on the current surface to the smoothing information
  ///
  /// @param meas the measurement on the current surface
  /// @param calib_cfg the measurement calibration configuration
  /// @param filtered the filtered parameters on the current surface
  /// @param residual the predicted residual terms on the current surface
  template <typename measurement_t>
  TRACCC_HOST_DEVICE inline void add_measurement(
      const measurement_t& meas, const measurement_selector::config& calib_cfg,
      const bound_track_parameters<algebra_t>& filtered,
      const predicted_residual<algebra_t>& residual) {
    const auto V =
        measurement_selector::calibrated_measurement_covariance<algebra_t, 2>(
            meas, calib_cfg);

    // TODO: Does not work for line surfaces!
    const auto H = measurement_selector::observation_model<algebra_t, 2>(
        meas, filtered, false);
    const auto H_T = matrix::transpose(H);

    // Kalman gain from the filtered covariance: K = F H^T V^-1
    const auto K = filtered.covariance() * H_T *
                   masked_inverse<algebra_t>(V, meas.dimensions());
    const auto C_hat = matrix::identity<matrix_t>() - K * H;

    m_small_lambda_tilde = -1.f * H_T * residual.weighted +
                           matrix::transpose(C_hat) * m_small_lambda_hat;
    m_big_lambda_tilde = H_T * residual.inv_cov * H +
                         matrix::transpose(C_hat) * m_big_lambda_hat * C_hat;
    symmetrize<algebra_t, e_bound_size>(m_big_lambda_tilde);
  }

  /// Transport the smoothing information from the next measurement surface
  ///
  /// @param jac_to_next the full Jacobian from the current to the next
  ///                    measurement surface (nullptr for the last measurement)
  TRACCC_HOST_DEVICE inline void transport(const matrix_t* jac_to_next) {
    if (jac_to_next != nullptr) {
      const matrix_t& jac = *jac_to_next;
      m_small_lambda_hat = matrix::transpose(jac) * m_small_lambda_tilde;
      m_big_lambda_hat = matrix::transpose(jac) * m_big_lambda_tilde * jac;
      symmetrize<algebra_t, e_bound_size>(m_big_lambda_hat);
    } else {
      m_small_lambda_hat = matrix::zero<vector_t>();
      m_big_lambda_hat = matrix::zero<matrix_t>();
    }
  }

 private:
  vector_t m_small_lambda_tilde = matrix::zero<vector_t>();
  matrix_t m_big_lambda_tilde = matrix::zero<matrix_t>();
  vector_t m_small_lambda_hat = matrix::zero<vector_t>();
  matrix_t m_big_lambda_hat = matrix::zero<matrix_t>();
};

/// Backward pass of the Kalman smoother in information form
///
/// A backward information filter runs on the stored transport (full Jacobian,
/// process noise and predicted parameters between the measurements), instead
/// of propagating the track again. The backward information is combined with
/// the forward filter as a sum of information matrices:
/// C_s = (F^-1 + Y)^-1, x_s = x_f + C_s y. Call @c smooth and then
/// @c add_measurement_and_transport for every measurement, from the last to
/// the first measurement of the track.
///
/// @tparam algebra_t the algebra type
template <detray::concepts::algebra algebra_t>
class info_smoother {
  using scalar_t = detray::dscalar<algebra_t>;
  using matrix_t = bound_matrix<algebra_t>;
  using vector_t = bound_vector<algebra_t>;
  static constexpr std::size_t N{e_bound_size};

 public:
  /// Calculate the smoothed parameters on the current measurement surface
  ///
  /// @param filtered the filtered parameters on the current surface
  /// @param[out] smoothed the smoothed parameters (the caller checks the
  ///                      smoothed variances)
  TRACCC_HOST_DEVICE inline void smooth(
      const bound_track_parameters<algebra_t>& filtered,
      bound_track_parameters<algebra_t>& smoothed) const {
    // C_s = (F^-1 + Y)^-1 = F (I + Y F)^-1: the filtered covariance F is not
    // inverted, since it can be close to singular (e.g. after a tight prior).
    // The eigenvalues of I + Y F are >= 1
    const matrix_t& F = filtered.covariance();
    matrix_t smoothed_cov =
        F * matrix::inverse(matrix::identity<matrix_t>() + m_info_mat * F);
    symmetrize<algebra_t, e_bound_size>(smoothed_cov);

    vector_t smoothed_vec = filtered.vector() + smoothed_cov * m_info_vec;
    normalize_angles<algebra_t>(smoothed_vec);
    smoothed.vector() = smoothed_vec;
    smoothed.covariance() = smoothed_cov;
  }

  /// Add the measurement on the current surface to the backward information
  /// and transport it to the previous measurement surface
  ///
  /// @param meas the measurement on the current surface
  /// @param calib_cfg the measurement calibration configuration
  /// @param filtered the filtered parameters on the current surface
  /// @param predicted the predicted parameters on the current surface
  /// @param jac the full Jacobian from the previous to the current
  ///            measurement surface
  /// @param prev_filtered_cov the filtered covariance on the previous
  ///                          measurement surface
  template <typename measurement_t>
  TRACCC_HOST_DEVICE inline void add_measurement_and_transport(
      const measurement_t& meas, const measurement_selector::config& calib_cfg,
      const bound_track_parameters<algebra_t>& filtered,
      const bound_track_parameters<algebra_t>& predicted, const matrix_t& jac,
      const matrix_t& prev_filtered_cov) {
    constexpr scalar_t pi{constant<scalar_t>::pi};

    const vector_t& filtered_vec = filtered.vector();

    // Add the measurement on this surface
    const auto V =
        measurement_selector::calibrated_measurement_covariance<algebra_t, 2>(
            meas, calib_cfg);
    const auto m =
        measurement_selector::calibrated_measurement_position<algebra_t, 2>(
            meas, calib_cfg);
    // TODO: Does not work for line surfaces!
    const auto H = measurement_selector::observation_model<algebra_t, 2>(
        meas, filtered, false);
    const auto HT_V_inv =
        matrix::transpose(H) * masked_inverse<algebra_t>(V, meas.dimensions());

    m_info_mat = m_info_mat + HT_V_inv * H;
    m_info_vec = m_info_vec + HT_V_inv * (m - H * filtered_vec);

    // Relative to the predicted parameters on this surface
    vector_t delta = filtered_vec - predicted.vector();
    scalar_t& d_phi = getter::element(delta, e_bound_phi, 0u);
    d_phi = (d_phi > pi) ? d_phi - 2.f * pi
                         : ((d_phi < -pi) ? d_phi + 2.f * pi : d_phi);
    m_info_vec = m_info_vec + m_info_mat * delta;

    // Remove the process noise since the previous measurement:
    // Q = P_pred - J F_prev J^T and (Y^-1 + Q)^-1 = (I + Y Q)^-1 Y, where
    // I + Y Q is well conditioned
    const matrix_t transported_cov =
        jac * prev_filtered_cov * matrix::transpose(jac);
    matrix_t noise = predicted.covariance() - transported_cov;
    symmetrize<algebra_t, e_bound_size>(noise);
    const matrix_t noise_inv =
        matrix::inverse(matrix::identity<matrix_t>() + m_info_mat * noise);
    m_info_mat = noise_inv * m_info_mat;
    m_info_vec = noise_inv * m_info_vec;

    // Transport to the previous measurement surface
    m_info_mat = matrix::transpose(jac) * m_info_mat * jac;
    m_info_vec = matrix::transpose(jac) * m_info_vec;
  }

 private:
  /// Backward information (measurements after the current state), relative
  /// to the filtered parameters on the current surface
  /// @{
  matrix_t m_info_mat = matrix::zero<matrix_t>();
  vector_t m_info_vec = matrix::zero<vector_t>();
  /// @}
};

/// Backward smoother of the track finding: runs the MBF smoother or the
/// Kalman smoother in information form on the data that was collected during
/// the track finding (filtered and predicted parameters, full Jacobian
/// between the measurement surfaces). Call @c smooth for every measurement,
/// from the last to the first measurement of the track.
///
/// @tparam algebra_t the algebra type
template <detray::concepts::algebra algebra_t>
class backward_smoother {
  using matrix_t = bound_matrix<algebra_t>;
  using parameters_t = bound_track_parameters<algebra_t>;

 public:
  /// Data of the previous measurement surface (unset for the first one)
  struct previous_state {
    /// Full Jacobian from the previous to the current surface
    const matrix_t* jac{nullptr};
    /// Filtered covariance on the previous surface
    const matrix_t* filtered_cov{nullptr};
  };

  /// Data of the next measurement surface (unset for the last one)
  struct next_state {
    /// Full Jacobian from the current to the next surface
    const matrix_t* jac{nullptr};
    /// Predicted parameters on the next surface
    const parameters_t* predicted{nullptr};
    /// Smoothed parameters on the next surface
    const parameters_t* smoothed{nullptr};
  };

  /// Constructor
  ///
  /// @param type the type of smoother: MBF smoother for
  ///             @c smoother_type::e_mbf, otherwise information form
  TRACCC_HOST_DEVICE explicit backward_smoother(const smoother_type type)
      : m_run_mbf{type == smoother_type::e_mbf} {}

  /// Calculate the smoothed parameters on the current measurement surface
  /// and add the measurement to the smoothing information
  ///
  /// @param meas the measurement on the current surface
  /// @param calib_cfg the measurement calibration configuration
  /// @param position the index of the current surface on the track
  /// @param filtered the filtered parameters on the current surface
  /// @param predicted the predicted parameters on the current surface
  /// @param prev the data of the previous measurement surface
  /// @param next the data of the next measurement surface
  /// @param[out] smoothed the smoothed parameters (vector and covariance), or
  ///                      the filtered parameters, if the smoothing failed
  ///
  /// @returns false if the smoothing failed or the smoothed covariance has
  ///          invalid variances
  template <typename measurement_t>
  TRACCC_HOST_DEVICE inline bool smooth(
      const measurement_t& meas, const measurement_selector::config& calib_cfg,
      const unsigned int position, const parameters_t& filtered,
      const parameters_t& predicted, const previous_state& prev,
      const next_state& next, parameters_t& smoothed) {
    // TODO: Does not work for line surfaces!
    if (m_run_mbf) {
      // On the first measurement surfaces, the filtered covariance can still
      // be the wide seed covariance: avoid the cancellation of the MBF
      // smoother there, if possible
      if (next.jac != nullptr && position < n_mbf_rts_states &&
          smooth_from_next_state(filtered, *next.jac, *next.predicted,
                                 *next.smoothed, smoothed)) {
        m_mbf.transport(next.jac);
      } else {
        m_mbf.smooth(filtered, next.jac, smoothed);
      }

      if (prev.jac != nullptr) {
        m_mbf.add_measurement(
            meas, calib_cfg, filtered,
            predicted_residual_terms(meas, predicted, calib_cfg, false));
      }
    } else {
      m_info.smooth(filtered, smoothed);

      if (prev.jac != nullptr) {
        m_info.add_measurement_and_transport(meas, calib_cfg, filtered,
                                             predicted, *prev.jac,
                                             *prev.filtered_cov);
      }
    }

    // Same checks of the smoothed covariance for all smoothers
    const bool success{has_valid_variances<algebra_t>(smoothed.covariance())};
    if (!success) {
      smoothed = filtered;
    }

    return success;
  }

 private:
  bool m_run_mbf{true};
  mbf_smoother<algebra_t> m_mbf{};
  info_smoother<algebra_t> m_info{};
};

/// Add a new track state for a measurement and fill the filtered data
///
/// @param track_states the track state collection
/// @param measurements the measurement collection
/// @param meas_idx the index of the measurement
/// @param chi2 the filtered chi2
/// @param filtered the filtered parameters
///
/// @returns the index of the new track state
template <detray::concepts::algebra algebra_t, typename track_states_t,
          typename measurements_t>
TRACCC_HOST_DEVICE inline unsigned int make_smoothed_track_state(
    track_states_t& track_states, const measurements_t& measurements,
    const unsigned int meas_idx, const detray::dscalar<algebra_t> chi2,
    const bound_track_parameters<algebra_t>& filtered) {
  const unsigned int track_state_index = track_states.push_back(
      edm::make_track_state<algebra_t>(measurements, meas_idx));
  auto track_state = track_states.at(track_state_index);

  track_state.set_hole(false);
  // TODO: The fact that we store the chi2 three times is nonsense.
  track_state.filtered_chi2() = chi2;
  track_state.smoothed_chi2() = chi2;
  track_state.backward_chi2() = chi2;
  track_state.filtered_params() = filtered;

  return track_state_index;
}

}  // namespace traccc::details
