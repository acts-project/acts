// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/definitions/track_parametrization.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/measurement_helpers.hpp"
#include "traccc/edm/track_state_collection.hpp"
#include "traccc/finding/finding_config.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/finding/track_state_candidate.hpp"
#include "traccc/fitting/kalman_filter/gain_matrix_updater.hpp"
#include "traccc/fitting/kalman_filter/is_line_visitor.hpp"
#include "traccc/fitting/status_codes.hpp"
#include "traccc/utils/logging.hpp"

// detray include(s)
#include <detray/algebra/utils/approximately_equal.hpp>
#include <detray/definitions/navigation.hpp>
#include <detray/propagator/actors/parameter_updater.hpp>
#include <detray/propagator/base_actor.hpp>
#include <detray/utils/ranges/detail/iterator_functions.hpp>

namespace traccc {

/// Some statistics of a given candidate track
template <detray::concepts::scalar scalar_t>
struct track_stats {
  float chi2_sum{0.f};
  std::uint_least16_t n_track_states{0u};
  std::uint_least16_t ndf_sum{0u};
  std::uint_least16_t n_holes{0u};
  std::uint_least16_t n_consecutive_holes{0u};
};

/// Find the optimal next measurement and perform a Kalman update on it
template <detray::concepts::algebra algebra_t>
struct measurement_updater : detray::base_actor {
  /// Contains the current track states and some statistics
  struct state {
    using scalar_t = detray::dscalar<algebra_t>;

    constexpr state() = default;

    TRACCC_HOST_DEVICE
    explicit state(
        typename edm::measurement_collection::const_device measurements,
        vecmem::data::vector_view<unsigned int> meas_ranges_view,
        void* track_state_candidates, const smoother_type smoother)
        : m_cand_ptr{track_state_candidates},
          m_run_smoother{smoother},
          m_measurements{measurements},
          m_measurement_ranges{meas_ranges_view} {}

    /// Track states for the current track
    void* m_cand_ptr{nullptr};

    /// Statistics for the current track
    track_stats<scalar_t> m_stats{};

    /// Config params
    float max_chi2{0.f};
    /// Max no. of track states this actor can accumulate
    std::uint_least16_t max_n_track_states{100u};
    /// Max no. holes on track
    std::uint_least16_t max_n_holes{3u};
    /// Max no. consecutive holes on track
    std::uint_least16_t max_n_consecutive_holes{2u};

    /// The track candidate collection type pointed to
    smoother_type m_run_smoother{smoother_type::e_mbf};

    /// Calibration configuration
    traccc::measurement_selector::config m_calib_cfg{};

    /// MBF and information smoother: parameter updater state that
    /// accumulates the full Jacobian into the next track state candidate
    /// (not set otherwise)
    detray::actor::parameter_updater_mbf_state<algebra_t>* m_jacobian_state{
        nullptr};

    /// @returns the track state candidate with index @param idx for the MBF
    /// smoother
    TRACCC_HOST_DEVICE
    full_track_state_candidate<algebra_t>& mbf_candidate(
        const unsigned int idx) const {
      assert(m_run_smoother == smoother_type::e_mbf);
      return static_cast<full_track_state_candidate<algebra_t>*>(
          m_cand_ptr)[idx];
    }

    /// @returns the track state candidate with index @param idx for the
    /// information smoother
    TRACCC_HOST_DEVICE
    info_track_state_candidate<algebra_t>& info_candidate(
        const unsigned int idx) const {
      assert(m_run_smoother == smoother_type::e_kalman_info);
      return static_cast<info_track_state_candidate<algebra_t>*>(
          m_cand_ptr)[idx];
    }

    /// Measurement container
    typename edm::measurement_collection::const_device m_measurements{
        typename edm::measurement_collection::const_view{}};
    /// Per surface measurement index ranges into measurement cont.
    vecmem::device_vector<unsigned int> m_measurement_ranges{
        vecmem::data::vector_view<unsigned int>{}};
  };

  /// Select the optimal next measurement and run the KF update
  template <typename propagator_state_t>
  TRACCC_HOST_DEVICE void operator()(
      state& updater_state, propagator_state_t& propagation,
      detray::actor::parameter_transporter_result<algebra_t>&
          transporter_result) const {
    using scalar_t = detray::dscalar<algebra_t>;

    // Check for a valid measurement updater state
    assert(updater_state.m_cand_ptr != nullptr);

    auto& navigation = propagation.navigation();
    auto& stepping = propagation.stepping();

    // Measurements are only available on sensitive surfaces
    if (!navigation.is_on_sensitive()) {
      return;
    }

    // The surface was only reached due to the mask tolerance: the predicted
    // track does not cross it. Do not select a measurement here, which can
    // be wrong while the track parameters are still imprecise, and do not
    // count a hole
    if (navigation.is_edge_candidate()) {
      TRACCC_VERBOSE_HOST_DEVICE("Edge candidate: Continue propagation");
      return;
    }

    TRACCC_VERBOSE_HOST_DEVICE(
        "Actor: Update track parameters with new measurement...");

    // Get current detector surface (sensitive)
    const auto sf = navigation.current_surface();
    const bool is_line = detail::is_line(sf);
    assert(sf.is_sensitive());

    // Track parameters on the sensitive surface
    auto& bound_param = transporter_result.destination_params();

    TRACCC_DEBUG_HOST("-> Predicted param.:\n" << bound_param);
    assert(!bound_param.is_invalid());
    TRACCC_VERBOSE_HOST_DEVICE("-> Calculate predicted chi2:");

    // Find the measurement with the smallest predicted chi2
    const auto& measurements = updater_state.m_measurements;
    const candidate_measurement cand =
        measurement_selector::find_optimal_measurement(
            bound_param, measurements, updater_state.m_measurement_ranges,
            updater_state.m_calib_cfg, is_line);
    if (cand.chi2 < std::numeric_limits<scalar_t>::max()) {
      // HACK: Silence SonarCloud S3923
      static_cast<void>(cand.chi2);
      TRACCC_VERBOSE_HOST_DEVICE("Optimal measurement: %d (pred. chi2 = %f)",
                                 cand.meas_idx, cand.chi2);
    } else {
      TRACCC_VERBOSE_HOST_DEVICE("No measurement found");
    }

    // Run the KF update and add the track state
    const scalar_t max_chi2{updater_state.max_chi2};

    kalman_fitter_status res{kalman_fitter_status::ERROR_OTHER};

    if (cand.chi2 <= max_chi2) {
      const auto meas = measurements.at(cand.meas_idx);

      // Information smoother: record the predicted parameters (point of
      // linearization of the transport and process noise to this surface)
      if (updater_state.m_run_smoother == smoother_type::e_kalman_info) {
        updater_state.info_candidate(updater_state.m_stats.n_track_states)
            .predicted_params = bound_param;
      }

      // No Kalman update on the seed surface (first sensitive surface), the
      // same as in the CKF: keep the seed parameters and use the measurement
      // covariance for the position
      const bool on_seed_surface{updater_state.m_stats.n_track_states == 0u &&
                                 updater_state.m_stats.n_holes == 0u};
      if (on_seed_surface && !sf.has_material()) {
        // Update measurement covariance
        measurement_selector::set_seed_measurement_covariance<algebra_t>(
            bound_param.covariance(), meas, updater_state.m_calib_cfg);

        TRACCC_DEBUG_HOST("-> Updated track parameters:\n" << bound_param);

        res = kalman_fitter_status::SUCCESS;
      } else {
        // Predicted position on the surface
        const scalar_t pred_loc0{bound_param.bound_local()[0]};
        const scalar_t pred_loc1{bound_param.bound_local()[1]};

        // MBF smoother: record the predicted residual information, which
        // cannot be recovered precisely from the filtered parameters
        if (updater_state.m_run_smoother == smoother_type::e_mbf &&
            updater_state.m_jacobian_state != nullptr) {
          auto& mbf_cand =
              updater_state.mbf_candidate(updater_state.m_stats.n_track_states);
          const auto H = measurement_selector::observation_model<algebra_t, 2>(
              meas, bound_param, is_line);
          const auto V =
              measurement_selector::calibrated_measurement_covariance<algebra_t,
                                                                      2>(
                  meas, updater_state.m_calib_cfg);
          const auto m =
              measurement_selector::calibrated_measurement_position<algebra_t,
                                                                    2>(
                  meas, updater_state.m_calib_cfg);
          mbf_cand.inv_residual_cov = masked_inverse<algebra_t>(
              H * bound_param.covariance() * matrix::transpose(H) + V,
              meas.dimensions());
          mbf_cand.weighted_residual =
              mbf_cand.inv_residual_cov * (m - H * bound_param.vector());
        }

        // Run the Kalman update on the bound track params (in place!)
        constexpr gain_matrix_updater<algebra_t> kalman_updater{};
        res = kalman_updater(bound_param, meas, bound_param,
                             updater_state.m_calib_cfg, is_line);

        TRACCC_DEBUG_HOST("-> KF status: " << fitter_debug_msg{res}());

        // If the Kalman filter produced an invalid track state, exit
        if (res != kalman_fitter_status::SUCCESS && bound_param.is_invalid()) {
          navigation.exit();
          propagation.heartbeat(false);
        }

        propagation.set_particle(detail::correct_particle_hypothesis(
            stepping.particle_hypothesis(), bound_param));

        // Flag renavigation of the current candidate (unless overlap)
        if (math::fabs(navigation()) > 1.f * unit<scalar_t>::um) {
          // The navigation cache was built for the predicted track: if the
          // update moved the track by more than 1 mm, surfaces might be
          // missing from the cache -> re-initialize the volume
          constexpr scalar_t max_shift{1.f * unit<scalar_t>::mm};
          const scalar_t d_loc0{bound_param.bound_local()[0] - pred_loc0};
          const scalar_t d_loc1{bound_param.bound_local()[1] - pred_loc1};
          if (d_loc0 * d_loc0 + d_loc1 * d_loc1 > max_shift * max_shift) {
            TRACCC_VERBOSE_HOST_DEVICE(
                "-> Large Kalman update (shift %f mm): Re-navigate",
                math::sqrt(d_loc0 * d_loc0 + d_loc1 * d_loc1));
            navigation.set_no_trust();
          } else {
            navigation.set_high_trust();
          }
        } else {
          TRACCC_DEBUG_HOST_DEVICE(
              "-> Encountered overlap, jump to next surface");
        }
      }
    }

    // Abandon measurement in case of filter failure or no measurement found
    if (res != kalman_fitter_status::SUCCESS) [[unlikely]] {
      if (cand.chi2 > max_chi2) {
        TRACCC_WARNING_HOST_DEVICE(
            "Found hole: Continue propagation without update");
      } else {
        TRACCC_ERROR_HOST("KF failure: " << fitter_debug_msg{res}());
        TRACCC_ERROR_DEVICE("KF failure: %d", static_cast<int>(res));

        TRACCC_WARNING_HOST_DEVICE("Counting this as hole!");
      }
      updater_state.m_stats.n_holes++;
      updater_state.m_stats.n_consecutive_holes++;

      // If the total number of holes is too large, exit
      if (updater_state.m_stats.n_holes > updater_state.max_n_holes) {
        TRACCC_WARNING_HOST_DEVICE("Maximum total number of holes");
        navigation.exit();
        propagation.heartbeat(false);
      }

      // If the number of consecutive holes is too large, exit
      if (updater_state.m_stats.n_consecutive_holes >
          updater_state.max_n_consecutive_holes) {
        TRACCC_WARNING_HOST_DEVICE("Maximum number of consecutive holes");
        navigation.exit();
        propagation.heartbeat(false);
      }
    } else {
      // Make a track state and record the track parameters
      const auto i{static_cast<int>(updater_state.m_stats.n_track_states)};
      traccc::make_track_state_candidate(updater_state.m_cand_ptr,
                                         updater_state.m_run_smoother, i, cand,
                                         bound_param);

      // Update statistics
      updater_state.m_stats.n_consecutive_holes = 0u;
      updater_state.m_stats.ndf_sum += static_cast<std::uint_least16_t>(
          measurements.at(cand.meas_idx).dimensions());
      updater_state.m_stats.chi2_sum += cand.chi2;
      updater_state.m_stats.n_track_states++;
      TRACCC_VERBOSE_HOST(
          "trk states: " << updater_state.m_stats.n_track_states);

      if (updater_state.m_stats.n_track_states >=
          updater_state.max_n_track_states) {
        TRACCC_WARNING_HOST_DEVICE("Max. number of track states reached");
        navigation.exit();
        propagation.heartbeat(false);
      } else {
        // Add the new measurement and track data to the track candidate
        TRACCC_VERBOSE_HOST_DEVICE("Assigned measurement: %d", cand.meas_idx);

        // MBF smoother: accumulate the Jacobian to the next measurement in
        // the next candidate
        const unsigned int next_idx{updater_state.m_stats.n_track_states};
        if (updater_state.m_run_smoother == smoother_type::e_mbf &&
            updater_state.m_jacobian_state != nullptr) {
          auto& next_cand = updater_state.mbf_candidate(next_idx);
          next_cand.jacobian = matrix::identity<bound_matrix<algebra_t>>();
          updater_state.m_jacobian_state->set_full_jacobian(
              &next_cand.jacobian);
        }
        // Information smoother: accumulate the Jacobian to the next
        // measurement in the next candidate
        if (updater_state.m_run_smoother == smoother_type::e_kalman_info &&
            updater_state.m_jacobian_state != nullptr) {
          auto& next_cand = updater_state.info_candidate(next_idx);
          next_cand.jacobian = matrix::identity<bound_matrix<algebra_t>>();
          updater_state.m_jacobian_state->set_full_jacobian(
              &next_cand.jacobian);
        }
      }
    }

    transporter_result.status = propagation.is_alive()
                                    ? detray::actor::status::e_success
                                    : detray::actor::status::e_failure;
  }
};

}  // namespace traccc
