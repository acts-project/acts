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
#include "traccc/edm/track_container.hpp"
#include "traccc/edm/track_state_helpers.hpp"
#include "traccc/finding/actors/measurement_kalman_updater.hpp"
#include "traccc/finding/details/progressive_kalman_filter_types.hpp"
#include "traccc/finding/finding_config.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/finding/track_state_candidate.hpp"
#include "traccc/utils/logging.hpp"
#include "traccc/utils/particle.hpp"
#include "traccc/utils/prob.hpp"
#include "traccc/utils/propagation.hpp"

// VecMem include(s).
#include <vecmem/memory/memory_resource.hpp>

// System include(s).
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>

namespace traccc::details {

/// Follow a track with the progressive Kalman filter, from the seed or from
/// the surface where the propagation of the track paused before.
///
/// Concrete track finding algorithms can use this function with the
/// appropriate specializations, to find tracks on top of a specific detector
/// type, magnetic field type, and track finding configuration. Check the
/// track statistics with @c check_pkf_track_stats when the track is finished.
///
/// @tparam detector_t The (host) detector type to use
/// @tparam bfield_t   The magnetic field type to use
///
/// @param det                       The detector object
/// @param field                     The magnetic field object
/// @param measurements_view         All measurements in an event
/// @param measurement_ranges_view   Measurement index ranges per surface
/// @param seed                      The seed track parameters
/// @param seed_idx                  The index of the seed
/// @param track_state_candidate_ptr The track state candidates of the seed,
///                                  starting at the track state with index
///                                  @p first_cand_idx
/// @param first_cand_idx            Index of the first track state in
///                                  @p track_state_candidate_ptr: zero, or
///                                  the number of track states found before
///                                  the propagation paused
/// @param pause_n_track_states      Pause the propagation after this number
///                                  of new track states (zero: no pause, see
///                                  @c finding_config::pkf_pause_interval)
/// @param surfaces_view             Surface sequences for the Kalman smoother
/// @param cfg                       The track finding configuration
/// @param[in,out] resume            The data to resume the propagation: Input
///                                  if @p is_resumed, output if paused. The
///                                  track statistics are always written
///                                  (empty, if the seed is not followed)
/// @param is_resumed                Resume a paused propagation
///
/// @return true if the propagation paused (see
/// @c finding_config::pkf_pause_n_track_states)
template <detray::concepts::detector detector_t, typename bfield_t>
TRACCC_HOST_DEVICE inline bool progressive_kalman_filter_segment(
    const detector_t& det, const bfield_t& field,
    const typename edm::measurement_collection::const_view& measurements_view,
    const vecmem::data::vector_view<unsigned int> measurement_ranges_view,
    const bound_track_parameters<typename detector_t::algebra_type>& seed,
    const unsigned int seed_idx, void* track_state_candidate_ptr,
    const unsigned int first_cand_idx, const unsigned int pause_n_track_states,
    vecmem::data::jagged_vector_view<typename detector_t::surface_type>
        surfaces_view,
    const finding_config& cfg, pkf_resume_state<detector_t>& resume,
    const bool is_resumed) {
  using algebra_t = typename detector_t::algebra_type;
  using scalar_t = detray::dscalar<algebra_t>;

  // Detray propagation types
  using propagator_t = traccc::details::pkf_propagator_t<detector_t, bfield_t>;

  // Create the measurement container.
  typename edm::measurement_collection::const_device measurements{
      measurements_view};

  // Check if the seed should be forwarded to the KF
  if (!is_resumed) {
    TRACCC_INFO_HOST("Seed: " << seed_idx);
    TRACCC_VERBOSE_HOST_DEVICE("Seed: %d", seed_idx);
    TRACCC_DEBUG_HOST("Seed params:\n" << seed);

    const scalar_t q{
        detail::correct_particle_hypothesis(cfg.ptc_hypothesis, seed).charge()};
    if (seed.pT(q) <= static_cast<scalar_t>(cfg.min_pT) / 10.f) {
      TRACCC_WARNING_HOST_DEVICE(
          "Seed below min. transverse momentum: |pT| = %f MeV", seed.pT(q));
      resume.stats = {};
      return false;
    }
    if (seed.p(q) <= static_cast<scalar_t>(cfg.min_p) / 10.f) {
      TRACCC_WARNING_HOST_DEVICE("Seed below min. momentum: |p| = %f MeV",
                                 seed.p(q));
      resume.stats = {};
      return false;
    }
  }

  // Create detray propagator. It pauses after each volume switch to
  // synchronize the tracks (threads) before the actors run
  detray::propagation::config prop_cfg{cfg.propagation};
  prop_cfg.pause_on_portal = true;
  propagator_t propagator(prop_cfg);

  // Start from the seed or from the filtered parameters of the surface where
  // the propagation paused
  const bound_track_parameters<algebra_t>& start_params{
      is_resumed ? resume.params : seed};

  // Construct propagation state
  typename propagator_t::state propagation(start_params, field, det);
  propagation.set_particle(
      detail::correct_particle_hypothesis(cfg.ptc_hypothesis, start_params));

  // Pathlimit aborter
  typename detray::actor::pathlimit_aborter<scalar_t>::state path_aborter_state;
  // Momentum aborter
  typename detray::actor::momentum_aborter<scalar_t>::state
      momentum_aborter_state{};
  // Track parameter transporter
  typename detray::actor::parameter_updater_mbf_state<algebra_t> updater_state{
      cfg.propagation, start_params};
  // Material interactor
  typename detray::actor::pointwise_material_interactor<algebra_t>::state
      interactor_state;
  // Do the measurement selection
  typename traccc::measurement_updater<algebra_t>::state meas_updater_state{
      measurements, measurement_ranges_view, track_state_candidate_ptr,
      cfg.run_smoother};
  meas_updater_state.m_first_cand_idx = first_cand_idx;
  // Collect the surface geometry identifiers for the Kalman smoother. Without
  // the Kalman smoother, no sequence buffer is allocated: use an empty
  // sequence, which the sequencer skips
  using surface_t = typename detector_t::surface_type;
  typename detray::actor::surface_sequencer<surface_t>::state sequencer_state{
      vecmem::device_vector<surface_t>(
          cfg.run_smoother == smoother_type::e_kalman
              ? *(surfaces_view.ptr() + seed_idx)
              : vecmem::data::vector_view<surface_t>{})};

  path_aborter_state.set_path_limit(cfg.propagation.stepping.path_limit);
  momentum_aborter_state.min_pT(static_cast<scalar_t>(cfg.min_pT));
  momentum_aborter_state.min_p(static_cast<scalar_t>(cfg.min_p));

  meas_updater_state.max_chi2 = cfg.chi2_max;
  meas_updater_state.max_n_track_states =
      static_cast<std::uint_least16_t>(cfg.max_track_candidates_per_track);
  meas_updater_state.max_n_holes =
      static_cast<std::uint_least16_t>(cfg.max_num_skipping_per_cand);
  meas_updater_state.max_n_consecutive_holes =
      static_cast<std::uint_least16_t>(cfg.max_num_consecutive_skipped);
  meas_updater_state.m_calib_cfg = cfg.meas_calibration;
  // The surface sequence of the Kalman smoother cannot be resumed
  meas_updater_state.pause_n_track_states =
      cfg.run_smoother == smoother_type::e_kalman
          ? 0u
          : static_cast<std::uint_least16_t>(pause_n_track_states);

  if (is_resumed) {
    meas_updater_state.m_stats = resume.stats;
    propagation.stepping().set_path_lengths(resume.path_length,
                                            resume.abs_path_length);
    propagation.navigation().restore(resume.navigation);
  }

  // MBF and information smoother: accumulate the full Jacobian between two
  // measurements in the track state candidate of the next measurement (the
  // propagation pauses on the surface of the last measurement)
  if (needs_transport(cfg.run_smoother)) {
    auto& next_cand = meas_updater_state.full_candidate(
        meas_updater_state.m_stats.n_track_states);
    next_cand.jacobian = matrix::identity<bound_matrix<algebra_t>>();
    updater_state.set_full_jacobian(&next_cand.jacobian);
    meas_updater_state.m_jacobian_state = &updater_state;
  }

  auto actor_states =
      detray::tie(path_aborter_state, sequencer_state, updater_state,
                  interactor_state, meas_updater_state, momentum_aborter_state);

  // A resumed track can have the maximum number of holes
  assert(meas_updater_state.m_stats.n_holes <= cfg.max_num_skipping_per_cand);
  assert(meas_updater_state.m_stats.n_consecutive_holes <=
         cfg.max_num_consecutive_skipped);

  // Run the measurement selection on the seed surface, but do not rerun it
  // when resuming
  updater_state.notify_on_initial(!is_resumed);

  // Resume after each pause on a portal: All threads that paused come
  // together here and run the actors on their surface together (one call
  // site, to avoid a second copy of the propagation loop)
  do {
    propagator.propagate(propagation, actor_states);
  } while (propagation.is_alive());

  resume.stats = meas_updater_state.m_stats;

  // Only resume, if the measurement updater paused the propagation (and no
  // other actor stopped it afterwards)
  if (meas_updater_state.m_is_paused && propagator.is_paused(propagation)) {
    resume.params = updater_state.bound_params();
    resume.navigation = propagation.navigation().take_snapshot();
    resume.path_length = propagation.stepping().path_length();
    resume.abs_path_length = propagation.stepping().abs_path_length();

    return true;
  }

  // Make the recorded surface sequence visible to the Kalman smoother
  sequencer_state.finalize();

  return false;
}

/// Check the statistics of a track that the progressive Kalman filter found
///
/// @param trk_stats The track statistics
/// @param seed_idx  The index of the seed
/// @param cfg       The track finding configuration
///
/// @return the track statistics, or empty statistics for a bad track
template <detray::concepts::scalar scalar_t>
TRACCC_HOST_DEVICE inline track_stats<scalar_t> check_pkf_track_stats(
    const track_stats<scalar_t>& trk_stats,
    [[maybe_unused]] const unsigned int seed_idx, const finding_config& cfg) {
  TRACCC_VERBOSE_HOST_DEVICE("Track following finished. Building track...");

  const unsigned int n_track_states{trk_stats.n_track_states};

  TRACCC_VERBOSE_HOST_DEVICE(
      "Found track for seed %d: (%d track states, %d holes)", seed_idx,
      n_track_states, trk_stats.n_holes);

  assert(n_track_states <= cfg.max_track_candidates_per_track);
  bool good_track{true};
  if (n_track_states < cfg.min_track_candidates_per_track) {
    TRACCC_WARNING_HOST_DEVICE("Short track (%d track states): discarding",
                               n_track_states);
    good_track = false;
  }

  // Check track stats
  const int ndf_sum{static_cast<int>(trk_stats.ndf_sum) - 5};
  if (good_track && ndf_sum < 0) {
    TRACCC_ERROR_HOST_DEVICE("Negative NDF sum for track: discarding");
    good_track = false;
  }

  if (good_track && trk_stats.n_holes > cfg.max_num_skipping_per_cand + 1) {
    TRACCC_ERROR_HOST_DEVICE("Hole count incorrect: max = %d, found = %d",
                             cfg.max_num_skipping_per_cand, trk_stats.n_holes);
  }

  if (good_track &&
      trk_stats.n_consecutive_holes > cfg.max_num_consecutive_skipped + 1) {
    TRACCC_ERROR_HOST_DEVICE(
        "Consecutive hole count incorrect: max = %d, found = %d",
        cfg.max_num_consecutive_skipped, trk_stats.n_consecutive_holes);
  }

  // Return the collected track statistics for further evaluation
  return good_track ? trk_stats : traccc::track_stats<scalar_t>{};
}

}  // namespace traccc::details
