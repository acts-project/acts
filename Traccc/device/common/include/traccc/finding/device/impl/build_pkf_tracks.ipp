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
#include "traccc/finding/details/backward_smoothers.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/finding/track_state_candidate.hpp"
#include "traccc/utils/logging.hpp"
#include "traccc/utils/prob.hpp"

namespace traccc::device {

/// Access to the track state candidates of a seed, which are stored in
/// chunks of equal size (or in one chunk)
///
/// @tparam cand_t The track state candidate type
template <typename cand_t>
struct pkf_seed_candidates {
  /// The chunks of the seed, in the order of the track states
  void* const* chunks{nullptr};
  /// Number of track state candidates per chunk
  unsigned int n_cands_per_chunk{0u};

  /// @returns the chunk that contains the track state candidate @p i
  TRACCC_HOST_DEVICE
  void* chunk(const unsigned int i) const {
    return chunks[i / n_cands_per_chunk];
  }

  /// @returns the track state candidate @p i
  TRACCC_HOST_DEVICE
  cand_t& operator[](const unsigned int i) const {
    return static_cast<cand_t*>(chunk(i))[i % n_cands_per_chunk];
  }
};

/// Run the backward smoother (MBF or information form) over the track state
/// candidates of a seed and add the smoothed track states to the track
///
/// @param cands         Access to the track state candidates of the seed
///                      (filtered parameters, Jacobian from the previous
///                      measurement surface, predicted parameters)
/// @param n_states      The number of track state candidates
/// @param smoother      The type of smoother to run
/// @param calib_cfg     The measurement calibration configuration
/// @param measurements  The measurement collection
/// @param track         The output track (constituent links already sized)
/// @param states_view   The output track state collection
///
/// @returns false if the smoothing failed on a track state
template <detray::concepts::algebra algebra_t, typename track_t>
TRACCC_HOST_DEVICE inline bool smooth_pkf_track(
    const pkf_seed_candidates<const full_track_state_candidate<algebra_t>>&
        cands,
    const unsigned int n_states, const smoother_type smoother,
    const measurement_selector::config& calib_cfg,
    const edm::measurement_collection::const_device& measurements,
    track_t track,
    typename edm::track_state_collection<algebra_t>::view states_view) {
  using backward_smoother_t = traccc::details::backward_smoother<algebra_t>;

  typename edm::track_state_collection<algebra_t>::device track_states(
      states_view);

  backward_smoother_t backward_smoother{smoother};
  bool success{true};

  for (unsigned int i = n_states; i-- > 0u;) {
    const full_track_state_candidate<algebra_t>& cand = cands[i];
    assert(cand.measurement_index < measurements.size());

    const unsigned int track_state_index =
        traccc::details::make_smoothed_track_state<algebra_t>(
            track_states, measurements, cand.measurement_index,
            cand.filtered_chi2, cand.filtered_params);
    auto track_state = track_states.at(track_state_index);

    // The Jacobian of a candidate starts on the previous surface
    typename backward_smoother_t::previous_state prev{};
    if (i > 0u) {
      prev = {&cand.jacobian, &(cands[i - 1u].filtered_params.covariance())};
    }
    typename backward_smoother_t::next_state next{};
    if (i + 1u < n_states) {
      next = {&(cands[i + 1u].jacobian), &(cands[i + 1u].predicted_params),
              &(track_states.at(track.constituent_links().at(i + 1u).index)
                    .smoothed_params())};
    }

    const bool smoothed{backward_smoother.smooth(
        measurements.at(cand.measurement_index), calib_cfg, i,
        cand.filtered_params, cand.predicted_params, prev, next,
        track_state.smoothed_params())};
    track_state.set_smoothed(smoothed);
    success = success && smoothed;

    track.constituent_links().at(i) = {edm::track_constituent_link::track_state,
                                       track_state_index};
  }

  // The track parameters are the smoothed parameters on the first surface
  if (n_states > 0u) {
    track.params() = track_states.at(track.constituent_links().at(0u).index)
                         .smoothed_params();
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

  // Output track index and seed index of the track
  const auto track_idx{static_cast<unsigned int>(globalIndex)};
  const vecmem::device_vector<const unsigned int> seed_ids(
      payload.seed_ids_view);
  const unsigned int seed_idx{seed_ids.size() == 0u ? track_idx
                                                    : seed_ids.at(track_idx)};

  // Results of the progressive Kalman filter for this seed
  const vecmem::device_vector<const track_stats<scalar_t>> track_stats_vec(
      payload.track_stats_view);
  const track_stats<scalar_t> trk_stats = track_stats_vec.at(seed_idx);

  const bound_track_parameters_collection_types::const_device seeds(
      payload.seeds_view);
  const typename edm::measurement_collection::const_device measurements(
      payload.measurements_view);

  // The track state candidates of the seed: in chunks, or in the range of
  // the seed
  const vecmem::device_vector<void*> cand_chunks(payload.cand_chunks_view);
  void* seed_range_ptr{nullptr};
  void* const* chunks{&seed_range_ptr};
  unsigned int n_cands_per_chunk{cfg.max_track_candidates_per_track};
  if (cand_chunks.size() == 0u) {
    seed_range_ptr =
        track_state_candidate_data<algebra_t>(
            cfg.run_smoother, seed_idx * cfg.max_track_candidates_per_track,
            payload.track_cand_view, payload.filtered_track_cand_view,
            payload.full_track_cand_view)
            .ptr();
  } else {
    chunks = cand_chunks.data() + seed_idx * payload.n_chunks_per_seed(cfg);
    n_cands_per_chunk = payload.n_cands_per_chunk;
  }

  // Output tracks
  typename edm::track_collection<algebra_t>::device track_candidates(
      payload.tracks_view.tracks);

  assert(track_idx < track_candidates.size());

  // Check track stats and build the new track object
  const unsigned int n_track_states{trk_stats.n_track_states};
  const int ndf_sum{static_cast<int>(trk_stats.ndf_sum) - 5};

  // Link the new states to the final track
  edm::track track = track_candidates.at(track_idx);

  track.params() = seeds.at(seed_idx);
  track.ndf() = static_cast<scalar_t>(ndf_sum);
  track.chi2() = trk_stats.chi2_sum;
  track.pval() = prob(static_cast<scalar_t>(trk_stats.chi2_sum),
                      static_cast<scalar_t>(ndf_sum));
  // Only the holes between the first and the last measurement are counted
  // (as in the ACTS track trimming): the holes after the last measurement are
  // the consecutive holes at the end of the track
  track.nholes() =
      static_cast<unsigned int>(trk_stats.n_holes - trk_stats.n_leading_holes -
                                trk_stats.n_consecutive_holes);
  track.constituent_links().resize(n_track_states);

  if (n_track_states == 0u) {
    track.fit_outcome() = track_fit_outcome::FAILURE_FITTER;
    return;
  }

  track.fit_outcome() = (cfg.run_smoother != smoother_type::e_none)
                            ? track_fit_outcome::SUCCESS
                            : track_fit_outcome::UNKNOWN;

  if (needs_transport(cfg.run_smoother)) {
    if (!smooth_pkf_track(
            pkf_seed_candidates<const full_track_state_candidate<algebra_t>>{
                chunks, n_cands_per_chunk},
            n_track_states, cfg.run_smoother, cfg.meas_calibration,
            measurements, track, payload.tracks_view.states)) {
      track.fit_outcome() = track_fit_outcome::FAILURE_SMOOTHER;
    }
    return;
  }

  for (unsigned int link_idx = 0u; link_idx < n_track_states; ++link_idx) {
    TRACCC_DEBUG_DEVICE("Adding track state (local idx %d)", link_idx);

    traccc::track_state_from_candidate<algebra_t>(
        chunks[link_idx / n_cands_per_chunk], cfg.run_smoother,
        link_idx % n_cands_per_chunk, link_idx, measurements, track,
        payload.tracks_view.states);
  }

  TRACCC_INFO_DEVICE(
      "Added track %d to track container (#states %d, #tracks %d)", seed_idx,
      n_track_states, track_candidates.size());
}

}  // namespace traccc::device
