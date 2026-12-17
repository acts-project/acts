// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include <type_traits>

#include "traccc/edm/measurement_helpers.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/edm/track_state_helpers.hpp"
#include "traccc/finding/details/backward_smoothers.hpp"
#include "traccc/finding/finding_config.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/utils/prob.hpp"
#include "traccc/utils/subspace.hpp"

namespace traccc::device {

TRACCC_HOST_DEVICE inline void build_tracks(
    const global_index_t globalIndex, const smoother_type smoother,
    const measurement_selector::config calib_cfg,
    const build_tracks_payload& payload) {
  using algebra_t = default_algebra;
  using matrix_t = bound_matrix<algebra_t>;

  const edm::measurement_collection::const_device measurements(
      payload.tracks_view.measurements);

  const bound_track_parameters_collection_types::const_device seeds(
      payload.seeds_view);

  const vecmem::device_vector<const candidate_link> links(payload.links_view);

  const vecmem::device_vector<const unsigned int> tips(payload.tips_view);

  edm::track_collection<algebra_t>::device track_candidates(
      payload.tracks_view.tracks);
  edm::track_state_collection<algebra_t>::device track_states(
      payload.tracks_view.states);
  bound_track_parameters_collection_types::const_device link_predicted_params(
      payload.link_predicted_parameter_view);
  bound_track_parameters_collection_types::const_device link_filtered_params(
      payload.link_filtered_parameter_view);

  if (globalIndex >= tips.size()) {
    return;
  }

  const vecmem::device_vector<const unsigned int> tip_to_output_map(
      payload.tip_to_output_map);
  const unsigned int output_idx = tip_to_output_map.size()
                                      ? tip_to_output_map.at(globalIndex)
                                      : globalIndex;

  if (output_idx == std::numeric_limits<unsigned int>::max()) {
    return;
  }

  const unsigned int tip = tips.at(globalIndex);
  edm::track track = track_candidates.at(output_idx);

  // Get the link corresponding to tip
  unsigned int link_idx = tip;
  candidate_link L = links.at(link_idx);

  const unsigned int n_meas = measurements.size();

  using backward_smoother_t = traccc::details::backward_smoother<algebra_t>;

  const bool run_smoother{needs_transport(smoother)};

  // Track summary variables
  scalar ndf_sum = 0.f;
  scalar chi2_sum = 0.f;

  backward_smoother_t backward_smoother{smoother};

  // Full Jacobian from the current to the next measurement surface
  matrix_t jac_to_next = matrix::identity<matrix_t>();
  // Data of the next measurement surface (unset for the last one)
  typename backward_smoother_t::next_state next{};

  // All track states are smoothed
  bool valid_smoothing = true;

  // Position of the current track state on the track
  auto state_pos{static_cast<unsigned int>(track.constituent_links().size())};

  // Number of holes up to the last measurement (as in the ACTS track
  // trimming, only the holes between the first and the last measurement are
  // counted)
  unsigned int n_skipped_last{0u};

  // Reversely iterate to fill the track candidates
  for (auto it = track.constituent_links().rbegin();
       it != track.constituent_links().rend(); it++) {
    --state_pos;

    // Skip the holes
    while (L.meas_idx >= n_meas && L.step != 0u) {
      link_idx = L.previous_candidate_idx;
      L = links.at(link_idx);
    }

    if (it == track.constituent_links().rbegin()) {
      n_skipped_last = L.n_skipped;
    }

    assert(L.meas_idx < n_meas);

    if (run_smoother) {
      // Find the previous measurement link and the full Jacobian from its
      // surface to the current one
      matrix_t jac_from_prev = matrix::identity<matrix_t>();
      unsigned int prev_idx = link_idx;
      bool has_prev{false};
      for (candidate_link P = L; P.step != 0u;) {
        const matrix_t& jac = payload.jacobian_ptr[P.previous_candidate_idx];
        jac_from_prev = (prev_idx == link_idx) ? jac : jac_from_prev * jac;
        prev_idx = P.previous_candidate_idx;
        P = links.at(prev_idx);
        if (P.meas_idx < n_meas) {
          has_prev = true;
          break;
        }
      }

      const bound_track_parameters<algebra_t>& filtered_params =
          link_filtered_params.at(link_idx);

      const unsigned int track_state_index =
          traccc::details::make_smoothed_track_state<algebra_t>(
              track_states, measurements, L.meas_idx, L.chi2, filtered_params);
      auto track_state = track_states.at(track_state_index);

      // With holes, the prediction from the previous link is still the full
      // prediction from the previous measurement surface
      const bound_track_parameters<algebra_t>& predicted_params =
          L.step == 0 ? seeds.at(L.seed_idx)
                      : link_predicted_params.at(L.previous_candidate_idx);

      typename backward_smoother_t::previous_state prev{};
      if (has_prev) {
        prev = {&jac_from_prev,
                &(link_filtered_params.at(prev_idx).covariance())};
      }

      const bool smoothed{backward_smoother.smooth(
          measurements.at(L.meas_idx), calib_cfg, state_pos, filtered_params,
          predicted_params, prev, next, track_state.smoothed_params())};
      track_state.set_smoothed(smoothed);
      valid_smoothing = valid_smoothing && smoothed;

      jac_to_next = jac_from_prev;
      next = {&jac_to_next, &predicted_params,
              &(track_states.at(track_state_index).smoothed_params())};

      *it = {edm::track_constituent_link::track_state, track_state_index};
    } else {
      *it = {edm::track_constituent_link::measurement, L.meas_idx};
    }

    // Sanity check on chi2
    assert(L.chi2 < std::numeric_limits<traccc::scalar>::max());
    assert(L.chi2 >= 0.f);

    ndf_sum += static_cast<scalar>(measurements.at(L.meas_idx).dimensions());
    chi2_sum += L.chi2;

    // Break the loop if the iterator is at the first candidate and fill the
    // seed and track quality
    if (it == track.constituent_links().rend() - 1) {
      if (run_smoother) {
        track.fit_outcome() = valid_smoothing
                                  ? track_fit_outcome::SUCCESS
                                  : track_fit_outcome::FAILURE_SMOOTHER;
        track.params() = track_states.at(it->index).smoothed_params();
      } else {
        track.fit_outcome() = track_fit_outcome::UNKNOWN;
        track.params() = seeds.at(L.seed_idx);
      }
      track.ndf() = ndf_sum - 5.f;
      track.chi2() = chi2_sum;
      track.pval() = prob(track.chi2(), track.ndf());
      track.nholes() = n_skipped_last - L.n_skipped;
    } else {
      link_idx = L.previous_candidate_idx;
      L = links.at(link_idx);
    }
  }

#ifndef NDEBUG
  // Assert that we did not make any duplicate track states.
  for (const auto& i : track.constituent_links()) {
    for (const auto& j : track.constituent_links()) {
      if (i.index != j.index) {
        // TODO: Re-enable me!
        // assert(measurements.at(i->index).identifier() !=
        //       measurement.at(j->index).identifier());
      }
    }
  }
#endif
}

}  // namespace traccc::device
