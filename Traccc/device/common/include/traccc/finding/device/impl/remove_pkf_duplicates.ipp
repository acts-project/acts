// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/utils/prob.hpp"

// VecMem include(s).
#include <vecmem/containers/device_vector.hpp>
#include <vecmem/memory/device_atomic_ref.hpp>

// System include(s).
#include <limits>

namespace traccc::device {

template <typename resume_state_t>
TRACCC_HOST_DEVICE inline void remove_pkf_duplicates(
    const global_index_t globalIndex,
    const fill_pkf_resume_sort_keys_payload<resume_state_t>& payload) {
  const vecmem::device_vector<const unsigned int> thread_ids(
      payload.thread_ids_view);

  if (globalIndex >= thread_ids.size()) {
    return;
  }

  // Only a paused track is checked. A thread can only remove its own track
  const unsigned int this_tid{thread_ids.at(globalIndex)};
  const vecmem::device_vector<const unsigned int> live(payload.live_view);
  if (live.at(this_tid) == 0u) {
    return;
  }

  const vecmem::device_vector<const unsigned int> seed_ids(
      payload.seed_ids_view);
  const vecmem::device_vector<const resume_state_t> resume_states(
      payload.resume_states_view);
  const unsigned int this_seed{seed_ids.at(this_tid)};
  const auto& this_stats = resume_states.at(this_seed).stats;
  const unsigned int n_track_states{this_stats.n_track_states};

  // The chi2 probability needs a positive number of degrees of freedom
  if (this_stats.ndf_sum <= 5u) {
    return;
  }

  // Range of the tracks with the same last measurement (sorted)
  const vecmem::device_vector<const unsigned int> last_meas(
      payload.last_meas_view);
  const unsigned int this_last_meas{last_meas.at(globalIndex)};
  unsigned int min_idx{static_cast<unsigned int>(globalIndex)};
  unsigned int max_idx{static_cast<unsigned int>(globalIndex)};
  while (min_idx > 0u && last_meas.at(min_idx - 1u) == this_last_meas) {
    --min_idx;
  }
  while (max_idx + 1u < last_meas.size() &&
         last_meas.at(max_idx + 1u) == this_last_meas) {
    ++max_idx;
  }

  const scalar prob_this{prob(this_stats.chi2_sum,
                              static_cast<scalar>(this_stats.ndf_sum - 5u))};

  const vecmem::device_vector<void*> cand_chunks(payload.cand_chunks_view);
  void* const* this_chunks{cand_chunks.data() +
                           this_seed * payload.n_chunks_per_seed};

  for (unsigned int i = min_idx; i <= max_idx; ++i) {
    if (i == globalIndex) {
      continue;
    }

    const unsigned int that_seed{seed_ids.at(thread_ids.at(i))};
    const auto& that_stats = resume_states.at(that_seed).stats;

    // The track states do not contain holes: tracks with the same
    // measurements have the same number of track states
    if (that_stats.n_track_states != n_track_states ||
        that_stats.ndf_sum <= 5u) {
      continue;
    }

    // Remove this track only if the other track is better
    const scalar prob_that{prob(that_stats.chi2_sum,
                                static_cast<scalar>(that_stats.ndf_sum - 5u))};
    if (prob_that < prob_this ||
        (prob_that == prob_this && that_seed > this_seed)) {
      continue;
    }

    // Compare the measurements (the last one is the same)
    void* const* that_chunks{cand_chunks.data() +
                             that_seed * payload.n_chunks_per_seed};
    bool is_same{true};
    for (unsigned int k = n_track_states - 1u; k-- > 0u;) {
      if (details::pkf_measurement_index(this_chunks,
                                         payload.n_cands_per_chunk,
                                         payload.run_smoother, k) !=
          details::pkf_measurement_index(that_chunks,
                                         payload.n_cands_per_chunk,
                                         payload.run_smoother, k)) {
        is_same = false;
        break;
      }
    }

    if (is_same) {
      vecmem::device_vector<device::sort_key> keys(payload.keys_view);
      keys.at(this_tid) = std::numeric_limits<device::sort_key>::max();
      vecmem::device_atomic_ref<unsigned int>(*payload.n_live).fetch_sub(1u);
      vecmem::device_vector<track_stats<traccc::scalar>> trk_stats(
          payload.track_stats_view);
      trk_stats.at(this_seed) = {};
      return;
    }
  }
}

}  // namespace traccc::device
