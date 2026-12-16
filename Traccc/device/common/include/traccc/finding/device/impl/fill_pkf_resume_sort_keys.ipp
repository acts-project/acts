// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/finding/track_state_candidate.hpp"

// VecMem include(s).
#include <vecmem/containers/device_vector.hpp>
#include <vecmem/memory/device_atomic_ref.hpp>

// System include(s).
#include <cassert>
#include <limits>

namespace traccc::device {

namespace details {

/// @returns the measurement index of track state @p i of a seed
///
/// @param chunks            The track state candidate chunks of the seed
/// @param n_cands_per_chunk The number of track state candidates per chunk
/// @param mode              The smoother type (type of the candidates)
/// @param i                 The index of the track state
TRACCC_HOST_DEVICE inline unsigned int pkf_measurement_index(
    void* const* chunks, const unsigned int n_cands_per_chunk,
    const smoother_type mode, const unsigned int i) {
  const void* chunk{chunks[i / n_cands_per_chunk]};
  const unsigned int k{i % n_cands_per_chunk};
  switch (mode) {
    case smoother_type::e_none:
      return static_cast<const track_state_candidate*>(chunk)[k]
          .measurement_index;
    case smoother_type::e_kalman:
      return static_cast<const filtered_track_state_candidate<default_algebra>*>(
                 chunk)[k]
          .measurement_index;
    default:
      return static_cast<const full_track_state_candidate<default_algebra>*>(
                 chunk)[k]
          .measurement_index;
  }
}

}  // namespace details

template <typename resume_state_t>
TRACCC_HOST_DEVICE inline void fill_pkf_resume_sort_keys(
    const global_index_t globalIndex,
    const fill_pkf_resume_sort_keys_payload<resume_state_t>& payload) {
  const vecmem::device_vector<const unsigned int> seed_ids(
      payload.seed_ids_view);

  if (globalIndex >= seed_ids.size()) {
    return;
  }

  const vecmem::device_vector<const unsigned int> live(payload.live_view);
  vecmem::device_vector<device::sort_key> keys(payload.keys_view);
  vecmem::device_vector<unsigned int> last_meas(payload.last_meas_view);
  const bool do_remove_duplicates{last_meas.size() > 0u};
  if (do_remove_duplicates) {
    vecmem::device_vector<unsigned int> thread_ids(payload.thread_ids_view);
    thread_ids.at(globalIndex) = globalIndex;
  }

  if (live.at(globalIndex) == 0u) {
    keys.at(globalIndex) = std::numeric_limits<device::sort_key>::max();
    if (do_remove_duplicates) {
      last_meas.at(globalIndex) = std::numeric_limits<unsigned int>::max();
    }
    return;
  }

  const unsigned int seed_idx{seed_ids.at(globalIndex)};
  const vecmem::device_vector<const resume_state_t> resume_states(
      payload.resume_states_view);
  const resume_state_t& resume = resume_states.at(seed_idx);
  keys.at(globalIndex) = device::get_sort_key(resume.params);

  if (do_remove_duplicates) {
    assert(resume.stats.n_track_states > 0u);
    const vecmem::device_vector<void*> cand_chunks(payload.cand_chunks_view);
    last_meas.at(globalIndex) = details::pkf_measurement_index(
        cand_chunks.data() + seed_idx * payload.n_chunks_per_seed,
        payload.n_cands_per_chunk, payload.run_smoother,
        resume.stats.n_track_states - 1u);
  }

  vecmem::device_atomic_ref<unsigned int>(*payload.n_live).fetch_add(1u);
}

}  // namespace traccc::device
