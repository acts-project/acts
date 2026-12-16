// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/device/global_index.hpp"

// Project include(s).
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/edm/device/sort_key.hpp"
#include "traccc/finding/actors/measurement_kalman_updater.hpp"
#include "traccc/finding/finding_config.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>

namespace traccc::device {

/// (Event Data) Payload for the @c traccc::device::fill_pkf_resume_sort_keys
/// function
///
/// @tparam resume_state_t The type of the data to resume a paused track
template <typename resume_state_t>
struct fill_pkf_resume_sort_keys_payload {
  /// View object to the data to resume the paused tracks, per seed
  vecmem::data::vector_view<const resume_state_t> resume_states_view;

  /// View object to the seed indices per thread of the last progressive
  /// Kalman filter launch
  vecmem::data::vector_view<const unsigned int> seed_ids_view;

  /// View object to the liveness of the tracks per thread of the last
  /// progressive Kalman filter launch
  vecmem::data::vector_view<const unsigned int> live_view;

  /// View object to the sort keys per thread (output)
  vecmem::data::vector_view<device::sort_key> keys_view;

  /// Number of live tracks (output, must be zero before the call)
  unsigned int* n_live;

  /// @name Duplicate removal at the pause (optional)
  /// See @c traccc::device::remove_pkf_duplicates. Switched off if
  /// @c last_meas_view is empty
  /// @{
  /// View object to the chunks of track state candidates (see
  /// @c progressive_kalman_filter_payload::cand_chunks_view)
  vecmem::data::vector_view<void*> cand_chunks_view{};
  /// Number of track state candidates per chunk
  unsigned int n_cands_per_chunk{0u};
  /// Number of track state candidate chunks per seed
  unsigned int n_chunks_per_seed{0u};
  /// The smoother type (type of the track state candidates)
  smoother_type run_smoother{smoother_type::e_none};
  /// Index of the last measurement per thread (output, sort key)
  vecmem::data::vector_view<unsigned int> last_meas_view{};
  /// Thread indices (output, to be sorted by the index of the last
  /// measurement)
  vecmem::data::vector_view<unsigned int> thread_ids_view{};
  /// View object to the track statistics, per seed (empty statistics for a
  /// removed track)
  vecmem::data::vector_view<track_stats<traccc::scalar>> track_stats_view{};
  /// @}
};

/// Function that fills the sort keys of the tracks after a progressive Kalman
/// filter launch, to sort the paused tracks for the next launch
///
/// A paused track gets the same sort key as in the CKF propagation, computed
/// from the track parameters on the surface where it paused. A finished track
/// gets the largest sort key, so that it is sorted to the end. Also counts
/// the paused tracks. With the duplicate removal, also writes the index of
/// the last measurement of a paused track (the largest index for a finished
/// track) and the thread index.
///
/// @tparam resume_state_t The type of the data to resume a paused track
///
/// @param[in] globalIndex The index of the current thread
/// @param[in,out] payload The function call payload
///
template <typename resume_state_t>
TRACCC_HOST_DEVICE inline void fill_pkf_resume_sort_keys(
    global_index_t globalIndex,
    const fill_pkf_resume_sort_keys_payload<resume_state_t>& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/fill_pkf_resume_sort_keys.ipp"
