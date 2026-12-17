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
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/track_container.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/finding/actors/measurement_kalman_updater.hpp"
#include "traccc/finding/details/progressive_kalman_filter_types.hpp"
#include "traccc/finding/finding_config.hpp"
#include "traccc/finding/track_state_candidate.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>

namespace traccc::device {

/// (Event Data) Payload for the @c traccc::device::progressive_kalman_filter
/// function
struct progressive_kalman_filter_payload {
  using algebra_t = default_algebra;
  using scalar_t = detray::dscalar<algebra_t>;

  /**
   * @brief View object to the vector of bound track parameters
   */
  bound_track_parameters_collection_types::view seeds_view;

  /**
   * @brief View object to the seed indices in processing order (optional)
   *
   * Thread @c i processes the seed @c seed_ids[i]. The results are written
   * at the seed index. Seeds that are not in the list are not followed. If
   * the view is empty, thread @c i processes seed @c i
   */
  vecmem::data::vector_view<const unsigned int> seed_ids_view{};

  /**
   * @brief View object to the vector of input measurements
   *
   * @warning Measurements on the same surface must be adjacent
   */
  edm::measurement_collection::const_view measurements_view;

  /**
   * @brief View object to the vector of measurement index ranges per surface
   */
  vecmem::data::vector_view<unsigned int> measurement_ranges_view;

  /**
   * @brief View object to the collected track statistic data
   */
  vecmem::data::vector_view<track_stats<scalar_t>> track_stats_view;

  /**
   * @brief View object to the collected track state data
   */
  vecmem::data::vector_view<track_state_candidate> track_cand_view;
  vecmem::data::vector_view<filtered_track_state_candidate<algebra_t>>
      filtered_track_cand_view;
  vecmem::data::vector_view<full_track_state_candidate<algebra_t>>
      full_track_cand_view;

  /**
   * @brief View object to the chunks of track state candidates (optional)
   *
   * If the view is not empty, the track state candidates of a seed are
   * stored in chunks of @c n_cands_per_chunk candidates: Thread @c i writes
   * the @c n_cands_per_segment candidates of the segment at index
   * @c i * n_cands_per_segment of the track state candidate view (one or more
   * chunks), and entry @c seed_idx * n_chunks_per_seed(cfg) + k points at the
   * chunk with the track states [k, k + 1) * n_cands_per_chunk of the seed.
   * If the view is empty, the track state candidates of a seed start at
   * index @c seed_idx * max_track_candidates_per_track
   */
  vecmem::data::vector_view<void*> cand_chunks_view{};

  /**
   * @brief Number of track state candidates per chunk
   */
  unsigned int n_cands_per_chunk{0u};

  /**
   * @brief Number of track state candidates per thread in the current
   * segment: the propagation pauses after this number of new track states
   * (a multiple of @c n_cands_per_chunk, zero if the propagation does not
   * pause)
   */
  unsigned int n_cands_per_segment{0u};

  /// @returns the number of track state candidate chunks per seed
  TRACCC_HOST_DEVICE
  unsigned int n_chunks_per_seed(const finding_config& cfg) const {
    return (cfg.max_track_candidates_per_track + n_cands_per_chunk - 1u) /
           n_cands_per_chunk;
  }

  /**
   * @brief View object to the vector of track candidates
   */
  edm::track_container<algebra_t>::view tracks_view;

  /**
   * @brief View object to the liveness of the tracks per thread (output)
   *
   * Thread @c i writes 1 if the propagation of its track paused (see
   * @c finding_config::pkf_pause_n_track_states), 0 if the track is
   * finished. Not written if the view is empty
   */
  vecmem::data::vector_view<unsigned int> live_view{};

  /**
   * @brief Resume the paused tracks, instead of starting from the seeds
   */
  bool is_resumed{false};
};

/// Data to resume a paused track in the progressive Kalman filter
template <typename propagator_t>
using pkf_resume_state_t = traccc::details::pkf_resume_state<
    std::remove_cvref_t<typename propagator_t::detector_type>>;

/// Function that runs Kalman filter based track following
///
/// Follows the track of the seed until it is finished or until its
/// propagation pauses (see @c finding_config::pkf_pause_n_track_states).
/// Writes the track state candidates, the data to resume a paused track and
/// the track statistics of a finished track. The output track is built
/// afterwards by @c traccc::device::build_pkf_tracks
///
/// @tparam propagator_t The propagator type
///
/// @param[in] globalIndex         The index of the current thread
/// @param[in] cfg                 Track finding config object
/// @param[in] det_data            The detector view
/// @param[in] field_data          The magnetic field view
/// @param[in] surfaces_view       Surface sequences for the Kalman smoother
/// @param[in,out] resume_states_view Data to resume the paused tracks, per
///                                seed (empty if the pausing is switched off)
/// @param[in,out] payload         The function call payload
///
template <typename propagator_t>
TRACCC_HOST_DEVICE inline void progressive_kalman_filter(
    global_index_t globalIndex, const finding_config& cfg,
    const typename propagator_t::detector_type::const_view_type& det_data,
    const typename propagator_t::stepper_type::magnetic_field_type& field_data,
    vecmem::data::jagged_vector_view<
        typename propagator_t::detector_type::surface_type>
        surfaces_view,
    vecmem::data::vector_view<pkf_resume_state_t<propagator_t>>
        resume_states_view,
    const progressive_kalman_filter_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/progressive_kalman_filter.ipp"
