// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/finding/details/progressive_kalman_filter.hpp"

#include "traccc/definitions/math.hpp"
#include "traccc/finding/finding_config.hpp"
#include "traccc/finding/track_state_candidate.hpp"

// VecMem include(s).
#include <vecmem/containers/device_vector.hpp>

namespace traccc::device {

template <typename propagator_t>
TRACCC_HOST_DEVICE inline void progressive_kalman_filter(
    const global_index_t globalIndex, const finding_config& cfg,
    const typename propagator_t::detector_type::const_view_type& det_data,
    const typename propagator_t::stepper_type::magnetic_field_type& field_data,
    vecmem::data::jagged_vector_view<
        typename propagator_t::detector_type::surface_type>
        surfaces_view,
    vecmem::data::vector_view<pkf_resume_state_t<propagator_t>>
        resume_states_view,
    const progressive_kalman_filter_payload& payload) {
  using detector_t = typename propagator_t::detector_type;
  using algebra_t = typename detector_t::algebra_type;
  using scalar_t = detray::dscalar<algebra_t>;

  // Seed that is processed by this thread (the seeds can be sorted, and the
  // list can contain only a part of the seeds)
  const vecmem::device_vector<const unsigned int> seed_ids(
      payload.seed_ids_view);
  if (globalIndex >=
      (seed_ids.size() == 0u ? payload.seeds_view.size() : seed_ids.size())) {
    return;
  }

  const unsigned int seed_idx{seed_ids.size() == 0u
                                  ? static_cast<unsigned int>(globalIndex)
                                  : seed_ids.at(globalIndex)};

  // Detector
  detector_t det(det_data);

  // Access to initial bound track parameters
  bound_track_parameters_collection_types::device seeds(payload.seeds_view);

  vecmem::device_vector<pkf_resume_state_t<propagator_t>> resume_states(
      resume_states_view);
  pkf_resume_state_t<propagator_t> resume{};
  if (payload.is_resumed) {
    resume = resume_states.at(seed_idx);
  }

  // Set the data pointer to the track state candidates of this segment: new
  // chunks per segment, or the range of the seed
  vecmem::device_vector<void*> cand_chunks(payload.cand_chunks_view);
  const unsigned int first_cand_idx{
      cand_chunks.size() == 0u ? 0u : resume.stats.n_track_states};
  // Without pauses, the only segment is one chunk
  const unsigned int n_seg_cands{payload.n_cands_per_segment == 0u
                                     ? payload.n_cands_per_chunk
                                     : payload.n_cands_per_segment};
  const auto cand_offset{static_cast<unsigned int>(
      cand_chunks.size() == 0u ? seed_idx * cfg.max_track_candidates_per_track
                               : globalIndex * n_seg_cands)};

  track_state_candidate_data<algebra_t> candidate_data(
      cfg.run_smoother, cand_offset, payload.track_cand_view,
      payload.filtered_track_cand_view, payload.full_track_cand_view);

  if (cand_chunks.size() > 0u) {
    assert(first_cand_idx % payload.n_cands_per_chunk == 0u);
    const unsigned int n_chunks{payload.n_chunks_per_seed(cfg)};
    const unsigned int first_chunk{first_cand_idx / payload.n_cands_per_chunk};
    for (unsigned int k = first_chunk;
         k < math::min(n_chunks,
                       first_chunk + n_seg_cands / payload.n_cands_per_chunk);
         ++k) {
      cand_chunks.at(seed_idx * n_chunks + k) =
          track_state_candidate_data<algebra_t>(
              cfg.run_smoother,
              cand_offset + (k - first_chunk) * payload.n_cands_per_chunk,
              payload.track_cand_view, payload.filtered_track_cand_view,
              payload.full_track_cand_view)
              .ptr();
    }
  }

  // Run the progressive filter for this seed, until the track is finished or
  // the propagation pauses. Only the track statistics are written here: the
  // tracks are built in a separate step
  const bool is_paused{traccc::details::progressive_kalman_filter_segment(
      det, field_data, payload.measurements_view,
      payload.measurement_ranges_view, seeds.at(seed_idx), seed_idx,
      candidate_data.ptr(), first_cand_idx, payload.n_cands_per_segment,
      surfaces_view, cfg, resume, payload.is_resumed)};

  if (is_paused) {
    resume_states.at(seed_idx) = resume;
  } else {
    vecmem::device_vector<track_stats<scalar_t>> trk_stats(
        payload.track_stats_view);
    trk_stats.at(seed_idx) =
        traccc::details::check_pkf_track_stats(resume.stats, seed_idx, cfg);
  }

  vecmem::device_vector<unsigned int> live(payload.live_view);
  if (live.size() > 0u) {
    live.at(globalIndex) = is_paused ? 1u : 0u;
  }
}

}  // namespace traccc::device
