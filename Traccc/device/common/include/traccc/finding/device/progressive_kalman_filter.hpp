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
  vecmem::data::vector_view<info_track_state_candidate<algebra_t>>
      info_track_cand_view{};

  /**
   * @brief View object to the vector of track candidates
   */
  edm::track_container<algebra_t>::view tracks_view;
};

/// Function that runs Kalman filter based track following
///
/// Writes the track state candidates and the track statistics of the seed.
/// The output track is built afterwards by
/// @c traccc::device::build_pkf_tracks
///
/// @param[in] globalIndex        The index of the current thread
/// @param[in] cfg                Track finding config object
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
    const progressive_kalman_filter_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/progressive_kalman_filter.ipp"
