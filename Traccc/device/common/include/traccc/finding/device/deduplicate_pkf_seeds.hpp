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
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/finding/finding_config.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>

namespace traccc::device {

/// Seed track parameters at the point of closest approach to the z axis
struct pkf_seed_perigee {
  scalar phi0;
  scalar theta;
  scalar qop;
  scalar z0;
};

/// (Event Data) Payload for @c traccc::device::fill_pkf_seed_perigee
struct fill_pkf_seed_perigee_payload {
  /// View object to the vector of seed track parameters
  bound_track_parameters_collection_types::const_view seeds_view;

  /// View object to the seed parameters at the z axis (output)
  vecmem::data::vector_view<pkf_seed_perigee> perigee_view;

  /// View object to the (phi0, theta) grid cell of every seed (output)
  vecmem::data::vector_view<unsigned int> cell_keys_view;

  /// View object to the seed indices (output)
  vecmem::data::vector_view<unsigned int> ids_view;
};

/// Transport the seed track parameters along a helix to the point of closest
/// approach to the z axis, and find the grid cell of the seed
///
/// The helix uses the z component of the magnetic field at the seed position.
///
/// @tparam detector_t The device detector type
/// @tparam bfield_t The magnetic field view type
///
/// @param[in] globalIndex   The index of the current thread
/// @param[in] cfg           The track finding configuration
/// @param[in] det           The detector
/// @param[in] field         The magnetic field
/// @param[in,out] payload   The function call payload
///
template <typename detector_t, typename bfield_t>
TRACCC_HOST_DEVICE inline void fill_pkf_seed_perigee(
    global_index_t globalIndex, const finding_config& cfg,
    const detector_t& det, const bfield_t& field,
    const fill_pkf_seed_perigee_payload& payload);

/// (Event Data) Payload for @c traccc::device::mark_pkf_seed_duplicates
struct mark_pkf_seed_duplicates_payload {
  /// View object to the seed parameters at the z axis (by seed index)
  vecmem::data::vector_view<const pkf_seed_perigee> perigee_view;

  /// View object to the grid cells of the seeds, sorted
  vecmem::data::vector_view<const unsigned int> sorted_cell_keys_view;

  /// View object to the seed indices, sorted by the grid cell
  vecmem::data::vector_view<const unsigned int> sorted_ids_view;

  /// View object to the seed flags (output): 1 to follow the seed, 0 for a
  /// duplicate
  vecmem::data::vector_view<unsigned int> keep_view;

  /// View object to the number of seeds to follow (output, one element)
  vecmem::data::vector_view<unsigned int> n_kept_view;
};

/// Mark a seed as duplicate if a seed with a lower index is closer than the
/// maximum distance (@see finding_config::pkf_seed_dedup_max_distance)
///
/// All seeds are compared in parallel: a seed is also a duplicate if the
/// closer seed is a duplicate itself
///
/// @param[in] globalIndex   The index of the current thread (seed index)
/// @param[in] cfg           The track finding configuration
/// @param[in,out] payload   The function call payload
///
TRACCC_HOST_DEVICE inline void mark_pkf_seed_duplicates(
    global_index_t globalIndex, const finding_config& cfg,
    const mark_pkf_seed_duplicates_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/deduplicate_pkf_seeds.ipp"
