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
#include "traccc/device/prefix_sum_element.hpp"
#include "traccc/edm/device/doublet_counter.hpp"

// Project include(s).
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/edm/spacepoint_collection.hpp"
#include "traccc/seeding/detail/seeding_config.hpp"
#include "traccc/seeding/detail/spacepoint_grid.hpp"
#include "traccc/seeding/detail/strip_spacepoint_calibration.hpp"

namespace traccc::device {

/// Function used for calculating the number of spacepoint doublets
///
/// The count is necessary for allocating the appropriate amount of memory
/// for storing the information of the candidates in a next step.
///
/// @tparam use_dphi_cut Whether to apply the doublet azimuthal separation cut
/// @tparam use_strip_doublet_cut Whether to reject strip doublets whose chord
///                               misses either strip pair
///
/// @param[in] globalIndex   The index of the current thread
/// @param[in] config        Seedfinder configuration
/// @param[in] spacepoints   All the spacepoints of the event
/// @param[in] strip_calibrations The per spacepoint strip calibrations
/// @param[in] sp_view       The spacepoint grid to count doublets on
/// @param[in] sp_ps_view    Prefix sum for iterating over the spacepoint grid
/// @param[out] doublet_view Collection storing the number of doublets for each
/// spacepoint
/// @param[out] nMidBot      Total number of middle-bottom doublets
/// @param[out] nMidTop      Total number of middle-top doublets
///
template <bool use_dphi_cut, bool use_strip_doublet_cut>
TRACCC_HOST_DEVICE inline void count_doublets(
    global_index_t globalIndex, const seedfinder_config& config,
    const edm::spacepoint_collection::const_view& spacepoints,
    const strip_spacepoint_calibration_collection_types::const_view&
        strip_calibrations,
    const traccc::details::spacepoint_grid_types::const_view& sp_view,
    const vecmem::data::vector_view<const prefix_sum_element_t>& sp_ps_view,
    doublet_counter_collection_types::view doublet_view, unsigned int& nMidBot,
    unsigned int& nMidTop);

}  // namespace traccc::device

// Include the implementation.
#include "traccc/seeding/device/impl/count_doublets.ipp"
