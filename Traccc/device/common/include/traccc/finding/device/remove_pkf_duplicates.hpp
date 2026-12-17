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
#include "traccc/finding/device/fill_pkf_resume_sort_keys.hpp"

// Project include(s).
#include "traccc/definitions/qualifiers.hpp"

namespace traccc::device {

/// Function that removes duplicate tracks when the PKF propagation pauses
///
/// Runs after @c traccc::device::fill_pkf_resume_sort_keys with the duplicate
/// removal, after the thread indices are sorted by the index of the last
/// measurement, and before the sort of the resume keys.
///
/// Same method as @c traccc::device::remove_duplicates for the CKF: a paused
/// track is removed if another paused track has the same measurements and a
/// better chi2 probability (or the same probability and a lower seed index).
/// The tracks with the same last measurement are compared. A removed track
/// gets the largest resume sort key (it is not resumed), is not counted as
/// live and gets empty track statistics (the track is dead, it is not
/// smoothed). Unlike in the CKF, all paused tracks are compared, independent
/// of their length: the PKF does not branch, and tracks with the same
/// measurements continue with almost the same track parameters.
///
/// @tparam resume_state_t The type of the data to resume a paused track
///
/// @param[in] globalIndex The index of the current thread
/// @param[in,out] payload The function call payload
///
template <typename resume_state_t>
TRACCC_HOST_DEVICE inline void remove_pkf_duplicates(
    global_index_t globalIndex,
    const fill_pkf_resume_sort_keys_payload<resume_state_t>& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/remove_pkf_duplicates.ipp"
