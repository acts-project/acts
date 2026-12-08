// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/geometry/host_detector.hpp"
#include "traccc/options/input_data.hpp"
#include "traccc/options/truth_finding.hpp"

// VecMem include(s).
#include <vecmem/memory/memory_resource.hpp>

// System include(s).
#include <cstddef>

namespace traccc::details {

/// Read the measurements of one event and make the truth seeds for it
///
/// @param[out] measurements The (sorted) measurements of the event
/// @param[out] seeds The truth seed track parameters of the event
/// @param[in] event The event ID to read
/// @param[in] input_opts The input data options
/// @param[in] truth_finding_opts The truth finding options (for the pT cut)
/// @param[in] detector The host detector
/// @param[in] mr The memory resource for the temporary truth objects
///
void read_truth_finding_input(
    edm::measurement_collection::host& measurements,
    bound_track_parameters_collection_types::host& seeds, std::size_t event,
    const opts::input_data& input_opts,
    const opts::truth_finding& truth_finding_opts,
    const host_detector& detector, vecmem::memory_resource& mr);

}  // namespace traccc::details
