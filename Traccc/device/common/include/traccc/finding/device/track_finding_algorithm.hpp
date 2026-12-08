// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/bfield/magnetic_field.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/track_container.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/geometry/detector_buffer.hpp"
#include "traccc/utils/algorithm.hpp"

namespace traccc::device {

/// Common interface of the device track finding algorithms
///
/// The combinatorial Kalman filter and the progressive Kalman filter find the
/// tracks from the same input, so that they can be exchanged.
using track_finding_algorithm =
    algorithm<edm::track_container<default_algebra>::buffer(
        const detector_buffer&, const magnetic_field&,
        const edm::measurement_collection::const_view&,
        const bound_track_parameters_collection_types::const_view&)>;

}  // namespace traccc::device
