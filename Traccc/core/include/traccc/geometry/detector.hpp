// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/primitives.hpp"

// Detray include(s).

// Turn off excessive detector building debug logs (only works with gcc!)
// clang-format off
#include <detray/utils/quiet_log_start.hpp>
#include <detray/detectors/array/detector_types.hpp>
#include <detray/utils/quiet_log_end.hpp>
// clang-format on

// System include(s).
#include <concepts>

namespace traccc {

static_assert(
    std::same_as<detray::detectors::array::algebra_type, default_algebra>,
    "Detray detector types use a different algebra than traccc");

/// All detray detector types with the array plugin: @c default_detector,
/// @c odd_detector, @c toy_detector and the external metadata configurations
/// (e.g. @c itk_detector, see DETRAY_GENERATE_METADATA). The aliases below
/// take precedence.
using namespace detray::detectors::array;

using default_detector_traits = detray::detector_traits<default_detector>;

/// Detray telescope detector (test detector)
using telescope_detector =
    detray::detectors::array::telescope_detector<detray::rectangle2D>;

/// Detray wire chamber detector (test detector)
using wire_chamber = detray::detectors::array::wire_chamber_detector;

}  // namespace traccc
