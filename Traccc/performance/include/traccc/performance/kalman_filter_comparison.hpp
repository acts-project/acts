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
#include "traccc/definitions/primitives.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/track_container.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/geometry/detector.hpp"
#include "traccc/utils/logging.hpp"
#include "traccc/utils/particle.hpp"
#include "traccc/utils/seed_generator.hpp"
#include "traccc/utils/transcribe_to_trace.hpp"

// Detray include(s)
#include <detray/propagator/propagation_config.hpp>
#include <detray/test/validation/propagation_validation.hpp>

// System include(s)
#include <memory>
#include <string>

namespace traccc {

/// Run a detray propagation with Kalman filter and compare the surfaces
/// and measurements that were encountered against a reference of
/// truth tracks
///
/// This is only a declaration: The function is precompiled in
/// @c traccc::performance for the detector types in
/// @c traccc::detector_type_list (one translation unit per detector type).
///
/// @tparam detector_t the host detector type
///
/// @param det the detector
/// @param names the detector and volume names
/// @param bfield the magnetic field representation
/// @param cfg the full test configuration
/// @param ilogger logging service
/// @param tracks the initial particle vertices as free track parameters
/// @param truth_traces_fw the reference data for each encountered module
/// @param device_measurements the truth measurements for the Kalman Filter
/// @param track_container the truth track container for the Kalman Filter
///
/// @returns whether the validation was successful
template <detray::concepts::detector detector_t>
bool kalman_filter_comparison(
    const detector_t& det, const detray::name_map& names,
    const traccc::magnetic_field& bfield,
    const detray::propagation_validation_config<traccc::scalar>& cfg,
    const typename traccc::seed_generator<detector_t>::config& smearing_cfg,
    std::unique_ptr<const traccc::Logger> ilogger,
    const std::vector<traccc::free_track_parameters<traccc::default_algebra>>&
        tracks,
    std::vector<vecmem::vector<
        traccc::propagation_validator::candidate_type<detector_t>>>&
        truth_traces_fw,
    edm::measurement_collection::const_device device_measurements,
    traccc::edm::track_container<traccc::default_algebra>::host&
        track_container);

}  // namespace traccc
