// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/geometry/host_detector.hpp"

// VecMem include(s).
#include <vecmem/memory/memory_resource.hpp>

// System include(s).
#include <string_view>

namespace traccc::io {

/// Construct a detector geometry from a set of input files
///
/// The detector type is selected from @c traccc::detector_type_list by the
/// metadata in the files. It is a wrapper around
/// @c detray::io::read_detector_json.
///
/// @throws std::invalid_argument if no supported detector type fits the files
///
/// @param detector The detector object to be set up
/// @param mr The memory resource to be used by the detector object
/// @param geometry_file The file containing the geometry description
/// @param material_file The file containing the material description
/// @param grid_file The file containing the detector grid description
/// @param do_consistency_check run check on detector after building
///
void read_detector(host_detector& detector, vecmem::memory_resource& mr,
                   const std::string_view geometry_file,
                   const std::string_view material_file = "",
                   const std::string_view grid_file = "",
                   const bool do_consistency_check = true);

}  // namespace traccc::io
