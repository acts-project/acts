// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/geometry/detector.hpp"
#include "traccc/geometry/detector_type_list.hpp"
#include "traccc/geometry/host_detector.hpp"

// Detray include(s).
#include <detray/core/detector_buffer.hpp>

// VecMem include(s).
#include <vecmem/memory/memory_resource.hpp>
#include <vecmem/utils/copy.hpp>

namespace traccc {

using detray::detector_buffer;
using detray::detector_buffer_visitor;

/// Create a detector buffer for one of the supported detector types
///
/// @param det the type-erased host detector
/// @param mr the memory resource for the buffer
/// @param copy the copy object to fill the buffer
///
/// @returns the type-erased detector buffer
inline detector_buffer buffer_from_host_detector(const host_detector& det,
                                                 vecmem::memory_resource& mr,
                                                 vecmem::copy& copy) {
  return detray::buffer_from_any_detector<traccc::detector_type_list>(det, mr,
                                                                      copy);
}

}  // namespace traccc
