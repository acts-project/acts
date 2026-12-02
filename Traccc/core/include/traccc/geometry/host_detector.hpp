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

// Detray include(s).
#include <detray/core/any_detector.hpp>

// System include(s).
#include <utility>

namespace traccc {

/// Type-erased, owning host detector object
using host_detector = detray::any_detector;

/// Visitor for type-erased host detectors (see @c detray::any_detector_visitor)
///
/// @tparam detector_list_t @c std::tuple of the supported detector types
/// @tparam callable_t function type, called with the detector object
///
/// @param det the type-erased detector
/// @param callable the function to call with the detector object
///
/// @returns the result of @p callable
template <typename detector_list_t, typename callable_t>
auto host_detector_visitor(const host_detector& det, callable_t&& callable) {
  return detray::any_detector_visitor<detector_list_t>(
      det, std::forward<callable_t>(callable));
}

}  // namespace traccc
