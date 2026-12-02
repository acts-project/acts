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
#include "traccc/io/detector.hpp"

// Detray include(s).
#include <detray/utils/type_list.hpp>

// System include(s).
#include <string_view>
#include <tuple>
#include <type_traits>

namespace traccc::io::details {

/// Call a function with the detector type that fits a detector payload
///
/// The detector type is selected from @c traccc::detector_type_list by the
/// metadata name in the payload header. Legacy ODD files without a metadata
/// name are identified by their detector name. If no supported detector type
/// fits, @c traccc::default_detector is used.
///
/// @tparam callable_t function type, called with an object of type
///                    @c std::type_identity<detector_t>
///
/// @param payload the detector payload with a filled header
/// @param callable the function to call with the selected detector type
template <typename callable_t>
void visit_detector_type(const detray::io::detector_payload& payload,
                         callable_t&& callable) {
  std::string_view metadata{payload.header.metadata};
  if (payload.header.detector == "Cylindrical detector from DD4hep blueprint") {
    metadata = "odd_metadata";
  }

  const bool found = []<typename... detector_ts>(std::string_view name,
                                                 callable_t& func,
                                                 std::tuple<detector_ts...>*) {
    return (
        (name == detray::types::get_name<typename detector_ts::metadata>() &&
         (func(std::type_identity<detector_ts>{}), true)) ||
        ...);
  }(metadata, callable, static_cast<traccc::detector_type_list*>(nullptr));

  if (!found) {
    callable(std::type_identity<traccc::default_detector>{});
  }
}

}  // namespace traccc::io::details
