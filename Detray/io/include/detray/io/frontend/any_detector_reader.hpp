// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s)
#include "detray/core/any_detector.hpp"
#include "detray/core/concepts.hpp"
#include "detray/core/name_map.hpp"
#include "detray/io/frontend/detector_reader.hpp"
#include "detray/io/frontend/detector_reader_config.hpp"
#include "detray/io/frontend/payloads.hpp"
#include "detray/utils/type_list.hpp"

// Vecmem include(s)
#include <vecmem/memory/memory_resource.hpp>

// System include(s)
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>

namespace detray::io {

/// @brief Call a function with the detector type that fits a detector payload
///
/// The detector type is selected from @p detector_list_t by the metadata name
/// in the payload header. Legacy ODD files without a metadata name are
/// identified by their detector name.
///
/// @tparam detector_list_t @c std::tuple of the supported detector types
/// @tparam callable_t function type, called with an object of type
///                    @c std::type_identity<detector_t>
///
/// @param payload the detector payload with a filled header
/// @param callable the function to call with the selected detector type
///
/// @throws std::invalid_argument if no detector type fits the payload
template <typename detector_list_t, typename callable_t>
void visit_detector_type(const detector_payload& payload,
                         callable_t&& callable) {
  std::string_view metadata{payload.header.metadata};
  if (payload.header.detector == "Cylindrical detector from DD4hep blueprint") {
    metadata = "odd_metadata";
  }

  const bool found = []<concepts::detector... detector_ts>(
                         std::string_view name, callable_t& func,
                         std::tuple<detector_ts...>*) {
    return (
        (name == detray::types::get_name<typename detector_ts::metadata>() &&
         (func(std::type_identity<detector_ts>{}), true)) ||
        ...);
  }(metadata, callable, static_cast<detector_list_t*>(nullptr));

  if (!found) {
    throw std::invalid_argument(
        "No supported detector type for the metadata '" +
        std::string{metadata} + "' of the detector '" +
        payload.header.detector + "'");
  }
}

/// @brief Build a detector of type @c detector_t from a payload
///
/// This is only a declaration: The detray detector types are precompiled in
/// the library @c detray::io_detectors_<plugin> (one translation unit per
/// detector type). For other detector types, include
/// @c detray/io/frontend/detail/any_detector_reader.hpp.
///
/// @tparam detector_t the type of detector to be built
///
/// @param[out] detector the type-erased host detector to be set up
/// @param resc the memory resource to be used for the detector container allocs
/// @param cfg the detector reader configuration (input files are ignored)
/// @param payload the detector payload with all detector data
///
/// @returns a map that contains the volume names
template <concepts::detector detector_t>
detray::name_map read_any_detector(any_detector& detector,
                                   vecmem::memory_resource& resc,
                                   const detector_reader_config& cfg,
                                   detector_payload& payload) noexcept(false);

/// @brief Read a detector of the type that fits the input files
///
/// The detector type is selected by @c visit_detector_type and built by
/// @c read_any_detector.
///
/// @tparam detector_list_t @c std::tuple of the supported detector types
/// @tparam input_converter_ts converter types for the input file formats
///
/// @param[out] detector the type-erased detector to be set up
/// @param resc the memory resource to be used for the detector container allocs
/// @param cfg the detector reader configuration
///
/// @returns a map that contains the volume names
template <typename detector_list_t, typename... input_converter_ts>
  requires(sizeof...(input_converter_ts) > 0)
detray::name_map read_detector(
    any_detector& detector, vecmem::memory_resource& resc,
    const detector_reader_config& cfg) noexcept(false) {
  // Read all input files first: The header selects the detector type
  detector_payload payload{};
  detray::io::convert_to_payload<input_converter_ts...>(payload, cfg.files());

  detray::name_map names{};
  visit_detector_type<detector_list_t>(
      payload, [&]<typename detector_t>(std::type_identity<detector_t>) {
        names = read_any_detector<detector_t>(detector, resc, cfg, payload);
      });

  return names;
}

}  // namespace detray::io
