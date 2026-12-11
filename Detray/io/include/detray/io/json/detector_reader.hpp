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
#include "detray/io/frontend/any_detector_reader.hpp"
#include "detray/io/frontend/detector_reader.hpp"
#include "detray/io/json/json_converter.hpp"

namespace detray::io {

/// @brief Convert data from json input files to detector payload
///
/// @param[out] payload payload containing detector data (all components)
/// @param[in] file_names a number of input file names
inline void convert_json_to_payload(
    detray::io::detector_payload& payload,
    std::initializer_list<std::string_view> file_names) {
  detray::io::convert_to_payload<json_input_converter>(payload, file_names);
}

/// @brief Read and build the detector completely from json files.
///
/// @tparam detector_t the type of detector to be built
/// @tparam GCAP surface grid bin capacity. If CAP is 0, the grid reader builds
///              a grid type with dynamic bin capacity
/// @tparam GDIM dimension of the surface grids, usually 2D
/// @tparam MDIM dimension of the material grids, usually 2D
/// @tparam volume_builder_t the type of base volume builder to be used
///
/// @param resc the memory resource to be used for the detector container allocs
/// @param cfg the detector reader configuration
///
/// @returns a complete detector object + a map that contains the volume names
template <class detector_t, std::size_t GCAP = 0u, std::size_t GDIM = 2u,
          std::size_t MDIM = 2u,
          template <typename> class volume_builder_t = volume_builder>
auto read_detector_json(vecmem::memory_resource& resc,
                        const detector_reader_config& cfg) noexcept(false) {
  return read_detector<detector_t, GCAP, GDIM, MDIM, volume_builder_t,
                       json_input_converter>(resc, cfg);
}

/// @brief Read a detector of type @c detector_t from json files
///
/// The detector is built by @c read_any_detector (precompiled for the detray
/// detector types).
///
/// @tparam detector_t the type of detector to be built
///
/// @param[out] detector the type-erased host detector to be set up
/// @param resc the memory resource to be used for the detector container allocs
/// @param cfg the detector reader configuration
///
/// @returns a map that contains the volume names
template <concepts::detector detector_t>
detray::name_map read_detector_json(
    any_detector& detector, vecmem::memory_resource& resc,
    const detector_reader_config& cfg) noexcept(false) {
  detector_payload payload{};
  detray::io::convert_to_payload<json_input_converter>(payload, cfg.files());
  return read_any_detector<detector_t>(detector, resc, cfg, payload);
}

/// @brief Read a detector of the type that fits the json files
///
/// The detector type is selected by @c visit_detector_type.
///
/// @tparam detector_list_t @c std::tuple of the supported detector types
///
/// @param[out] detector the type-erased detector to be set up
/// @param resc the memory resource to be used for the detector container allocs
/// @param cfg the detector reader configuration
///
/// @returns a map that contains the volume names
template <typename detector_list_t>
  requires(!concepts::detector<detector_list_t>)
detray::name_map read_detector_json(
    any_detector& detector, vecmem::memory_resource& resc,
    const detector_reader_config& cfg) noexcept(false) {
  return read_detector<detector_list_t, json_input_converter>(detector, resc,
                                                              cfg);
}

}  // namespace detray::io
