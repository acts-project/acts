// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/io/read_detector.hpp"

#include "detector_type_dispatch.hpp"
#include "traccc/geometry/host_detector.hpp"
#include "traccc/io/detector.hpp"
#include "traccc/io/utils.hpp"

// Detray include(s)
#include <detray/core/concepts.hpp>

// System include(s).
#include <string>
#include <type_traits>

namespace {

/// Common implementation for constructing a detector from a set of input files
template <detray::concepts::detector detector_t>
void read_detector(traccc::host_detector& detector, vecmem::memory_resource& mr,
                   detray::io::detector_payload& payload,
                   const detray::io::detector_reader_config& cfg) {
  // Geometry payload is already filled
  assert(!payload.geometry.volumes.empty());

  // Read the detector.
  auto det = detray::io::read_detector<detector_t>(mr, cfg, payload);
  detector.set<detector_t>(std::move(det.first));
}

}  // namespace

namespace traccc::io {

void read_detector(host_detector& detector, vecmem::memory_resource& mr,
                   const std::string_view geometry_file,
                   const std::string_view material_file,
                   const std::string_view grid_file,
                   const bool do_consistency_check) {
  detray::io::detector_payload payload{};
  detray::io::convert_json_to_payload(
      payload, {traccc::io::get_absolute_path(geometry_file),
                traccc::io::get_absolute_path(material_file),
                traccc::io::get_absolute_path(grid_file)});

  // Build the detector (of a specific type) from payload
  detray::io::detector_reader_config cfg;
  cfg.do_check(do_consistency_check);

  // Build the detector type that fits the payload
  details::visit_detector_type(
      payload, [&]<typename detector_t>(std::type_identity<detector_t>) {
        ::read_detector<detector_t>(detector, mr, payload, cfg);
      });
}

}  // namespace traccc::io
