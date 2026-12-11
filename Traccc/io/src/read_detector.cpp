// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/io/read_detector.hpp"

#include "traccc/geometry/detector.hpp"
#include "traccc/geometry/detector_type_list.hpp"
#include "traccc/io/detector.hpp"
#include "traccc/io/utils.hpp"

// System include(s).
#include <string_view>

namespace traccc::io {

void read_detector(host_detector& detector, vecmem::memory_resource& mr,
                   const std::string_view geometry_file,
                   const std::string_view material_file,
                   const std::string_view grid_file,
                   const bool do_consistency_check) {
  detray::io::detector_reader_config cfg;
  cfg.add_files(traccc::io::get_absolute_path(geometry_file),
                traccc::io::get_absolute_path(material_file),
                traccc::io::get_absolute_path(grid_file))
      .do_check(do_consistency_check);

  // Build the detector of the supported type that fits the files
  detray::io::read_detector_json<traccc::detector_type_list>(detector, mr, cfg);
}

}  // namespace traccc::io
