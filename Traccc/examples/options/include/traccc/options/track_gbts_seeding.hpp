// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/gbts_seeding/gbts_seeding_config.hpp"
#include "traccc/geometry/host_detector.hpp"
#include "traccc/options/details/interface.hpp"

// System include(s).
#include <cstddef>
#include <string>

namespace traccc::opts {

/// Option(s) for multi-threaded code execution
class track_gbts_seeding : public interface {
 public:
  /// @name Options
  /// @{
  bool useGBTS = false;
  std::string layer_map_file = "";
  std::string connection_table_file = "";
  /// Start the track finding from the fit of the GBTS seeds instead of the
  /// triplet estimate
  bool fit_parameters = false;

  /// @}
  // algorithm config
  float min_pt = 900;
  gbts_seedfinder_config gbts_config;

  /// The configuration, with the linking scheme of @p detector if GBTS is used
  ///
  /// @param detector The detector the GBTS layers are made of
  ///
  gbts_seedfinder_config config(const host_detector& detector) const;

  /// Constructor
  track_gbts_seeding();

  /// Read/process the command line options
  ///
  /// @param vm The command line options to interpret/read
  ///
  void read(const boost::program_options::variables_map& vm) override;

  std::unique_ptr<configuration_printable> as_printable() const override;
};

}  // namespace traccc::opts
