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
#include "traccc/utils/logging.hpp"

// System include(s).
#include <memory>
#include <string_view>

namespace traccc::io {

/// Set up the GBTS linking scheme from the ACTS GBTS configuration files
///
/// The layers of the layer map are found on the sensitive surfaces of the
/// detector through the ACTS geometry identifier each detray surface keeps as
/// its source, and are binned in eta as the connection table asks.
///
/// @param[out] config                The configuration to set up
/// @param[in]  detector              The detector the layers are made of
/// @param[in]  layer_map_file        The ACTS GBTS layer map file
/// @param[in]  connection_table_file The ACTS GBTS connection table file
/// @param[in]  min_pt                The minimum pT the cuts are scaled to
/// @param[in]  logger                Logger to use for output messages
///
/// @throws std::runtime_error if the linking scheme cannot be set up
///
void read_gbts_config(
    gbts_seedfinder_config& config, const host_detector& detector,
    std::string_view layer_map_file, std::string_view connection_table_file,
    float min_pt,
    std::unique_ptr<const Logger> logger = getDummyLogger().clone());

}  // namespace traccc::io
