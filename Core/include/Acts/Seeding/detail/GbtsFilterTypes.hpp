// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/SpacePointKalmanFilter.hpp"

namespace Acts::Experimental::detail {

/// State of the GBTS tracking filter at the current node of a chain.
struct GbtsEdgeState final {
  /// Score of the chain so far
  float score{};
  /// State of the space point Kalman filter, framed along the head edge
  SpacePointKalmanFilter::State filter;
};

}  // namespace Acts::Experimental::detail
