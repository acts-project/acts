// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/MeasurementHelpers.hpp"

#include <array>

namespace Acts::detail {

/// Convert the chi2 cut @p cut1D for one-dimensional measurements to the cut
/// with the same p-value for each measurement dimension. Without
/// @p perDimension every dimension uses @p cut1D.
/// @param cut1D the chi2 cut for one-dimensional measurements
/// @param perDimension whether to convert the cut per dimension
/// @return the cut for each measurement dimension, index 0 is not used
/// @throws std::invalid_argument if @p perDimension is set and @p cut1D is
///         NaN or negative, because such a cut has no p-value
std::array<double, kMeasurementSizeMax + 1> chi2CutPerDimension(
    double cut1D, bool perDimension);

}  // namespace Acts::detail
