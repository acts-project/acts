// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/AnyTrackStateProxy.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"

#include <cstddef>
#include <span>

namespace Acts::detail {

/// Turn measurement states into outliers and run the Kalman filter and the
/// MBF smoother again on the stored trajectory, without propagation.
///
/// The filter restarts at the first rejected state. Its prediction is the
/// stored one moved by the transported change of the previous filtered state,
/// `xp' = xp + F (xf' - xf)`, `Pp' = Pp + F (Pf' - Pf) F^T`, so process noise
/// and offsets of the propagation are kept. Exact for a linear model around
/// the stored trajectory with noise that does not depend on the state.
///
/// The predicted, filtered and chi2 values from the first rejected state on
/// and the smoothed values of all states change. States after the last
/// smoothed state are filtered but not smoothed. Nothing changes on error.
///
/// @param states The states of the track in filter order
/// @param rejected The positions in @p states of the measurements to reject
/// @param logger The logger
/// @return The change of the chi2 summed over the measurement states, or
///         `KalmanFitterError::SmoothFailed` if a state lacks components or a
///         result is not finite
Result<double> refilterWithOutliers(std::span<AnyMutableTrackStateProxy> states,
                                    std::span<const std::size_t> rejected,
                                    const Logger& logger);

}  // namespace Acts::detail
