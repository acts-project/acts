// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/AnyTrackStateProxy.hpp"
#include "Acts/EventData/TrackProxyConcept.hpp"
#include "Acts/EventData/TrackStatePropMask.hpp"
#include "Acts/TrackFitting/KalmanFitterError.hpp"
#include "Acts/TrackFitting/detail/LinearRefiltering.hpp"
#include "Acts/TrackFitting/detail/SmoothedConditioning.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <span>
#include <stdexcept>
#include <vector>

namespace Acts {

/// @addtogroup track_fitting
/// @{

/// Reject measurements of a smoothed track without a refit. The states
/// become outliers and the track becomes that of a fit with these outliers,
/// exact in the linear model around the stored trajectory.
///
/// The Kalman filter runs again from the first rejected state on with the
/// stored jacobians, without propagation, and the MBF smoother over the whole
/// track. The predicted, filtered and smoothed states and the per-state chi2
/// are those of that fit, so the call can be repeated on the same track and
/// @ref calculateTrackQuantities gives the same summary. Process noise and
/// energy loss are kept as they were stored, at the momentum of the old fit.
///
/// Works in place; copy a track whose states are shared with other tracks.
/// The track must come from one filter pass (Kalman fitter, CKF), not from
/// joined tracklets or the GSF. Tracks smoothed by a reverse filter have no
/// smoothed middle states and fail.
///
/// The track parameters at the reference surface are not updated: they were
/// extrapolated from a smoothed state and the transport is not stored.
/// Extrapolate the track to its reference surface again if they are needed.
///
/// @tparam track_proxy_t The track proxy type
/// @param track The track, smoothed
/// @param states The measurement states to reject
/// @param logger The logger
/// @return Success or the first error; on error the track is unchanged
template <TrackProxyConcept track_proxy_t>
Result<void> rejectMeasurements(
    track_proxy_t& track,
    std::span<const typename track_proxy_t::TrackStateProxy> states,
    const Logger& logger = getDummyLogger()) {
  if (states.empty()) {
    return Result<void>::success();
  }
  std::vector<AnyMutableTrackStateProxy> chain = detail::statesInFilterOrder(
      track.container().trackStateContainer(), track.tipIndex());
  std::vector<std::size_t> positions;
  positions.reserve(states.size());
  unsigned int nDoF = 0;
  for (const auto& state : states) {
    if (&state.container() != &track.container().trackStateContainer()) {
      throw std::invalid_argument(
          "rejectMeasurements: state is not on the track");
    }
    if (!state.typeFlags().isMeasurement()) {
      throw std::invalid_argument(
          "rejectMeasurements: state is no measurement");
    }
    const auto it = std::ranges::find_if(
        chain, [&](const auto& ts) { return ts.index() == state.index(); });
    if (it == chain.end()) {
      throw std::invalid_argument(
          "rejectMeasurements: state is not on the track");
    }
    const auto pos = static_cast<std::size_t>(std::distance(chain.begin(), it));
    if (std::ranges::contains(positions, pos)) {
      throw std::invalid_argument("rejectMeasurements: state given twice");
    }
    positions.push_back(pos);
    nDoF += state.calibratedSize();
  }

  auto chi2Change = detail::refilterWithOutliers(chain, positions, logger);
  if (!chi2Change.ok()) {
    return chi2Change.error();
  }
  for (auto state : states) {
    state.shareFrom(TrackStatePropMask::Predicted,
                    TrackStatePropMask::Filtered);
  }
  track.chi2() += static_cast<float>(*chi2Change);
  track.nDoF() -= nDoF;
  track.nMeasurements() -= static_cast<unsigned int>(positions.size());
  track.nOutliers() += static_cast<unsigned int>(positions.size());
  return Result<void>::success();
}

/// @}

}  // namespace Acts
