// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/TrackFitting/RefittingCalibrator.hpp"

#include "Acts/EventData/MeasurementHelpers.hpp"
#include "Acts/EventData/SourceLink.hpp"
#include "Acts/Utilities/CalibrationContext.hpp"

#include <cstddef>
#include <type_traits>

namespace ActsExamples {

void RefittingCalibrator::calibrate(const Acts::GeometryContext& /*gctx*/,
                                    const Acts::CalibrationContext& /*cctx*/,
                                    const Acts::SourceLink& sourceLink,
                                    Proxy trackState) const {
  const auto sl = sourceLink.get<RefittingSourceLink>();

  // Reset the original uncalibrated source link on this track state
  trackState.setUncalibratedSourceLink(sl.state.getUncalibratedSourceLink());

  // Here we construct a measurement by extracting the information available
  // in the state
  Acts::visit_measurement(
      sl.state.calibratedSize(),
      [&]<std::size_t Size>(std::integral_constant<std::size_t, Size>) {
        using namespace Acts;

        trackState.allocateCalibrated(
            sl.state.template calibrated<Size>().eval(),
            sl.state.template calibratedCovariance<Size>().eval());
      });

  trackState.setProjectorSubspaceIndices(sl.state.projectorSubspaceIndices());
}

}  // namespace ActsExamples
