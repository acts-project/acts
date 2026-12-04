// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// GX2F backend. One heavy Eigen decomposition per translation unit to keep
// the peak compile memory low.

#include "Acts/EventData/MeasurementHelpers.hpp"
#include "Acts/TrackFitting/GlobalChiSquareFitterBackend.hpp"

#include <cstddef>
#include <type_traits>

void Acts::Experimental::updateGx2fCovarianceParams(
    BoundMatrix& fullCovariancePredicted, Gx2fSystem& extendedSystem) {
  // make invertible
  for (std::size_t i = 0; i < extendedSystem.nDims(); ++i) {
    if (extendedSystem.aMatrix()(i, i) == 0.) {
      extendedSystem.aMatrix()(i, i) = 1.;
    }
  }

  visit_measurement(
      extendedSystem.findRequiredNdf(),
      [&]<std::size_t N>(std::integral_constant<std::size_t, N>) {
        fullCovariancePredicted.topLeftCorner<N, N>() =
            extendedSystem.aMatrix().inverse().topLeftCorner<N, N>();
      });

  return;
}
