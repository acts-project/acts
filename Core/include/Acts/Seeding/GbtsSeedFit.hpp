// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"

namespace Acts::Experimental {

/// Fit of the GBTS tracking filter to a seed, at its innermost space point.
struct GbtsSeedFit final {
  /// Position at the innermost space point.
  Vector3 position{Vector3::Zero()};
  /// Azimuthal angle of the direction.
  double phi{0};
  /// cot(theta) of the direction.
  double cotTheta{0};
  /// Charge over transverse momentum.
  double qOverPt{0};
};

/// Free track parameters from the fit of the GBTS tracking filter.
///
/// @param fit Fit of the tracking filter
/// @return Free track parameters, with q/p zero for a fit without a momentum
FreeVector freeParametersFromGbtsSeedFit(const GbtsSeedFit& fit);

}  // namespace Acts::Experimental
