// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/definitions/track_parametrization.hpp"
#include "traccc/edm/track_parameters.hpp"

// System include(s).
#include <cmath>

namespace traccc::details {

/// Check that all variances of a covariance matrix are finite and not
/// negative
///
/// This is a cheap test that does not change the matrix. It is done once on
/// the smoothed covariances at the end of the fit, and not after every
/// Kalman update. It does not detect an indefinite matrix with a valid
/// diagonal.
///
/// @tparam algebra_t the algebra type
///
/// @param[in] cov the covariance matrix to check
///
/// @returns true if all variances are finite and not negative
template <detray::concepts::algebra algebra_t>
TRACCC_HOST_DEVICE constexpr bool has_valid_variances(
    const traccc::bound_matrix<algebra_t>& cov) {
  for (unsigned int i = 0u; i < e_bound_size; ++i) {
    const auto var = getter::element(cov, i, i);
    if (!(var >= 0.f) || !std::isfinite(var)) {
      return false;
    }
  }
  return true;
}

}  // namespace traccc::details
