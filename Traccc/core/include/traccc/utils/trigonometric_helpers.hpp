// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/common.hpp"
#include "traccc/definitions/math.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"

// System include(s).
#include <concepts>
#include <utility>

/// @see
/// https://github.com/acts-project/acts/blob/8098e6953ac35771c34a4e3b13dbfee50869a0c1/Core/include/Acts/Utilities/detail/periodic.hpp
namespace traccc::detail {

/// Wrap a periodic value back into the nominal range.
template <std::floating_point scalar_t>
TRACCC_HOST_DEVICE constexpr scalar_t wrap_periodic(scalar_t value,
                                                    scalar_t start,
                                                    scalar_t range) {
  // only wrap if really necessary
  const scalar_t diff{value - start};
  return ((0 <= diff) && (diff < range))
             ? value
             : (value - range * math::floor(diff / range));
}

/// Calculate the equivalent angle in the [-pi, pi) range.
template <std::floating_point scalar_t>
TRACCC_HOST_DEVICE constexpr scalar_t wrap_phi(scalar_t phi) {
  constexpr scalar_t PI{traccc::constant<scalar_t>::pi};
  constexpr scalar_t TWOPI{2 * traccc::constant<scalar_t>::pi};
  return wrap_periodic(phi, -PI, TWOPI);
}

/// Calculate the equivalent angle in the [0, 2*pi) range.
template <std::floating_point scalar_t>
TRACCC_HOST_DEVICE constexpr scalar_t wrap_theta(scalar_t theta) {
  constexpr scalar_t TWOPI{2 * traccc::constant<scalar_t>::pi};
  return wrap_periodic(theta, scalar_t{0}, TWOPI);
}

/// Ensure both phi and theta direction angles are within the allowed range.
///
/// @param[in] phi Transverse direction angle
/// @param[in] theta Longitudinal direction angle
/// @return pair<phi,theta> containing the updated angles
///
/// The phi angle is truly cyclic, i.e. all values outside the nominal range
/// [-pi,pi) have a corresponding value inside nominal range, independent from
/// the theta angle. The theta angle is more complicated. Imagine that the two
/// angles describe a position on the unit sphere. If theta moves outside its
/// nominal range [0,pi], we are moving over one of the two poles of the unit
/// sphere along the great circle defined by phi. The angles still describe a
/// valid position on the unit sphere, but to describe it with angles within
/// their nominal range, both phi and theta need to be updated; when moving over
/// the poles, phi needs to be flipped by 180degree to allow theta to remain
/// within its nominal range.
template <std::floating_point scalar_t>
constexpr std::pair<scalar_t, scalar_t> wrap_phi_theta(scalar_t phi,
                                                       scalar_t theta) {
  constexpr scalar_t PI{traccc::constant<scalar_t>::pi};
  constexpr scalar_t TWOPI{2 * traccc::constant<scalar_t>::pi};

  // wrap to [0,2pi). while the nominal range of theta is [0,pi], it is
  // periodic, i.e. describes identical positions, in the full [0,2pi) range.
  // moving it first to the periodic range simplifies further steps as the
  // possible range of theta becomes fixed.
  theta = wrap_theta(theta);
  if (PI < theta) {
    // theta is in the second half of the great circle and outside its
    // nominal range. need to change both phi and theta to be within range.
    phi += PI;
    theta = TWOPI - theta;
  }

  return {wrap_phi(phi), theta};
}

}  // namespace traccc::detail
