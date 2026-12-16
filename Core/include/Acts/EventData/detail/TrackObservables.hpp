// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Utilities/Diagnostics.hpp"

namespace Acts::detail {

// External proxies can implement only the context-free accessor, or supply
// context-aware overloads for a subset of the observables.
ACTS_PUSH_IGNORE_DEPRECATED()
struct TrackObservables {
  static double theta(const auto& track, const auto&... context) {
    if constexpr (requires { track.theta(context...); }) {
      return track.theta(context...);
    } else {
      return track.theta();
    }
  }

  static double phi(const auto& track, const auto&... context) {
    if constexpr (requires { track.phi(context...); }) {
      return track.phi(context...);
    } else {
      return track.phi();
    }
  }

  static double transverseMomentum(const auto& track, const auto&... context) {
    if constexpr (requires { track.transverseMomentum(context...); }) {
      return track.transverseMomentum(context...);
    } else {
      return track.transverseMomentum();
    }
  }

  static Vector3 momentum(const auto& track, const auto&... context) {
    if constexpr (requires { track.momentum(context...); }) {
      return track.momentum(context...);
    } else {
      return track.momentum();
    }
  }
};
ACTS_POP_IGNORE_DEPRECATED()

}  // namespace Acts::detail
