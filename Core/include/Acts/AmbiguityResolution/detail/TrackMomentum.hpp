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

// External track proxies may only provide the original momentum accessor.
template <typename Track, typename... Context>
Vector3 trackMomentum(const Track& track, const Context&... context) {
  if constexpr (sizeof...(Context) != 0 &&
                requires { track.momentum(context...); }) {
    return track.momentum(context...);
  } else {
    ACTS_PUSH_IGNORE_DEPRECATED()
    return track.momentum();
    ACTS_POP_IGNORE_DEPRECATED()
  }
}

}  // namespace Acts::detail
