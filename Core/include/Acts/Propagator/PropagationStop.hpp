// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <cstdint>
#include <ostream>

namespace Acts {

/// The condition that stopped a propagation
enum class PropagationStop : std::uint8_t {
  endOfWorld,        ///< The navigator left the world
  volumeConstraint,  ///< The propagation left the allowed volumes
  target,            ///< The target surface is reached
  pathLimit,         ///< The path limit (or loop protection) is reached
};

/// @brief Stream a stop condition
/// @param os Output stream
/// @param stop The stop condition
/// @return The output stream
std::ostream& operator<<(std::ostream& os, PropagationStop stop);

}  // namespace Acts
