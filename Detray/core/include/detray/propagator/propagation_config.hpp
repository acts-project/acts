// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "detray/core/detail/data_context.hpp"
#include "detray/definitions/detail/qualifiers.hpp"
#include "detray/navigation/navigation_config.hpp"
#include "detray/propagator/stepping_config.hpp"

// System includes
#include <ostream>

namespace detray::propagation {

/// Configuration of the propagation
struct config {
  /// Navigation options controlling candidate selection and stopping.
  navigation::config navigation{};
  /// Stepper options controlling integration and step limits.
  stepping::config stepping{};
  /// Geometry context passed to propagator actors and surface transforms.
  geometry_context context{};
  /// Return from the propagation when a step reaches a portal, after the
  /// volume switch and before the actors run on it (e.g. to synchronize the
  /// threads of a GPU warp). The propagation keeps its heartbeat: the next
  /// call continues with the actors
  bool pause_on_portal{false};

  /// Print the propagation configuration
  DETRAY_HOST
  friend std::ostream& operator<<(std::ostream& out, const config& cfg) {
    out << "Navigation\n"
        << "----------------------------\n"
        << cfg.navigation << "\nParameter Transport\n"
        << "----------------------------\n"
        << cfg.stepping << "\nGeometry Context\n"
        << "----------------------------\n"
        << "  No.                   : " << cfg.context.get() << "\n";

    return out;
  }
};

}  // namespace detray::propagation
