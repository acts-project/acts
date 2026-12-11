// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Vertexing/VertexingOptions.hpp"

namespace Acts::detail {

inline bool hasFitConstraint(const VertexingOptions& options) {
  ACTS_PUSH_IGNORE_DEPRECATED()
  return options.fitConstraint.has_value() || options.useConstraintInFit;
  ACTS_POP_IGNORE_DEPRECATED()
}

inline std::optional<Vertex> externalFitConstraint(
    const VertexingOptions& options) {
  ACTS_PUSH_IGNORE_DEPRECATED()
  if (options.fitConstraint || !options.useConstraintInFit) {
    return options.fitConstraint;
  }
  return options.constraint;
  ACTS_POP_IGNORE_DEPRECATED()
}

}  // namespace Acts::detail
