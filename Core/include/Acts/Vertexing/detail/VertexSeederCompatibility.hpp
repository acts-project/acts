// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Vertexing/IVertexSeeder.hpp"

#include <memory>

namespace Acts::detail {

/// Project legacy options onto the inputs used by native seeders.
VertexSeedingOptions seedingOptions(const VertexingOptions& options);

/// Recover the native seeder, or adapt a finder-only implementation.
std::shared_ptr<const IVertexSeeder> asVertexSeeder(
    std::shared_ptr<const IVertexFinder> finder);

}  // namespace Acts::detail
