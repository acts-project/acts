// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Vertexing/IVertexSeeder.hpp"

namespace Acts::detail {

/// @param options Legacy finder options which outlive the returned view.
/// @return Seeding contexts and the legacy reference.
VertexSeedingOptions seedingOptions(const VertexingOptions& options);

/// @param seeds Candidates returned by a native seeder.
/// @return Full vertices for the legacy finder entry point, in candidate order.
std::vector<Vertex> seedVertices(const std::vector<VertexSeed>& seeds);

}  // namespace Acts::detail
