// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Vertexing/IVertexSeeder.hpp"

#include "Acts/Utilities/Diagnostics.hpp"
#include "Acts/Vertexing/VertexingError.hpp"
#include "Acts/Vertexing/detail/VertexSeederCompatibility.hpp"

namespace Acts {

const Vertex& VertexSeedingOptions::referenceOrOrigin() const {
  static const Vertex origin;
  return reference != nullptr ? *reference : origin;
}

VertexSeedingOptions detail::seedingOptions(const VertexingOptions& options) {
  return {options.geoContext, options.magFieldContext,
          &options.seedingReference()};
}

VertexingOptions detail::legacySeedingOptions(const VertexingOptions& options) {
  VertexingOptions legacy = options;
  ACTS_PUSH_IGNORE_DEPRECATED()
  legacy.constraint = options.seedingReference();
  ACTS_POP_IGNORE_DEPRECATED()
  legacy.fitConstraint.reset();
  legacy.useSeedPrior = false;
  return legacy;
}

Result<std::vector<Vertex>> IVertexSeeder::find(
    const std::vector<InputTrack>& tracks, const VertexingOptions& options,
    State& state) const {
  if (options.fitConstraint || options.useSeedPrior) {
    return VertexingError::InvalidInput;
  }
  return seed(tracks, detail::seedingOptions(options), state)
      .transform(detail::seedVertices);
}

std::vector<Vertex> detail::seedVertices(const std::vector<VertexSeed>& seeds) {
  std::vector<Vertex> vertices;
  vertices.reserve(seeds.size());
  for (const auto& seed : seeds) {
    auto& vertex = vertices.emplace_back(seed.position);
    if (seed.covariance) {
      vertex.setFullCovariance(*seed.covariance);
    }
  }
  return vertices;
}

}  // namespace Acts
