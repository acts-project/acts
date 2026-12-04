// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Vertexing/IVertexFinder.hpp"

#include <optional>

namespace Acts {

/// A candidate position and the uncertainty supplied by the seeder.
struct VertexSeed {
  /// Four-position of the candidate.
  Vector4 position = Vector4::Zero();
  /// May include reference uncertainty or a measured peak width.
  std::optional<SquareMatrix4> covariance = std::nullopt;
};

/// Borrowed inputs for one synchronous seeding call.
struct VertexSeedingOptions {
  /// Geometry context for track positions and propagation.
  const GeometryContext& geoContext;
  /// Magnetic field context for propagation.
  const MagneticFieldContext& magFieldContext;
  /// Optional reference position and covariance for seed finding.
  const Vertex* reference = nullptr;

  /// @return The reference, or an origin vertex with zero covariance.
  const Vertex& referenceOrOrigin() const;
};

/// Produces candidate vertices from tracks and an optional seeding reference.
/// Inheritance preserves existing finder calls during migration. Once the
/// legacy seeder API is retired, this interface can stand on its own.
class IVertexSeeder : public IVertexFinder {
 public:
  /// @param tracks Input track collection.
  /// @param options Seeding contexts and optional reference.
  /// @param state State created by this seeder's makeState().
  /// @return Ordered seed candidates, possibly empty, or a seeding error.
  virtual Result<std::vector<VertexSeed>> seed(
      const std::vector<InputTrack>& tracks,
      const VertexSeedingOptions& options, State& state) const = 0;

  /// @param tracks Input track collection.
  /// @param options Legacy finder options used to construct the seeding inputs.
  /// @param state State created by this seeder's makeState().
  /// @return Ordered seed candidates, possibly empty, or a seeding error.
  /// @deprecated Call seed() with VertexSeedingOptions.
  [[deprecated("Call seed() with VertexSeedingOptions")]]
  Result<std::vector<Vertex>> find(const std::vector<InputTrack>& tracks,
                                   const VertexingOptions& options,
                                   State& state) const override;
};

}  // namespace Acts
