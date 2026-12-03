// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Vertexing/TrackDensityVertexFinder.hpp"

Acts::Result<std::vector<Acts::VertexSeed>>
Acts::TrackDensityVertexFinder::seed(const std::vector<InputTrack>& trackVector,
                                     const VertexSeedingOptions& options,
                                     IVertexFinder::State& /*state*/) const {
  GaussianTrackDensity::State densityState(trackVector.size());

  // Calculate z seed position
  auto zAndWidthRes = m_cfg.trackDensityEstimator.globalMaximumWithWidth(
      densityState, trackVector);
  if (!zAndWidthRes.ok()) {
    return zAndWidthRes.error();
  }
  const auto& zAndWidthOpt = *zAndWidthRes;
  if (!zAndWidthOpt) {
    return std::vector<VertexSeed>();
  }
  const auto& zAndWidth = *zAndWidthOpt;

  double z = zAndWidth.first;

  // Calculate seed position
  // Note: constraint position is (0,0,0) if no constraint provided
  const Vertex& reference = options.referenceOrOrigin();
  Vector4 seedPos = reference.fullPosition() + Vector4(0., 0., z, 0.);

  VertexSeed seed{seedPos};
  if (options.reference != nullptr) {
    seed.covariance = reference.fullCovariance();
  }
  if (seed.covariance && *seed.covariance != SquareMatrix4::Zero() &&
      std::isnormal(zAndWidth.second)) {
    (*seed.covariance)(eZ, eZ) = zAndWidth.second * zAndWidth.second;
  }
  return std::vector<VertexSeed>{seed};
}
