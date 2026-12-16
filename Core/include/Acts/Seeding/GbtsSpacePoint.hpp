// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/StripSpacePointCalibrationDetails.hpp"
#include "Acts/EventData/Types.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"

namespace Acts::Experimental {

//! [gbts space point]
/// A space point as `GraphBasedTrackSeeder::createSeeds` takes it, for a caller
/// to fill from its own space point EDM.
struct GbtsSpacePoint final {
  /// Index in the caller's own collection, which the seeds refer to
  SpacePointIndex index{};
  /// Global x coordinate
  float x{};
  /// Global y coordinate
  float y{};
  /// Global z coordinate
  float z{};
  /// Transverse distance from the beamline
  float r{};
  /// Azimuthal angle in the xy plane, in [-pi, pi]
  float phi{};
  /// Dense layer index, see `GbtsGeometry::layerIndex`
  GbtsLayerIndex layer{};
  /// Width of the pixel cluster along eta, only read by the cluster width cuts
  float clusterWidth{};
  /// Position of the cluster along eta from the middle of its module, only read
  /// by the cluster width cuts
  float localPositionEta{};
  /// Stereo pair the point was formed from, null for a pixel one. It has to
  /// live until the seeds are created.
  const OuterStripSpacePointCalibrationDetails* strip{};
};
//! [gbts space point]

}  // namespace Acts::Experimental
