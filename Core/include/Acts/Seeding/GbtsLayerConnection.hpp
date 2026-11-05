// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/GbtsLayerDescription.hpp"

#include <cstdint>

namespace Acts::Experimental {

/// A pair of layers the seeder may build a graph edge between. Edges are made
/// outside-in, so a hit on @c src is the outer end of the doublet and a hit on
/// @c dst the inner one.
///
/// A triplet is cut at the larger of the tolerances its inner and outer pair
/// carry for that role.
/// The caller fills them, since how much to widen a pair differs between
/// seeding configurations.
struct GbtsLayerConnection {
  /// Smallest `minSeedLevel`: a seed has at least three space points
  static constexpr std::uint8_t kSmallestMinSeedLevel = 2;

  /// Outer layer id.
  GbtsExperimentLayerId src{};
  /// Inner layer id.
  GbtsExperimentLayerId dst{};
  /// Largest |tau ratio| if this is the inner pair of a triplet.
  float tauRatioCutInner = 0.007f;
  /// Largest |tau ratio| if this is the outer pair of a triplet.
  float tauRatioCutOuter = 0.007f;
  /// Chain length, in edges, a seed candidate whose innermost edge joins this
  /// pair must reach: a triplet plus one confirmation by default.
  std::uint8_t minSeedLevel = 3;
};

}  // namespace Acts::Experimental
