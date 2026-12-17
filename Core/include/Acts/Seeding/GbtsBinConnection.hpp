// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"

#include <array>
#include <compare>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace Acts::Experimental {

/// One eta bin of a GBTS layer.
struct GbtsLayerBin {
  /// Id of the layer the bin belongs to.
  GbtsExperimentLayerId layer{};
  /// Index of the bin inside that layer, not in the global bin numbering. A
  /// connection side without one stands for all bins of the layer.
  std::optional<std::uint32_t> bin{};

  /// Order two bins, by layer id and then bin index
  /// @param lhs The first bin
  /// @param rhs The second bin
  /// @return The ordering of the two bins
  friend auto operator<=>(const GbtsLayerBin& lhs,
                          const GbtsLayerBin& rhs) = default;
};

/// A pair of eta bins the seeder may build a graph edge between. Edges are
/// made outside-in, so a hit in @c src is the outer end of the doublet and a
/// hit in @c dst the inner one.
///
/// A triplet is cut at the larger of the tolerances its inner and outer pair
/// carry for that role.
struct GbtsBinConnection {
  /// Smallest `minSeedLevel`: a seed has at least three space points
  static constexpr std::uint8_t kSmallestMinSeedLevel = 2;

  /// Outer bin.
  GbtsLayerBin src{};
  /// Inner bin.
  GbtsLayerBin dst{};
  /// Largest |tau ratio| if this is the inner pair of a triplet.
  float tauRatioCutInner = 0.007f;
  /// Largest |tau ratio| if this is the outer pair of a triplet.
  float tauRatioCutOuter = 0.007f;
  /// Chain length, in edges, a seed candidate whose innermost edge joins this
  /// pair must reach: a triplet plus one confirmation by default.
  std::uint8_t minSeedLevel = 3;
  /// (Bz, Br) along the pair, for the tracking filter.
  std::array<float, 2> magneticField = {2 * UnitConstants::T, 0.f};
  /// Radiation lengths crossed from the inner to the outer bin, the outer layer
  /// included, for the tracking filter.
  float radLen = 0.025f;
};

/// The bin pairs of a connection table and how the layers were split into eta
/// bins, which the seeding splits them by for the bins to match.
struct GbtsConnectionTable {
  /// Width of the eta bins the layers are split into.
  float etaBinWidth = 0.2f;
  /// Whether the eta bins are cut along the module tilt of inclined layers.
  bool useLayerTilt = false;
  /// The bin pairs.
  std::vector<GbtsBinConnection> connections{};
};

/// Tau ratio tolerances for `assignAdaptiveTauRatioCuts`.
struct GbtsAdaptiveTauRatioCuts {
  /// Tolerance of a triplet nothing widens.
  float tauRatioCut = 0.007f;
  /// Widening for a pixel barrel layer skipped, or for the pixel barrel left.
  float tauRatioCorr = 0.006f;
  /// Widening, on top, for a strip layer in the triplet.
  float tauRatioCorrStrip = 0.03f;
};

/// Fill the tau ratio tolerances of the bin pairs from their layers. A pair is
/// widened by `tauRatioCorr` if it skips a pixel barrel layer, or, as an outer
/// pair, if it leaves the pixel barrel. A pair with a strip layer is widened by
/// `tauRatioCorrStrip` on top.
///
/// @param connections The bin pairs, whose tolerances are overwritten
/// @param layers The layers the geometry is built from
/// @param cuts The tolerances to assign
void assignAdaptiveTauRatioCuts(std::span<GbtsBinConnection> connections,
                                std::span<const GbtsLayerDescription> layers,
                                const GbtsAdaptiveTauRatioCuts& cuts = {});

}  // namespace Acts::Experimental
