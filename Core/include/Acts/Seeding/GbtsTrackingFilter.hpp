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
#include "Acts/Seeding/detail/GbtsFilterTypes.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace Acts::Experimental {

class GbtsGeometry;
class GraphBasedTrackSeeder;

/// Kalman filter that follows a chain of the GBTS edge graph inwards, node by
/// node. Transverse: a circle in a frame with its x axis along the chain's head
/// edge, fitting the offset across that edge (edgeFrameY), the sine of the
/// direction against it and q/pT. Longitudinal: z linear in the transverse arc
/// length, fitting z and cot(theta).
class GbtsTrackingFilter final {
 public:
  /// Configuration for the tracking filter.
  struct Config {
    /// Material of a layer at normal incidence, in radiation lengths.
    float radLen = 0.025;

    /// Measurement uncertainty of a pixel node in edgeFrameY.
    float sigmaY = 0.08 * Acts::UnitConstants::mm;
    /// Measurement uncertainty of a pixel node in z (barrel) or r (endcap).
    float sigmaZ = 0.25 * Acts::UnitConstants::mm;

    /// Across the strips; along them it follows from the node's strip.
    float sigmaYStrip = 0.03 * Acts::UnitConstants::mm;

    /// Weight of the edgeFrameY chi2 in the score.
    float weightY = 0.5;
    /// Weight of the z chi2 in the score.
    float weightZ = 0.5;

    /// Maximum delta chi2 in edgeFrameY.
    float maxDChi2Y = 5.0;
    /// Maximum delta chi2 in z.
    float maxDChi2Z = 6.0;

    /// Score a hit adds to a path before its weighted chi2 is subtracted.
    float addHit = 14.0;

    /// Softest track kept, as a fraction of `GbtsGraphBuilder::Config::minPt`.
    float minPtFraction = 0.5f;
    /// Initial variance of (y' (edgeFrameY), sin(phi), q/pT):
    /// - y' (edgeFrameY): 0.25 mm^2, from the ATLAS FTF filter
    /// - sin(phi): 0.001, from the ATLAS FTF filter
    /// - q/pT: 55.6 (e/GeV)^2, from a scan on ttbar (2e-5 mm^-2 in curvature
    ///   at 2 T)
    std::array<float, 3> initialVarianceTransverse = {
        0.25f * Acts::UnitConstants::mm2, 0.001f,
        55.6f * Acts::UnitConstants::e * Acts::UnitConstants::e /
            (Acts::UnitConstants::GeV * Acts::UnitConstants::GeV)};
    /// Initial variance of (z, cot(theta)):
    /// - z: 1.5 mm^2, from the ATLAS FTF filter
    /// - cot(theta): 0.001, from the ATLAS FTF filter
    std::array<float, 2> initialVarianceLongitudinal = {
        1.5f * Acts::UnitConstants::mm2, 0.001f};

    /// (Bz, Br) on bins in (r, |z|), at idxBinsR * fieldGridNBinsZ + idxBinsZ.
    /// Empty: `bFieldInZ` everywhere.
    std::vector<std::array<float, 2>> fieldGrid;
    /// Bin size of `fieldGrid` in r and |z|.
    float fieldGridStep = 20 * Acts::UnitConstants::mm;
    /// Number of bins of `fieldGrid` along |z|.
    std::uint32_t fieldGridNBinsZ = 0;
  };

  /// @param config Configuration for seed finder
  /// @param geometry GBTS geometry for layer information
  /// @param logger Logging instance
  GbtsTrackingFilter(const Config& config,
                     const std::shared_ptr<const GbtsGeometry>& geometry,
                     std::unique_ptr<const Logger> logger = getDefaultLogger(
                         "GbtsTrackingFilter", Logging::Level::INFO));

 private:
  // Only the seeder walks the edge graph.
  friend class GraphBasedTrackSeeder;

  /// Configuration for the tracking filter.
  Config m_cfg{};

  /// Highland angle squared times p^2 at normal incidence.
  float m_scattering{};
  /// Inverse bin size and number of bins along r of `fieldGrid`.
  float m_invFieldGridStep{};
  std::int64_t m_fieldGridNBinsR{};

  /// GBTS geometry for layer information
  std::shared_ptr<const GbtsGeometry> m_geometry;

  /// Logging instance
  std::unique_ptr<const Logger> m_logger;

  /// Access the logging instance
  /// @return Logger reference
  const Logger& logger() const { return *m_logger; }

  /// Step the state to the inner node of the edge and update it with that node.
  /// @param nodeView View of the node positions and layers
  /// @param edge Edge whose inner node is added
  /// @param state State at the outer node of the edge
  /// @param bFieldInZ Field along z, used without a field grid
  /// @param maxInvPt Largest |q/pT| kept
  /// @return False if the node is rejected
  bool update(const detail::GbtsNodeView& nodeView, const GbtsEdge& edge,
              detail::GbtsEdgeState& state, float bFieldInZ,
              float maxInvPt) const;

  /// Get layer type from layer index
  /// @param layerIndex Layer index
  /// @return Layer type
  GbtsLayerType getLayerType(GbtsLayerIndex layerIndex) const;

  /// @param node The node
  /// @param cotTheta cot(theta) of the track
  /// @return Bz - cot(theta) sign(z) Br from `fieldGrid`
  float bendingField(const detail::GbtsNodeProxy& node, float cotTheta) const;
};

}  // namespace Acts::Experimental
