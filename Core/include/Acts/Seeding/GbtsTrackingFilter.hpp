// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/Seeding/GbtsEdge.hpp"
#include "Acts/Seeding/SpacePointKalmanFilter.hpp"
#include "Acts/Seeding/detail/GbtsFilterTypes.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"
#include "Acts/Utilities/CompilerAttributes.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace Acts::Experimental {

class GbtsGeometry;
class GraphBasedTrackSeeder;

/// Follows a chain of the GBTS edge graph inwards, node by node, with a
/// `SpacePointKalmanFilter` framed along the chain's head edge (edgeFrameY is
/// its y'), and holds the chi2 gates, the score and the q/pT and z0 cuts.
class GbtsTrackingFilter final {
 public:
  /// Configuration for the tracking filter.
  struct Config {
    /// Measurement uncertainty of a pixel node in edgeFrameY.
    float sigmaTransverse = 0.08 * Acts::UnitConstants::mm;
    /// Measurement uncertainty of a pixel node in z (barrel) or r (endcap).
    float sigmaLongitudinal = 0.25 * Acts::UnitConstants::mm;

    /// Across the strips; along them it follows from the node's strip.
    float sigmaTransverseStrip = 0.03 * Acts::UnitConstants::mm;

    /// Weight of the edgeFrameY chi2 in the score.
    float weightTransverse = 0.5;
    /// Weight of the z chi2 in the score.
    float weightLongitudinal = 0.5;

    /// Maximum delta chi2 in edgeFrameY.
    float maxDChi2Transverse = 5.0;
    /// Maximum delta chi2 in z.
    float maxDChi2Longitudinal = 6.0;

    /// Score a hit adds to a path before its weighted chi2 is subtracted.
    float addHit = 14.0;

    /// Softest track kept, as a fraction of `GbtsGraphBuilder::Config::minPt`.
    float minPtFraction = 0.5f;
    /// Initial variance of (y' (edgeFrameY), sin(phi), q/pT):
    /// - y' (edgeFrameY): 0.25 mm^2
    /// - sin(phi): 0.001
    /// - q/pT: 55.6 (e/GeV)^2
    std::array<float, 3> initialVarianceTransverse = {0.25f, 0.001f, 55.6f};
    /// Initial variance of (z, cot(theta)):
    /// - z: 1.5 mm^2
    /// - cot(theta): 0.001
    std::array<float, 2> initialVarianceLongitudinal = {1.5f, 0.001f};
  };

  /// @param config Configuration for seed finder
  /// @param geometry GBTS geometry for layer information
  /// @param minPt `GbtsGraphBuilder::Config::minPt` of the graph builder
  /// @param logger Logging instance
  GbtsTrackingFilter(const Config& config,
                     const std::shared_ptr<const GbtsGeometry>& geometry,
                     float minPt,
                     std::unique_ptr<const Logger> logger = getDefaultLogger(
                         "GbtsTrackingFilter", Logging::Level::INFO));

 private:
  // Only the seeder walks the edge graph.
  friend class GraphBasedTrackSeeder;

  /// Configuration for the tracking filter.
  Config m_cfg{};

  /// GBTS geometry for layer information
  std::shared_ptr<const GbtsGeometry> m_geometry;

  /// Filter on the nodes; its `maxQOverPt` is the largest |q/pT| kept, from
  /// `minPt` and `Config::minPtFraction`
  SpacePointKalmanFilter m_filter;

  /// Logging instance
  std::unique_ptr<const Logger> m_logger;

  /// Access the logging instance
  /// @return Logger reference
  const Logger& logger() const { return *m_logger; }

  /// State at the outer node of a head edge, fitting inwards.
  /// @param nodeView View of the node positions and layers
  /// @param edge Head edge of the chain
  /// @return Initial state
  detail::GbtsEdgeState initialize(const detail::GbtsNodeView& nodeView,
                                   const GbtsEdge& edge) const;

  /// Step the state to the inner node of the edge and update it with that node.
  /// @param nodeView View of the node positions and layers
  /// @param edge Edge whose inner node is added
  /// @param state State at the outer node of the edge
  /// @return False if the node is rejected
  bool update(const detail::GbtsNodeView& nodeView, const GbtsEdge& edge,
              detail::GbtsEdgeState& state) const;

  /// `update`, saying which cut failed on a rejection.
  /// @param nodeView View of the node positions and layers
  /// @param edge Edge whose inner node is added
  /// @param state State at the outer node of the edge
  /// @param failure Set to the failed cut on a rejection
  /// @return False if the node is rejected
  bool update(const detail::GbtsNodeView& nodeView, const GbtsEdge& edge,
              detail::GbtsEdgeState& state,
              detail::GbtsCutFailure& failure) const;

  /// Fit a chain again, as a refit of a track: from the outer node of the
  /// head edge, with the direction and q/pT of `fit` carried back there and
  /// the initial covariance. With `calibrateStrips`, every strip node sits
  /// where `fit`, carried back to it, crosses its stereo pair, with the error
  /// of that crossing (`SpacePointKalmanFilter::calibrateStrip`).
  /// @param nodeView View of the node positions and layers
  /// @param edgeStorage Edges of the graph
  /// @param chain Edges of the chain, the head edge first
  /// @param nodes Filled with the nodes of the chain, the outer node of the
  ///        head edge first; storage reused from one call to the next
  /// @param fit Fit of the chain at its innermost node
  /// @param calibrateStrips Whether the strip nodes are placed at the crossings
  /// @param maxStripLengthFraction How far along a strip a crossing may land,
  ///        in strip half lengths
  /// @return The refit, or nothing if a node fails a cut
  std::optional<SpacePointKalmanFilter::State> refitChain(
      const detail::GbtsNodeView& nodeView,
      const std::vector<GbtsEdge>& edgeStorage,
      const std::vector<std::uint32_t>& chain,
      std::vector<SpacePointKalmanFilterInput>& nodes,
      const SpacePointKalmanFilter::State& fit, bool calibrateStrips,
      float maxStripLengthFraction) const;

  /// Both `update`s, with the failure reported only if not null.
  template <bool doProfile>
  ACTS_FLATTEN bool updateImpl(const GbtsEdge& edge,
                               const SpacePointKalmanFilterInput& innerNode,
                               detail::GbtsEdgeState& state,
                               detail::GbtsCutFailure* failure) const;
};

}  // namespace Acts::Experimental
