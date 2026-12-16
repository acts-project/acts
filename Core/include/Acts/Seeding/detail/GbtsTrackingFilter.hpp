// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/GbtsConfig.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/SpacePointKalmanFilter.hpp"
#include "Acts/Seeding/detail/GbtsCutFailure.hpp"
#include "Acts/Seeding/detail/GbtsEdge.hpp"
#include "Acts/Seeding/detail/GbtsFilterTypes.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"
#include "Acts/Utilities/CompilerAttributes.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <memory>

namespace Acts::Experimental::detail {

/// Follows a chain of the GBTS edge graph inwards, node by node, with a
/// `SpacePointKalmanFilter` framed along the chain's head edge (edgeFrameY is
/// its y'), and holds the chi2 gates, the score and the q/pT and z0 cuts.
class GbtsTrackingFilter final {
 public:
  /// @param config Configuration for the filter
  /// @param minPt Minimum transverse momentum
  /// @param geometry GBTS geometry for layer information
  /// @param logger Logging instance
  GbtsTrackingFilter(const GbtsFilterConfig& config, float minPt,
                     std::shared_ptr<const GbtsGeometry> geometry,
                     std::unique_ptr<const Logger> logger = getDefaultLogger(
                         "GbtsTrackingFilter", Logging::Level::INFO));

  /// Access the configuration.
  /// @return The configuration
  const GbtsFilterConfig& config() const { return m_cfg; }

  /// Access the Kalman filter on the nodes.
  /// @return The filter
  const SpacePointKalmanFilter& kalmanFilter() const { return m_filter; }

  /// State at the outer node of a head edge, fitting inwards.
  /// @param nodeView View of the node positions and layers
  /// @param edge Head edge of the chain
  /// @return Initial state
  GbtsEdgeState initialize(const GbtsNodeView& nodeView,
                           const GbtsEdge& edge) const;

  /// Step the state to the inner node of the edge and update it with that node.
  /// @param nodeView View of the node positions and layers
  /// @param edge Edge whose inner node is added
  /// @param bFieldInZ Bz for an edge whose bin link has no field
  /// @param state State at the outer node of the edge
  /// @return False if the node is rejected
  bool update(const GbtsNodeView& nodeView, const GbtsEdge& edge,
              float bFieldInZ, GbtsEdgeState& state) const;

  /// `update`, saying which cut failed on a rejection.
  /// @param nodeView View of the node positions and layers
  /// @param edge Edge whose inner node is added
  /// @param bFieldInZ Bz for an edge whose bin link has no field
  /// @param state State at the outer node of the edge
  /// @param failure Set to the failed cut on a rejection
  /// @return False if the node is rejected
  bool update(const GbtsNodeView& nodeView, const GbtsEdge& edge,
              float bFieldInZ, GbtsEdgeState& state,
              GbtsCutFailure& failure) const;

 private:
  /// Configuration for the tracking filter.
  GbtsFilterConfig m_cfg;

  /// GBTS geometry for layer information
  std::shared_ptr<const GbtsGeometry> m_geometry;

  /// Filter on the nodes; its `maxQOverPt` is the largest |q/pT| kept, from
  /// `minPt` and `GbtsFilterConfig::minPtFraction`
  SpacePointKalmanFilter m_filter;

  /// Logging instance
  std::unique_ptr<const Logger> m_logger;

  /// Access the logging instance
  /// @return Logger reference
  const Logger& logger() const { return *m_logger; }

  /// Both `update`s, with the failure reported only if not null.
  template <bool doProfile>
  ACTS_FLATTEN bool updateImpl(const GbtsNodeView& nodeView,
                               const GbtsEdge& edge, float bFieldInZ,
                               GbtsEdgeState& state,
                               GbtsCutFailure* failure) const;
};

}  // namespace Acts::Experimental::detail
