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
#include "Acts/Seeding/GbtsConfig.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Seeding/GbtsSpacePoint.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"

#include <cassert>
#include <cstdint>
#include <span>
#include <vector>

namespace Acts::Experimental::detail {

/// The nodes of the GBTS graph: the space points ordered by (eta bin, phi).
///
/// Each per-node quantity is a plain array indexed by node, since the graph
/// builder reads them one at a time in its hot loops and never as space points.
class GbtsNodeStorage final {
 public:
  /// @param config Cuts on the width of the pixel clusters
  /// @param geometry GBTS geometry
  /// @param spacePoints Space points to make the nodes from, less the wide
  ///                    endcap clusters
  GbtsNodeStorage(const GbtsClusterWidthConfig& config,
                  const GbtsGeometry& geometry,
                  std::span<const GbtsSpacePoint> spacePoints);

  /// Get the total number of nodes
  /// @return Total number of nodes
  std::uint32_t numberOfNodes() const {
    return static_cast<std::uint32_t>(m_positions.size());
  }

  /// Map a node index back to the caller's space point index.
  /// @param node Node index
  /// @return The caller's space point index
  SpacePointIndex spacePointIndex(SpacePointIndex node) const {
    return m_spacePointIndex[node];
  }

  /// Whether any node carries a stereo pair, i.e. whether the graph has a
  /// strip path to take.
  /// @return Whether there are any
  bool hasStrips() const { return !m_strips.empty(); }

  /// Get eta bin info by index
  /// @param idx Eta bin index
  /// @return Reference to the eta bin info
  const GbtsEtaBinInfo& etaBin(std::uint32_t idx) const {
    return m_etaBins.at(idx);
  }

  /// Read-only view of the node positions and layers
  /// @return Node view
  GbtsNodeView nodeView() const {
    return GbtsNodeView{m_positions, m_layers, m_strips, m_stripIndex};
  }

  /// Per-node graph parameters, indexed by node index
  /// @return Span over the node parameters
  std::span<const GbtsNodeParams> nodeParams() const { return m_params; }

  /// The stereo pair of a strip node, in the form the calibration reads.
  ///
  /// @pre The node carries one, i.e. its eta bin is not a pixel bin.
  ///
  /// @param node Node index
  /// @return The pair
  const OuterStripSpacePointCalibrationDetailsDerived& strip(
      SpacePointIndex node) const {
    // A space point on a strip layer without a pair leaves the node without
    // one while its bin still says it is a strip bin.
    assert(node < m_stripIndex.size() && m_stripIndex[node] != kNoStrip &&
           "node carries no stereo pair");
    return m_strips[m_stripIndex[node]];
  }

 private:
  /// Per node, in node order, i.e. by (eta bin, phi): the packed (x, y, z, r)
  /// position, the caller's index and the derived data.
  std::vector<GbtsNodePosition> m_positions;
  std::vector<SpacePointIndex> m_spacePointIndex;
  std::vector<GbtsNodeParams> m_params;

  /// Dense layer index per node, in node order.
  std::vector<GbtsLayerIndex> m_layers;

  /// Stereo pairs of the strip nodes, in node order and compacted: too large
  /// to carry for every node of a mostly pixel detector.
  std::vector<OuterStripSpacePointCalibrationDetailsDerived> m_strips;
  /// Index into `m_strips` per node, empty when nothing carries a pair.
  std::vector<std::uint32_t> m_stripIndex;

  std::vector<GbtsEtaBinInfo> m_etaBins;
};

}  // namespace Acts::Experimental::detail
