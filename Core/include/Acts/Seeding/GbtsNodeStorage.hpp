// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/SpacePointColumnProxy.hpp"
#include "Acts/EventData/SpacePointContainer.hpp"
#include "Acts/EventData/StripSpacePointCalibrationDetails.hpp"
#include "Acts/EventData/Types.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Seeding/GbtsTauLookupTable.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"

#include <cassert>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace Acts::Experimental {

class GraphBasedTrackSeeder;
class GbtsGeometry;
class GbtsGraphBuilder;

/// Source of the |cot(theta)| window a pixel node's cluster width narrows, if
/// any.
enum class GbtsClusterWidthCut : std::uint8_t {
  /// No cluster width cuts
  None,
  /// Window per cluster width bin from the tau lookup table, pixel barrel
  /// only
  LookupTable,
  /// Window around (width - pitch) / thickness: on |tau| in the pixel
  /// barrel, on 1 / |tau| in the flat pixel endcap layers
  SensorWindow,
};

/// Storage for the GBTS graph nodes.
///
/// Nodes go in one at a time through `insert`, which takes plain scalars so
/// that a caller can fill the storage from its own space point EDM. `finalize`
/// then orders the nodes by (eta bin, phi). Each per-node quantity is a plain
/// array indexed by node, since the graph builder reads them one at a time in
/// its hot loops and never as space points.
class GbtsNodeStorage final {
 public:
  /// Neither copied nor moved: the graph builder holds spans into it while it
  /// runs.
  GbtsNodeStorage(const GbtsNodeStorage&) = delete;
  GbtsNodeStorage(GbtsNodeStorage&&) = delete;
  GbtsNodeStorage& operator=(const GbtsNodeStorage&) = delete;
  GbtsNodeStorage& operator=(GbtsNodeStorage&&) = delete;
  ~GbtsNodeStorage() = default;

  //! [gbts insert]
  /// Insert a space point, deriving r and phi from the global position.
  /// @param index Index of the space point in the caller's own collection
  /// @param x Global x coordinate
  /// @param y Global y coordinate
  /// @param z Global z coordinate
  /// @param layerIndex Dense GBTS layer index
  /// @param clusterWidth Pixel cluster width
  /// @param localPositionY Local y cluster position
  /// @return The eta bin the node was placed in, or nullopt if it was rejected
  std::optional<std::uint32_t> insert(SpacePointIndex index, float x, float y,
                                      float z, GbtsLayerIndex layerIndex,
                                      float clusterWidth = 0.f,
                                      float localPositionY = 0.f);
  //! [gbts insert]

  /// Insert a space point for callers that already have r and phi.
  /// @param index Index of the space point in the caller's own collection
  /// @param x Global x coordinate
  /// @param y Global y coordinate
  /// @param z Global z coordinate
  /// @param r Transverse distance from the beamline
  /// @param phi Azimuthal angle in the xy plane
  /// @param layerIndex Dense GBTS layer index
  /// @param clusterWidth Pixel cluster width
  /// @param localPositionY Local y cluster position
  /// @param strip Stereo pair the point was formed from, null for a pixel one
  /// @return The eta bin the node was placed in, or nullopt if it was rejected
  std::optional<std::uint32_t> insert(
      SpacePointIndex index, float x, float y, float z, float r, float phi,
      GbtsLayerIndex layerIndex, float clusterWidth = 0.f,
      float localPositionY = 0.f,
      const OuterStripSpacePointCalibrationDetails* strip = nullptr);

  /// Insert a space point from an ACTS space point container.
  /// @param sp The space point to insert
  /// @param layerColumn Column holding the dense GBTS layer index
  /// @param clusterWidthColumn Column holding the pixel cluster width
  /// @param localPositionYColumn Column holding the local y cluster position
  /// @param strips Whether the container carries the stereo pairs
  /// @return The eta bin the node was placed in, or nullopt if it was rejected
  std::optional<std::uint32_t> insert(
      const ConstSpacePointProxy& sp,
      const ConstSpacePointColumnProxy<GbtsLayerIndex>& layerColumn,
      const ConstSpacePointColumnProxy<float>& clusterWidthColumn,
      const ConstSpacePointColumnProxy<float>& localPositionYColumn,
      bool strips = false) {
    return insert(sp.index(), sp.x(), sp.y(), sp.z(), sp.r(), sp.phi(),
                  sp.extra(layerColumn), sp.extra(clusterWidthColumn),
                  sp.extra(localPositionYColumn),
                  strips ? &sp.outerStripCalibrationDetails() : nullptr);
  }

  /// Insert every space point of a container. A container carrying
  /// `SpacePointColumns::StripCalibrationDetails` has its stereo pairs taken
  /// with it, for the layers the configuration marks as strip layers.
  ///
  /// @param spacePoints The space points to insert
  /// @param layerColumn Column holding the dense GBTS layer index
  /// @param clusterWidthColumn Column holding the pixel cluster width
  /// @param localPositionYColumn Column holding the local y cluster position
  void extend(const SpacePointContainer& spacePoints,
              const ConstSpacePointColumnProxy<GbtsLayerIndex>& layerColumn,
              const ConstSpacePointColumnProxy<float>& clusterWidthColumn,
              const ConstSpacePointColumnProxy<float>& localPositionYColumn);

  /// Sort the nodes by (eta bin, phi) and build the derived per-node data.
  /// Must be called once after all inserts and before the storage is read.
  void finalize();

  /// Get the total number of nodes
  /// @return Total number of nodes
  std::uint32_t numberOfNodes() const {
    return static_cast<std::uint32_t>(m_positions.size());
  }

  /// Map a node index back to the index the caller used when inserting it.
  /// @param node Node index
  /// @return The caller's space point index
  SpacePointIndex spacePointIndex(SpacePointIndex node) const {
    return m_spacePointIndex[node];
  }

  /// Whether any node carries a stereo pair, i.e. whether the graph has a
  /// strip path to take. A caller that fed strip space points in can check
  /// here that their pairs arrived.
  /// @return Whether there are any
  bool hasStrips() const { return !m_strips.empty(); }

 private:
  // Only the seeder builds one, and only it and the graph walk the nodes.
  friend class GraphBasedTrackSeeder;
  friend class GbtsGraphBuilder;

  /// Configuration for node loading.
  struct Config {
    /// Source of the cluster width cuts: tau narrowing of the pixel barrel
    /// nodes and, unless None, wide endcap rejection.
    GbtsClusterWidthCut clusterWidthCut = GbtsClusterWidthCut::None;
    /// Maximum endcap cluster width, applied to pixel endcap nodes with the
    /// LookupTable cut.
    float maxEndcapClusterWidth = 0.35f;
    /// Half-length in local y of a pixel module, against which the distance of
    /// a cluster to the module edge is measured, for a layer that leaves its
    /// own at zero.
    float moduleHalfLengthY = 10.f;
    /// Distance to the module edge below which a cluster may be shortened,
    /// which switches to the tau lookup table's near-edge bounds.
    float moduleEdgeTolerance = 0.3f;
    /// How far below the SensorWindow centre the |tau| of an edge may lie.
    float nodeTauBelow = 1.f;
    /// How far above the SensorWindow centre the |tau| of an edge may lie.
    float nodeTauAbove = 1.f;
    /// How far below the SensorWindow centre the 1 / |tau| of an edge may
    /// lie, in the pixel endcap.
    float endcapNodeTauBelow = 1.f;
    /// How far above the SensorWindow centre the 1 / |tau| of an edge may
    /// lie, in the pixel endcap.
    float endcapNodeTauAbove = 1.f;
    /// Width of the phi slice used to build the phi indexing.
    float phiSliceWidth = 0.f;
    /// Multiples of `phiSliceWidth` duplicated either side of the wrap-around,
    /// so a sliding window never has to wrap.
    float phiIndexMargin = 1.5f;
    /// Cluster width covered by one bin of the tau lookup table.
    float tauLutBinWidth = 0.05f;
  };

  /// Access the node loading configuration.
  /// @return The configuration
  const Config& config() const { return m_cfg; }

  /// @param config Node loading configuration
  /// @param geometry Shared pointer to GBTS geometry
  /// @param tauLut Per-cluster-width tau bounds
  GbtsNodeStorage(const Config& config,
                  std::shared_ptr<const GbtsGeometry> geometry,
                  GbtsTauLookupTable tauLut);

  /// Get eta bin info by index
  /// @param idx Eta bin index
  /// @return Reference to the eta bin info
  const detail::GbtsEtaBinInfo& etaBin(std::uint32_t idx) const {
    return m_etaBins.at(idx < m_etaBins.size() ? idx : idx - 1);
  }

  /// Read-only view of the node positions and layers
  /// @return Node view
  detail::GbtsNodeView nodeView() const {
    return detail::GbtsNodeView{m_positions, m_layers, m_strips, m_stripIndex};
  }

  /// Per-node graph parameters, indexed by node index
  /// @return Span over the node parameters
  std::span<const detail::GbtsNodeParams> nodeParams() const {
    return m_params;
  }

  /// Per-node graph bookkeeping, indexed by node index
  /// @return Mutable span over the node edge info
  std::span<detail::GbtsNodeEdgeInfo> nodeEdgeInfo() { return m_edgeInfo; }

  /// Per-node graph bookkeeping, indexed by node index
  /// @return Span over the node edge info
  std::span<const detail::GbtsNodeEdgeInfo> nodeEdgeInfo() const {
    return m_edgeInfo;
  }

  /// The stereo pair of a strip node, in the form the calibration reads.
  ///
  /// @pre The node carries one, i.e. its eta bin is not a pixel bin.
  ///
  /// @param node Node index
  /// @return The pair
  const OuterStripSpacePointCalibrationDetailsDerived& strip(
      SpacePointIndex node) const {
    // A strip layer fed from a container without the pairs leaves the node
    // without one while its bin still says it is a strip bin.
    assert(node < m_stripIndex.size() &&
           m_stripIndex[node] != detail::kNoStrip &&
           "node carries no stereo pair");
    return m_strips[m_stripIndex[node]];
  }

  /// A node as recorded by `insert`, before sorting.
  struct StagedNode {
    SpacePointIndex spacePointIndex{};
    float x{};
    float y{};
    float z{};
    float r{};
    float phi{};
    float clusterWidth{};
    float localPositionY{};
    /// Dense layer index
    GbtsLayerIndex layer{};
    /// Index into the staged stereo pairs, `detail::kNoStrip` for a pixel node
    std::uint32_t strip{detail::kNoStrip};
  };

  /// Narrow a node's tau window using the tau lookup table or the
  /// SensorWindow.
  /// @param staged The staged node
  /// @param params The node parameters to narrow
  void applyTauCuts(const StagedNode& staged,
                    detail::GbtsNodeParams& params) const;

  /// Narrow a pixel barrel node's tau window to the SensorWindow.
  /// @param layer The node's layer
  /// @param staged The staged node
  /// @param params The node parameters to narrow
  void applyBarrelSensorWindow(const GbtsLayerDescription& layer,
                               const StagedNode& staged,
                               detail::GbtsNodeParams& params) const;

  /// Narrow a pixel endcap node's tau window to the SensorWindow.
  /// @param layer The node's layer
  /// @param staged The staged node
  /// @param params The node parameters to narrow
  void applyEndcapSensorWindow(const GbtsLayerDescription& layer,
                               const StagedNode& staged,
                               detail::GbtsNodeParams& params) const;

  /// The module half length of a layer, or the configured one where the
  /// layer leaves it zero.
  /// @param layer The layer
  /// @return The half length in local y
  float moduleHalfLengthY(const GbtsLayerDescription& layer) const;

  Config m_cfg;

  std::shared_ptr<const GbtsGeometry> m_geometry;

  GbtsTauLookupTable m_tauLut;

  /// Per node, in node order, i.e. by (eta bin, phi): the packed (x, y, z, r)
  /// position, the caller's index and the derived data.
  std::vector<detail::GbtsNodePosition> m_positions;
  std::vector<SpacePointIndex> m_spacePointIndex;
  std::vector<detail::GbtsNodeParams> m_params;
  std::vector<detail::GbtsNodeEdgeInfo> m_edgeInfo;

  /// Dense layer index per node, in node order.
  std::vector<GbtsLayerIndex> m_layers;

  /// Stereo pairs of the strip nodes, in node order and compacted: too large
  /// to carry for every node of a mostly pixel detector.
  std::vector<OuterStripSpacePointCalibrationDetailsDerived> m_strips;
  /// Index into `m_strips` per node, empty when nothing carries a pair.
  std::vector<std::uint32_t> m_stripIndex;

  std::vector<detail::GbtsEtaBinInfo> m_etaBins;

  /// Inserted nodes, per eta bin in insertion order, so that finalize reads
  /// each bin's nodes contiguously instead of through an index list.
  std::vector<std::vector<StagedNode>> m_stagedPerBin;
};

}  // namespace Acts::Experimental
