// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/TrackingGeometry.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "Acts/Seeding/GbtsBinning.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Seeding/detail/GbtsLayer.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace Acts::Experimental {

class GbtsGeometry;
class GbtsNodeStorage;
class GbtsTrackingFilter;
class GraphBasedTrackSeeder;

namespace detail {
std::vector<GbtsBinConnection> fillBinConnectionFieldAndMaterial(
    std::span<const GbtsBinConnection> connections,
    const GbtsGeometry& geometry, const MagneticFieldProvider* field,
    const MagneticFieldContext& fieldContext,
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx);
}  // namespace detail

/// The z0 window of the seeding: it fixes the bin table, the doublet cut and
/// the tracking filter cut. Held by the geometry, so there is one.
struct GbtsZ0Range final {
  /// Minimum z0.
  float min = -200.0f * UnitConstants::mm;
  /// Maximum z0.
  float max = 200.0f * UnitConstants::mm;
};

/// Geometry helper built from layers and connectors.
class GbtsGeometry final {
 public:
  /// Constructor
  /// @param layerDescriptions Layer descriptions for the layers
  /// @param binConnections Pairs of eta bins the seeder may connect
  /// @param etaBinWidth Width of the eta bins each layer is split into
  /// @param z0Range z0 range the bin table is built against
  /// @param logger Logging instance, only used during construction
  GbtsGeometry(std::span<const GbtsLayerDescription> layerDescriptions,
               std::span<const GbtsBinConnection> binConnections,
               float etaBinWidth, const GbtsZ0Range& z0Range = {},
               const Logger& logger = getDummyLogger());

  /// Get the number of layers the geometry was built from
  /// @return The layer count
  std::size_t numLayers() const { return m_layers.size(); }

  /// Get the number of eta bins across all layers
  /// @return The bin count
  std::uint32_t numBins() const { return m_nEtaBins; }

  /// The z0 window of the seeding
  /// @return The window
  const GbtsZ0Range& z0Range() const { return m_z0Range; }

  /// Resolve a layer id into the index GbtsNodeStorage::insert takes.
  /// @param id Layer id, as the layer descriptions carry it
  /// @return The layer's index, or nullopt if this geometry has no such layer
  std::optional<GbtsLayerIndex> layerIndex(GbtsExperimentLayerId id) const;

  /// Get the eta bin a point on a layer falls into
  /// @param idx Index of the layer the point is on
  /// @param z Global z
  /// @param r Transverse radius
  /// @return The index of the bin inside that layer
  std::uint32_t etaBin(GbtsLayerIndex idx, float z, float r) const;

  /// Get the description a layer was built from
  /// @param idx Layer index
  /// @return Reference to the layer description
  const GbtsLayerDescription& layerDescription(GbtsLayerIndex idx) const {
    return layerByIndex(idx).layerDescription();
  }

  /// Get the eta binning the geometry gave a layer
  /// @param idx Layer index
  /// @return Reference to the layer's binning
  const GbtsLayerBinning& layerBinning(GbtsLayerIndex idx) const {
    return layerByIndex(idx).binning();
  }

  /// Get the eta bin pairs the graph is built over, in build order
  /// @return The bin groups
  std::span<const GbtsBinGroup> binGroups() const { return m_binGroups; }

 private:
  // The layer object is shared only with the classes that build the graph.
  friend class GbtsNodeStorage;
  friend class GbtsTrackingFilter;
  friend class GraphBasedTrackSeeder;
  // The field and material fill reads the layers of the bin pairs.
  friend std::vector<GbtsBinConnection>
  detail::fillBinConnectionFieldAndMaterial(
      std::span<const GbtsBinConnection> connections,
      const GbtsGeometry& geometry, const MagneticFieldProvider* field,
      const MagneticFieldContext& fieldContext,
      const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
      const GeometryContext& gctx);

  /// Get layer by ID
  /// @param id Layer ID
  /// @return Pointer to layer or nullptr
  const detail::GbtsLayer* layerById(GbtsExperimentLayerId id) const;

  /// Get layer by index
  /// @param idx Layer index
  /// @return Reference to layer
  const detail::GbtsLayer& layerByIndex(GbtsLayerIndex idx) const;

  /// @param layerDescription Layer description for the layer
  /// @param bin0 Starting bin index
  /// @return Reference to the newly added layer
  const detail::GbtsLayer& createLayer(
      const GbtsLayerDescription& layerDescription, std::uint32_t bin0);

  /// Eta bin width
  float m_etaBinWidth{};
  /// The z0 window
  GbtsZ0Range m_z0Range;

  /// Layer array
  std::vector<detail::GbtsLayer> m_layers;
  /// Layer per user ID map
  std::map<GbtsExperimentLayerId, GbtsLayerIndex> m_layerFromUserIdMap;
  /// Number of eta bins
  std::uint32_t m_nEtaBins{};

  /// Bin groups
  std::vector<GbtsBinGroup> m_binGroups;
};

}  // namespace Acts::Experimental
