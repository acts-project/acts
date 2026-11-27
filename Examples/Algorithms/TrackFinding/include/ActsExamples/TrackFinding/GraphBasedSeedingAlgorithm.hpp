// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// basing off of SeedingOrtho

#pragma once

#include "Acts/EventData/SpacePointContainer.hpp"
#include "Acts/Geometry/GeometryHierarchyMap.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/Geometry/TrackingGeometry.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsGraphBuilder.hpp"
#include "Acts/Seeding/GbtsLayerConnection.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"
#include "Acts/Seeding/GraphBasedTrackSeeder.hpp"
#include "ActsExamples/EventData/Cluster.hpp"
#include "ActsExamples/EventData/Seed.hpp"
#include "ActsExamples/EventData/SpacePoint.hpp"
#include "ActsExamples/Framework/DataHandle.hpp"
#include "ActsExamples/Framework/IAlgorithm.hpp"

#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace ActsExamples {

class GraphBasedSeedingAlgorithm final : public IAlgorithm {
 public:
  /// One module's entry in the layer mapping file.
  struct GbtsLayerInfo {
    /// GBTS layer id
    Acts::Experimental::GbtsExperimentLayerId layerId{};
    /// whether the layer is a barrel or an endcap layer
    Acts::Experimental::GbtsLayerType type{};
    /// sensor technology of the layer
    Acts::Experimental::GbtsLayerTechnology technology{};
  };

  struct Config {
    /// this is used to initialise the handle that points to the container of
    /// space points
    std::string inputSpacePoints;

    /// this is used to initialise the handle that points to the container of
    /// clusters which each SpacePoint is constructed from
    std::string inputClusters;  // TODO: add the cluster width

    /// this is used to initialise the handle that points to the container of
    /// seeds
    std::string outputSeeds;

    /// Field of the tracking filter's grid; without it `bFieldInZ` everywhere.
    std::shared_ptr<const Acts::MagneticFieldProvider> magneticField;

    /// Output free track parameters of the seeds (optional), zero for a seed
    /// without a fit of its own.
    std::string outputFreeParameters;

    /// Magnetic field in z direction
    float bFieldInZ = 2 * Acts::UnitConstants::T;

    /// Extent of the field grid in r and |z|.
    float fieldGridMaxR = 1200 * Acts::UnitConstants::mm;
    float fieldGridMaxZ = 3600 * Acts::UnitConstants::mm;
    /// Number of azimuths each bin of the field grid is averaged over.
    std::uint32_t fieldGridNPhi = 8;

    /// keeps or disregards strip layers during parsing
    bool useStripConnections = false;

    /// contains all the options used to steer the algorithm
    /// includes both user options available to change in the python script and
    /// those seen just be the algorithm
    Acts::Experimental::GraphBasedTrackSeeder::Config seedFinderConfig;

    /// steers the chain-following filter of seed extraction
    Acts::Experimental::GbtsTrackingFilter::Config trackingFilterConfig;

    /// steers doublet creation, edge linking and chain selection
    Acts::Experimental::GbtsGraphBuilder::Config graphConfig;

    /// the connection table (parsed from json file) used to make geoemetry cuts
    /// be GBTS
    std::string layerMappingFile;

    /// the json connector file listing which layers may be connected
    std::string connectorInputFile;

    /// the ATLAS lookup table of tau bounds per cluster width, needed by the
    /// cluster width cuts
    std::filesystem::path lutInputFile;

    /// Eta bin width the layers are split into (0.2 in ATLAS'
    /// createLinkingScheme.py)
    float etaBinWidth = 0.2f;

    /// Widen the tau ratio cut of layer pairs by `tauRatioCuts`
    bool useAdaptiveCuts = true;
    /// Tau ratio cuts assigned to the layer pairs
    Acts::Experimental::GbtsAdaptiveTauRatioCuts tauRatioCuts;

    /// Cut the eta bins along the module tilt of inclined layers.
    bool useLayerTilt = false;

    /// The luminous region along the beam line: the z0 window of the whole
    /// seeding, which the geometry holds for the eta bin table, the doublet
    /// cut and the tracking filter.
    float collisionRegionMin = -200. * Acts::UnitConstants::mm;
    /// See @ref collisionRegionMin
    float collisionRegionMax = 200. * Acts::UnitConstants::mm;

    /// holds detector information, used to make the geometry objects used by
    /// GBTS
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry;

    bool fillModuleCsv = false;
  };

  /// @param cfg is the algorithm configuration
  /// @param logger is the logger for the algorithm
  explicit GraphBasedSeedingAlgorithm(
      const Config &cfg, std::unique_ptr<const Acts::Logger> logger = nullptr);

  /// access to config
  /// allows python bindings to work
  const Config &config() const { return m_cfg; }

  /// @param txt is the algorithm context with event information
  /// @return a process code indication success or failure
  ProcessCode execute(const AlgorithmContext &ctx) const override;

 private:
  /// holds all objects either used in initialise or handed out of algorithm
  Config m_cfg{};

  /// the geometry information the seeding works on
  std::shared_ptr<Acts::Experimental::GbtsGeometry> m_geometry;

  /// actual seed finder algorithm
  std::optional<Acts::Experimental::GraphBasedTrackSeeder> m_finder;

  /// graph used in creating and extracting edges, edge connections
  /// and valid chains
  std::optional<Acts::Experimental::GbtsGraphBuilder> m_gbtsGraphBuilder;

  /// filter used to extract seed candidates from graph
  std::optional<Acts::Experimental::GbtsTrackingFilter> m_filter;

  /// conversion between ACTS labelling of volume, layer and modules to that
  /// used by GBTS: the entry of a surface is the one of its module or, without
  /// one, the one of its whole layer
  Acts::GeometryHierarchyMap<GbtsLayerInfo> m_actsGbtsMap;

  /// used to define region of interest
  std::optional<Acts::Experimental::GbtsRoiDescriptor> m_internalRoi;

  /// handle that points to the container of input space points
  ReadDataHandle<SpacePointContainer> m_inputSpacePoints{this,
                                                         "InputSpacePoints"};

  // handle that points to the container of input clusters
  ReadDataHandle<ClusterContainer> m_inputClusters{this, "InputClusters"};

  /// handle that points to container of output seeds
  WriteDataHandle<SeedContainer> m_outputSeeds{this, "OutputSeeds"};

  WriteDataHandle<std::vector<Acts::FreeVector>> m_outputFreeParameters{
      this, "OutputFreeParameters"};

  /// make the map between ACTS geometry ID's and GBTS geometry ID's
  Acts::GeometryHierarchyMap<GbtsLayerInfo> makeActsGbtsMap() const;

  /// Fill the field grid of the tracking filter from `magneticField`.
  /// @param filterConfig Configuration of the tracking filter
  void fillFieldGrid(
      Acts::Experimental::GbtsTrackingFilter::Config &filterConfig) const;

  /// Resolve the GBTS layer index for a space point, or nullopt if it is not
  /// part of the GBTS geometry.
  std::optional<Acts::Experimental::GbtsLayerIndex> gbtsLayerIndex(
      const ConstSpacePointProxy &spacePoint) const;

  /// Add a surface of the tracking geometry to the description of its GBTS
  /// layer: the reference coordinates are summed and the bounds extended.
  /// @param surface The surface to add
  /// @param gctx The geometry context
  /// @param inputVector The layer descriptions, one per GBTS layer seen so far
  /// @param countVector The number of surfaces added to each layer description
  void addSurfaceToGbtsLayers(
      const Acts::Surface &surface, const Acts::GeometryContext &gctx,
      std::vector<Acts::Experimental::GbtsLayerDescription> &inputVector,
      std::vector<std::size_t> &countVector) const;

  /// makes the geometry objects used by GBTS that correspond to the objects in
  /// the connection table for ease these are sometimes called "logical layers"
  std::vector<Acts::Experimental::GbtsLayerDescription> layerNumbering(
      const Acts::GeometryContext &gctx) const;

  void printConfig() const;
};

}  // namespace ActsExamples
