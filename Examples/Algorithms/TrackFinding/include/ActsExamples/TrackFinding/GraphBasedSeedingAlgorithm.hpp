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
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/Geometry/TrackingGeometry.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsGraphBuilder.hpp"
#include "Acts/Seeding/GbtsLayerDescriptions.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"
#include "Acts/Seeding/GraphBasedTrackSeeder.hpp"
#include "ActsExamples/Digitization/DigitizationConfig.hpp"
#include "ActsExamples/EventData/Cluster.hpp"
#include "ActsExamples/EventData/Seed.hpp"
#include "ActsExamples/EventData/SpacePoint.hpp"
#include "ActsExamples/Framework/DataHandle.hpp"
#include "ActsExamples/Framework/IAlgorithm.hpp"

#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace ActsExamples {

class GraphBasedSeedingAlgorithm final : public IAlgorithm {
 public:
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

    /// Field filled into the bin links; without it they keep the table's or
    /// the `GbtsBinConnection` default.
    std::shared_ptr<const Acts::MagneticFieldProvider> magneticField;

    /// Output free track parameters of the seeds (optional), zero for a seed
    /// without a fit of its own.
    std::string outputFreeParameters;

    /// Magnetic field in z direction
    float bFieldInZ = 2 * Acts::UnitConstants::T;

    /// Fill the field (with `magneticField`) and the material (from
    /// `trackingGeometry`) of every bin link, over the table's; otherwise
    /// they keep the table's, or the `GbtsBinConnection` defaults
    bool fillLinkFieldAndMaterial = true;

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
    /// LookupTable cluster width cut
    std::filesystem::path lutInputFile;

    /// the digitization, from which the cluster width cuts take the pixel
    /// sensor of each pixel layer; needed by SensorWindow, without it
    /// LookupTable takes the seeder's half length
    DigiConfigContainer digitizationConfigs;

    /// Widen the tau ratio cut of layer pairs by `tauRatioCuts`
    bool useAdaptiveCuts = true;
    /// Tau ratio cuts assigned to the layer pairs
    Acts::Experimental::GbtsAdaptiveTauRatioCuts tauRatioCuts;

    /// The luminous region along the beam line: the z0 window of the whole
    /// seeding, which the geometry holds for the eta bin table, the doublet
    /// cut and the tracking filter.
    float collisionRegionMin = -200. * Acts::UnitConstants::mm;
    /// See @ref collisionRegionMin
    float collisionRegionMax = 200. * Acts::UnitConstants::mm;

    /// holds detector information, used to make the geometry objects used by
    /// GBTS
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry;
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
  /// used by GBTS
  Acts::Experimental::GbtsLayerMap m_actsGbtsMap;

  /// handle that points to the container of input space points
  ReadDataHandle<SpacePointContainer> m_inputSpacePoints{this,
                                                         "InputSpacePoints"};

  // handle that points to the container of input clusters
  ReadDataHandle<ClusterContainer> m_inputClusters{this, "InputClusters"};

  /// handle that points to container of output seeds
  WriteDataHandle<SeedContainer> m_outputSeeds{this, "OutputSeeds"};

  WriteDataHandle<std::vector<Acts::FreeVector>> m_outputFreeParameters{
      this, "OutputFreeParameters"};

  /// Resolve the GBTS layer index for a space point, or nullopt if it is not
  /// part of the GBTS geometry.
  std::optional<Acts::Experimental::GbtsLayerIndex> gbtsLayerIndex(
      const ConstSpacePointProxy &spacePoint) const;

  /// Fill the sensor fields of the pixel layers from the digitization.
  /// @param layers The layers to fill
  void addPixelSensors(
      std::vector<Acts::Experimental::GbtsLayerDescription> &layers) const;

  void printConfig() const;
};

}  // namespace ActsExamples
