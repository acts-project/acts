// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/TrackFinding/GraphBasedSeedingAlgorithm.hpp"

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsTauLookupTable.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"
#include "ActsExamples/EventData/IndexSourceLink.hpp"
#include "ActsPlugins/Json/GbtsConfigJsonConverter.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace ActsExamples {

GraphBasedSeedingAlgorithm::GraphBasedSeedingAlgorithm(
    const Config &cfg, std::unique_ptr<const Acts::Logger> logger)
    : IAlgorithm("GraphBasedSeedingAlgorithm", std::move(logger)), m_cfg(cfg) {
  // initialise the space point, seed and cluster handles
  m_inputSpacePoints.initialize(m_cfg.inputSpacePoints);
  m_outputSeeds.initialize(m_cfg.outputSeeds);
  m_outputFreeParameters.maybeInitialize(m_cfg.outputFreeParameters);
  m_inputClusters.initialize(m_cfg.inputClusters);

  // parse the mapping file and turn into map
  m_actsGbtsMap = Acts::Experimental::makeGbtsLayerMap(
      Acts::Experimental::readGbtsLayers(m_cfg.layerMappingFile));

  // read which eta bins may be connected, and the eta binning they were made
  // with
  auto [etaBinWidth, useLayerTilt, connections] =
      Acts::Experimental::readGbtsConnections(m_cfg.connectorInputFile);

  // keep the connections between layers of the seeded technology
  const Acts::Experimental::GbtsLayerTechnology seededTechnology =
      m_cfg.useStripConnections
          ? Acts::Experimental::GbtsLayerTechnology::Strip
          : Acts::Experimental::GbtsLayerTechnology::Pixel;
  std::map<Acts::Experimental::GbtsExperimentLayerId,
           Acts::Experimental::GbtsLayerTechnology>
      layerTechnology;
  for (const Acts::Experimental::GbtsLayerInfo &layerInfo : m_actsGbtsMap) {
    layerTechnology.emplace(layerInfo.layerId, layerInfo.technology);
  }
  const auto isSeededTechnology =
      [&](Acts::Experimental::GbtsExperimentLayerId id) {
        const auto technology = layerTechnology.find(id);
        return technology != layerTechnology.end() &&
               technology->second == seededTechnology;
      };
  std::erase_if(connections,
                [&](const Acts::Experimental::GbtsBinConnection &connection) {
                  return !isSeededTechnology(connection.src.layer) ||
                         !isSeededTechnology(connection.dst.layer);
                });

  // the cluster width cuts are the only user of the tau lookup table
  if (m_cfg.seedFinderConfig.useClusterWidthCuts) {
    m_cfg.seedFinderConfig.tauLookupTable =
        Acts::Experimental::readGbtsTauLookupTable(m_cfg.lutInputFile);
  }

  // create the TrigInDetSiLayers (Logical Layers),
  // as well as a map that tracks there index in m_layerGeometry
  const auto layerGeometry = Acts::Experimental::makeGbtsLayerDescriptions(
      *m_cfg.trackingGeometry, m_actsGbtsMap,
      Acts::GeometryContext::dangerouslyDefaultConstruct(), useLayerTilt,
      this->logger());

  Acts::Experimental::GbtsAdaptiveTauRatioCuts tauRatioCuts =
      m_cfg.tauRatioCuts;
  if (!m_cfg.useAdaptiveCuts) {
    tauRatioCuts.tauRatioCorr = 0.f;
  }
  Acts::Experimental::assignAdaptiveTauRatioCuts(connections, layerGeometry,
                                                 tauRatioCuts);

  // the collision region is the one z0 window of the seeding
  const Acts::Experimental::GbtsZ0Range z0Range{
      .min = m_cfg.collisionRegionMin, .max = m_cfg.collisionRegionMax};

  // initialise the object that holds all the geometry information needed for
  // the algorithm
  m_geometry = std::make_shared<Acts::Experimental::GbtsGeometry>(
      layerGeometry, connections, etaBinWidth, z0Range, this->logger());

  // ROI file:Defines what region in detector we are interested in, currently
  // set to entire detector
  // for pixel seeding, roi z bounds are used
  m_internalRoi.emplace(-4.5, 4.5, m_cfg.collisionRegionMin,
                        m_cfg.collisionRegionMax);

  m_gbtsGraphBuilder.emplace(
      m_cfg.graphConfig, m_geometry,
      this->logger().cloneWithSuffix("GbtsGraphBuilder"));

  m_finder.emplace(Acts::Experimental::GraphBasedTrackSeeder::DerivedConfig(
                       m_cfg.seedFinderConfig),
                   m_geometry, this->logger().cloneWithSuffix("GbtsFinder"));

  Acts::Experimental::GbtsTrackingFilter::Config filterConfig =
      m_cfg.trackingFilterConfig;
  if (m_cfg.magneticField != nullptr) {
    if (m_cfg.fieldGridNPhi == 0) {
      throw std::invalid_argument("fieldGridNPhi must be at least 1");
    }
    fillFieldGrid(filterConfig);
  }

  m_filter = Acts::Experimental::GbtsTrackingFilter(
      filterConfig, m_geometry, this->logger().cloneWithSuffix("GbtsFilter"));

  printConfig();
}

ProcessCode GraphBasedSeedingAlgorithm::execute(
    const AlgorithmContext &ctx) const {
  // initialise input space points from handle and define new container
  const SpacePointContainer &spacePoints = m_inputSpacePoints(ctx);

  const Acts::Experimental::GraphBasedTrackSeeder::Options options{
      .bFieldInZ = m_cfg.bFieldInZ};

  // The node storage is filled straight from the input space points. It takes
  // plain scalars, so no intermediate space point container is needed and the
  // seeds come back indexed into the input container directly.
  Acts::Experimental::GbtsNodeStorage nodeStorage = m_finder->makeNodeStorage();

  std::uint32_t nUnmapped = 0;

  for (const auto &spacePoint : spacePoints) {
    const std::optional<Acts::Experimental::GbtsLayerIndex> layerIndex =
        gbtsLayerIndex(spacePoint);
    if (!layerIndex.has_value()) {
      ++nUnmapped;
      continue;
    }

    // Cluster width and local position are not available in the examples
    // framework, so the cluster width cuts stay switched off.
    nodeStorage.insert(spacePoint.index(), spacePoint.x(), spacePoint.y(),
                       spacePoint.z(), *layerIndex);
  }

  nodeStorage.finalize();

  ACTS_VERBOSE("Loaded " << nodeStorage.numberOfNodes() << " graph nodes, "
                         << nUnmapped << " space points not in the GBTS map");

  Acts::SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);

  // create the seeds

  std::vector<std::optional<Acts::Experimental::GbtsSeedFit>> fits;
  m_finder->createSeeds(
      nodeStorage, m_internalRoi.value(), *m_gbtsGraphBuilder, *m_filter,
      options, seeds, m_outputFreeParameters.isInitialized() ? &fits : nullptr);

  // free track parameters from the fit of the tracking filter
  if (m_outputFreeParameters.isInitialized()) {
    std::vector<Acts::FreeVector> freeParameters;
    freeParameters.reserve(seeds.size());
    for (std::size_t i = 0; i < seeds.size(); ++i) {
      // zeros for a seed without a fit
      if (!fits.at(i).has_value()) {
        freeParameters.push_back(Acts::FreeVector::Zero());
        continue;
      }
      freeParameters.push_back(
          Acts::Experimental::freeParametersFromGbtsSeedFit(
              fits.at(i).value()));
    }
    m_outputFreeParameters(ctx, std::move(freeParameters));
  }

  m_outputSeeds(ctx, std::move(seeds));

  return ProcessCode::SUCCESS;
}

void GraphBasedSeedingAlgorithm::fillFieldGrid(
    Acts::Experimental::GbtsTrackingFilter::Config &filterConfig) const {
  // Bz and Br at the bin centres, averaged over phi
  const std::uint32_t nPhi = m_cfg.fieldGridNPhi;
  const float step = filterConfig.fieldGridStep;
  const auto nBinsR =
      static_cast<std::uint32_t>(std::ceil(m_cfg.fieldGridMaxR / step));
  const auto nBinsZ =
      static_cast<std::uint32_t>(std::ceil(m_cfg.fieldGridMaxZ / step));
  auto fieldCache =
      m_cfg.magneticField->makeCache(Acts::MagneticFieldContext{});
  filterConfig.fieldGrid.assign(static_cast<std::size_t>(nBinsR) * nBinsZ,
                                {0, 0});
  filterConfig.fieldGridNBinsZ = nBinsZ;
  for (std::uint32_t idxBinsR = 0; idxBinsR < nBinsR; ++idxBinsR) {
    const double r = (idxBinsR + 0.5) * step;
    for (std::uint32_t idxBinsZ = 0; idxBinsZ < nBinsZ; ++idxBinsZ) {
      const double z = (idxBinsZ + 0.5) * step;
      double bz = 0;
      double br = 0;
      for (std::uint32_t phiIndex = 0; phiIndex < nPhi; ++phiIndex) {
        const double phi = 2 * std::numbers::pi * phiIndex / nPhi;
        const Acts::Vector3 position(r * std::cos(phi), r * std::sin(phi), z);
        const auto field = m_cfg.magneticField->getField(position, fieldCache);
        if (!field.ok()) {
          // outside the field map: the nominal field
          bz += m_cfg.bFieldInZ;
          continue;
        }
        bz += field->z();
        br += field->x() * std::cos(phi) + field->y() * std::sin(phi);
      }
      filterConfig.fieldGrid[idxBinsR * nBinsZ + idxBinsZ] = {
          static_cast<float>(bz / nPhi), static_cast<float>(br / nPhi)};
    }
  }
}

std::optional<Acts::Experimental::GbtsLayerIndex>
GraphBasedSeedingAlgorithm::gbtsLayerIndex(
    const ConstSpacePointProxy &spacePoint) const {
  const auto &sourceLink = spacePoint.sourceLinks();

  if (sourceLink.empty()) {
    ACTS_WARNING("warning source link vector is empty");
    return std::nullopt;
  }

  const auto &indexSourceLink = sourceLink.front().get<IndexSourceLink>();

  const Acts::GeometryIdentifier geoId = indexSourceLink.geometryId();

  // the entry of the module or, without one, the one of its whole layer
  const auto find = m_actsGbtsMap.find(geoId);

  // a space point off the GBTS layers takes no part in the seeding
  if (find == m_actsGbtsMap.end()) {
    ACTS_DEBUG("No GBTS layer for volume: "
               << geoId.volume() << " Layer: " << geoId.layer()
               << " Surface: " << geoId.sensitive());
    return std::nullopt;
  }

  return m_geometry->layerIndex(find->layerId);
}

void GraphBasedSeedingAlgorithm::printConfig() const {
  ACTS_DEBUG("===== GraphBasedSeedingAlgorithm =====");
  ACTS_DEBUG("layerMappingFile: " << m_cfg.layerMappingFile);
  ACTS_DEBUG("connectorInputFile: " << m_cfg.connectorInputFile);
  ACTS_DEBUG("lutInputFile: " << m_cfg.lutInputFile);
  ACTS_DEBUG("collisionRegionMin: " << m_cfg.collisionRegionMin);
  ACTS_DEBUG("collisionRegionMax: " << m_cfg.collisionRegionMax);
  ACTS_DEBUG("useStripConnections: " << m_cfg.useStripConnections);
  ACTS_DEBUG("===== GraphBasedTrackSeeder =====");
  const auto &cfg1 = m_cfg.seedFinderConfig;
  ACTS_DEBUG("nMaxPhiSlice: " << cfg1.nMaxPhiSlice);
  ACTS_DEBUG("useClusterWidthCuts: " << cfg1.useClusterWidthCuts);
  ACTS_DEBUG("hitShareThreshold: " << cfg1.hitShareThreshold);
  ACTS_DEBUG("maxEndcapClusterWidth: " << cfg1.maxEndcapClusterWidth);
  ACTS_DEBUG("maxChainLength: " << cfg1.maxChainLength);
  ACTS_DEBUG("=====GbtsGraphBuilder=====");
  const auto &cfg2 = m_cfg.graphConfig;
  ACTS_DEBUG("matchBeforeCreate: " << cfg2.matchBeforeCreate);
  ACTS_DEBUG("tauRatioCut: " << cfg2.tauRatioCut);
  ACTS_DEBUG("tauRatioPrecut: " << cfg2.tauRatioPrecut);
  ACTS_DEBUG("minPt: " << cfg2.minPt);
  ACTS_DEBUG("useEtaBinning: " << cfg2.useEtaBinning);
  ACTS_DEBUG("doubletFilterRZ: " << cfg2.doubletFilterRZ);
  ACTS_DEBUG("maxEdgesPerSP: " << cfg2.maxEdgesPerSP);
  ACTS_DEBUG("minDeltaRadius: " << cfg2.minDeltaRadius);
  ACTS_DEBUG("validateTriplets: " << cfg2.validateTriplets);
  ACTS_DEBUG("d0Max: " << cfg2.d0Max);
  ACTS_DEBUG("cutDPhiMax: " << cfg2.cutDPhiMax);
  ACTS_DEBUG("cutDCurvMax: " << cfg2.cutDCurvMax);
  ACTS_DEBUG("maxOuterRadius: " << cfg2.maxOuterRadius);
  ACTS_DEBUG("useAdaptiveCuts: " << m_cfg.useAdaptiveCuts);
  ACTS_DEBUG("tauRatioCut: " << m_cfg.tauRatioCuts.tauRatioCut);
  ACTS_DEBUG("tauRatioCorr: " << m_cfg.tauRatioCuts.tauRatioCorr);
  ACTS_DEBUG("tauRatioCorrStrip: " << m_cfg.tauRatioCuts.tauRatioCorrStrip);
  ACTS_DEBUG("===== GbtsTrackFilter =====");
  const auto &cfg3 = m_cfg.trackingFilterConfig;
  ACTS_DEBUG("radLen: " << cfg3.radLen);
  ACTS_DEBUG("sigmaX: " << cfg3.sigmaX);
  ACTS_DEBUG("sigmaY: " << cfg3.sigmaY);
  ACTS_DEBUG("weightX: " << cfg3.weightX);
  ACTS_DEBUG("weightY: " << cfg3.weightY);
  ACTS_DEBUG("maxDChi2X: " << cfg3.maxDChi2X);
  ACTS_DEBUG("maxDChi2Y: " << cfg3.maxDChi2Y);
  ACTS_DEBUG("addHit: " << cfg3.addHit);
  ACTS_DEBUG("minPtFraction: " << cfg3.minPtFraction);
  ACTS_DEBUG("field grid: " << (m_cfg.magneticField != nullptr));
  ACTS_DEBUG("================================");
}

}  // namespace ActsExamples
