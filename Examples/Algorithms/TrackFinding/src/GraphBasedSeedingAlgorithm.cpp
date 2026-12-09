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
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <map>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace ActsExamples {

namespace {

/// Fill the tau ratio tolerances of the bin pairs from their layers. A pair is
/// widened by `tauRatioCorr` if it skips a layer with a barrel depth, or, as an
/// outer pair, if it leaves those layers. A pair with a strip layer is widened
/// by `tauRatioCorrStrip` on top.
void assignTauRatioCuts(
    std::vector<Acts::Experimental::GbtsBinConnection> &connections,
    const std::vector<Acts::Experimental::GbtsLayerDescription> &layers,
    const GraphBasedSeedingAlgorithm::TauRatioCuts &cuts) {
  std::map<Acts::Experimental::GbtsExperimentLayerId,
           const Acts::Experimental::GbtsLayerDescription *>
      byId;
  for (const auto &layer : layers) {
    byId.emplace(layer.id, &layer);
  }
  const auto find = [&](Acts::Experimental::GbtsExperimentLayerId id) {
    const auto it = byId.find(id);
    if (it == byId.end()) {
      throw std::invalid_argument(
          "GraphBasedSeedingAlgorithm: connection to an unknown layer");
    }
    return it->second;
  };

  for (auto &connection : connections) {
    const auto *outer = find(connection.src.layer);
    const auto *inner = find(connection.dst.layer);

    const std::optional<std::uint32_t> &outerDepth = outer->barrelDepth;
    const std::optional<std::uint32_t> &innerDepth = inner->barrelDepth;
    const bool skipsLayer = outerDepth.has_value() && innerDepth.has_value() &&
                            *outerDepth != *innerDepth + 1;
    const bool leavesBarrelDepth =
        innerDepth.has_value() && !outerDepth.has_value();
    const float strip =
        (outer->technology == Acts::Experimental::GbtsLayerTechnology::Strip ||
         inner->technology == Acts::Experimental::GbtsLayerTechnology::Strip)
            ? cuts.tauRatioCorrStrip
            : 0.f;

    // leaving widens only the triplet that leaves after its middle
    connection.tauRatioCutInner =
        cuts.tauRatioCut + (skipsLayer ? cuts.tauRatioCorr : 0.f) + strip;
    connection.tauRatioCutOuter =
        cuts.tauRatioCut +
        (skipsLayer || leavesBarrelDepth ? cuts.tauRatioCorr : 0.f) + strip;
  }
}

}  // namespace

GraphBasedSeedingAlgorithm::GraphBasedSeedingAlgorithm(
    const Config &cfg, std::unique_ptr<const Acts::Logger> logger)
    : IAlgorithm("GraphBasedSeedingAlgorithm", std::move(logger)), m_cfg(cfg) {
  if (m_cfg.trackingGeometry == nullptr) {
    throw std::invalid_argument("Missing tracking geometry");
  }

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
  auto layerGeometry = Acts::Experimental::makeGbtsLayerDescriptions(
      *m_cfg.trackingGeometry, m_actsGbtsMap,
      Acts::GeometryContext::dangerouslyDefaultConstruct(), useLayerTilt,
      this->logger());
  // the innermost-layer cuts count the pixel barrel layers, inside out
  Acts::Experimental::assignPixelBarrelDepth(layerGeometry);

  TauRatioCuts tauRatioCuts = m_cfg.tauRatioCuts;
  if (!m_cfg.useAdaptiveCuts) {
    tauRatioCuts.tauRatioCorr = 0.f;
  }
  assignTauRatioCuts(connections, layerGeometry, tauRatioCuts);

  // the collision region is the one z0 window of the seeding
  const Acts::Experimental::GbtsZ0Range z0Range{
      .min = m_cfg.collisionRegionMin, .max = m_cfg.collisionRegionMax};

  // initialise the object that holds all the geometry information needed for
  // the algorithm
  m_geometry = std::make_shared<Acts::Experimental::GbtsGeometry>(
      layerGeometry, connections, etaBinWidth, z0Range, this->logger());
  // field and material of every bin link, over the table's
  if (m_cfg.fillLinkFieldAndMaterial) {
    m_geometry->fillLinkFieldAndMaterial(
        m_cfg.magneticField.get(), Acts::MagneticFieldContext{},
        m_cfg.trackingGeometry,
        Acts::GeometryContext::dangerouslyDefaultConstruct());
  }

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

  m_filter = Acts::Experimental::GbtsTrackingFilter(
      m_cfg.trackingFilterConfig, m_geometry, m_cfg.graphConfig.minPt,
      this->logger().cloneWithSuffix("GbtsFilter"));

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
  ACTS_DEBUG("maxHeadsPerChain: " << cfg1.maxHeadsPerChain);
  ACTS_DEBUG("headsFromOutside: " << cfg1.headsFromOutside);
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
  ACTS_DEBUG("sigmaTransverse: " << cfg3.sigmaTransverse);
  ACTS_DEBUG("sigmaLongitudinal: " << cfg3.sigmaLongitudinal);
  ACTS_DEBUG("weightTransverse: " << cfg3.weightTransverse);
  ACTS_DEBUG("weightLongitudinal: " << cfg3.weightLongitudinal);
  ACTS_DEBUG("maxDChi2Transverse: " << cfg3.maxDChi2Transverse);
  ACTS_DEBUG("maxDChi2Longitudinal: " << cfg3.maxDChi2Longitudinal);
  ACTS_DEBUG("addHit: " << cfg3.addHit);
  ACTS_DEBUG("minPtFraction: " << cfg3.minPtFraction);
  ACTS_DEBUG("fillLinkFieldAndMaterial: " << m_cfg.fillLinkFieldAndMaterial);
  ACTS_DEBUG("link field: " << (m_cfg.magneticField != nullptr));
  ACTS_DEBUG("================================");
}

}  // namespace ActsExamples
