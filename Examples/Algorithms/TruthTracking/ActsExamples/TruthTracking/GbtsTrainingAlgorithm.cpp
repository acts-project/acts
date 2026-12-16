// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/TruthTracking/GbtsTrainingAlgorithm.hpp"

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "ActsExamples/EventData/SimParticle.hpp"
#include "ActsExamples/Utilities/Range.hpp"
#include "ActsPlugins/Json/GbtsConfigJsonConverter.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ActsExamples {

GbtsTrainingAlgorithm::GbtsTrainingAlgorithm(
    const Config& config, std::unique_ptr<const Acts::Logger> inputLogger)
    : IAlgorithm("GbtsTrainingAlgorithm", std::move(inputLogger)),
      m_cfg(config) {
  if (m_cfg.inputParticles.empty()) {
    throw std::invalid_argument("Missing input truth particles collection");
  }
  if (m_cfg.inputParticleMeasurementsMap.empty()) {
    throw std::invalid_argument("Missing input hit-particles map collection");
  }

  if (m_cfg.inputMeasurements.empty()) {
    throw std::invalid_argument("Missing input measurements collection");
  }
  if (m_cfg.inputSimHits.empty()) {
    throw std::invalid_argument("Missing input simulated hits collection");
  }
  if (m_cfg.inputMeasurementSimHitsMap.empty()) {
    throw std::invalid_argument(
        "Missing input simulated hits measurements map");
  }

  m_inputParticles.initialize(m_cfg.inputParticles);
  m_inputParticleMeasurementsMap.initialize(m_cfg.inputParticleMeasurementsMap);
  m_inputMeasurements.initialize(m_cfg.inputMeasurements);
  m_inputSimHits.initialize(m_cfg.inputSimHits);
  m_inputMeasurementSimHitsMap.initialize(m_cfg.inputMeasurementSimHitsMap);

  ACTS_INFO("BinConnectionTool chosen");

  if (m_cfg.trackingGeometry == nullptr) {
    throw std::invalid_argument("Missing tracking geometry");
  }
  if (m_cfg.magneticField == nullptr) {
    throw std::invalid_argument("Missing magnetic field");
  }

  // the layers and the surfaces they are made of
  const auto layers = Acts::Experimental::readGbtsLayers(m_cfg.geometryFileDir);
  m_surfaceLayers = Acts::Experimental::makeGbtsLayerMap(layers);

  // the layers and their eta bins as the seeding makes them, which the bins of
  // the connection table refer to
  const auto gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  m_layerDescriptions = Acts::Experimental::makeGbtsLayerDescriptions(
      *m_cfg.trackingGeometry, m_surfaceLayers, gctx, m_cfg.useLayerTilt,
      logger());
  m_geometry = std::make_shared<const Acts::Experimental::GbtsGeometry>(
      m_layerDescriptions,
      std::span<const Acts::Experimental::GbtsBinConnection>{},
      m_cfg.etaBinWidth, Acts::Experimental::GbtsZ0Range{}, logger());

  for (const auto& layer : layers) {
    if (!m_geometry->layerIndex(layer.id).has_value()) {
      ACTS_WARNING("No surface of GBTS layer " << layer.id
                                               << " is in the geometry");
    }
  }

  m_binConnectionTool.emplace(
      m_cfg.gbtsBinConnectionToolConfig, m_geometry,
      this->logger().cloneWithSuffix("GbtsBinConnectionTool"));
}

ProcessCode GbtsTrainingAlgorithm::finalize() {
  auto connections = m_binConnectionTool->createConnectionTable();
  for (auto& connection : connections) {
    connection.minEdges = m_cfg.minEdges;
  }
  // field and material of every connection, for the tracking filter, filled
  // on the links of a geometry built from them; an unbounded z0 window keeps
  // every trained pair, the seeding cuts them with its own
  constexpr float inf = std::numeric_limits<float>::infinity();
  Acts::Experimental::GbtsGeometry trained(
      m_layerDescriptions, connections, m_cfg.etaBinWidth,
      Acts::Experimental::GbtsZ0Range{.min = -inf, .max = inf}, logger());
  trained.fillLinkFieldAndMaterial(
      m_cfg.magneticField.get(), Acts::MagneticFieldContext{},
      m_cfg.trackingGeometry,
      Acts::GeometryContext::dangerouslyDefaultConstruct());
  Acts::Experimental::writeGbtsConnections(
      m_cfg.outputFileDir, {.etaBinWidth = m_cfg.etaBinWidth,
                            .useLayerTilt = m_cfg.useLayerTilt,
                            .connections = trained.binConnections()});

  return ProcessCode::SUCCESS;
}

ProcessCode GbtsTrainingAlgorithm::execute(const AlgorithmContext& ctx) const {
  // prepare input collections
  const auto& particles = m_inputParticles(ctx);
  const auto& particleMeasurementsMap = m_inputParticleMeasurementsMap(ctx);
  const auto& measurementsIn = m_inputMeasurements(ctx);
  const auto& simHits = m_inputSimHits(ctx);
  const auto& measurementSimHitsMap = m_inputMeasurementSimHitsMap(ctx);

  ACTS_VERBOSE("analysis hit information for " << particles.size()
                                               << " particles");

  for (const auto& [i, particle] : Acts::enumerate(particles)) {
    // find the corresponding hits for this particle
    const auto& measurements =
        makeRange(particleMeasurementsMap.equal_range(particle.particleId()));
    ACTS_VERBOSE(measurements.size()
                 << " measurements for particle " << particle);

    // the time and the GBTS bin of every hit on one of the layers
    std::vector<std::pair<double, Acts::Experimental::GbtsLayerBin>> hits;

    hits.reserve(measurements.size());

    for (const auto& [barcode, index] : measurements) {
      ConstVariableBoundMeasurementProxy measurement =
          measurementsIn.getMeasurement(index);

      ACTS_VERBOSE("   - Measurement " << index << " with barcode " << barcode
                                       << " at " << measurement.geometryId());

      const auto simHitMapIt = measurementSimHitsMap.find(index);
      if (simHitMapIt == measurementSimHitsMap.end()) {
        ACTS_WARNING("No sim hit found for measurement index " << index);
        continue;
      }

      const auto simHitIndex = simHitMapIt->second;

      const auto simHitIt = simHits.nth(simHitIndex);
      if (simHitIt == simHits.end()) {
        ACTS_WARNING("No sim hit found for sim hit index "
                     << simHitIndex << " from measurement " << index);
        continue;
      }

      const auto layer = m_surfaceLayers.find(measurement.geometryId());
      if (layer == m_surfaceLayers.end()) {
        ACTS_DEBUG("No GBTS layer for volume: "
                   << measurement.geometryId().volume()
                   << " Layer: " << measurement.geometryId().layer()
                   << " Surface: " << measurement.geometryId().sensitive());
        continue;
      }

      const auto layerIndex = m_geometry->layerIndex(layer->id);
      if (!layerIndex.has_value()) {
        ACTS_DEBUG("GBTS layer " << layer->id
                                 << " has no surface in the geometry");
        continue;
      }

      // the eta bin of the hit, as the seeding bins its space point
      const Acts::Vector3 position = simHitIt->position();
      const auto z = static_cast<float>(position.z());
      const auto r =
          static_cast<float>(Acts::fastHypot(position.x(), position.y()));
      hits.emplace_back(simHitIt->time(),
                        Acts::Experimental::GbtsLayerBin{
                            .layer = layer->id,
                            .bin = m_geometry->etaBin(*layerIndex, z, r)});
    }

    // the bins in the order the particle passed them
    std::ranges::sort(hits, {}, [](const auto& hit) { return hit.first; });

    std::vector<Acts::Experimental::GbtsLayerBin> bins;

    bins.reserve(hits.size());

    for (const auto& [time, bin] : hits) {
      bins.push_back(bin);
    }

    {
      std::lock_guard<std::mutex> lock(m_gbtsBinConnectionToolMutex);
      m_binConnectionTool->addTrack(bins);
    }
  }

  return ProcessCode::SUCCESS;
}

}  // namespace ActsExamples
