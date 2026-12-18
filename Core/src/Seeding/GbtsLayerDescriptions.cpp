// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsLayerDescriptions.hpp"

#include "Acts/Geometry/Polyhedron.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/MathHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

namespace Acts::Experimental {

namespace {

/// Add a surface of the tracking geometry to the description of its GBTS
/// layer: the reference coordinates are summed and the bounds extended.
/// @param surface The surface to add
/// @param gctx The geometry context
/// @param layerMap The GBTS layer of the surfaces
/// @param inputVector The layer descriptions, one per GBTS layer seen so far
/// @param countVector The number of surfaces added to each layer description
/// @param logger The logger the module and a surface on none of the layers go
///               to
void addSurfaceToGbtsLayers(const Acts::Surface &surface,
                            const Acts::GeometryContext &gctx,
                            const GbtsLayerMap &layerMap,
                            std::vector<GbtsLayerDescription> &inputVector,
                            std::vector<std::size_t> &countVector,
                            const Acts::Logger &logger) {
  Acts::GeometryIdentifier geoId = surface.geometryId();
  auto actsVolId = geoId.volume();
  auto actsLayId = geoId.layer();
  auto actsModId = geoId.sensitive();
  auto center = surface.center(gctx);

  // A polygonal surface gives its corners whatever the segment count
  // is, curved bounds an approximation of that resolution.
  const std::vector<Acts::Vector3> corners =
      surface.polyhedronRepresentation(gctx, 4u).vertices;

  float rc = 0.0;
  float minBound = std::numeric_limits<float>::infinity();
  float maxBound = -std::numeric_limits<float>::infinity();

  // convert to Gbts ID
  const auto find = layerMap.find(geoId);

  // a surface off the GBTS layers takes no part in the seeding
  if (find == layerMap.end()) {
    ACTS_DEBUG("No GBTS layer for volume: "
               << geoId.volume() << " Layer: " << geoId.layer()
               << " Surface: " << geoId.sensitive());
    return;  // skip this surface
  }

  const GbtsExperimentLayerId gbtsId = find->layerId;

  // a variable that says if barrrel, 0 = barrel
  GbtsLayerType barrelEc = find->type;

  if (barrelEc == GbtsLayerType::Barrel) {
    rc = Acts::fastHypot(center.x(), center.y());  // barrel center in r
    // bounds of z
    for (const Acts::Vector3 &corner : corners) {
      minBound = std::min(minBound, static_cast<float>(corner.z()));
      maxBound = std::max(maxBound, static_cast<float>(corner.z()));
    }
  } else if (barrelEc == GbtsLayerType::Endcap) {
    rc = center.z();  // not barrel center in Z
    // bounds of r
    for (const Acts::Vector3 &corner : corners) {
      const auto r =
          static_cast<float>(Acts::fastHypot(corner.x(), corner.y()));
      minBound = std::min(minBound, r);
      maxBound = std::max(maxBound, r);
    }
  } else {
    throw std::runtime_error("Invalid barrel/endcap assignment for GbtsLayer");
  }

  // tilt of a plane module in r-z, along which n_r dr + n_z dz = 0
  float slope = 0.f;
  if (surface.type() == Acts::Surface::Plane) {
    const Acts::Vector3 normal =
        surface.normal(gctx, center, Acts::Vector3::UnitZ());
    const double nr = normal.head<2>().dot(center.head<2>().normalized());
    const double nz = normal.z();
    slope = static_cast<float>(barrelEc == GbtsLayerType::Barrel ? -nz / nr
                                                                 : -nr / nz);
  }

  const auto currentIndex =
      find_if(inputVector.begin(), inputVector.end(),
              [gbtsId](auto n) { return n.id == gbtsId; });
  if (currentIndex != inputVector.end()) {  // not end so does exist
    const auto index = static_cast<std::size_t>(
        std::distance(inputVector.begin(), currentIndex));
    inputVector[index].refCoord += rc;
    inputVector[index].minBound =
        std::min(inputVector[index].minBound, minBound);
    inputVector[index].maxBound =
        std::max(inputVector[index].maxBound, maxBound);
    inputVector[index].slope += slope;
    countVector[index] += 1;  // increase count at the index

  } else {  // end so doesn't exists
    // make new if one with Gbts ID doesn't exist:
    inputVector.push_back(GbtsLayerDescription{.id = gbtsId,
                                               .type = barrelEc,
                                               .technology = find->technology,
                                               .refCoord = rc,
                                               .minBound = minBound,
                                               .maxBound = maxBound,
                                               .slope = slope});
    // so the element exists and not divinding by 0
    countVector.push_back(1);
  }

  ACTS_DEBUG("GBTS module: volume " << actsVolId << " layer " << actsLayId
                                    << " sensitive " << actsModId << " GBTS id "
                                    << gbtsId << " z " << center.z() << " r "
                                    << Acts::fastHypot(center.x(), center.y()));
}

}  // namespace

GbtsLayerMap makeGbtsLayerMap(std::span<const GbtsLayerConfig> layers) {
  std::vector<GbtsLayerMap::InputElement> actsToGbtsMap;

  // one entry per surface of a layer, sensitive 0 for a whole geometry layer
  for (const GbtsLayerConfig &layer : layers) {
    for (const Acts::GeometryIdentifier &surface : layer.surfaces) {
      const GbtsLayerInfo layerInfo{.layerId = layer.id,
                                    .type = layer.type,
                                    .technology = layer.technology};
      actsToGbtsMap.emplace_back(surface, layerInfo);
    }
  }

  return GbtsLayerMap(std::move(actsToGbtsMap));
}

std::vector<GbtsLayerDescription> makeGbtsLayerDescriptions(
    const Acts::TrackingGeometry &trackingGeometry,
    const GbtsLayerMap &layerMap, const Acts::GeometryContext &gctx,
    const Acts::Logger &logger) {
  std::vector<GbtsLayerDescription> inputVector;
  std::vector<std::size_t> countVector;

  trackingGeometry.visitSurfaces([&](const Acts::Surface *surface) {
    addSurfaceToGbtsLayers(*surface, gctx, layerMap, inputVector, countVector,
                           logger);
  });

  for (std::size_t i = 0; i < inputVector.size(); i++) {
    inputVector[i].refCoord = inputVector[i].refCoord / countVector[i];
    // mean module tilt; below 1e-3 it is rounding in the module placement
    const float slope = inputVector[i].slope / countVector[i];
    inputVector[i].slope = std::abs(slope) >= 1e-3f ? slope : 0.f;
  }

  return inputVector;
}

std::size_t fillGbtsPixelSensors(std::span<GbtsLayerDescription> layers,
                                 const TrackingGeometry &trackingGeometry,
                                 const GbtsLayerMap &layerMap,
                                 const GbtsPixelSensorLookup &sensorLookup,
                                 const Logger &logger) {
  std::size_t nLayers = 0;
  trackingGeometry.visitSurfaces([&](const Surface *surface) {
    const auto layerInfo = layerMap.find(surface->geometryId());
    if (layerInfo == layerMap.end() ||
        layerInfo->technology != GbtsLayerTechnology::Pixel) {
      return;
    }
    const auto layer = std::ranges::find(layers, layerInfo->layerId,
                                         &GbtsLayerDescription::id);
    if (layer == layers.end()) {
      return;
    }
    const std::optional<GbtsPixelSensor> sensor = sensorLookup(*surface);
    if (!sensor.has_value()) {
      return;
    }

    if (layer->moduleHalfLengthY <= 0.f) {
      layer->moduleHalfLengthY = sensor->moduleHalfLengthY;
      layer->sensorThickness = sensor->sensorThickness;
      layer->pitchY = sensor->pitchY;
      ++nLayers;
      ACTS_INFO("Pixel sensor of layer "
                << layer->id << ": thickness " << sensor->sensorThickness
                << ", pitch " << sensor->pitchY << ", half length "
                << sensor->moduleHalfLengthY);
    } else if (layer->sensorThickness != sensor->sensorThickness ||
               layer->pitchY != sensor->pitchY) {
      throw std::invalid_argument(
          "The cluster width cuts need the same sensor thickness and pitch on "
          "all modules of the pixel layer " +
          std::to_string(layer->id));
    } else {
      // with modules of several lengths in a layer, the shortest one marks
      // more clusters as cut short by the edge, which only loosens the cut
      layer->moduleHalfLengthY =
          std::min(layer->moduleHalfLengthY, sensor->moduleHalfLengthY);
    }
  });
  return nLayers;
}

}  // namespace Acts::Experimental
