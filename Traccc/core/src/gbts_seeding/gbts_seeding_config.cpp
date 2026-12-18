// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "traccc/gbts_seeding/gbts_seeding_config.hpp"

#include "Acts/Seeding/GbtsGeometry.hpp"

#include <algorithm>
#include <climits>
#include <cstdint>
#include <limits>
#include <optional>
#include <ranges>

namespace traccc {

// binTables contains pairs of linked layer-eta bins
// GeoIDBinning pair is detray geo ID and bin index (corresponding to the
// layers in layerInfo) minPt in MeV
bool gbts_seedfinder_config::setLinkingScheme(
    const std::vector<std::pair<unsigned int, std::vector<unsigned int>>>&
        input_binTables,
    const device::gbts_layerInfo input_layerInfo,
    std::vector<std::pair<std::uint64_t, std::int16_t>>& detrayGeoIDBinning,
    const float minPt = 900.0f,
    std::unique_ptr<const traccc::Logger> callers_logger =
        getDummyLogger().clone()) {
  TRACCC_LOCAL_LOGGER(std::move(callers_logger));
  // copy layer-eta binning information
  layerInfo = input_layerInfo;
  // unroll binTables
  for (std::pair<unsigned int, std::vector<unsigned int>> binPairs :
       input_binTables) {
    for (unsigned int bin2 : binPairs.second) {
      binTables.emplace_back(binPairs.first, gbts_bin_link{.bin = bin2});
    }
  }

  for (std::pair<unsigned int, unsigned int> lI : layerInfo.info)
    n_eta_bins = std::max(n_eta_bins, lI.first + lI.second);

  // bin by volume
  std::ranges::sort(detrayGeoIDBinning,
                    [](const std::pair<std::uint64_t, std::int16_t> a,
                       const std::pair<std::uint64_t, std::int16_t> b) {
                      return a.first > b.first;
                    });

  unsigned int largest_volume_index =
      detray::geometry::identifier(detrayGeoIDBinning[0].first).volume();
  auto current_volume = static_cast<std::int16_t>(largest_volume_index);
  if (largest_volume_index >= std::numeric_limits<std::int16_t>::max()) {
    TRACCC_ERROR(
        "volume index to large to fit in type-short GBTS volume to layer "
        "map");
    return false;
  }

  bool layerChange = false;
  std::int16_t current_layer = detrayGeoIDBinning[0].second;

  unsigned int split_volumes = 0;
  std::vector<std::pair<std::int16_t, unsigned int>> volumeToLayerMap_unordered;
  detrayGeoIDBinning.push_back(
      std::make_pair(UINT_MAX, -1));  // end-of-vector element
  std::vector<std::pair<unsigned int, unsigned int>> surfacesInVolume;
  for (std::pair<std::uint64_t, std::int16_t> geoIDLayerPair :
       detrayGeoIDBinning) {
    detray::geometry::identifier geo_id(geoIDLayerPair.first);
    if (current_volume != static_cast<std::int16_t>(geo_id.volume())) {
      // reached the end of this volume so add it to the maps
      std::int16_t bin = current_layer;
      if (layerChange) {
        split_volumes++;
        bin = -1 * static_cast<std::int16_t>(
                       surfaceToLayerMap.size() +
                       1);  // start of this volume's surfaces in the map + 1
        for (std::pair<unsigned int, unsigned int> pair : surfacesInVolume)
          surfaceToLayerMap.push_back(pair);
      }
      volumeToLayerMap_unordered.push_back(std::make_pair(
          bin, current_volume));  // layerIdx if not split, begin-index in
                                  // the surface map otherwise

      current_volume = static_cast<std::int16_t>(geo_id.volume());
      current_layer = geoIDLayerPair.second;
      layerChange = false;
      surfacesInVolume.clear();
    }
    // is volume encompassed by a layer
    layerChange |= (current_layer != geoIDLayerPair.second);

    // save surfaces in case volume is not encommpassed by a layer
    surfacesInVolume.push_back(
        std::make_pair(static_cast<unsigned int>(geo_id.index()),
                       static_cast<unsigned int>(geoIDLayerPair.second)));
  }
  // make volume by layer map
  volumeToLayerMap.reserve(largest_volume_index + 1);
  for (unsigned int i = 0; i < largest_volume_index + 1; ++i)
    volumeToLayerMap.push_back(std::numeric_limits<std::int16_t>::max());
  for (std::pair<std::int16_t, unsigned int> vLpair :
       volumeToLayerMap_unordered)
    volumeToLayerMap[vLpair.second] = vLpair.first;
  // scale cuts
  float ptScale = 900.0f / minPt;
  gbts_dphi_window_params.min_delta_phi *= ptScale;
  gbts_dphi_window_params.dphi_coeff *= ptScale;
  gbts_dphi_window_params.min_delta_phi_low_dr *= ptScale;
  gbts_dphi_window_params.dphi_coeff_low_dr *= ptScale;
  gbts_make_graph_edges_params.max_Kappa_low_tau *= ptScale;
  gbts_make_graph_edges_params.max_Kappa_high_tau *= ptScale;
  gbts_fit_segments_params.max_q_over_pt =
      1.f /
      (gbts_fit_segments_params.min_pt_fraction * minPt * unit<float>::MeV);

  // containers sizes
  nLayers = static_cast<unsigned int>(layerInfo.type.size());

  TRACCC_INFO("volume layer map has " << volumeToLayerMap_unordered.size()
                                      << " volumes");
  TRACCC_INFO("The maximum volume index in the layer map is "
              << volumeToLayerMap.size());
  TRACCC_INFO("surface to layer map has " << surfaceToLayerMap.size()
                                          << " geo IDs from " << split_volumes
                                          << " multi-layer volumes");
  TRACCC_INFO("layer info found for " << nLayers << " layers");
  TRACCC_INFO(binTables.size() << " linked layer-eta bins for GBTS");

  if (nLayers == 0) {
    TRACCC_ERROR("no layers input");
    return false;
  } else if (volumeToLayerMap.size() == 0) {
    TRACCC_ERROR("empty volume to layer map");
    return false;
  } else if (surfaceToLayerMap.size() >
             std::numeric_limits<std::int16_t>::max()) {
    TRACCC_ERROR("surface to layer map is to large");
    return false;
  }
  return true;
}

bool gbts_seedfinder_config::setGbtsGeometry(
    std::span<const Acts::Experimental::GbtsLayerDescription> layers,
    std::span<const Acts::Experimental::GbtsBinConnection> connections,
    const float etaBinWidth,
    std::span<const std::pair<std::uint64_t,
                              Acts::Experimental::GbtsExperimentLayerId>>
        detrayGeoIDLayers,
    const float minPt, std::unique_ptr<const traccc::Logger> callers_logger) {
  TRACCC_LOCAL_LOGGER(std::move(callers_logger));

  if (detrayGeoIDLayers.empty()) {
    TRACCC_ERROR("no surfaces on the GBTS layers");
    return false;
  }

  // the bins are linked against the z0 range of the graph making
  const Acts::Experimental::GbtsGeometry geometry(
      layers, connections, etaBinWidth,
      {.min = gbts_make_graph_edges_params.min_z0,
       .max = gbts_make_graph_edges_params.max_z0},
      logger());

  // the eta binning of every layer, in the order of the layer indices
  device::gbts_layerInfo etaBinning;
  etaBinning.reserve(static_cast<unsigned int>(geometry.numLayers()));
  for (std::size_t i = 0; i < geometry.numLayers(); ++i) {
    const auto index = static_cast<Acts::Experimental::GbtsLayerIndex>(i);
    const Acts::Experimental::GbtsLayerBinning& binning =
        geometry.layerBinning(index);
    etaBinning.addLayer(
        static_cast<char>(geometry.layerDescription(index).type),
        binning.firstBin, binning.numBins, binning.minEta, binning.etaBinWidth);
  }

  // the linked inner and outer bins, with the values of their links
  for (const Acts::Experimental::GbtsBinGroup& group : geometry.binGroups()) {
    for (const Acts::Experimental::GbtsBinLink& link : group.links) {
      binTables.emplace_back(
          group.bin, gbts_bin_link{.bin = link.bin,
                                   .min_seed_level = link.minSeedLevel,
                                   .magnetic_field = {link.magneticField[0],
                                                      link.magneticField[1]},
                                   .rad_len = link.radLen});
    }
  }

  // the layer index of every surface
  std::vector<std::pair<std::uint64_t, std::int16_t>> detrayGeoIDBinning;
  detrayGeoIDBinning.reserve(detrayGeoIDLayers.size() + 1);
  for (const auto& [geo_id, layer_id] : detrayGeoIDLayers) {
    const std::optional<Acts::Experimental::GbtsLayerIndex> index =
        geometry.layerIndex(layer_id);
    if (!index.has_value() ||
        *index > std::numeric_limits<std::int16_t>::max()) {
      TRACCC_ERROR("no GBTS layer index for layer " << layer_id);
      return false;
    }
    detrayGeoIDBinning.emplace_back(geo_id, static_cast<std::int16_t>(*index));
  }

  // the bin tables are filled already
  return setLinkingScheme({}, etaBinning, detrayGeoIDBinning, minPt,
                          logger().clone());
}

}  // namespace traccc
