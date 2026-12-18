// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/io/read_gbts_config.hpp"

// Project include(s).
#include "traccc/definitions/primitives.hpp"

// Acts include(s).
#include "Acts/Seeding/GbtsLayerDescriptions.hpp"
#include "ActsPlugins/Json/GbtsConfigJsonConverter.hpp"

// Detray include(s).
#include <detray/geometry/concepts.hpp>
#include <detray/geometry/detail/vertexer.hpp>
#include <detray/geometry/surface.hpp>

// System include(s).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace traccc::io {
namespace {

using Acts::Experimental::GbtsExperimentLayerId;
using Acts::Experimental::GbtsLayerDescription;
using Acts::Experimental::GbtsLayerMap;
using Acts::Experimental::GbtsLayerType;

/// Segments along an arc of a curved surface boundary, as many as the ACTS
/// layer descriptions use. A polygonal surface gives its corners.
constexpr detray::dindex arc_segments = 4u;

/// A mean module tilt below this is rounding in the module placement, and
/// leaves the layer untilted, as in the ACTS layer descriptions.
constexpr float min_layer_slope = 1e-3f;

/// Whether the surface has a cartesian frame, like an ACTS plane surface: only
/// such a module has a tilt in r-z, as in the ACTS layer descriptions.
struct is_rectilinear_surface {
  template <typename mask_group_t, typename index_t>
  constexpr bool operator()(const mask_group_t& /*mask_group*/,
                            const index_t /*index*/) const {
    return detray::concepts::rectilinear_object<
        typename mask_group_t::value_type>;
  }
};

/// The GBTS layers found on the sensitive surfaces of a detector
struct gbts_layer_surfaces {
  /// One description per layer, in the order the layers are first found
  std::vector<GbtsLayerDescription> layers;
  /// The detray identifier of every surface on a layer and its layer id
  std::vector<std::pair<std::uint64_t, GbtsExperimentLayerId>> surfaces;
};

/// Describe the GBTS layers as the ACTS layer descriptions do, from the detray
/// surfaces: the reference coordinate is the mean module centre (r for a
/// barrel layer, z for an endcap layer), the bounds span the module corners
/// and the slope is the mean tilt of the plane modules in r-z.
template <detray::concepts::detector detector_t>
gbts_layer_surfaces find_layers(const detector_t& detector,
                                const GbtsLayerMap& layer_map) {
  const typename detector_t::geometry_context gctx{};

  gbts_layer_surfaces result;
  std::vector<std::size_t> n_modules;

  for (const auto& surface_desc : detector.surfaces()) {
    const Acts::GeometryIdentifier acts_geom_id{surface_desc.source};
    if (acts_geom_id.sensitive() == 0) {
      continue;
    }
    // a surface off the GBTS layers takes no part in the seeding
    const auto layer_info = layer_map.find(acts_geom_id);
    if (layer_info == layer_map.end()) {
      continue;
    }

    const detray::geometry::surface surface(detector, surface_desc);
    const bool is_barrel = layer_info->type == GbtsLayerType::Barrel;

    const auto center = surface.center(gctx);
    const float ref_coord =
        static_cast<float>(is_barrel ? vector::perp(center) : center[2]);
    float min_bound = std::numeric_limits<float>::infinity();
    float max_bound = -std::numeric_limits<float>::infinity();
    for (const auto& corner :
         detray::detail::get_global_vertices(gctx, surface, arc_segments)) {
      const float bound =
          static_cast<float>(is_barrel ? corner[2] : vector::perp(corner));
      min_bound = std::min(min_bound, bound);
      max_bound = std::max(max_bound, bound);
    }

    // tilt of a plane module in r-z, along which n_r dr + n_z dz = 0
    float slope = 0.f;
    if (surface.template visit_mask<is_rectilinear_surface>()) {
      const auto normal = surface.transform(gctx).z();
      // the normal along the radial direction of the module centre
      const double n_r = (normal[0] * center[0] + normal[1] * center[1]) /
                         std::hypot(center[0], center[1]);
      const double n_z = normal[2];
      slope = static_cast<float>(is_barrel ? -n_z / n_r : -n_r / n_z);
    }

    const auto layer = std::ranges::find(result.layers, layer_info->layerId,
                                         &GbtsLayerDescription::id);
    if (layer != result.layers.end()) {
      const auto index =
          static_cast<std::size_t>(layer - result.layers.begin());
      layer->refCoord += ref_coord;
      layer->minBound = std::min(layer->minBound, min_bound);
      layer->maxBound = std::max(layer->maxBound, max_bound);
      layer->slope += slope;
      ++n_modules[index];
    } else {
      result.layers.push_back({.id = layer_info->layerId,
                               .type = layer_info->type,
                               .technology = layer_info->technology,
                               .refCoord = ref_coord,
                               .minBound = min_bound,
                               .maxBound = max_bound,
                               .slope = slope});
      n_modules.push_back(1u);
    }
    result.surfaces.emplace_back(surface_desc.identifier().value(),
                                 layer_info->layerId);
  }

  for (std::size_t i = 0; i < result.layers.size(); ++i) {
    result.layers[i].refCoord /= static_cast<float>(n_modules[i]);
    const float slope =
        result.layers[i].slope / static_cast<float>(n_modules[i]);
    result.layers[i].slope = std::abs(slope) >= min_layer_slope ? slope : 0.f;
  }

  return result;
}

}  // namespace

void read_gbts_config(gbts_seedfinder_config& config,
                      const host_detector& detector,
                      std::string_view layer_map_file,
                      std::string_view connection_table_file, float min_pt,
                      std::unique_ptr<const Logger> ilogger) {
  // Set up a local logger.
  TRACCC_LOCAL_LOGGER(std::move(ilogger));

  const GbtsLayerMap layer_map =
      Acts::Experimental::makeGbtsLayerMap(Acts::Experimental::readGbtsLayers(
          std::filesystem::path(layer_map_file)));
  const Acts::Experimental::GbtsConnectionTable table =
      Acts::Experimental::readGbtsConnections(
          std::filesystem::path(connection_table_file));

  const gbts_layer_surfaces found = host_detector_visitor<detector_type_list>(
      detector,
      [&layer_map]<detray::concepts::detector detector_t>(
          const detector_t& det) { return find_layers(det, layer_map); });

  if (!config.setGbtsGeometry(found.layers, table.connections,
                              table.etaBinWidth, found.surfaces, min_pt,
                              logger().clone())) {
    throw std::runtime_error("failed to set the GBTS linking scheme from " +
                             std::string(layer_map_file) + " and " +
                             std::string(connection_table_file));
  }
}

}  // namespace traccc::io
