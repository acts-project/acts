// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/GeometryHierarchyMap.hpp"
#include "Acts/Geometry/TrackingGeometry.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <span>
#include <vector>

namespace Acts::Experimental {

/// One module's entry in the layer mapping file.
struct GbtsLayerInfo {
  /// GBTS layer id
  GbtsExperimentLayerId layerId{};
  /// whether the layer is a barrel or an endcap layer
  GbtsLayerType type{};
  /// sensor technology of the layer
  GbtsLayerTechnology technology{};
};

/// conversion between ACTS labelling of volume, layer and modules to that used
/// by GBTS: the entry of a surface is the one of its module or, without one,
/// the one of its whole layer
using GbtsLayerMap = GeometryHierarchyMap<GbtsLayerInfo>;

/// make the map between ACTS geometry ID's and GBTS geometry ID's
/// @param layers The layers of the layer mapping file
/// @return The entry of every surface of the layers
GbtsLayerMap makeGbtsLayerMap(std::span<const GbtsLayerConfig> layers);

/// makes the geometry objects used by GBTS that correspond to the objects in
/// the connection table for ease these are sometimes called "logical layers"
/// @param trackingGeometry The detector the layers are made of
/// @param layerMap The GBTS layer of the surfaces
/// @param gctx The geometry context
/// @param useLayerTilt Whether to give inclined layers the slope of their
///                     modules, along which the eta bins are cut
/// @param logger The logger the modules are listed to at debug level
/// @return One description per GBTS layer
std::vector<GbtsLayerDescription> makeGbtsLayerDescriptions(
    const TrackingGeometry& trackingGeometry, const GbtsLayerMap& layerMap,
    const GeometryContext& gctx, bool useLayerTilt,
    const Logger& logger = getDummyLogger());

}  // namespace Acts::Experimental
