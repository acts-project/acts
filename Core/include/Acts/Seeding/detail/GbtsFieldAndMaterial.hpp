// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/TrackingGeometry.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"

#include <memory>
#include <span>
#include <vector>

namespace Acts::Experimental::detail {

/// Fill the field (Bz, Br) and the radiation lengths of the bin pairs, for the
/// tracking filter. A side that names no bin becomes one pair per bin of its
/// layer, for the bins the geometry's z0 range can connect, as the geometry
/// links them. A pair keeps its values where the field or the material gives
/// none.
/// @param connections The bin connections, of bins or of whole layers
/// @param geometry The geometry with the layers and eta binning of the
///        connections; its own connections are not used
/// @param field Magnetic field, none to keep the field of the pairs
/// @param fieldContext Magnetic field context
/// @param trackingGeometry Tracking geometry with the material, none to keep
///        the radiation lengths of the pairs
/// @param gctx Geometry context
/// @return The connections, one per bin pair, with the field and material
std::vector<GbtsBinConnection> fillBinConnectionFieldAndMaterial(
    std::span<const GbtsBinConnection> connections,
    const GbtsGeometry& geometry, const MagneticFieldProvider* field,
    const MagneticFieldContext& fieldContext,
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx);

}  // namespace Acts::Experimental::detail
