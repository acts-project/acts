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

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>

namespace Acts::Experimental {

/// An inner and an outer eta bin, each of its layer, and the field and
/// material between them, for the tracking filter.
class GbtsBinPair final {
 public:
  /// @param connection A bin pair of a connection table
  /// @param geometry The geometry built with the layers and eta binning of the
  ///        pair
  /// @return The pair, none if the connection does not name a bin on both sides
  static std::optional<GbtsBinPair> fromConnection(
      const GbtsBinConnection& connection, const GbtsGeometry& geometry);

  /// (Bz, Br) averaged along five lines from points of the inner to points of
  /// the outer bin, five points each, at eight azimuths, over the points the
  /// field has a value at
  /// @param field Magnetic field
  /// @param context Magnetic field context
  /// @return The field, none without any such point
  std::optional<std::array<float, 2>> field(
      const MagneticFieldProvider& field,
      const MagneticFieldContext& context) const;

  /// Radiation lengths crossed from past the inner bin's layer to past the
  /// outer bin's layer, on straight lines from three points of the inner to
  /// the same points of the outer bin, at eight azimuths, over the lines with
  /// a material result
  /// @param trackingGeometry Tracking geometry with the material
  /// @param gctx Geometry context
  /// @return The radiation lengths, none without any such line
  std::optional<float> radLen(
      const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
      const GeometryContext& gctx) const;

  /// Fill the field (`field`) and the radiation lengths (`radLen`) of every
  /// bin link of the geometry, over the table's. A link keeps a value the
  /// field or the material gives none for.
  /// @param geometry The geometry whose links are filled
  /// @param field Magnetic field, none to keep the field of the links
  /// @param fieldContext Magnetic field context
  /// @param trackingGeometry Tracking geometry with the material, none to keep
  ///        the radiation lengths of the links
  /// @param gctx Geometry context
  static void fillLinkFieldAndMaterial(
      GbtsGeometry& geometry, const MagneticFieldProvider* field,
      const MagneticFieldContext& fieldContext,
      const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
      const GeometryContext& gctx);

 private:
  GbtsBinPair(const detail::GbtsLayer& innerLayer, std::uint32_t innerBin,
              const detail::GbtsLayer& outerLayer, std::uint32_t outerBin);

  /// @param geometry The geometry the bins belong to
  /// @param innerBin Global index of the inner bin
  /// @param outerBin Global index of the outer bin
  /// @return The pair of the bin link between the two bins
  static GbtsBinPair fromLink(const GbtsGeometry& geometry,
                              std::uint32_t innerBin, std::uint32_t outerBin);

  const detail::GbtsLayer* m_innerLayer;
  /// Eta bin within the inner layer
  std::uint32_t m_innerBin;
  const detail::GbtsLayer* m_outerLayer;
  /// Eta bin within the outer layer
  std::uint32_t m_outerBin;
};

/// Fill the field (`GbtsBinPair::field`) and the radiation lengths
/// (`GbtsBinPair::radLen`) of the bin pairs that name a bin on both sides. A
/// pair with a whole-layer side keeps its values, as does a pair the field or
/// the material gives none for; `GbtsBinPair::fillLinkFieldAndMaterial` fills
/// whole-layer pairs per bin link.
/// @param connections The bin pairs, whose values are overwritten
/// @param geometry The geometry built with the layers and eta binning of the pairs
/// @param field Magnetic field, none to keep the field of the pairs
/// @param fieldContext Magnetic field context
/// @param trackingGeometry Tracking geometry with the material, none to keep
///        the radiation lengths of the pairs
/// @param gctx Geometry context
void fillBinConnectionFieldAndMaterial(
    std::span<GbtsBinConnection> connections, const GbtsGeometry& geometry,
    const MagneticFieldProvider* field,
    const MagneticFieldContext& fieldContext,
    const std::shared_ptr<const TrackingGeometry>& trackingGeometry,
    const GeometryContext& gctx);

}  // namespace Acts::Experimental
