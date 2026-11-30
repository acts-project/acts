// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/Geometry/Volume.hpp"
#include "Acts/Utilities/detail/periodic.hpp"
#include "ActsPlugins/Root/TGeoAxes.hpp"

#include <cmath>
#include <memory>
#include <numbers>
#include <optional>
#include <tuple>

#include "RtypesCore.h"

class TGeoShape;
class TGeoMatrix;
class TGeoVolume;

namespace Acts {

class CylinderBounds;
class DiscBounds;
class LineBounds;
class PlanarBounds;
class Surface;

}  // namespace Acts

namespace ActsPlugins {
/// @addtogroup root_plugin
/// @{

class TGeoDetectorElement;

/// Helper struct to convert TGeoShapes into Surface or Volume Bounds
struct TGeoSurfaceConverter {
  /// Convert a TGeoShape into cylinder surface components
  ///
  /// @param tgShape The TGeoShape
  /// @param rotation The rotation matrix as Double_t* from root
  /// @param translation The translation vector as Double_t* from root
  /// @param axes The axes definition
  /// @param scalor The unit scalor between TGeo and Acts
  ///
  /// @return tuple of DiscBounds, Transform, thickness
  static std::tuple<std::shared_ptr<const Acts::CylinderBounds>,
                    const Acts::Transform3, double>
  cylinderComponents(const TGeoShape& tgShape, const Double_t* rotation,
                     const Double_t* translation, TGeoAxes axes,
                     double scalor = 10.) noexcept(false);

  /// Convert a TGeoShape into disk surface components
  ///
  /// @param tgShape The TGeoShape
  /// @param rotation The rotation matrix as Double_t* from root
  /// @param translation The translation vector as Double_t* from root
  /// @param axes The axes definition
  /// @param scalor The unit scalor between TGeo and Acts
  ///
  /// @return tuple of DiscBounds, Transform, thickness
  static std::tuple<std::shared_ptr<const Acts::DiscBounds>,
                    const Acts::Transform3, double>
  discComponents(const TGeoShape& tgShape, const Double_t* rotation,
                 const Double_t* translation, TGeoAxes axes,
                 double scalor = 10.) noexcept(false);

  /// Convert a TGeoShape into plane surface components
  ///
  /// @param tgShape The TGeoShape
  /// @param rotation The rotation matrix as Double_t* from root
  /// @param translation The translation as a Double_t*
  /// @param axes The axes definition
  /// @param scalor The unit scalor between TGeo and Acts
  ///
  /// @return tuple of PlanarBounds, Transform, thickness
  static std::tuple<std::shared_ptr<const Acts::PlanarBounds>,
                    const Acts::Transform3, double>
  planeComponents(const TGeoShape& tgShape, const Double_t* rotation,
                  const Double_t* translation, TGeoAxes axes,
                  double scalor = 10.) noexcept(false);

  /// Convert a TGeoShape into line (straw) surface components
  ///
  /// Only full tubes are converted: the line runs along the tube axis and the
  /// bounds radius is the outer radius. A tube can describe a cylinder as
  /// well as a straw, so @ref toSurface never picks this conversion; use it
  /// explicitly, e.g. from a detector element factory.
  ///
  /// @param tgShape The TGeoShape
  /// @param rotation The rotation matrix as Double_t* from root
  /// @param translation The translation vector as Double_t* from root
  /// @param scalor The unit scalor between TGeo and Acts
  ///
  /// @return tuple of LineBounds, Transform, thickness, with null bounds if
  ///         the shape is not a full tube
  static std::tuple<std::shared_ptr<const Acts::LineBounds>,
                    const Acts::Transform3, double>
  lineComponents(const TGeoShape& tgShape, const Double_t* rotation,
                 const Double_t* translation,
                 double scalor = 10.) noexcept(false);

  /// Convert a TGeoShape to a Surface
  ///
  /// @param tgShape The TGeoShape
  /// @param tgMatrix The matrix representing the transform
  /// @param axes The axes definition
  /// @param scalor The unit scalor between TGeo and Acts
  ///
  /// @return shared pointer to a surface and the original thickness that
  /// has been condensed to the surface
  static std::tuple<std::shared_ptr<Acts::Surface>, double> toSurface(
      const TGeoShape& tgShape, const TGeoMatrix& tgMatrix, TGeoAxes axes,
      double scalor = 10.) noexcept(false);

  /// Extract the transform from a TGeoShape by trying cylinder, disc, then
  /// plane conversion.
  ///
  /// @param tgShape The TGeoShape
  /// @param tgMatrix The matrix representing the transform
  /// @param axes The axes definition
  /// @param scalor The unit scalor between TGeo and Acts
  /// @return The Acts transform
  /// @throws std::runtime_error if the shape cannot be converted
  static Acts::Transform3 transformFromShape(
      const TGeoShape& tgShape, const TGeoMatrix& tgMatrix, TGeoAxes axes,
      double scalor = 10.) noexcept(false);

  /// Convert a tube- or disc-like TGeoShape into a cylindrical volume
  ///
  /// Tube-like shapes (z half-length larger than the radial thickness, e.g. a
  /// support tube) become a cylinder shell, disc-like shapes (e.g. an
  /// endplate) an annular disc, both keeping the shape's own inner and outer
  /// radius.
  ///
  /// @param tgShape The TGeoShape
  /// @param tgMatrix The matrix representing the global transform
  /// @param scalor The unit scalor between TGeo and Acts
  /// @return The volume, or std::nullopt if the shape is neither tube- nor
  ///         disc-like
  static std::optional<Acts::Volume> cylinderVolume(
      const TGeoShape& tgShape, const TGeoMatrix& tgMatrix,
      double scalor = 10.) noexcept(false);

  /// Convert a TGeoVolume into a cylindrical volume around the z axis
  ///
  /// A volume with a shape of its own is converted like its shape, see the
  /// overload above. An assembly (e.g. a set of support rings) has no shape of
  /// its own: it becomes the cylindrical volume enclosing all its daughters,
  /// each converted the same way (nested assemblies included). The daughters
  /// have to lie on the z axis, because the enclosing volume is a cylinder
  /// around it.
  ///
  /// @param tgVolume The TGeoVolume
  /// @param tgMatrix The matrix representing the global transform of the volume
  /// @param scalor The unit scalor between TGeo and Acts
  /// @return The volume, or std::nullopt if the shape, or the shape of any
  ///         daughter of an assembly, is neither tube- nor disc-like, if a
  ///         daughter is not centred on and aligned with the z axis, or if an
  ///         assembly has no daughters
  static std::optional<Acts::Volume> cylinderVolume(
      const TGeoVolume& tgVolume, const TGeoMatrix& tgMatrix,
      double scalor = 10.) noexcept(false);

  /// Translate TGeo degree [0, 360) to radian
  /// * will correct to [-pi,pi)
  /// * it will return any multiple of 360.0 to 2pi
  /// @param deg The input in degree
  /// @return angle in radians
  static double toRadian(double deg) {
    double d = Acts::detail::wrap_periodic(deg, -180.0, 360.0);

    // If the angle was mapped to 0 from a non-0 multiple of 360, set it to 360
    if (constexpr double eps = 1e-6; std::abs(d) < eps && std::abs(deg) > eps) {
      d = 360.;
    }

    // Convert to rads
    return d * Acts::UnitConstants::degree;
  }
};

/// @}
}  // namespace ActsPlugins
