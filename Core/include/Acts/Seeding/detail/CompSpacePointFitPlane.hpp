// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Utilities/detail/Line3DWithPartialDerivatives.hpp"

#include <utility>

namespace Acts::Experimental::detail {

/// A line fitted in one projection (bending or non-bending) of a set of
/// composite space points: the plane <p, eY - tan(theta) eZ> = y0 through the
/// line and the sensors, in the frame (eY, eZ) of the reference sensor. The
/// sensors only measure across themselves, so the fit determines this plane
/// and not a line.
struct FitPlane {
  /// Parameters of a line, indexed by Line3DWithPartialDerivatives::ParIndex
  using LinePars_t =
      Acts::detail::Line3DWithPartialDerivatives<double>::ParamVector;

  /// Direction to the next sensor of the reference sensor (the measured
  /// direction)
  Vector3 eY{Vector3::UnitY()};
  /// Plane normal of the reference sensor
  Vector3 eZ{Vector3::UnitZ()};
  /// Intercept of the line along eY at z' = 0
  double y0{0.};
  /// Angle of the line in the frame (eY, eZ)
  double theta{0.};
  /// Uncertainty on the intercept
  double dY0{0.};
  /// Uncertainty on the angle
  double dTheta{0.};
  /// Covariance between the intercept and the angle
  double covY0Theta{0.};
  
  /// The line of the plane perpendicular to the sensors, oriented with
  /// sin(theta) >= 0 along eY, through its point at z = 0 of the common frame.
  /// @param fit: The fitted plane
  /// @return The line position and direction
  static std::pair<Vector3, Vector3> 
    makeLine(const FitPlane& fit);
  /// The line of the plane on which the coordinate it does not measure is zero
  /// (x = 0 if eY leans to y, y = 0 otherwise).
  /// @param fit: The fitted plane
  /// @return The (intercept, slope) and their covariance
  static std::pair<Vector2, SquareMatrix<2>> 
    makeLine2D(const FitPlane& fit);
  /// The line where two fit planes cross, e.g. the fits in the bending and in
  /// the non-bending projection, or a fit and an imposed plane: exact for any
  /// orientation of the sensors. The two planes must not contain a common
  /// direction in the x-y plane.
  /// @param a: First plane
  /// @param b: Second plane
  /// @return The line parameters and their covariance
  static std::pair<LinePars_t, SquareMatrix<4>>
    intersect(const FitPlane& a, const FitPlane& b);

};





}  // namespace Acts::Experimental::detail
