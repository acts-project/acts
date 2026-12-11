// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsPlugins/Root/TGeoSurfaceConverter.hpp"

#include "Acts/Definitions/Tolerance.hpp"
#include "Acts/Geometry/CylinderVolumeBounds.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Surfaces/AnnulusBounds.hpp"
#include "Acts/Surfaces/ConvexPolygonBounds.hpp"
#include "Acts/Surfaces/CylinderBounds.hpp"
#include "Acts/Surfaces/CylinderSurface.hpp"
#include "Acts/Surfaces/DiscBounds.hpp"
#include "Acts/Surfaces/DiscSurface.hpp"
#include "Acts/Surfaces/LineBounds.hpp"
#include "Acts/Surfaces/PlaneSurface.hpp"
#include "Acts/Surfaces/RadialBounds.hpp"
#include "Acts/Surfaces/RectangleBounds.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Surfaces/TrapezoidBounds.hpp"
#include "Acts/Utilities/Helpers.hpp"
#include "Acts/Utilities/detail/periodic.hpp"
#include "ActsPlugins/Root/TGeoPrimitivesHelper.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/predicate.hpp>

#include "RtypesCore.h"
#include "TGeoArb8.h"
#include "TGeoBBox.h"
#include "TGeoBoolNode.h"
#include "TGeoCompositeShape.h"
#include "TGeoMatrix.h"
#include "TGeoNode.h"
#include "TGeoShape.h"
#include "TGeoTrd1.h"
#include "TGeoTrd2.h"
#include "TGeoTube.h"
#include "TGeoVolume.h"

using namespace Acts;

namespace {

/// Whether a TGeo tube segment spans a full turn. TGeo keeps phi2 > phi1, so
/// this is checked on the raw angles, before they are wrapped.
bool isFullTurn(const TGeoTubeSeg& tubeSeg) {
  return tubeSeg.GetPhi2() - tubeSeg.GetPhi1() >= 360. - 1e-9;
}

/// Half opening angle and centre of a TGeo tube segment in radian. TGeo runs
/// counter-clockwise from phi1 to phi2 > phi1, so both follow from the raw
/// angles. Wrapping them first would give the complementary sector for
/// segments that cross 180 degrees.
std::pair<double, double> phiSector(const TGeoTubeSeg& tubeSeg) {
  const double phi1 = tubeSeg.GetPhi1() * std::numbers::pi / 180.;
  const double phi2 = tubeSeg.GetPhi2() * std::numbers::pi / 180.;
  return {0.5 * (phi2 - phi1), Acts::detail::radian_sym(0.5 * (phi1 + phi2))};
}

/// Whether a TGeo shape is a cut tube. Its end faces can be sloped, which is
/// not supported.
bool isCutTube(const TGeoShape& shape) {
  return dynamic_cast<const TGeoCtub*>(&shape) != nullptr;
}

}  // namespace

std::tuple<std::shared_ptr<const CylinderBounds>, const Transform3, double>
ActsPlugins::TGeoSurfaceConverter::cylinderComponents(
    const TGeoShape& tgShape, const Double_t* rotation,
    const Double_t* translation, ActsPlugins::TGeoAxes axes,
    double scalor) noexcept(false) {
  auto a = axes.value();
  std::shared_ptr<const CylinderBounds> bounds = nullptr;
  Transform3 transform = Transform3::Identity();
  double thickness = 0.;

  // Check if it's a tube (segment), but not a cut tube
  auto tube = dynamic_cast<const TGeoTube*>(&tgShape);
  if (tube != nullptr && !isCutTube(tgShape)) {
    if (!boost::istarts_with(a, "XY") && !boost::istarts_with(a, "YX")) {
      throw std::invalid_argument(
          "TGeoShape -> CylinderSurface (full): can only be converted with "
          "'(x/X)(y/Y)(*)' or '(y/Y)(x/X)(*) axes.");
    }

    // The sign of the axes
    int xs = std::islower(a[0]) != 0 ? -1 : 1;
    int ys = std::islower(a[1]) != 0 ? -1 : 1;

    // Create translation and rotation
    Vector3 t(scalor * translation[0], scalor * translation[1],
              scalor * translation[2]);
    bool flipxy = !boost::istarts_with(a, "X");
    Vector3 ax = flipxy ? xs * Vector3(rotation[1], rotation[4], rotation[7])
                        : xs * Vector3(rotation[0], rotation[3], rotation[6]);
    Vector3 ay = flipxy ? ys * Vector3(rotation[0], rotation[3], rotation[6])
                        : ys * Vector3(rotation[1], rotation[4], rotation[7]);
    Vector3 az = ax.cross(ay);

    double minR = tube->GetRmin() * scalor;
    double maxR = tube->GetRmax() * scalor;
    double deltaR = maxR - minR;
    double medR = 0.5 * (minR + maxR);
    double halfZ = tube->GetDz() * scalor;
    if (halfZ > deltaR) {
      transform = TGeoPrimitivesHelper::makeTransform(ax, ay, az, t);
      double halfPhi = std::numbers::pi;
      double avgPhi = 0.;
      // Check if it's a segment; one spanning a full turn (e.g. from 180 to
      // 540 degrees) is a full tube, its wrapped ends would coincide
      auto tubeSeg = dynamic_cast<const TGeoTubeSeg*>(tube);
      if (tubeSeg != nullptr && !isFullTurn(*tubeSeg)) {
        if (!boost::starts_with(a, "X")) {
          throw std::invalid_argument(
              "TGeoShape -> CylinderSurface (sectorial): can only be "
              "converted "
              "with "
              "'(X)(y/Y)(*)' axes.");
        }
        std::tie(halfPhi, avgPhi) = phiSector(*tubeSeg);
      }
      bounds = std::make_shared<CylinderBounds>(medR, halfZ, halfPhi, avgPhi);
      thickness = deltaR;
    }
  }
  return {bounds, transform, thickness};
}

std::tuple<std::shared_ptr<const DiscBounds>, const Transform3, double>
ActsPlugins::TGeoSurfaceConverter::discComponents(
    const TGeoShape& tgShape, const Double_t* rotation,
    const Double_t* translation, ActsPlugins::TGeoAxes axes,
    double scalor) noexcept(false) {
  auto a = axes.value();
  using Line2D = Eigen::Hyperplane<double, 2>;
  std::shared_ptr<const DiscBounds> bounds = nullptr;
  Transform3 transform = Transform3::Identity();

  double thickness = 0.;
  // Special test for composite shape of silicon
  auto compShape = dynamic_cast<const TGeoCompositeShape*>(&tgShape);
  if (compShape != nullptr) {
    if (!boost::istarts_with(a, "XY")) {
      throw std::invalid_argument(
          "TGeoShape -> DiscSurface (Annulus): can only be converted with "
          "'(x/X)(y/Y)(*)' "
          "axes");
    }

    // Create translation and rotation
    Vector3 t(scalor * translation[0], scalor * translation[1],
              scalor * translation[2]);
    Vector3 ax(rotation[0], rotation[3], rotation[6]);
    Vector3 ay(rotation[1], rotation[4], rotation[7]);
    Vector3 az(rotation[2], rotation[5], rotation[8]);

    transform = TGeoPrimitivesHelper::makeTransform(ax, ay, az, t);

    auto interNode = dynamic_cast<TGeoIntersection*>(compShape->GetBoolNode());
    if (interNode != nullptr) {
      auto baseTube = dynamic_cast<TGeoTubeSeg*>(interNode->GetLeftShape());
      if (baseTube != nullptr) {
        double rMin = baseTube->GetRmin() * scalor;
        double rMax = baseTube->GetRmax() * scalor;
        auto maskShape = dynamic_cast<TGeoArb8*>(interNode->GetRightShape());
        if (maskShape != nullptr) {
          auto maskTransform = interNode->GetRightMatrix();
          // Get the only vertices
          const Double_t* polyVrt = maskShape->GetVertices();
          // Apply the whole transformation stored for the
          // polyhedron, since there is a translation and
          // also a side flip that needs to be applied.
          // @TODO check that 3rd coordinate is not altered by
          // the transformation ?
          std::vector<Vector2> vertices;
          for (unsigned int v = 0; v < 8; v += 2) {
            std::array<double, 3> local{polyVrt[v + 0], polyVrt[v + 1], 0.};
            std::array<double, 3> global{};
            maskTransform->LocalToMaster(local.data(), global.data());
            Vector2 vtx = Vector2(global[0] * scalor, global[1] * scalor);
            vertices.push_back(vtx);
          }

          std::vector<std::pair<Vector2, Vector2>> boundLines;
          for (std::size_t i = 0; i < vertices.size(); ++i) {
            Vector2 va = vertices.at(i);
            Vector2 vb = vertices.at((i + 1) % vertices.size());
            Vector2 ab = vb - va;
            double phi = VectorHelpers::phi(ab);

            if (std::abs(phi) > 3 * std::numbers::pi / 4. ||
                std::abs(phi) < std::numbers::pi / 4.) {
              if (va.norm() < vb.norm()) {
                boundLines.push_back(std::make_pair(va, vb));
              } else {
                boundLines.push_back(std::make_pair(vb, va));
              }
            }
          }

          if (boundLines.size() != 2) {
            throw std::logic_error(
                "Input DiscPoly bounds type does not have sensible edges.");
          }

          Line2D lA =
              Line2D::Through(boundLines[0].first, boundLines[0].second);
          Line2D lB =
              Line2D::Through(boundLines[1].first, boundLines[1].second);
          Vector2 ix = lA.intersection(lB);

          const Eigen::Translation3d originTranslation(ix.x(), ix.y(), 0.);
          const Vector2 originShift = -ix;

          // Update transform by prepending the origin shift translation
          transform = transform * originTranslation;
          // Transform phi line point to new origin and get phi
          double phi1 =
              VectorHelpers::phi(boundLines[0].second - boundLines[0].first);
          double phi2 =
              VectorHelpers::phi(boundLines[1].second - boundLines[1].first);
          double phiMax = std::max(phi1, phi2);
          double phiMin = std::min(phi1, phi2);
          double phiShift = 0.;

          // Create the bounds
          auto annulusBounds = std::make_shared<const AnnulusBounds>(
              rMin, rMax, phiMin, phiMax, originShift, phiShift);

          thickness = maskShape->GetDZ() * scalor;
          bounds = annulusBounds;
        }
      }
    }
  } else {
    // Check if it's a tube, but not a cut tube
    auto tube = dynamic_cast<const TGeoTube*>(&tgShape);
    if (tube != nullptr && !isCutTube(tgShape)) {
      if (!boost::istarts_with(a, "XY") && !boost::istarts_with(a, "YX")) {
        throw std::invalid_argument(
            "TGeoShape -> DiscSurface: can only be converted with "
            "'(x/X)(y/Y)(*)' or '(y/Y)(x/X)(*) axes.");
      }

      // The sign of the axes
      int xs = std::islower(a[0]) != 0 ? -1 : 1;
      int ys = std::islower(a[1]) != 0 ? -1 : 1;

      // Create translation and rotation
      Vector3 t(scalor * translation[0], scalor * translation[1],
                scalor * translation[2]);
      Vector3 ax = xs * Vector3(rotation[0], rotation[3], rotation[6]);
      Vector3 ay = ys * Vector3(rotation[1], rotation[4], rotation[7]);
      Vector3 az = ax.cross(ay);
      transform = TGeoPrimitivesHelper::makeTransform(ax, ay, az, t);

      double minR = tube->GetRmin() * scalor;
      double maxR = tube->GetRmax() * scalor;
      double halfZ = tube->GetDz() * scalor;
      double halfPhi = std::numbers::pi;
      double avgPhi = 0.;
      // Check if it's a segment; one spanning a full turn (e.g. from 180 to
      // 540 degrees) is a full tube, its wrapped ends would coincide
      auto tubeSeg = dynamic_cast<const TGeoTubeSeg*>(tube);
      if (tubeSeg != nullptr && !isFullTurn(*tubeSeg)) {
        if (!boost::starts_with(a, "X")) {
          throw std::invalid_argument(
              "TGeoShape -> CylinderSurface (sectorial): can only be "
              "converted "
              "with "
              "'(X)(y/Y)(*)' axes.");
        }
        std::tie(halfPhi, avgPhi) = phiSector(*tubeSeg);
      }
      bounds = std::make_shared<RadialBounds>(minR, maxR, halfPhi, avgPhi);
      thickness = 2 * halfZ;
    }
  }
  return {bounds, transform, thickness};
}

std::tuple<std::shared_ptr<const LineBounds>, const Transform3, double>
ActsPlugins::TGeoSurfaceConverter::lineComponents(
    const TGeoShape& tgShape, const Double_t* rotation,
    const Double_t* translation, double scalor) noexcept(false) {
  auto tube = dynamic_cast<const TGeoTube*>(&tgShape);
  // A straw is a full tube; segments are not converted, unless they span a
  // full turn, nor are cut tubes
  const auto* tubeSeg = dynamic_cast<const TGeoTubeSeg*>(tube);
  if (tube == nullptr || (tubeSeg != nullptr && !isFullTurn(*tubeSeg)) ||
      isCutTube(tgShape)) {
    return {nullptr, Transform3::Identity(), 0.};
  }

  // The line surface keeps the local frame of the tube: z along its axis
  Vector3 t(scalor * translation[0], scalor * translation[1],
            scalor * translation[2]);
  Vector3 ax(rotation[0], rotation[3], rotation[6]);
  Vector3 ay(rotation[1], rotation[4], rotation[7]);
  Vector3 az = ax.cross(ay);

  double minR = tube->GetRmin() * scalor;
  double maxR = tube->GetRmax() * scalor;
  double halfZ = tube->GetDz() * scalor;
  return {std::make_shared<LineBounds>(maxR, halfZ),
          TGeoPrimitivesHelper::makeTransform(ax, ay, az, t), maxR - minR};
}

std::tuple<std::shared_ptr<const PlanarBounds>, const Transform3, double>
ActsPlugins::TGeoSurfaceConverter::planeComponents(
    const TGeoShape& tgShape, const Double_t* rotation,
    const Double_t* translation, TGeoAxes axes, double scalor) noexcept(false) {
  auto a = axes.value();
  // Create translation and rotation
  Vector3 t(scalor * translation[0], scalor * translation[1],
            scalor * translation[2]);
  Vector3 ax(rotation[0], rotation[3], rotation[6]);
  Vector3 ay(rotation[1], rotation[4], rotation[7]);
  Vector3 az(rotation[2], rotation[5], rotation[8]);

  std::shared_ptr<const PlanarBounds> bounds = nullptr;

  // Check if it's a box - always true, hence last ressort
  auto box = dynamic_cast<const TGeoBBox*>(&tgShape);

  // Check if it's a trapezoid2
  auto trapezoid1 = dynamic_cast<const TGeoTrd1*>(&tgShape);
  if ((trapezoid1 != nullptr) && !boost::istarts_with(a, "XZ") &&
      !boost::istarts_with(a, "XY") && !boost::istarts_with(a, "YX")) {
    throw std::invalid_argument(
        "TGeoTrd1 -> PlaneSurface: can only be converted with '(x/X)(z/Z)(*)', "
        "'(x/X)(y/Y)(*)' or '(y/Y)(x/X)(*)' axes");
  }

  // Check if it's a trapezoid2
  auto trapezoid2 = dynamic_cast<const TGeoTrd2*>(&tgShape);
  if (trapezoid2 != nullptr) {
    if (!boost::istarts_with(a, "X") &&
        std::abs(trapezoid2->GetDx1() - trapezoid2->GetDx2()) > s_epsilon) {
      throw std::invalid_argument(
          "TGeoTrd2 -> PlaneSurface: dx1 must be be equal to dx2 if not taken "
          "as trapezoidal side.");
    } else if (!boost::istarts_with(a, "Y") &&
               std::abs(trapezoid2->GetDy1() - trapezoid2->GetDy2()) >
                   s_epsilon) {
      throw std::invalid_argument(
          "TGeoTrd2 -> PlaneSurface: dy1 must be be equal to dy2 if not taken "
          "as trapezoidal side.");
    }
    // Not allowed
    if (boost::istarts_with(a, "XY") || boost::istarts_with(a, "YX")) {
      throw std::invalid_argument(
          "TGeoTrd2 -> PlaneSurface: only works with (x/X)(z/Z) and "
          "(y/Y)(z/Z).");
    }
  }

  // Check if it's a Arb8
  auto polygon8c = dynamic_cast<const TGeoArb8*>(&tgShape);
  TGeoArb8* polygon8 = nullptr;
  if (polygon8c != nullptr) {
    // Needed otherwise you can access GetVertices
    polygon8 = const_cast<TGeoArb8*>(polygon8c);
  }

  if ((polygon8c != nullptr) &&
      !(boost::istarts_with(a, "XY") || boost::istarts_with(a, "YX"))) {
    throw std::invalid_argument(
        "TGeoArb8 -> PlaneSurface: dz must be normal component of Surface.");
  }

  // The thickness will be filled
  double thickness = 0.;

  // The sign of the axes
  int xs = std::islower(a[0]) != 0 ? -1 : 1;
  int ys = std::islower(a[1]) != 0 ? -1 : 1;

  // Set up the columns : only cyclic iterations are allowed
  Vector3 cx = xs * ax;
  Vector3 cy = ys * ay;
  if (boost::istarts_with(a, "XY")) {
    if (trapezoid1 != nullptr) {
      // Tapered along the normal: the mid-plane section is a rectangle
      bounds = std::make_shared<const RectangleBounds>(
          scalor * 0.5 * (trapezoid1->GetDx1() + trapezoid1->GetDx2()),
          scalor * trapezoid1->GetDy());
      thickness = 2 * scalor * trapezoid1->GetDz();
    } else if (trapezoid2 != nullptr) {
      double dx1 = (ys < 0) ? trapezoid1->GetDx2() : trapezoid1->GetDx1();
      double dx2 = (ys < 0) ? trapezoid1->GetDx1() : trapezoid1->GetDx2();
      bounds = std::make_shared<const TrapezoidBounds>(
          scalor * dx1, scalor * dx2, scalor * trapezoid2->GetDy1());
      thickness = 2 * scalor * trapezoid2->GetDz();
    } else if (polygon8 != nullptr) {
      Double_t* tgverts = polygon8->GetVertices();
      std::vector<Vector2> pVertices;
      for (unsigned int ivtx = 0; ivtx < 4; ++ivtx) {
        pVertices.push_back(Vector2(scalor * xs * tgverts[ivtx * 2],
                                    scalor * ys * tgverts[ivtx * 2 + 1]));
      }
      bounds = std::make_shared<ConvexPolygonBounds<4>>(pVertices);
      thickness = 2 * scalor * polygon8->GetDz();
    } else if (box != nullptr) {
      bounds = std::make_shared<const RectangleBounds>(scalor * box->GetDX(),
                                                       scalor * box->GetDY());
      thickness = 2 * scalor * box->GetDZ();
    }
  } else if (boost::istarts_with(a, "YZ")) {
    cx = xs * ay;
    cy = ys * az;
    if (trapezoid1 != nullptr) {
      throw std::invalid_argument(
          "TGeoTrd1 can only be converted with '(x/X)(z/Z)(y/Y)' axes");
    } else if (trapezoid2 != nullptr) {
      double dx1 = (ys < 0) ? trapezoid2->GetDy2() : trapezoid2->GetDy1();
      double dx2 = (ys < 0) ? trapezoid2->GetDy1() : trapezoid2->GetDy2();
      bounds = std::make_shared<const TrapezoidBounds>(
          scalor * dx1, scalor * dx2, scalor * trapezoid2->GetDz());
      thickness = 2 * scalor * trapezoid2->GetDx1();
    } else if (box != nullptr) {
      bounds = std::make_shared<const RectangleBounds>(scalor * box->GetDY(),
                                                       scalor * box->GetDZ());
      thickness = 2 * scalor * box->GetDX();
    }
  } else if (boost::istarts_with(a, "ZX")) {
    cx = xs * az;
    cy = ys * ax;
    if (box != nullptr) {
      bounds = std::make_shared<const RectangleBounds>(scalor * box->GetDZ(),
                                                       scalor * box->GetDX());
      thickness = 2 * scalor * box->GetDY();
    }
  } else if (boost::istarts_with(a, "XZ")) {
    cx = xs * ax;
    cy = ys * az;
    if (trapezoid1 != nullptr) {
      double dx1 = (ys < 0) ? trapezoid1->GetDx2() : trapezoid1->GetDx1();
      double dx2 = (ys < 0) ? trapezoid1->GetDx1() : trapezoid1->GetDx2();
      bounds = std::make_shared<const TrapezoidBounds>(
          scalor * dx1, scalor * dx2, scalor * trapezoid1->GetDz());
      thickness = 2 * scalor * trapezoid1->GetDy();
    } else if (trapezoid2 != nullptr) {
      double dx1 = (ys < 0) ? trapezoid2->GetDx2() : trapezoid2->GetDx1();
      double dx2 = (ys < 0) ? trapezoid2->GetDx1() : trapezoid2->GetDx2();
      bounds = std::make_shared<const TrapezoidBounds>(
          scalor * dx1, scalor * dx2, scalor * trapezoid2->GetDz());
      thickness = 2 * scalor * trapezoid2->GetDy1();
    } else if (box != nullptr) {
      bounds = std::make_shared<const RectangleBounds>(scalor * box->GetDX(),
                                                       scalor * box->GetDZ());
      thickness = 2 * scalor * box->GetDY();
    }
  } else if (boost::istarts_with(a, "YX")) {
    cx = xs * ay;
    cy = ys * ax;
    if (trapezoid1 != nullptr) {
      // Tapered along the normal: the mid-plane section is a rectangle
      bounds = std::make_shared<const RectangleBounds>(
          scalor * trapezoid1->GetDy(),
          scalor * 0.5 * (trapezoid1->GetDx1() + trapezoid1->GetDx2()));
      thickness = 2 * scalor * trapezoid1->GetDz();
    } else if (trapezoid2 != nullptr) {
      double dx1 = (ys < 0) ? trapezoid2->GetDy2() : trapezoid2->GetDy1();
      double dx2 = (ys < 0) ? trapezoid2->GetDy1() : trapezoid2->GetDy2();
      bounds = std::make_shared<const TrapezoidBounds>(
          scalor * dx1, scalor * dx2, scalor * trapezoid2->GetDx1());
      thickness = 2 * scalor * trapezoid2->GetDz();
    } else if (polygon8 != nullptr) {
      const Double_t* tgverts = polygon8->GetVertices();
      std::vector<Vector2> pVertices;
      for (unsigned int ivtx = 0; ivtx < 4; ++ivtx) {
        pVertices.push_back(Vector2(scalor * xs * tgverts[ivtx * 2 + 1],
                                    scalor * ys * tgverts[ivtx * 2]));
      }
      bounds = std::make_shared<ConvexPolygonBounds<4>>(pVertices);
      thickness = 2 * scalor * polygon8->GetDz();
    } else if (box != nullptr) {
      bounds = std::make_shared<const RectangleBounds>(scalor * box->GetDY(),
                                                       scalor * box->GetDX());
      thickness = 2 * scalor * box->GetDZ();
    }
  } else if (boost::istarts_with(a, "ZY")) {
    cx = xs * az;
    cy = ys * ay;
    if (box != nullptr) {
      bounds = std::make_shared<const RectangleBounds>(scalor * box->GetDZ(),
                                                       scalor * box->GetDY());
      thickness = 2 * scalor * box->GetDX();
    }
  } else {
    throw std::invalid_argument(
        "TGeoConverter: axes definition must be permutation of "
        "'(x/X)(y/Y)(z/Z)'");
  }

  // Create the normal vector & the transform
  auto cz = cx.cross(cy);
  auto transform = TGeoPrimitivesHelper::makeTransform(cx, cy, cz, t);

  return {bounds, transform, thickness};
}

std::tuple<std::shared_ptr<Surface>, double>
ActsPlugins::TGeoSurfaceConverter::toSurface(const TGeoShape& tgShape,
                                             const TGeoMatrix& tgMatrix,
                                             TGeoAxes axes,
                                             double scalor) noexcept(false) {
  // Get the placement and orientation in respect to its mother
  const Double_t* rotation = tgMatrix.GetRotationMatrix();
  const Double_t* translation = tgMatrix.GetTranslation();

  auto [cBounds, cTransform, cThickness] =
      cylinderComponents(tgShape, rotation, translation, axes, scalor);
  if (cBounds != nullptr) {
    return {Surface::makeShared<CylinderSurface>(cTransform, cBounds),
            cThickness};
  }

  auto [dBounds, dTransform, dThickness] =
      discComponents(tgShape, rotation, translation, axes, scalor);
  if (dBounds != nullptr) {
    return {Surface::makeShared<DiscSurface>(dTransform, dBounds), dThickness};
  }

  auto [pBounds, pTransform, pThickness] =
      planeComponents(tgShape, rotation, translation, axes, scalor);
  if (pBounds != nullptr) {
    return {Surface::makeShared<PlaneSurface>(pTransform, pBounds), pThickness};
  }

  return {nullptr, 0.};
}

Acts::Transform3 ActsPlugins::TGeoSurfaceConverter::transformFromShape(
    const TGeoShape& tgShape, const TGeoMatrix& tgMatrix, TGeoAxes axes,
    double scalor) noexcept(false) {
  const Double_t* rotation = tgMatrix.GetRotationMatrix();
  const Double_t* translation = tgMatrix.GetTranslation();

  auto [cBounds, cTransform, cThickness] =
      cylinderComponents(tgShape, rotation, translation, axes, scalor);
  if (cBounds != nullptr) {
    return cTransform;
  }

  auto [dBounds, dTransform, dThickness] =
      discComponents(tgShape, rotation, translation, axes, scalor);
  if (dBounds != nullptr) {
    return dTransform;
  }

  auto [pBounds, pTransform, pThickness] =
      planeComponents(tgShape, rotation, translation, axes, scalor);
  if (pBounds != nullptr) {
    return pTransform;
  }

  throw std::runtime_error(
      "Could not extract transform from TGeoShape of type " +
      std::string(tgShape.ClassName()));
}

std::optional<Acts::Volume> ActsPlugins::TGeoSurfaceConverter::cylinderVolume(
    const TGeoShape& tgShape, const TGeoMatrix& tgMatrix,
    double scalor) noexcept(false) {
  const Double_t* rotation = tgMatrix.GetRotationMatrix();
  const Double_t* translation = tgMatrix.GetTranslation();

  // Try a tube-shaped conversion first: cylinderComponents only succeeds
  // when the shape's z half-length exceeds its radial thickness (i.e.
  // actual tube-like shapes, e.g. a support tube), and returns null bounds
  // otherwise -- no exception, so falling through to the disc case below is
  // safe.
  auto [cylBounds, cylTransform, cylThickness] =
      cylinderComponents(tgShape, rotation, translation, "XYZ", scalor);
  if (cylBounds != nullptr) {
    const double medR = cylBounds->get(Acts::CylinderBounds::eR);
    return Acts::Volume(
        cylTransform, std::make_shared<Acts::CylinderVolumeBounds>(
                          medR - cylThickness / 2.0, medR + cylThickness / 2.0,
                          cylBounds->get(Acts::CylinderBounds::eHalfLengthZ),
                          cylBounds->get(Acts::CylinderBounds::eHalfPhiSector),
                          cylBounds->get(Acts::CylinderBounds::eAveragePhi)));
  }

  // Not tube-shaped -- try the opposite aspect ratio (radial extent larger
  // than z half-length, e.g. an endplate) via discComponents, which has no
  // such aspect-ratio restriction.
  auto [discBounds, discTransform, discThickness] =
      discComponents(tgShape, rotation, translation, "XYZ", scalor);
  if (discBounds == nullptr) {
    return std::nullopt;
  }
  // Keep the phi sector of a disc segment, other disc bounds (annuli) are
  // enclosed in a full disc
  double halfPhi = std::numbers::pi;
  double avgPhi = 0.;
  if (const auto* radialBounds =
          dynamic_cast<const Acts::RadialBounds*>(discBounds.get());
      radialBounds != nullptr) {
    halfPhi = radialBounds->get(Acts::RadialBounds::eHalfPhiSector);
    avgPhi = radialBounds->get(Acts::RadialBounds::eAveragePhi);
  }
  return Acts::Volume(discTransform,
                      std::make_shared<Acts::CylinderVolumeBounds>(
                          discBounds->rMin(), discBounds->rMax(),
                          discThickness / 2.0, halfPhi, avgPhi));
}

std::optional<Acts::Volume>
ActsPlugins::TGeoSurfaceConverter::enclosingCylinderVolume(
    const TGeoVolume& tgAssembly, const TGeoMatrix& tgMatrix,
    double scalor) noexcept(false) {
  if (!tgAssembly.IsAssembly()) {
    throw std::invalid_argument("enclosingCylinderVolume: TGeoVolume '" +
                                std::string(tgAssembly.GetName()) +
                                "' is not an assembly");
  }
  if (tgAssembly.GetNdaughters() == 0) {
    return std::nullopt;
  }

  // The daughter volumes only carry their nominal placement
  const auto gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  // The daughters have to lie on a common axis parallel to z, which is given
  // by the x/y position of the first daughter
  std::optional<Acts::Vector2> axis;
  double rMin = std::numeric_limits<double>::max();
  double rMax = 0.;
  double zMin = std::numeric_limits<double>::max();
  double zMax = std::numeric_limits<double>::lowest();
  for (int i = 0; i < tgAssembly.GetNdaughters(); ++i) {
    const TGeoNode* daughter = tgAssembly.GetNode(i);
    const TGeoVolume& daughterVolume = *daughter->GetVolume();
    TGeoHMatrix daughterMatrix(tgMatrix);
    daughterMatrix.Multiply(daughter->GetMatrix());
    const auto volume =
        daughterVolume.IsAssembly()
            ? enclosingCylinderVolume(daughterVolume, daughterMatrix, scalor)
            : cylinderVolume(*daughterVolume.GetShape(), daughterMatrix,
                             scalor);
    if (!volume.has_value()) {
      return std::nullopt;
    }
    const Acts::Transform3& transform = volume->localToGlobalTransform(gctx);
    const Acts::Vector3 center = transform.translation();
    if (!axis.has_value()) {
      axis = center.head<2>();
    }
    const bool onAxis =
        (center.head<2>() - *axis).norm() <= Acts::s_onSurfaceTolerance;
    const auto* bounds = dynamic_cast<const Acts::CylinderVolumeBounds*>(
        &volume->volumeBounds());
    if (!onAxis || bounds == nullptr) {
      return std::nullopt;
    }
    const double halfZ = bounds->get(Acts::CylinderVolumeBounds::eHalfLengthZ);
    // A tilt by theta moves the end faces by halfZ * sin(theta) and the rim by
    // rMax * sin(theta).
    const double sinTilt = transform.rotation().col(2).head<2>().norm();
    if (std::max(halfZ, bounds->get(Acts::CylinderVolumeBounds::eMaxR)) *
            sinTilt >
        Acts::s_onSurfaceTolerance) {
      return std::nullopt;
    }
    rMin = std::min(rMin, bounds->get(Acts::CylinderVolumeBounds::eMinR));
    rMax = std::max(rMax, bounds->get(Acts::CylinderVolumeBounds::eMaxR));
    zMin = std::min(zMin, center.z() - halfZ);
    zMax = std::max(zMax, center.z() + halfZ);
  }
  return Acts::Volume(Acts::Transform3(Acts::Translation3(axis->x(), axis->y(),
                                                          0.5 * (zMin + zMax))),
                      std::make_shared<Acts::CylinderVolumeBounds>(
                          rMin, rMax, 0.5 * (zMax - zMin)));
}
