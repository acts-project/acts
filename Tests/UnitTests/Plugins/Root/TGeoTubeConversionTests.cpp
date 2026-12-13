// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Tolerance.hpp"
#include "Acts/Geometry/CylinderVolumeBounds.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Surfaces/CylinderBounds.hpp"
#include "Acts/Surfaces/LineBounds.hpp"
#include "Acts/Surfaces/RadialBounds.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Surfaces/SurfaceBounds.hpp"
#include "Acts/Visualization/GeometryView3D.hpp"
#include "Acts/Visualization/ObjVisualization3D.hpp"
#include "Acts/Visualization/ViewConfig.hpp"
#include "ActsPlugins/Root/TGeoDetectorElement.hpp"
#include "ActsPlugins/Root/TGeoSurfaceConverter.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <cmath>
#include <cstddef>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMatrix.h"
#include "TGeoMedium.h"
#include "TGeoTube.h"
#include "TGeoVolume.h"
#include "TView.h"

using namespace Acts;
using namespace ActsPlugins;

namespace ActsTests {

GeometryContext tgContext = GeometryContext::dangerouslyDefaultConstruct();

ViewConfig red{.color = {200, 0, 0}};
ViewConfig green{.color = {0, 200, 0}};
ViewConfig blue{.color = {0, 0, 200}};

std::vector<TGeoAxes> allowedAxes = {"XYZ", "XyZ", "xyZ", "xYZ",
                                     "YXZ", "yxZ", "yXZ", "YxZ"};

std::vector<TGeoAxes> notAllowedAxes = {"YZX", "ZXY", "ZYX"};

BOOST_AUTO_TEST_SUITE(RootSuite)

/// @brief Unit test to convert a TGeoTube into a CylinderSurface
///
/// * The TGeoTrd1 can only have (x/X)(y/Y) orientation
BOOST_AUTO_TEST_CASE(TGeoTube_to_CylinderSurface) {
  ObjVisualization3D objVis;

  double rmin = 10.;
  double rmax = 11;
  double hz = 40.;
  double phimin = -45.;
  double phimax = 45.;

  new TGeoManager("trd1", "poza9");
  TGeoMaterial *mat = new TGeoMaterial("Al", 26.98, 13, 2.7);
  TGeoMedium *med = new TGeoMedium("MED", 1, mat);
  TGeoVolume *top = gGeoManager->MakeBox("TOP", med, 100, 100, 100);
  gGeoManager->SetTopVolume(top);
  TGeoVolume *vol = gGeoManager->MakeTube("Tube", med, rmin, rmax, hz);
  TGeoVolume *vols =
      gGeoManager->MakeTubs("Tube", med, rmin, rmax, hz, phimin, phimax);
  gGeoManager->CloseGeometry();

  std::size_t icyl = 0;
  for (const auto &axes : allowedAxes) {
    auto [cylinder, thickness] = TGeoSurfaceConverter::toSurface(
        *vol->GetShape(), *gGeoIdentity, axes, 1);
    BOOST_REQUIRE_NE(cylinder, nullptr);
    BOOST_CHECK_EQUAL(cylinder->type(), Surface::Cylinder);
    CHECK_CLOSE_ABS(thickness, rmax - rmin, s_epsilon);

    auto bounds = dynamic_cast<const CylinderBounds *>(&(cylinder->bounds()));
    BOOST_REQUIRE_NE(bounds, nullptr);
    double bR = bounds->get(CylinderBounds::eR);
    double bhZ = bounds->get(CylinderBounds::eHalfLengthZ);

    CHECK_CLOSE_ABS(bR, 10.5, s_epsilon);
    CHECK_CLOSE_ABS(bhZ, hz, s_epsilon);

    auto transform = cylinder->localToGlobalTransform(tgContext);
    auto rotation = transform.rotation();

    // Check if the surface is the (negative) identity
    GeometryView3D::drawSurface(objVis, *cylinder, tgContext);
    const Vector3 center = cylinder->center(tgContext);
    GeometryView3D::drawArrowForward(
        objVis, center, center + 1.2 * bR * rotation.col(0), 4., 2.5, red);
    GeometryView3D::drawArrowForward(
        objVis, center, center + 1.2 * bR * rotation.col(1), 4., 2.5, green);
    GeometryView3D::drawArrowForward(
        objVis, center, center + 1.2 * bhZ * rotation.col(2), 4., 2.5, blue);
    objVis.write("TGeoConversion_TGeoTube_CylinderSurface_" +
                 std::to_string(icyl));
    objVis.clear();

    if (icyl < 2) {
      auto [cylinderSegment, cThickness] = TGeoSurfaceConverter::toSurface(
          *vols->GetShape(), *gGeoIdentity, axes, 1);
      BOOST_REQUIRE_NE(cylinderSegment, nullptr);
      BOOST_CHECK_EQUAL(cylinderSegment->type(), Surface::Cylinder);
      CHECK_CLOSE_ABS(cThickness, rmax - rmin, s_epsilon);

      auto boundsSegment =
          dynamic_cast<const CylinderBounds *>(&(cylinderSegment->bounds()));
      BOOST_REQUIRE_NE(boundsSegment, nullptr);
      bR = boundsSegment->get(CylinderBounds::eR);
      bhZ = boundsSegment->get(CylinderBounds::eHalfLengthZ);
      double hphi = boundsSegment->get(CylinderBounds::eHalfPhiSector);
      double mphi = boundsSegment->get(CylinderBounds::eAveragePhi);
      CHECK_CLOSE_ABS(bR, 10.5, s_epsilon);
      CHECK_CLOSE_ABS(bhZ, hz, s_epsilon);
      CHECK_CLOSE_ABS(hphi, std::numbers::pi / 4., s_epsilon);
      CHECK_CLOSE_ABS(mphi, 0., s_epsilon);
      GeometryView3D::drawSurface(objVis, *cylinderSegment, tgContext);
      GeometryView3D::drawArrowForward(
          objVis, center, center + 1.2 * bR * rotation.col(0), 4., 2.5, red);
      GeometryView3D::drawArrowForward(
          objVis, center, center + 1.2 * bR * rotation.col(1), 4., 2.5, green);
      GeometryView3D::drawArrowForward(
          objVis, center, center + 1.2 * bhZ * rotation.col(2), 4., 2.5, blue);
      objVis.write("TGeoConversion_TGeoTube_CylinderSegmentSurface_" +
                   std::to_string(icyl));
      objVis.clear();
    } else {
      BOOST_CHECK_THROW(TGeoSurfaceConverter::toSurface(*vols->GetShape(),
                                                        *gGeoIdentity, axes, 1),
                        std::invalid_argument);
    }
    ++icyl;
  }

  // Check exceptions for not allowed axis definition
  for (const auto &naxes : notAllowedAxes) {
    BOOST_CHECK_THROW(TGeoSurfaceConverter::toSurface(*vol->GetShape(),
                                                      *gGeoIdentity, naxes, 1),
                      std::invalid_argument);
  }
}

/// @brief Unit test to convert a TGeoTube into a DiscSurface
///
/// * The TGeoTrd1 can only have (x/X)(y/Y) orientation
BOOST_AUTO_TEST_CASE(TGeoTube_to_DiscSurface) {
  ObjVisualization3D objVis;

  double rmin = 5.;
  double rmax = 25;
  double hz = 2.;
  double phimin = -45.;
  double phimax = 45.;

  new TGeoManager("trd1", "poza9");
  TGeoMaterial *mat = new TGeoMaterial("Al", 26.98, 13, 2.7);
  TGeoMedium *med = new TGeoMedium("MED", 1, mat);
  TGeoVolume *top = gGeoManager->MakeBox("TOP", med, 100, 100, 100);
  gGeoManager->SetTopVolume(top);
  TGeoVolume *vol = gGeoManager->MakeTube("Tube", med, rmin, rmax, hz);
  vol->SetLineWidth(2);
  TGeoVolume *vols =
      gGeoManager->MakeTubs("Tube", med, rmin, rmax, hz, phimin, phimax);
  gGeoManager->CloseGeometry();

  std::size_t idisc = 0;
  for (const auto &axes : allowedAxes) {
    auto [disc, thickness] = TGeoSurfaceConverter::toSurface(
        *vol->GetShape(), *gGeoIdentity, axes, 1);
    BOOST_REQUIRE_NE(disc, nullptr);
    BOOST_CHECK_EQUAL(disc->type(), Surface::Disc);
    CHECK_CLOSE_ABS(thickness, 2 * hz, s_epsilon);

    auto bounds = dynamic_cast<const RadialBounds *>(&(disc->bounds()));
    BOOST_REQUIRE_NE(bounds, nullptr);
    double bminr = bounds->get(RadialBounds::eMinR);
    double bmaxr = bounds->get(RadialBounds::eMaxR);

    CHECK_CLOSE_ABS(bminr, rmin, s_epsilon);
    CHECK_CLOSE_ABS(bmaxr, rmax, s_epsilon);

    // Check if the surface is the (negative) identity
    GeometryView3D::drawSurface(objVis, *disc, tgContext);
    const Vector3 center = disc->center(tgContext);
    GeometryView3D::drawArrowForward(
        objVis, center, center + 1.2 * rmax * Vector3::UnitX(), 4., 2.5, red);
    GeometryView3D::drawArrowForward(
        objVis, center, center + 1.2 * rmax * Vector3::UnitY(), 4., 2.5, green);
    GeometryView3D::drawArrowForward(
        objVis, center, center + 1.2 * hz * Vector3::UnitZ(), 4., 2.5, blue);
    objVis.write("TGeoConversion_TGeoTube_DiscSurface_" +
                 std::to_string(idisc));
    objVis.clear();

    if (idisc < 2) {
      auto [discSegment, dThickness] = TGeoSurfaceConverter::toSurface(
          *vols->GetShape(), *gGeoIdentity, axes, 1);
      BOOST_REQUIRE_NE(discSegment, nullptr);
      BOOST_CHECK_EQUAL(discSegment->type(), Surface::Disc);
      CHECK_CLOSE_ABS(dThickness, 2 * hz, s_epsilon);

      auto boundsSegment =
          dynamic_cast<const RadialBounds *>(&(discSegment->bounds()));
      BOOST_REQUIRE_NE(boundsSegment, nullptr);
      bminr = boundsSegment->get(RadialBounds::eMinR);
      bmaxr = boundsSegment->get(RadialBounds::eMaxR);
      double hphi = boundsSegment->get(RadialBounds::eHalfPhiSector);
      double mphi = boundsSegment->get(RadialBounds::eAveragePhi);
      CHECK_CLOSE_ABS(bminr, rmin, s_epsilon);
      CHECK_CLOSE_ABS(bmaxr, rmax, s_epsilon);
      CHECK_CLOSE_ABS(hphi, std::numbers::pi / 4., s_epsilon);
      CHECK_CLOSE_ABS(mphi, 0., s_epsilon);
      GeometryView3D::drawSurface(objVis, *discSegment, tgContext);
      GeometryView3D::drawArrowForward(objVis, center,
                                       center + 1.2 * bmaxr * Vector3::UnitX(),
                                       4., 2.5, red);
      GeometryView3D::drawArrowForward(objVis, center,
                                       center + 1.2 * bmaxr * Vector3::UnitY(),
                                       4., 2.5, green);
      GeometryView3D::drawArrowForward(
          objVis, center, center + 1.2 * hz * Vector3::UnitZ(), 4., 2.5, blue);
      objVis.write("TGeoConversion_TGeoTube_DiscSegmentSurface_" +
                   std::to_string(idisc));
      objVis.clear();

    } else {
      BOOST_CHECK_THROW(TGeoSurfaceConverter::toSurface(*vols->GetShape(),
                                                        *gGeoIdentity, axes, 1),
                        std::invalid_argument);
    }
    ++idisc;
  }

  // Check exceptions for not allowed axis definition
  for (const auto &naxes : notAllowedAxes) {
    BOOST_CHECK_THROW(TGeoSurfaceConverter::toSurface(*vol->GetShape(),
                                                      *gGeoIdentity, naxes, 1),
                      std::invalid_argument);
  }
}

/// @brief Unit test to convert a TGeoTube into a StrawSurface
///
/// * Only full tubes are converted, the line follows the tube axis
BOOST_AUTO_TEST_CASE(TGeoTube_to_StrawSurface) {
  double rmin = 0.98;
  double rmax = 1.;
  double hz = 200.;

  new TGeoManager("straw", "straw");
  TGeoMaterial *mat = new TGeoMaterial("Al", 26.98, 13, 2.7);
  TGeoMedium *med = new TGeoMedium("MED", 1, mat);
  TGeoVolume *top = gGeoManager->MakeBox("TOP", med, 300, 300, 300);
  gGeoManager->SetTopVolume(top);
  TGeoVolume *vol = gGeoManager->MakeTube("Straw", med, rmin, rmax, hz);
  TGeoVolume *vols =
      gGeoManager->MakeTubs("StrawSeg", med, rmin, rmax, hz, 45., -45.);
  TGeoVolume *box = gGeoManager->MakeBox("Box", med, 1., 1., 1.);
  // A stereo straw: axis in the x-y plane, tilted by 5 degrees from x
  auto *rotation = new TGeoRotation("stereo");
  rotation->SetAngles(95., 90., 0.);
  auto *placement = new TGeoCombiTrans(1., 2., 3., rotation);
  top->AddNode(vol, 1, placement);
  gGeoManager->CloseGeometry();

  const double scalor = 10.;
  auto [bounds, transform, thickness] = TGeoSurfaceConverter::lineComponents(
      *vol->GetShape(), placement->GetRotationMatrix(),
      placement->GetTranslation(), scalor);
  BOOST_REQUIRE_NE(bounds, nullptr);
  CHECK_CLOSE_ABS(bounds->get(LineBounds::eR), scalor * rmax, s_epsilon);
  CHECK_CLOSE_ABS(bounds->get(LineBounds::eHalfLengthZ), scalor * hz,
                  s_epsilon);
  CHECK_CLOSE_ABS(thickness, scalor * (rmax - rmin), 1e-9);
  CHECK_CLOSE_ABS(transform.translation(), Vector3(10., 20., 30.), s_epsilon);

  // The line direction is the tube axis in the global frame
  const Double_t localAxis[3] = {0., 0., 1.};
  Double_t globalAxis[3];
  placement->LocalToMasterVect(localAxis, globalAxis);
  CHECK_CLOSE_ABS(transform.rotation().col(2),
                  Vector3(globalAxis[0], globalAxis[1], globalAxis[2]),
                  s_epsilon);
  CHECK_CLOSE_ABS(std::abs(transform.rotation().col(2).x()),
                  std::cos(5. * std::numbers::pi / 180.), s_epsilon);

  // Tube segments and other shapes are not lines
  BOOST_CHECK_EQUAL(std::get<0>(TGeoSurfaceConverter::lineComponents(
                        *vols->GetShape(), placement->GetRotationMatrix(),
                        placement->GetTranslation(), scalor)),
                    nullptr);
  BOOST_CHECK_EQUAL(std::get<0>(TGeoSurfaceConverter::lineComponents(
                        *box->GetShape(), placement->GetRotationMatrix(),
                        placement->GetTranslation(), scalor)),
                    nullptr);

  // A detector element built from the components carries a straw surface
  const TGeoNode *node = top->GetNode(0);
  TGeoDetectorElement element(42, *node, transform, bounds, thickness);
  BOOST_CHECK_EQUAL(element.surface().type(), Surface::Straw);
  BOOST_CHECK_EQUAL(element.surface().surfacePlacement(), &element);
  CHECK_CLOSE_ABS(element.thickness(), scalor * (rmax - rmin), 1e-9);
  CHECK_CLOSE_ABS(element.surface().center(tgContext), Vector3(10., 20., 30.),
                  s_epsilon);
}

/// A tube segment crossing 180 degrees keeps its own phi sector, not the
/// complementary one, for the cylinder and the disc case and in the volume.
/// TGeo stores the segment from 45 to -45 degrees as 45 to 315 degrees, i.e.
/// 270 degrees around 180 degrees.
BOOST_AUTO_TEST_CASE(TGeoTubeSeg_PhiSector) {
  new TGeoManager("phiSector", "tube segments crossing 180 degrees");
  TGeoMaterial *mat = new TGeoMaterial("Al", 26.98, 13, 2.7);
  TGeoMedium *med = new TGeoMedium("MED", 1, mat);
  TGeoVolume *top = gGeoManager->MakeBox("TOP", med, 100, 100, 100);
  gGeoManager->SetTopVolume(top);
  TGeoVolume *cylinder =
      gGeoManager->MakeTubs("Cylinder", med, 20., 21., 50., 45., -45.);
  TGeoVolume *disc = gGeoManager->MakeTubs("Disc", med, 5., 25., 1., 45., -45.);
  gGeoManager->CloseGeometry();

  auto [cylinderSurface, cylinderThickness] = TGeoSurfaceConverter::toSurface(
      *cylinder->GetShape(), *gGeoIdentity, "XYZ", 1);
  BOOST_REQUIRE_NE(cylinderSurface, nullptr);
  auto cylinderBounds =
      dynamic_cast<const CylinderBounds *>(&(cylinderSurface->bounds()));
  BOOST_REQUIRE_NE(cylinderBounds, nullptr);
  CHECK_CLOSE_ABS(cylinderBounds->get(CylinderBounds::eHalfPhiSector),
                  3. * std::numbers::pi / 4., s_epsilon);
  CHECK_CLOSE_ABS(std::abs(cylinderBounds->get(CylinderBounds::eAveragePhi)),
                  std::numbers::pi, s_epsilon);

  auto [discSurface, discThickness] = TGeoSurfaceConverter::toSurface(
      *disc->GetShape(), *gGeoIdentity, "XYZ", 1);
  BOOST_REQUIRE_NE(discSurface, nullptr);
  auto discBounds =
      dynamic_cast<const RadialBounds *>(&(discSurface->bounds()));
  BOOST_REQUIRE_NE(discBounds, nullptr);
  CHECK_CLOSE_ABS(discBounds->get(RadialBounds::eHalfPhiSector),
                  3. * std::numbers::pi / 4., s_epsilon);
  CHECK_CLOSE_ABS(std::abs(discBounds->get(RadialBounds::eAveragePhi)),
                  std::numbers::pi, s_epsilon);

  // The volumes keep the phi sector as well
  for (const TGeoVolume *tgVolume : {cylinder, disc}) {
    BOOST_TEST_CONTEXT(tgVolume->GetName()) {
      auto volume = TGeoSurfaceConverter::cylinderVolume(*tgVolume->GetShape(),
                                                         *gGeoIdentity, 1);
      BOOST_REQUIRE(volume.has_value());
      const auto *bounds =
          dynamic_cast<const CylinderVolumeBounds *>(&volume->volumeBounds());
      BOOST_REQUIRE_NE(bounds, nullptr);
      CHECK_CLOSE_ABS(bounds->get(CylinderVolumeBounds::eHalfPhiSector),
                      3. * std::numbers::pi / 4., s_epsilon);
      CHECK_CLOSE_ABS(std::abs(bounds->get(CylinderVolumeBounds::eAveragePhi)),
                      std::numbers::pi, s_epsilon);
    }
  }
}

/// A tube segment spanning a full turn with a shifted phi range (here from
/// 180 to 540 degrees) is converted like a full tube, for the cylinder and
/// the disc case, and a full-turn segment is a straw like a full tube.
BOOST_AUTO_TEST_CASE(TGeoTubeSeg_FullTurn) {
  new TGeoManager("fullTurn", "full turn tube segments");
  TGeoMaterial *mat = new TGeoMaterial("Al", 26.98, 13, 2.7);
  TGeoMedium *med = new TGeoMedium("MED", 1, mat);
  TGeoVolume *top = gGeoManager->MakeBox("TOP", med, 100, 100, 100);
  gGeoManager->SetTopVolume(top);
  TGeoVolume *cylinder =
      gGeoManager->MakeTubs("Cylinder", med, 20., 21., 50., 180., 540.);
  TGeoVolume *disc =
      gGeoManager->MakeTubs("Disc", med, 5., 25., 1., 180., 540.);
  TGeoVolume *straw =
      gGeoManager->MakeTubs("Straw", med, 0., 0.1, 50., 0., 360.);
  gGeoManager->CloseGeometry();

  auto [cylinderSurface, cylinderThickness] = TGeoSurfaceConverter::toSurface(
      *cylinder->GetShape(), *gGeoIdentity, "XYZ", 1);
  BOOST_REQUIRE_NE(cylinderSurface, nullptr);
  BOOST_CHECK_EQUAL(cylinderSurface->type(), Surface::Cylinder);
  auto cylinderBounds =
      dynamic_cast<const CylinderBounds *>(&(cylinderSurface->bounds()));
  BOOST_REQUIRE_NE(cylinderBounds, nullptr);
  CHECK_CLOSE_ABS(cylinderBounds->get(CylinderBounds::eHalfPhiSector),
                  std::numbers::pi, s_epsilon);

  auto [discSurface, discThickness] = TGeoSurfaceConverter::toSurface(
      *disc->GetShape(), *gGeoIdentity, "XYZ", 1);
  BOOST_REQUIRE_NE(discSurface, nullptr);
  BOOST_CHECK_EQUAL(discSurface->type(), Surface::Disc);
  auto discBounds =
      dynamic_cast<const RadialBounds *>(&(discSurface->bounds()));
  BOOST_REQUIRE_NE(discBounds, nullptr);
  CHECK_CLOSE_ABS(discBounds->get(RadialBounds::eHalfPhiSector),
                  std::numbers::pi, s_epsilon);

  auto [lineBounds, lineTransform, lineThickness] =
      TGeoSurfaceConverter::lineComponents(*straw->GetShape(),
                                           gGeoIdentity->GetRotationMatrix(),
                                           gGeoIdentity->GetTranslation(), 1.);
  BOOST_REQUIRE_NE(lineBounds, nullptr);
  CHECK_CLOSE_ABS(lineBounds->get(LineBounds::eR), 0.1, s_epsilon);
  CHECK_CLOSE_ABS(lineBounds->get(LineBounds::eHalfLengthZ), 50., s_epsilon);
}

/// A cut tube can have sloped end faces, so it is neither a cylinder, a disc
/// nor a straw.
BOOST_AUTO_TEST_CASE(TGeoCtub_NotConverted) {
  new TGeoManager("ctub", "cut tubes");
  const double s = std::sin(10. * std::numbers::pi / 180.);
  const double c = std::cos(10. * std::numbers::pi / 180.);
  TGeoCtub cylinder(20., 21., 50., 0., 360., 0., -s, -c, 0., s, c);
  TGeoCtub disc(5., 25., 1., 0., 360., 0., -s, -c, 0., s, c);
  TGeoCtub straw(0., 0.1, 50., 0., 360., 0., -s, -c, 0., s, c);
  const Double_t *rotation = gGeoIdentity->GetRotationMatrix();
  const Double_t *translation = gGeoIdentity->GetTranslation();
  BOOST_CHECK_EQUAL(std::get<0>(TGeoSurfaceConverter::cylinderComponents(
                        cylinder, rotation, translation, "XYZ", 1.)),
                    nullptr);
  BOOST_CHECK_EQUAL(std::get<0>(TGeoSurfaceConverter::discComponents(
                        disc, rotation, translation, "XYZ", 1.)),
                    nullptr);
  BOOST_CHECK_EQUAL(std::get<0>(TGeoSurfaceConverter::lineComponents(
                        straw, rotation, translation, 1.)),
                    nullptr);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
