// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Surfaces/LineBounds.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsPlugins/DD4hep/BlueprintBuilder.hpp"
#include "ActsPlugins/DD4hep/DD4hepDetectorElement.hpp"
#include "ActsPlugins/Root/TGeoAxes.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <DD4hep/DetElement.h>
#include <DD4hep/Detector.h>

#include "DD4hep/DetFactoryHelper.h"
#include "XML/Utilities.h"
#include "XMLFragments.hpp"

using namespace Acts;
using namespace ActsPlugins;

auto tContext = GeometryContext::dangerouslyDefaultConstruct();

const char* cylinder_xml =
    R""""(
    <detectors>
        <detector id="1" name="Cylinder" type="Cylinder">
            <type_flags type="DetType_TRACKER"/>
            <tubs name="Cylinder" rmin="10*cm" rmax="11*cm" dz="100*cm" material="Vacuum" sensitive="true"/>
        </detector>
    </detectors>
)"""";

const char* sectoral_cylinder_xml =
    R""""(
    <detectors>
        <detector id="1" name="SectoralCylinder" type="Cylinder">
            <type_flags type="DetType_TRACKER"/>
            <tubs name="Cylinder" rmin="10*cm" rmax="11*cm" dz="100*cm" phimin="0.1*rad" phimax="0.8*rad" material="Vacuum" sensitive="true"/>
        </detector>
    </detectors>
)"""";

const char* disc_xml =
    R""""(
    <detectors>
        <detector id="1" name="Disc" type="Disc">
            <type_flags type="DetType_TRACKER"/>
            <tubs name="Disc" rmin="10*cm" rmax="90*cm" dz="1*cm" material="Vacuum" sensitive="true"/>
        </detector>
    </detectors>
)"""";

const char* sectoral_disc_xml =
    R""""(
    <detectors>
        <detector id="1" name="SectoralDisc" type="Disc">
            <type_flags type="DetType_TRACKER"/>
            <tubs name="Disc" rmin="10*cm" rmax="90*cm" dz="1*cm" phimin="0.*rad" phimax="1.5*rad" material="Vacuum" sensitive="true"/>
        </detector>
    </detectors>
)"""";

const char* rectangle_xml =
    R""""(
    <detectors>
        <detector id="1" name="Rectangle" type="Rectangle">
            <type_flags type="DetType_TRACKER"/>
            <box name="Rectangle" dx="10*cm" dy="90*cm" dz="0.1*cm" cx="1.*cm" cy="2.*cm" cz="3.*cm" material="Vacuum" sensitive="true"/>
        </detector>
    </detectors>
)"""";

const char* trapezoid_xml =
    R""""(
    <detectors>
        <detector id="1" name="Trapezoid" type="Trapezoid">
            <type_flags type="DetType_TRACKER"/>
            <trap name="Trapezoid" x1="10*cm" x2="20*cm" dy="30*cm" dz="0.1*cm" cx="2.*cm" cy="3.*cm" cz="4.*cm" material="Vacuum" sensitive="true"/>
        </detector>
    </detectors>
)"""";

namespace ActsTests {

BOOST_AUTO_TEST_SUITE(DD4hepSuite)

BOOST_AUTO_TEST_CASE(DD4hepPluginDetectorElementCylinder) {
  std::ofstream cxml;
  cxml.open("Cylinder.xml");
  cxml << head_xml;
  cxml << cylinder_xml;
  cxml << end_xml;
  cxml.close();

  auto lcdd = &(dd4hep::Detector::getInstance());
  lcdd->fromCompact("Cylinder.xml");
  lcdd->volumeManager();
  lcdd->apply("DD4hepVolumeManager", 0, nullptr);

  auto world = lcdd->world();

  std::shared_ptr<ActsPlugins::DD4hepDetectorElement> cylindricalElement =
      nullptr;
  for (const auto& [chn, child] : world.children()) {
    cylindricalElement = std::make_shared<ActsPlugins::DD4hepDetectorElement>(
        child, TGeoAxes{"XYZ"}, 10.);
  }

  BOOST_REQUIRE_NE(cylindricalElement, nullptr);

  const auto& surface = cylindricalElement->surface();
  BOOST_CHECK_EQUAL(surface.type(), Surface::SurfaceType::Cylinder);
  BOOST_CHECK(surface.localToGlobalTransform(tContext).isApprox(
      Transform3::Identity()));
  auto boundValues = surface.bounds().values();
  CHECK_CLOSE_ABS(boundValues[0u], 105., 1e-10);
  CHECK_CLOSE_ABS(boundValues[1u], 1000., 1e-10);
  lcdd->destroyInstance();
}

BOOST_AUTO_TEST_CASE(DD4hepPluginDetectorElementSectoralCylinder) {
  std::ofstream cxml;
  cxml.open("SectoralCylinder.xml");
  cxml << head_xml;
  cxml << sectoral_cylinder_xml;
  cxml << end_xml;
  cxml.close();

  auto lcdd = &(dd4hep::Detector::getInstance());
  lcdd->fromCompact("SectoralCylinder.xml");
  lcdd->volumeManager();
  lcdd->apply("DD4hepVolumeManager", 0, nullptr);

  auto world = lcdd->world();

  std::shared_ptr<ActsPlugins::DD4hepDetectorElement> cylindricalElement =
      nullptr;
  for (const auto& [chn, child] : world.children()) {
    cylindricalElement = std::make_shared<ActsPlugins::DD4hepDetectorElement>(
        child, TGeoAxes{"XYZ"}, 10.);
  }

  BOOST_REQUIRE_NE(cylindricalElement, nullptr);

  const auto& surface = cylindricalElement->surface();
  BOOST_CHECK_EQUAL(surface.type(), Surface::SurfaceType::Cylinder);
  BOOST_CHECK(surface.localToGlobalTransform(tContext).isApprox(
      Transform3::Identity()));
  auto boundValues = surface.bounds().values();
  CHECK_CLOSE_ABS(boundValues[0u], 105., 1e-10);
  CHECK_CLOSE_ABS(boundValues[1u], 1000., 1e-10);
  CHECK_CLOSE_ABS(boundValues[2u], 0.35, 1e-10);
  CHECK_CLOSE_ABS(boundValues[3u], 0.45, 1e-10);
  lcdd->destroyInstance();
}

BOOST_AUTO_TEST_CASE(DD4hepPluginDetectorElementDisc) {
  std::ofstream cxml;
  cxml.open("Disc.xml");
  cxml << head_xml;
  cxml << disc_xml;
  cxml << end_xml;
  cxml.close();

  auto lcdd = &(dd4hep::Detector::getInstance());
  lcdd->fromCompact("Disc.xml");
  lcdd->volumeManager();
  lcdd->apply("DD4hepVolumeManager", 0, nullptr);

  auto world = lcdd->world();

  std::shared_ptr<ActsPlugins::DD4hepDetectorElement> discElement = nullptr;
  for (const auto& [chn, child] : world.children()) {
    discElement = std::make_shared<ActsPlugins::DD4hepDetectorElement>(
        child, TGeoAxes{"XYZ"}, 10.);
  }

  BOOST_REQUIRE_NE(discElement, nullptr);

  const auto& surface = discElement->surface();
  BOOST_CHECK_EQUAL(surface.type(), Surface::SurfaceType::Disc);
  BOOST_CHECK(surface.localToGlobalTransform(tContext).isApprox(
      Transform3::Identity()));
  auto boundValues = surface.bounds().values();
  CHECK_CLOSE_ABS(boundValues[0u], 100., 1e-10);
  CHECK_CLOSE_ABS(boundValues[1u], 900., 1e-10);
  lcdd->destroyInstance();
}

BOOST_AUTO_TEST_CASE(DD4hepPluginDetectorElementSectoralDisc) {
  std::ofstream cxml;
  cxml.open("SectoralDisc.xml");
  cxml << head_xml;
  cxml << sectoral_disc_xml;
  cxml << end_xml;
  cxml.close();

  auto lcdd = &(dd4hep::Detector::getInstance());
  lcdd->fromCompact("SectoralDisc.xml");
  lcdd->volumeManager();
  lcdd->apply("DD4hepVolumeManager", 0, nullptr);

  auto world = lcdd->world();

  std::shared_ptr<ActsPlugins::DD4hepDetectorElement> discElement = nullptr;
  for (const auto& [chn, child] : world.children()) {
    discElement = std::make_shared<ActsPlugins::DD4hepDetectorElement>(
        child, TGeoAxes{"XYZ"}, 10.);
  }

  BOOST_REQUIRE_NE(discElement, nullptr);

  const auto& surface = discElement->surface();
  BOOST_CHECK_EQUAL(surface.type(), Surface::SurfaceType::Disc);
  BOOST_CHECK(surface.localToGlobalTransform(tContext).isApprox(
      Transform3::Identity()));
  auto boundValues = surface.bounds().values();

  CHECK_CLOSE_ABS(boundValues[0u], 100., 1e-10);
  CHECK_CLOSE_ABS(boundValues[1u], 900., 1e-10);
  CHECK_CLOSE_ABS(boundValues[2u], 0.75, 1e-10);
  CHECK_CLOSE_ABS(boundValues[3u], 0.75, 1e-10);
  lcdd->destroyInstance();
}

BOOST_AUTO_TEST_CASE(DD4hepPluginDetectorElementRectangle) {
  std::ofstream cxml;
  cxml.open("Rectangle.xml");
  cxml << head_xml;
  cxml << rectangle_xml;
  cxml << end_xml;
  cxml.close();

  auto lcdd = &(dd4hep::Detector::getInstance());
  lcdd->fromCompact("Rectangle.xml");
  lcdd->volumeManager();
  lcdd->apply("DD4hepVolumeManager", 0, nullptr);

  auto world = lcdd->world();

  std::shared_ptr<ActsPlugins::DD4hepDetectorElement> rectangleElement =
      nullptr;
  for (const auto& [chn, child] : world.children()) {
    rectangleElement = std::make_shared<ActsPlugins::DD4hepDetectorElement>(
        child, TGeoAxes{"XYZ"}, 10.);
  }

  BOOST_REQUIRE_NE(rectangleElement, nullptr);

  Surface& surface = rectangleElement->surface();
  surface.assignGeometryId(GeometryIdentifier().withVolume(1).withLayer(2));
  BOOST_CHECK_EQUAL(surface.type(), Surface::SurfaceType::Plane);

  auto sTransform = surface.localToGlobalTransform(tContext);
  BOOST_CHECK(sTransform.translation().isApprox(Vector3(10., 20., 30.)));

  const auto& sBounds = surface.bounds();
  BOOST_CHECK_EQUAL(sBounds.type(), SurfaceBounds::BoundsType::eRectangle);

  auto boundValues = sBounds.values();

  CHECK_CLOSE_ABS(boundValues[0u], -50., 1e-10);
  CHECK_CLOSE_ABS(boundValues[1u], -450., 1e-10);
  CHECK_CLOSE_ABS(boundValues[2u], 50, 1e-10);
  CHECK_CLOSE_ABS(boundValues[3u], 450, 1e-10);

  // memory cleanup
  lcdd->destroyInstance();
}

BOOST_AUTO_TEST_CASE(DD4hepPluginDetectorElementTrapezoid) {
  std::ofstream cxml;
  cxml.open("Trapezoid.xml");
  cxml << head_xml;
  cxml << trapezoid_xml;
  cxml << end_xml;
  cxml.close();

  auto lcdd = &(dd4hep::Detector::getInstance());
  lcdd->fromCompact("Trapezoid.xml");
  lcdd->volumeManager();
  lcdd->apply("DD4hepVolumeManager", 0, nullptr);

  auto world = lcdd->world();

  std::shared_ptr<ActsPlugins::DD4hepDetectorElement> trapezoidElement =
      nullptr;
  for (const auto& [chn, child] : world.children()) {
    trapezoidElement = std::make_shared<ActsPlugins::DD4hepDetectorElement>(
        child, TGeoAxes("xZy"), 10.);
  }

  BOOST_REQUIRE_NE(trapezoidElement, nullptr);

  const auto& surface = trapezoidElement->surface();
  BOOST_CHECK_EQUAL(surface.type(), Surface::SurfaceType::Plane);

  auto sTransform = surface.localToGlobalTransform(tContext);
  BOOST_CHECK(sTransform.translation().isApprox(Vector3(20., 30., 40.)));

  const auto& sBounds = surface.bounds();
  BOOST_CHECK_EQUAL(sBounds.type(), SurfaceBounds::BoundsType::eTrapezoid);

  auto boundValues = sBounds.values();
  CHECK_CLOSE_ABS(boundValues[0u], 100., 1e-10);
  CHECK_CLOSE_ABS(boundValues[1u], 200., 1e-10);
  CHECK_CLOSE_ABS(boundValues[2u], 150, 1e-10);

  lcdd->destroyInstance();
}

BOOST_AUTO_TEST_CASE(DD4hepPluginDetectorElementStraw) {
  std::ofstream cxml;
  cxml.open("StrawCell.xml");
  cxml << head_xml;
  cxml << cylinder_xml;
  cxml << end_xml;
  cxml.close();

  auto lcdd = &(dd4hep::Detector::getInstance());
  lcdd->fromCompact("StrawCell.xml");
  lcdd->volumeManager();
  lcdd->apply("DD4hepVolumeManager", 0, nullptr);

  // The cylinder plays the drift cell, the line surface its sense wire: a
  // stereo wire at x = 105 mm, tilted by 0.1 rad around the x axis
  const auto cell = lcdd->world().child("Cylinder");
  Transform3 wireTransform = Transform3::Identity();
  wireTransform.pretranslate(Vector3(105., 0., 0.));
  wireTransform.rotate(AngleAxis3(0.1, Vector3::UnitX()));
  auto wireBounds = std::make_shared<const LineBounds>(5., 1000.);

  auto strawElement = std::make_shared<ActsPlugins::DD4hepDetectorElement>(
      cell, wireTransform, wireBounds);

  // The identifier and the source element come from the cell, the surface from
  // the given transform and bounds
  BOOST_CHECK_EQUAL(
      strawElement->identifier(),
      static_cast<TGeoDetectorElement::Identifier>(cell.volumeID()));
  BOOST_CHECK(strawElement->sourceElement() == cell);

  const auto& surface = strawElement->surface();
  BOOST_CHECK_EQUAL(surface.type(), Surface::SurfaceType::Straw);
  BOOST_CHECK(surface.localToGlobalTransform(tContext).isApprox(wireTransform));
  BOOST_CHECK_EQUAL(surface.bounds().type(), SurfaceBounds::BoundsType::eLine);
  auto boundValues = surface.bounds().values();
  CHECK_CLOSE_ABS(boundValues[0u], 5., 1e-10);
  CHECK_CLOSE_ABS(boundValues[1u], 1000., 1e-10);

  lcdd->destroyInstance();
}

BOOST_AUTO_TEST_CASE(DD4hepPluginWarnNonSensitiveSensors) {
  // Warnings of makeSurfaces for the rectangle, made sensitive or not
  auto warnings = [](bool sensitive) {
    std::ofstream cxml("PassiveRectangle.xml");
    cxml << head_xml << rectangle_xml << end_xml;
    cxml.close();

    auto lcdd = &(dd4hep::Detector::getInstance());
    lcdd->fromCompact("PassiveRectangle.xml");
    lcdd->volumeManager();
    lcdd->apply("DD4hepVolumeManager", 0, nullptr);

    const auto rectangle = lcdd->world().child("Rectangle");
    if (sensitive) {
      dd4hep::SensitiveDetector sd("RectangleSD", "tracker");
      lcdd->addSensitiveDetector(sd);
      rectangle.volume().setSensitiveDetector(sd);
    }

    std::ostringstream log;
    auto logger = getDefaultLogger("DD4hepBackend", Logging::WARNING, &log);
    using ActsPlugins::DD4hep::DD4hepBackend;
    DD4hepBackend backend{
        {.dd4hepDetector = lcdd, .lengthScale = 10., .gctx = tContext},
        *logger};
    {
      Logging::ScopedFailureThreshold threshold{Logging::Level::FATAL};
      backend.makeSurfaces(std::vector{rectangle},
                           DD4hepBackend::LayerSpec{.axes = TGeoAxes{"XYZ"},
                                                    .layerAxes = std::nullopt,
                                                    .layerName = std::nullopt});
    }

    lcdd->destroyInstance();
    return log.str();
  };

  BOOST_CHECK(warnings(false).find(
                  "1 of 1 sensor elements are not sensitive volumes") !=
              std::string::npos);
  BOOST_CHECK(warnings(true).empty());
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
