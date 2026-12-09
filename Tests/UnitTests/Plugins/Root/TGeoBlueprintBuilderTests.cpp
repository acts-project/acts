// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Geometry/BlueprintOptions.hpp"
#include "Acts/Geometry/CylinderVolumeBounds.hpp"
#include "Acts/Geometry/Extent.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/StaticBlueprintNode.hpp"
#include "Acts/Geometry/Volume.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsPlugins/Root/BlueprintBuilder.hpp"
#include "ActsPlugins/Root/TGeoSurfaceConverter.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>

#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMatrix.h"
#include "TGeoMedium.h"
#include "TGeoVolume.h"

using namespace Acts;
using namespace ActsPlugins;

namespace ActsTests {

static_assert(detail::HasPassiveVolume<TGeoBlueprintBuilderBackend>);

namespace {

/// Builds a small TGeo world (in cm) with a support tube, an endplate disc,
/// a box, an assembly of two support rings, an assembly of two pipes on a
/// common axis off the z axis, an assembly of two pipes on different axes,
/// two assemblies with a slightly tilted disc or tube, and a rotated tube
/// segment on its own and in an assembly.
void buildPassiveGeometry() {
  new TGeoManager("passive", "passive elements");
  auto* mat = new TGeoMaterial("Al", 26.98, 13, 2.7);
  auto* med = new TGeoMedium("MED", 1, mat);
  TGeoVolume* top = gGeoManager->MakeBox("World", med, 500., 500., 500.);
  gGeoManager->SetTopVolume(top);

  // Tube-like: radial thickness 0.4 cm, z half-length 100 cm.
  TGeoVolume* tube = gGeoManager->MakeTube("SupportTube", med, 20., 20.4, 100.);
  top->AddNode(tube, 1);

  // Disc-like: radial extent 10 cm, z half-length 0.5 cm, shifted to z=150 cm.
  TGeoVolume* disc = gGeoManager->MakeTube("Endplate", med, 5., 15., 0.5);
  top->AddNode(disc, 1, new TGeoTranslation(0., 0., 150.));

  // Neither tube- nor disc-like.
  TGeoVolume* box = gGeoManager->MakeBox("Box", med, 1., 1., 1.);
  top->AddNode(box, 1);

  // Assembly of two support rings at z = -250 and -150 cm, nested in a
  // second assembly to check that the placements are combined.
  TGeoVolume* ring = gGeoManager->MakeTube("Ring", med, 30., 30.5, 1.);
  auto* rings = new TGeoVolumeAssembly("Rings");
  rings->AddNode(ring, 1, new TGeoTranslation(0., 0., -50.));
  rings->AddNode(ring, 2, new TGeoTranslation(0., 0., 50.));
  auto* ringHolder = new TGeoVolumeAssembly("RingHolder");
  ringHolder->AddNode(rings, 1);
  top->AddNode(ringHolder, 1, new TGeoTranslation(0., 0., -200.));

  // Assembly of two pipes on a common axis at x = 10 cm, off the z axis.
  TGeoVolume* pipe = gGeoManager->MakeTube("Pipe", med, 0., 0.5, 20.);
  auto* offAxis = new TGeoVolumeAssembly("OffAxis");
  offAxis->AddNode(pipe, 1, new TGeoTranslation(10., 0., -30.));
  offAxis->AddNode(pipe, 2, new TGeoTranslation(10., 0., 30.));
  top->AddNode(offAxis, 1, new TGeoTranslation(0., 0., 300.));

  // Assembly of two pipes on different axes.
  auto* misaligned = new TGeoVolumeAssembly("Misaligned");
  misaligned->AddNode(pipe, 1);
  misaligned->AddNode(pipe, 2, new TGeoTranslation(10., 0., 0.));
  top->AddNode(misaligned, 1, new TGeoTranslation(0., 0., 400.));

  // Assemblies with a slightly tilted daughter. A flat, wide disc tilted by
  // 0.001 degree: its faces move by only 2e-5 mm, but its rim by 7e-3 mm. A
  // long, thin tube tilted by 0.0005 degree: its rim moves by only 9e-5 mm,
  // but its ends by 4e-3 mm.
  TGeoVolume* tiltedDisc =
      gGeoManager->MakeTube("TiltedDisc", med, 10., 40.5, 0.1);
  auto* discTilt = new TGeoRotation("DiscTilt");
  discTilt->RotateX(0.001);
  auto* flatTilted = new TGeoVolumeAssembly("FlatTilted");
  flatTilted->AddNode(tiltedDisc, 1, new TGeoCombiTrans(0., 0., 0., discTilt));
  top->AddNode(flatTilted, 1, new TGeoTranslation(0., 0., -400.));

  TGeoVolume* tiltedTube =
      gGeoManager->MakeTube("TiltedTube", med, 0.9, 1., 50.);
  auto* tubeTilt = new TGeoRotation("TubeTilt");
  tubeTilt->RotateX(0.0005);
  auto* longTilted = new TGeoVolumeAssembly("LongTilted");
  longTilted->AddNode(tiltedTube, 1, new TGeoCombiTrans(0., 0., 0., tubeTilt));
  top->AddNode(longTilted, 1, new TGeoTranslation(0., 0., -600.));

  // Tube segment of 270 degrees around 180 degrees (TGeo stores 45 to -45 as
  // 45 to 315 degrees), rotated by 90 degrees around z. On its own it keeps
  // its phi sector, in an assembly it is enclosed in a full cylinder.
  TGeoVolume* shell =
      gGeoManager->MakeTubs("Shell", med, 40., 40.5, 50., 45., -45.);
  auto* shellRotation = new TGeoRotation("ShellRotation");
  shellRotation->RotateZ(90.);
  top->AddNode(shell, 1, new TGeoCombiTrans(0., 0., 0., shellRotation));
  auto* shellHolder = new TGeoVolumeAssembly("ShellHolder");
  shellHolder->AddNode(shell, 1, new TGeoCombiTrans(0., 0., 0., shellRotation));
  top->AddNode(shellHolder, 1, new TGeoTranslation(0., 0., 200.));

  gGeoManager->CloseGeometry();
}

}  // namespace

BOOST_AUTO_TEST_SUITE(RootSuite)

BOOST_AUTO_TEST_CASE(TGeoBlueprintBuilderPassiveElement) {
  buildPassiveGeometry();

  TGeoBlueprintBuilderBackend::Config cfg;
  cfg.root = gGeoManager->GetTopNode();
  cfg.lengthScale = 10.;  // cm -> mm
  ActsPlugins::BlueprintBuilder builder{cfg};

  auto gctx = GeometryContext::dangerouslyDefaultConstruct();

  // Tube-like element becomes a cylinder shell around the beam axis.
  auto tubeElement = builder.findDetElementByName("SupportTube");
  BOOST_REQUIRE(tubeElement.has_value());
  auto tubeNode = builder.makePassiveElement(*tubeElement);
  BOOST_CHECK_EQUAL(tubeNode->name(), "SupportTube");
  const Volume& tubeVolume = tubeNode->build(BlueprintOptions{}, gctx);
  const auto* tubeBounds =
      dynamic_cast<const CylinderVolumeBounds*>(&tubeVolume.volumeBounds());
  BOOST_REQUIRE(tubeBounds != nullptr);
  CHECK_CLOSE_ABS(tubeBounds->get(CylinderVolumeBounds::eMinR), 200., 1e-9);
  CHECK_CLOSE_ABS(tubeBounds->get(CylinderVolumeBounds::eMaxR), 204., 1e-9);
  CHECK_CLOSE_ABS(tubeBounds->get(CylinderVolumeBounds::eHalfLengthZ), 1000.,
                  1e-9);
  CHECK_CLOSE_ABS(tubeVolume.localToGlobalTransform(gctx).translation().z(), 0.,
                  1e-9);

  // Disc-like element becomes an annular disc at its placement, with an
  // explicit volume name.
  auto discElement = builder.findDetElementByName("Endplate");
  BOOST_REQUIRE(discElement.has_value());
  auto discNode = builder.makePassiveElement(*discElement, "PositiveEndplate");
  BOOST_CHECK_EQUAL(discNode->name(), "PositiveEndplate");
  const Volume& discVolume = discNode->build(BlueprintOptions{}, gctx);
  const auto* discBounds =
      dynamic_cast<const CylinderVolumeBounds*>(&discVolume.volumeBounds());
  BOOST_REQUIRE(discBounds != nullptr);
  CHECK_CLOSE_ABS(discBounds->get(CylinderVolumeBounds::eMinR), 50., 1e-9);
  CHECK_CLOSE_ABS(discBounds->get(CylinderVolumeBounds::eMaxR), 150., 1e-9);
  CHECK_CLOSE_ABS(discBounds->get(CylinderVolumeBounds::eHalfLengthZ), 5.,
                  1e-9);
  CHECK_CLOSE_ABS(discVolume.localToGlobalTransform(gctx).translation().z(),
                  1500., 1e-9);

  // A shape that is neither tube- nor disc-like is rejected.
  auto boxElement = builder.findDetElementByName("Box");
  BOOST_REQUIRE(boxElement.has_value());
  BOOST_CHECK_THROW(builder.makePassiveElement(*boxElement),
                    std::runtime_error);

  // An assembly becomes the cylinder enclosing its daughters: r = [300, 305],
  // z = [-2510, -1490] mm.
  auto ringsElement = builder.findDetElementByName("RingHolder");
  BOOST_REQUIRE(ringsElement.has_value());
  auto ringsNode = builder.makePassiveElement(*ringsElement);
  const Volume& ringsVolume = ringsNode->build(BlueprintOptions{}, gctx);
  const auto* ringsBounds =
      dynamic_cast<const CylinderVolumeBounds*>(&ringsVolume.volumeBounds());
  BOOST_REQUIRE(ringsBounds != nullptr);
  CHECK_CLOSE_ABS(ringsBounds->get(CylinderVolumeBounds::eMinR), 300., 1e-9);
  CHECK_CLOSE_ABS(ringsBounds->get(CylinderVolumeBounds::eMaxR), 305., 1e-9);
  CHECK_CLOSE_ABS(ringsBounds->get(CylinderVolumeBounds::eHalfLengthZ), 510.,
                  1e-9);
  CHECK_CLOSE_ABS(ringsVolume.localToGlobalTransform(gctx).translation().z(),
                  -2000., 1e-9);

  // The enclosing cylinder follows the common axis of the daughters, also off
  // the z axis: r = [0, 5], z = [2500, 3500] mm at x = 100 mm.
  auto offAxisElement = builder.findDetElementByName("OffAxis");
  BOOST_REQUIRE(offAxisElement.has_value());
  auto offAxisNode = builder.makePassiveElement(*offAxisElement);
  const Volume& offAxisVolume = offAxisNode->build(BlueprintOptions{}, gctx);
  const auto* offAxisBounds =
      dynamic_cast<const CylinderVolumeBounds*>(&offAxisVolume.volumeBounds());
  BOOST_REQUIRE(offAxisBounds != nullptr);
  CHECK_CLOSE_ABS(offAxisBounds->get(CylinderVolumeBounds::eMaxR), 5., 1e-9);
  CHECK_CLOSE_ABS(offAxisBounds->get(CylinderVolumeBounds::eHalfLengthZ), 500.,
                  1e-9);
  CHECK_CLOSE_ABS(offAxisVolume.localToGlobalTransform(gctx).translation(),
                  Vector3(100., 0., 3000.), 1e-9);

  // Daughters on different axes, or tilted to the z axis, are rejected.
  for (const char* name : {"Misaligned", "FlatTilted", "LongTilted"}) {
    BOOST_TEST_CONTEXT(name) {
      auto tiltedElement = builder.findDetElementByName(name);
      BOOST_REQUIRE(tiltedElement.has_value());
      BOOST_CHECK_THROW(builder.makePassiveElement(*tiltedElement),
                        std::runtime_error);
    }
  }

  // A tube segment keeps its phi sector and rotation, also with an envelope:
  // r = [400, 405] mm, 270 degrees around 180 degrees in its local frame.
  auto shellElement = builder.findDetElementByName("Shell");
  BOOST_REQUIRE(shellElement.has_value());
  for (const auto& envelope :
       {ExtentEnvelope::Zero(),
        ExtentEnvelope{}.set(AxisDirection::AxisR, {1., 2.})}) {
    auto shellNode = builder.makePassiveElement(*shellElement, "", envelope);
    const Volume& shellVolume = shellNode->build(BlueprintOptions{}, gctx);
    const auto* shellBounds =
        dynamic_cast<const CylinderVolumeBounds*>(&shellVolume.volumeBounds());
    BOOST_REQUIRE(shellBounds != nullptr);
    const bool withEnvelope = envelope != ExtentEnvelope::Zero();
    BOOST_TEST_CONTEXT("with envelope: " << withEnvelope) {
      CHECK_CLOSE_ABS(shellBounds->get(CylinderVolumeBounds::eMinR),
                      withEnvelope ? 399. : 400., 1e-9);
      CHECK_CLOSE_ABS(shellBounds->get(CylinderVolumeBounds::eHalfPhiSector),
                      3. * std::numbers::pi / 4., 1e-9);
      CHECK_CLOSE_ABS(
          std::abs(shellBounds->get(CylinderVolumeBounds::eAveragePhi)),
          std::numbers::pi, 1e-9);
      // The local x axis points along global y
      CHECK_CLOSE_ABS(
          shellVolume.localToGlobalTransform(gctx).rotation().col(0),
          Vector3(0., 1., 0.), 1e-9);
    }
  }

  // In an assembly, the segment is enclosed in a full cylinder.
  auto shellHolderElement = builder.findDetElementByName("ShellHolder");
  BOOST_REQUIRE(shellHolderElement.has_value());
  auto shellHolderNode = builder.makePassiveElement(*shellHolderElement);
  const Volume& shellHolderVolume =
      shellHolderNode->build(BlueprintOptions{}, gctx);
  const auto* shellHolderBounds = dynamic_cast<const CylinderVolumeBounds*>(
      &shellHolderVolume.volumeBounds());
  BOOST_REQUIRE(shellHolderBounds != nullptr);
  CHECK_CLOSE_ABS(shellHolderBounds->get(CylinderVolumeBounds::eHalfPhiSector),
                  std::numbers::pi, 1e-9);

  // The enclosing cylinder is only defined for assemblies.
  BOOST_CHECK_THROW(TGeoSurfaceConverter::enclosingCylinderVolume(
                        *gGeoManager->GetVolume("Box"), TGeoIdentity{}),
                    std::invalid_argument);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
