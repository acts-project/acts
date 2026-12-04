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
#include "Acts/Surfaces/PlaneSurface.hpp"
#include "Acts/Surfaces/RectangleBounds.hpp"
#include "ActsExamples/DetectorCommons/AlignmentGenerator.hpp"

#include <cmath>
#include <memory>
#include <utility>

using namespace Acts;
using namespace ActsExamples::AlignmentGenerator;

namespace {

/// Tolerance for double-precision transform comparisons
constexpr double kTol = 1e-12;

/// A nominal example surface: a plane at @p position, rotated by @p angle
/// around @p axis
Transform3 nominalTransform(const Vector3& position, const Vector3& axis,
                            double angle) {
  Transform3 transform = Transform3::Identity();
  transform.prerotate(AngleAxis3(angle, axis));
  transform.pretranslate(position);
  return transform;
}

std::shared_ptr<PlaneSurface> makeSurface(const Transform3& transform) {
  auto bounds = std::make_shared<RectangleBounds>(100., 100.);
  return Surface::makeShared<PlaneSurface>(transform, std::move(bounds));
}

bool sameTransform(const Transform3& lhs, const Transform3& rhs) {
  return lhs.matrix().isApprox(rhs.matrix(), kTol);
}

}  // namespace

BOOST_AUTO_TEST_SUITE(AlignmentGeneratorSuite)

BOOST_AUTO_TEST_CASE(LocalShiftMovesSurfaceAlongLocalAxis) {
  GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();

  // Example surface: center at (1, 2, 3), rotated 60 deg around global Z
  const Vector3 position{1., 2., 3.};
  const Transform3 nominal =
      nominalTransform(position, Vector3::UnitZ(), std::numbers::pi / 3.);
  const auto rotation = nominal.rotation();
  const auto nominalSurface = makeSurface(nominal);
  std::cout << nominalSurface->center(gctx) << std::endl;
  BOOST_CHECK(nominalSurface->center(gctx).isApprox(position, kTol));

  for (const auto& [axisDirection, col] :
       {std::pair{AxisDirection::AxisX, 0}, std::pair{AxisDirection::AxisY, 1},
        std::pair{AxisDirection::AxisZ, 2}}) {
    const double shift = 5.;
    Transform3 misaligned = nominal;
    LocalShift generator;
    generator.axisDirection = axisDirection;
    generator.shift = shift;
    generator(&misaligned);

    // The surface center must move by `shift` along the *local* axis
    const Vector3 expectedCenter = position + shift * rotation.col(col);
    auto surface = makeSurface(misaligned);
    BOOST_CHECK(surface->center(gctx).isApprox(expectedCenter, kTol));
    // The orientation is left untouched
    BOOST_CHECK(misaligned.rotation().isApprox(rotation, kTol));
    // The applied transform is exactly translation * nominal
    BOOST_CHECK(sameTransform(
        misaligned, Translation3(shift * rotation.col(col)) * nominal));
  }
}

BOOST_AUTO_TEST_CASE(LocalRotationRotatesAboutLocalAxis) {
  GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();

  const Vector3 position{1., 2., 3.};
  const Transform3 nominal =
      nominalTransform(position, Vector3::UnitZ(), std::numbers::pi / 3.);
  const auto rotation = nominal.rotation();

  const double angle = 0.4;
  Transform3 misaligned = nominal;
  LocalRotation generator;
  generator.axis = Vector3::UnitZ();  // the local z axis
  generator.angle = angle;
  generator(&misaligned);

  // A local rotation is applied by right-multiplication: T' = T * R(angle,
  // axis)
  BOOST_CHECK(
      sameTransform(misaligned, nominal * AngleAxis3(angle, Vector3::UnitZ())));
  // The surface center (the rotation pivot) must not move
  auto surface = makeSurface(misaligned);
  BOOST_CHECK(surface->center(gctx).isApprox(position, kTol));
  // The local z axis points in the same global direction as before
  BOOST_CHECK(misaligned.rotation().col(2).isApprox(rotation.col(2), kTol));
  // A local point is carried with the surface frame
  const Vector2 localPoint{10., 20.};
  const Vector3 expectedGlobal =
      (rotation * AngleAxis3(angle, Vector3::UnitZ())) *
          Vector3(localPoint.x(), localPoint.y(), 0.) +
      position;
  BOOST_CHECK(surface->localToGlobal(gctx, localPoint, Vector3::UnitZ())
                  .isApprox(expectedGlobal, kTol));
}

BOOST_AUTO_TEST_CASE(LocalMisalignmentsFollowTiltedSurfaceFrame) {
  GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();

  // Surface whose local frame is tilted: rotated 90 deg around global Y,
  // hence local z points along global +x and local x along global -z
  const Vector3 position{1., 2., 3.};
  const Transform3 nominal =
      nominalTransform(position, Vector3::UnitY(), std::numbers::pi / 2.);
  const auto rotation = nominal.rotation();

  // Sanity: check the tilted frame axes we are going to use
  BOOST_CHECK(rotation.col(0).isApprox(Vector3(0., 0., -1.), kTol));
  BOOST_CHECK(rotation.col(2).isApprox(Vector3(1., 0., 0.), kTol));

  // A shift along local x must point along global -z, not global x
  {
    const double shift = 4.;
    Transform3 misaligned = nominal;
    LocalShift generator;
    generator.axisDirection = AxisDirection::AxisX;
    generator.shift = shift;
    generator(&misaligned);
    const Vector3 expectedCenter = position + shift * rotation.col(0);
    BOOST_CHECK(misaligned.translation().isApprox(expectedCenter, kTol));
    BOOST_CHECK(!misaligned.translation().isApprox(
        position + Vector3(shift, 0., 0.), kTol));
  }

  // A rotation about local z (i.e. global +x) keeps local z aligned with
  // global +x, while the surface center stays put
  {
    const double angle = 0.3;
    Transform3 misaligned = nominal;
    LocalRotation generator;
    generator.axis = Vector3::UnitZ();
    generator.angle = angle;
    generator(&misaligned);
    BOOST_CHECK(sameTransform(misaligned,
                              nominal * AngleAxis3(angle, Vector3::UnitZ())));
    BOOST_CHECK(misaligned.translation().isApprox(position, kTol));
    BOOST_CHECK(
        misaligned.rotation().col(2).isApprox(Vector3(1., 0., 0.), kTol));
  }
}

BOOST_AUTO_TEST_CASE(RandomizeScalesTheMisalignment) {
  GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();

  const Vector3 position{0., 0., 5.};
  const Transform3 nominal = nominalTransform(position, Vector3::UnitZ(), 0.);

  Transform3 shifted = nominal;
  LocalShift shiftGenerator;
  shiftGenerator.axisDirection = AxisDirection::AxisY;
  shiftGenerator.shift = 2.5;
  shiftGenerator.randomize = [] { return 2.0; };
  shiftGenerator(&shifted);
  BOOST_CHECK(
      shifted.translation().isApprox(position + Vector3(0., 5., 0.), kTol));

  Transform3 rotated = nominal;
  LocalRotation rotationGenerator;
  rotationGenerator.axis = Vector3::UnitZ();
  rotationGenerator.angle = 0.1;
  rotationGenerator.randomize = [] { return -1.0; };
  rotationGenerator(&rotated);
  BOOST_CHECK(
      sameTransform(rotated, nominal * AngleAxis3(-0.1, Vector3::UnitZ())));
}

BOOST_AUTO_TEST_CASE(FreeTranslationMovesSurfaceAlongLocalAxis) {
  GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();

  // Example surface: center at (1, 2, 3), rotated 60 deg around global Z
  const Vector3 position{1., 2., 3.};
  const Transform3 nominal =
      nominalTransform(position, Vector3::UnitZ(), std::numbers::pi / 3.);
  const auto rotation = nominal.rotation();
  const auto nominalSurface = makeSurface(nominal);
  BOOST_CHECK(nominalSurface->center(gctx).isApprox(position, kTol));

  Vector3 trans = {1., 2., 5.};
  Vector3 rot = {0., 0., 0.};
  Local6DofTransform tf;
  tf.shift = trans;
  Transform3 misaligned = nominal;
  tf(&misaligned);

  const Vector3 expectedCenter = position + rotation * trans;
  auto surface = makeSurface(misaligned);
  BOOST_CHECK(surface->center(gctx).isApprox(expectedCenter, kTol));
  // The orientation is left untouched
  BOOST_CHECK(misaligned.rotation().isApprox(rotation, kTol));
  // The applied transform is exactly translation * nominal
  BOOST_CHECK(
      sameTransform(misaligned, Translation3(rotation * trans) * nominal));
}

BOOST_AUTO_TEST_CASE(FreeTranslationRotatesSurfaceAroundLocalAxis) {
  GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();

  // Example surface: center at (1, 2, 3), rotated 60 deg around global Z
  const Vector3 position{1., 2., 3.};
  const Transform3 nominal =
      nominalTransform(position, Vector3::UnitZ(), std::numbers::pi / 3.);
  const auto rotation = nominal.rotation();
  const auto nominalSurface = makeSurface(nominal);
  BOOST_CHECK(nominalSurface->center(gctx).isApprox(position, kTol));

  Vector3 trans = {1., 0, 0};
  Vector3 rot = {std::numbers::pi / 2., 0., 0.};
  Local6DofTransform tf;
  tf.shift = trans;
  tf.rot = rot;
  Transform3 misaligned = nominal;
  tf(&misaligned);

  const Vector3 expectedCenter = position + rotation * trans;
  const RotationMatrix3 expectedRotation =
      rotation * AngleAxis3(rot.norm(), rot / rot.norm());
  auto surface = makeSurface(misaligned);
  BOOST_CHECK(surface->center(gctx).isApprox(expectedCenter, kTol));
  // The orientation is left untouched
  std::cout << misaligned.rotation() << std::endl;
  std::cout << expectedRotation << std::endl;
  BOOST_CHECK(misaligned.rotation().isApprox(expectedRotation, kTol));
  // The applied transform is exactly translation * nominal
  BOOST_CHECK(
      sameTransform(misaligned, nominal * Acts::Translation3(trans) *
                                    AngleAxis3(rot.norm(), rot / rot.norm())));
}

BOOST_AUTO_TEST_SUITE_END()
