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

#include <array>
#include <cmath>
#include <memory>
#include <numbers>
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

/// Explicit (right-handed, active) elementary rotation matrices, written out
/// by hand so that the expectations do not rely on the same Eigen machinery
/// as the implementation under test
RotationMatrix3 rotX(double a) {
  RotationMatrix3 m;
  m << 1., 0., 0., 0., std::cos(a), -std::sin(a), 0., std::sin(a), std::cos(a);
  return m;
}
RotationMatrix3 rotY(double a) {
  RotationMatrix3 m;
  m << std::cos(a), 0., std::sin(a), 0., 1., 0., -std::sin(a), 0., std::cos(a);
  return m;
}
RotationMatrix3 rotZ(double a) {
  RotationMatrix3 m;
  m << std::cos(a), -std::sin(a), 0., std::sin(a), std::cos(a), 0., 0., 0., 1.;
  return m;
}

/// A nominal frame with a generic orientation (no local axis is aligned with
/// a global one), so that local vs. global axis mix-ups become visible
Transform3 genericNominal(const Vector3& position) {
  return nominalTransform(position, Vector3(1., 2., 3.).normalized(), 0.7);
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
  Local6DofTransform tf;
  tf.shift = trans;
  Transform3 misaligned = nominal;
  tf(&misaligned);

  const Vector3 expectedCenter = position + rotation * trans;
  auto surface = makeSurface(misaligned);
  BOOST_CHECK(surface->center(gctx).isApprox(expectedCenter, kTol));
  BOOST_CHECK(misaligned.rotation().isApprox(rotation, kTol));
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
  BOOST_CHECK(misaligned.rotation().isApprox(expectedRotation, kTol));
  BOOST_CHECK(
      sameTransform(misaligned, nominal * Acts::Translation3(trans) *
                                    AngleAxis3(rot.norm(), rot / rot.norm())));
}

BOOST_AUTO_TEST_CASE(Local6DofSingleAxisRotationsAreRightHandedAboutLocalAxes) {
  // Quarter turns about a single local axis, checked via the images of the
  // local axes (expressed in the nominal local frame):
  //  - about x: y -> z, z -> -y
  //  - about y: z -> x, x -> -z
  //  - about z: x -> y, y -> -x
  const Vector3 position{1., 2., 3.};
  const Transform3 nominal = genericNominal(position);
  const RotationMatrix3 rotation = nominal.rotation();
  const double q = std::numbers::pi / 2.;

  struct Case {
    Vector3 rot;
    std::array<Vector3, 3> localAxisImages;
  };
  const std::array<Case, 3> cases = {
      Case{Vector3(q, 0., 0.),
           {Vector3::UnitX(), Vector3::UnitZ(), -Vector3::UnitY()}},
      Case{Vector3(0., q, 0.),
           {-Vector3::UnitZ(), Vector3::UnitY(), Vector3::UnitX()}},
      Case{Vector3(0., 0., q),
           {Vector3::UnitY(), -Vector3::UnitX(), Vector3::UnitZ()}}};

  for (const auto& [rot, images] : cases) {
    Local6DofTransform tf;
    tf.rot = rot;
    Transform3 misaligned = nominal;
    tf(&misaligned);
    for (std::size_t i = 0; i < 3; ++i) {
      BOOST_CHECK(
          misaligned.rotation().col(i).isApprox(rotation * images[i], kTol));
    }
    // Pure rotation: the surface center (pivot) does not move
    BOOST_CHECK(misaligned.translation().isApprox(position, kTol));
  }

  // Same for a generic angle, compared to the explicit elementary matrices
  const double a = 0.37;
  for (const auto& [rot, expected] : {std::pair{Vector3(a, 0., 0.), rotX(a)},
                                      std::pair{Vector3(0., a, 0.), rotY(a)},
                                      std::pair{Vector3(0., 0., a), rotZ(a)}}) {
    Local6DofTransform tf;
    tf.rot = rot;
    Transform3 misaligned = nominal;
    tf(&misaligned);
    BOOST_CHECK(misaligned.rotation().isApprox(rotation * expected, kTol));
  }
}

BOOST_AUTO_TEST_CASE(Local6DofRotationOrderQuarterTurns) {
  // Combinations of quarter turns give unambiguous, hand-derived results
  // that differ between rotation orders. Documented convention: first about
  // fixed local x, then fixed local y, then fixed local z, i.e.
  // dR = Rz * Ry * Rx. The expected images of the local axes are given in
  // the nominal local frame.
  const Vector3 position{1., 2., 3.};
  const Transform3 nominal = genericNominal(position);
  const RotationMatrix3 rotation = nominal.rotation();
  const double q = std::numbers::pi / 2.;

  struct Case {
    Vector3 rot;
    std::array<Vector3, 3> expectedImages;  // convention: Rz * Ry * Rx
    Vector3 wrongOrderImageX;               // image of x for reversed order
  };
  const std::array<Case, 4> cases = {
      // Ry * Rx: x -> x -> -z ; y -> z -> x ; z -> -y -> -y
      // (reversed, Rx * Ry: x -> -z -> y)
      Case{Vector3(q, q, 0.),
           {-Vector3::UnitZ(), Vector3::UnitX(), -Vector3::UnitY()},
           Vector3::UnitY()},
      // Rz * Ry: x -> -z -> -z ; y -> y -> -x ; z -> x -> y
      // (reversed, Ry * Rz: x -> y -> y)
      Case{Vector3(0., q, q),
           {-Vector3::UnitZ(), -Vector3::UnitX(), Vector3::UnitY()},
           Vector3::UnitY()},
      // Rz * Rx: x -> x -> y ; y -> z -> z ; z -> -y -> x
      // (reversed, Rx * Rz: x -> y -> z)
      Case{Vector3(q, 0., q),
           {Vector3::UnitY(), Vector3::UnitZ(), Vector3::UnitX()},
           Vector3::UnitZ()},
      // Rz * Ry * Rx: x -> x -> -z -> -z ; y -> z -> x -> y ;
      //               z -> -y -> -y -> x
      // (reversed, Rx * Ry * Rz: x -> y -> y -> z)
      Case{Vector3(q, q, q),
           {-Vector3::UnitZ(), Vector3::UnitY(), Vector3::UnitX()},
           Vector3::UnitZ()}};

  for (const auto& [rot, images, wrongX] : cases) {
    Local6DofTransform tf;
    tf.rot = rot;
    Transform3 misaligned = nominal;
    tf(&misaligned);
    for (std::size_t i = 0; i < 3; ++i) {
      BOOST_CHECK(
          misaligned.rotation().col(i).isApprox(rotation * images[i], kTol));
    }
    BOOST_CHECK(
        !misaligned.rotation().col(0).isApprox(rotation * wrongX, 1e-6));
    BOOST_CHECK(misaligned.translation().isApprox(position, kTol));
  }
}

BOOST_AUTO_TEST_CASE(Local6DofRotationOrderGenericAngles) {
  GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();

  const Vector3 position{1., 2., 3.};
  const Transform3 nominal = genericNominal(position);
  const RotationMatrix3 rotation = nominal.rotation();

  // Generic, sizeable angles so that all orderings give distinct results
  const double a = 0.3;
  const double b = -0.5;
  const double c = 0.7;
  const Vector3 shift{1., -2., 0.5};

  Local6DofTransform tf;
  tf.shift = shift;
  tf.rot = Vector3(a, b, c);
  Transform3 misaligned = nominal;
  tf(&misaligned);

  // 1) The documented formula, T' = T * Translation(shift) * Rz * Ry * Rx
  const RotationMatrix3 dRot = rotZ(c) * rotY(b) * rotX(a);
  BOOST_CHECK(misaligned.rotation().isApprox(rotation * dRot, kTol));
  Transform3 expected = nominal;
  expected.translate(shift);
  expected.rotate(dRot);
  BOOST_CHECK(sameTransform(misaligned, expected));

  // 2) None of the other five orderings matches
  const std::array<RotationMatrix3, 5> wrongOrders = {
      rotX(a) * rotY(b) * rotZ(c), rotX(a) * rotZ(c) * rotY(b),
      rotY(b) * rotX(a) * rotZ(c), rotY(b) * rotZ(c) * rotX(a),
      rotZ(c) * rotX(a) * rotY(b)};
  for (const auto& wrong : wrongOrders) {
    BOOST_CHECK(!misaligned.rotation().isApprox(rotation * wrong, 1e-6));
  }

  // 3) Literal reading of the documentation: rotate successively about the
  // *fixed* (nominal) local x, y and z axes, expressed as global axes and
  // pivoting around the shifted surface center
  {
    const Vector3 pivot = position + rotation * shift;
    Transform3 fixedAxes = Translation3(rotation * shift) * nominal;
    for (const auto& [angle, col] :
         {std::pair{a, 0}, std::pair{b, 1}, std::pair{c, 2}}) {
      const Vector3 fixedAxis = rotation.col(col);
      fixedAxes = Translation3(pivot) * AngleAxis3(angle, fixedAxis) *
                  Translation3(-pivot) * fixedAxes;
    }
    BOOST_CHECK(sameTransform(misaligned, fixedAxes));
  }

  // 4) Equivalently, successive rotations about the *moving* local axes in
  // reverse order (z, then y, then x) reproduce the result, while the
  // forward order (x, then y, then z) about moving axes does not
  {
    auto applySequentially = [&](const std::array<Vector3, 3>& steps) {
      Transform3 t = nominal;
      Local6DofTransform shiftOnly;
      shiftOnly.shift = shift;
      shiftOnly(&t);
      for (const auto& step : steps) {
        Local6DofTransform single;
        single.rot = step;
        single(&t);
      }
      return t;
    };
    const Transform3 zyx = applySequentially(
        {Vector3(0., 0., c), Vector3(0., b, 0.), Vector3(a, 0., 0.)});
    const Transform3 xyz = applySequentially(
        {Vector3(a, 0., 0.), Vector3(0., b, 0.), Vector3(0., 0., c)});
    BOOST_CHECK(sameTransform(misaligned, zyx));
    BOOST_CHECK(!misaligned.matrix().isApprox(xyz.matrix(), 1e-6));
  }

  // 5) Translation is applied before the rotation, along the nominal (not
  // the rotated) local axes: the center moves by rotation * shift, and a
  // local point is mapped through the rotated frame around the new center
  auto surface = makeSurface(misaligned);
  const Vector3 expectedCenter = position + rotation * shift;
  BOOST_CHECK(surface->center(gctx).isApprox(expectedCenter, kTol));
  BOOST_CHECK(!surface->center(gctx).isApprox(
      position + rotation * dRot * shift, 1e-6));
  const Vector2 localPoint{10., -20.};
  const Vector3 expectedGlobal =
      expectedCenter +
      rotation * dRot * Vector3(localPoint.x(), localPoint.y(), 0.);
  BOOST_CHECK(surface->localToGlobal(gctx, localPoint, Vector3::UnitZ())
                  .isApprox(expectedGlobal, kTol));
}

BOOST_AUTO_TEST_SUITE_END()
