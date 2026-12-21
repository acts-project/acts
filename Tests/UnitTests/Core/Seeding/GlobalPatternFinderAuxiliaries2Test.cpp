// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Units.hpp"
#include "Acts/Seeding/CompositeSpacePointLineSeeder.hpp"
#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <array>
#include <cmath>
#include <numbers>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "StrawHitGeneratorHelper.hpp"

using namespace Acts::Experimental::detail::v2;
using ParIndex = LinearFit3D::ParIndex;
using TangentAmbi = CompositeSpacePointLineSeeder::TangentAmbi;

namespace ActsTests {

/// The parameters of a line at z = 0, each slope in the slot of its angle
Vector4 lineParameters(const double x0, const double y0, const double tanAlpha,
                       const double tanBeta) {
  Vector4 pars{};
  pars[toUnderlying(ParIndex::x0)] = x0;
  pars[toUnderlying(ParIndex::y0)] = y0;
  pars[toUnderlying(ParIndex::phi)] = tanAlpha;
  pars[toUnderlying(ParIndex::theta)] = tanBeta;
  return pars;
}

/// The point of a line of parameters pars at depth z
Vector3 pointOn(const Vector4& pars, const double z) {
  return Vector3{
      pars[toUnderlying(ParIndex::x0)] + z * pars[toUnderlying(ParIndex::phi)],
      pars[toUnderlying(ParIndex::y0)] +
          z * pars[toUnderlying(ParIndex::theta)],
      z};
}

/// A line of the given parameters with the covariance of measurements of x and
/// y of the given variance at four depths
LinearFit3D exactLine(const Vector4& pars, const double variance = 1.) {
  LineMoments3D moments{};
  for (const double z : {-300., -100., 100., 300.}) {
    moments.add(pointOn(pars, z), Vector3::UnitX(), variance);
    moments.add(pointOn(pars, z), Vector3::UnitY(), variance);
  }
  const auto fit{moments.fit()};
  BOOST_REQUIRE(fit.has_value());
  return *fit;
}

/// A bucket frame (local to global): x = y cross z, centred at the given point
Transform3 bucketFrame(const Vector3& centre, const Vector3& yDir,
                       const Vector3& zDir) {
  Transform3 trf{Transform3::Identity()};
  trf.linear().col(0) = yDir.cross(zDir).normalized();
  trf.linear().col(1) = yDir.normalized();
  trf.linear().col(2) = zDir.normalized();
  trf.translation() = centre;
  return trf;
}

/// The bucket frames of the beam spot tests, with the bending deviation of
/// their bucket
struct BeamspotCase {
  std::string name{};
  Transform3 toGlobal{Transform3::Identity()};
  double deviation{0.};
};
std::vector<BeamspotCase> beamspotCases() {
  const double phi{0.3};
  const Vector3 radial{std::cos(phi), std::sin(phi), 0.};
  std::vector<BeamspotCase> cases{};
  /// Barrel, R = 7.5 m and eta 0.5: depth radial, y along the beam
  cases.push_back(
      {"barrel",
       bucketFrame(7.5_m * radial + 7.5_m * std::sinh(0.5) * Vector3::UnitZ(),
                   Vector3::UnitZ(), radial),
       1._m});
  /// Endcap, z = +-14 m and R = 4 m: depth along the beam (outwards), y radial
  cases.push_back({"endcapA",
                   bucketFrame(4._m * radial + 14._m * Vector3::UnitZ(), radial,
                               Vector3::UnitZ()),
                   5._m});
  cases.push_back({"endcapC",
                   bucketFrame(4._m * radial - 14._m * Vector3::UnitZ(), radial,
                               -Vector3::UnitZ()),
                   5._m});
  /// A chamber tilted by 45 degrees between the radial direction and the beam
  cases.push_back({"tilted",
                   bucketFrame(6._m * radial + 7._m * Vector3::UnitZ(),
                               (Vector3::UnitZ() - radial).normalized(),
                               (Vector3::UnitZ() + radial).normalized()),
                   2._m});
  return cases;
}

/// The slopes of the line from the beam spot to the bucket centre (the local
/// origin)
Vector2 pointingSlopes(const BeamspotInfo& bs, const Transform3& toLocal) {
  const Vector3 toCentre{-(toLocal * bs.position)};
  return toCentre.head<2>() / toCentre.z();
}

/// Points of the beam spot: a 3D Gaussian of sigma radius across its axis and
/// length along it
class BeamspotSampler {
 public:
  explicit BeamspotSampler(const BeamspotInfo& bs)
      : m_bs{bs},
        m_across1{bs.direction.unitOrthogonal()},
        m_across2{bs.direction.cross(m_across1)} {}
  Vector3 operator()(RandomEngine& rng) {
    return m_bs.position +
           m_bs.radius * (m_gaus(rng) * m_across1 + m_gaus(rng) * m_across2) +
           m_bs.length * m_gaus(rng) * m_bs.direction;
  }

 private:
  BeamspotInfo m_bs{};
  Vector3 m_across1{}, m_across2{};
  normal_t m_gaus{0., 1.};
};

/// A beam spot off the origin and slightly tilted
BeamspotInfo displacedBeamspot() {
  BeamspotInfo bs{};
  bs.position = Vector3{0.5_mm, -1._mm, 20._mm};
  bs.direction = Vector3{2.e-4, -1.e-4, 1.}.normalized();
  return bs;
}

/// A rotation about z, y and x, each angle uniform within +- size
SquareMatrix3 randomRotation(RandomEngine& rng, const double size) {
  std::uniform_real_distribution<double> uni{-size, size};
  return SquareMatrix3{AngleAxis3(uni(rng), Vector3::UnitZ()) *
                       AngleAxis3(uni(rng), Vector3::UnitY()) *
                       AngleAxis3(uni(rng), Vector3::UnitX())};
}

/// A tube of a chamber of the given rotation: wire along its x, the next tube
/// along its y, the layers along its z
FitTestSpacePoint rotatedTube(const SquareMatrix3& rot, const Vector3& pos,
                              const double driftR, const double sigma) {
  FitTestSpacePoint tube{pos, rot.col(0), driftR, sigma};
  tube.setToNextSensor(rot.col(1));
  return tube;
}

BOOST_AUTO_TEST_SUITE(SeedingSuite)

/// Weighted straight-line fit in 2D: exact points, its uncertainty and the
/// failures
BOOST_AUTO_TEST_CASE(GpfLineMoments2D) {
  /// u = 0, 10, 20 with weights 1, 4, 1: centroid u = 10, sum w = 6, sum w (u -
  /// 10)^2 = 200; far from the origin, to test the moments relative to the
  /// first point
  const double u0{1.e6};
  LineMoments2D moments{};
  for (const auto& [u, w] :
       {std::pair{0., 1.}, std::pair{10., 4.}, std::pair{20., 1.}}) {
    moments.add(Vector2{u0 + u, 3. + 0.5 * (u0 + u)}, w);
  }
  const auto fit{moments.fit()};
  BOOST_REQUIRE(fit.has_value());
  CHECK_CLOSE_ABS(fit->slope, 0.5, 1.e-9);
  CHECK_CLOSE_ABS(fit->point.x(), u0 + 10., 1.e-6);
  CHECK_CLOSE_ABS((*fit)(u0 + 30.), 3. + 0.5 * (u0 + 30.), 1.e-6);
  CHECK_CLOSE_REL(fit->varIntercept, 1. / 6., 1.e-9);
  CHECK_CLOSE_REL(fit->varSlope, 1. / 200., 1.e-9);
  CHECK_CLOSE_REL(fit->variance(u0 + 20.), 1. / 6. + 100. / 200., 1.e-9);
  /// Fewer than two points, or all at the same u: no fit
  LineMoments2D single{};
  single.add(Vector2{1., 2.}, 1.);
  BOOST_CHECK(!single.fit().has_value());
  LineMoments2D vertical{};
  vertical.add(Vector2{1., 2.}, 1.);
  vertical.add(Vector2{1., 5.}, 1.);
  BOOST_CHECK(!vertical.fit().has_value());

  /// Pulls of the slope and of the value at u = 0 for points with Gaussian
  /// errors
  RandomEngine rng{1802};
  normal_t gaus{0., 1.};
  constexpr int nToys{5000};
  double sumSlope{0.}, sumSlopeSq{0.}, sumValue{0.}, sumValueSq{0.};
  for (int t = 0; t < nToys; ++t) {
    LineMoments2D toy{};
    for (int i = 0; i < 6; ++i) {
      const double u{100. * i};
      const double sigma{0.5 + 0.2 * i};
      toy.add(Vector2{u, -4. + 0.02 * u + sigma * gaus(rng)},
              1. / square(sigma));
    }
    const auto toyFit{toy.fit()};
    BOOST_REQUIRE(toyFit.has_value());
    const double pullSlope{(toyFit->slope - 0.02) /
                           std::sqrt(toyFit->varSlope)};
    const double pullValue{((*toyFit)(0.) + 4.) /
                           std::sqrt(toyFit->variance(0.))};
    sumSlope += pullSlope;
    sumSlopeSq += square(pullSlope);
    sumValue += pullValue;
    sumValueSq += square(pullValue);
  }
  BOOST_TEST_MESSAGE("2D fit pulls: slope " << sumSlope / nToys << " +- "
                                            << std::sqrt(sumSlopeSq / nToys)
                                            << ", value " << sumValue / nToys
                                            << " +- "
                                            << std::sqrt(sumValueSq / nToys));
  CHECK_CLOSE_ABS(sumSlope / nToys, 0., 0.05);
  CHECK_CLOSE_ABS(sumValue / nToys, 0., 0.05);
  CHECK_CLOSE_REL(std::sqrt(sumSlopeSq / nToys), 1., 0.03);
  CHECK_CLOSE_REL(std::sqrt(sumValueSq / nToys), 1., 0.03);
}

/// The 2D line of the tangent to two drift circles (a FitPlane): tangent to
/// both, with the uncertainty of the tangent's parameters (y0 at z = 0, theta)
BOOST_AUTO_TEST_CASE(GpfMakeLine2D) {
  const FitTestSpacePoint bottom{Vector3{0., 0., 0.}, 5._mm, 0.1_mm};
  const FitTestSpacePoint top{Vector3{0., 40._mm, 300._mm}, 8._mm, 0.2_mm};
  for (const TangentAmbi ambi :
       {TangentAmbi::RR, TangentAmbi::RL, TangentAmbi::LR, TangentAmbi::LL}) {
    const auto pars{
        CompositeSpacePointLineSeeder::constructTangentSeed(top, bottom, ambi)};
    const LinearFit2D line{makeLine2D(pars)};
    CHECK_CLOSE_ABS(line.slope, std::tan(pars.theta), 1.e-12);
    CHECK_CLOSE_ABS(line(0.), pars.y0, 1.e-9);
    /// Tangent to both circles: the distance of each wire from the line is its
    /// radius
    for (const FitTestSpacePoint* straw : {&bottom, &top}) {
      const Vector3& wire{straw->localPosition()};
      const double distance{std::abs(wire.y() - line(wire.z())) /
                            std::sqrt(1. + square(line.slope))};
      CHECK_CLOSE_ABS(distance, straw->driftRadius(), 1.e-6);
    }
    /// y(u) = y0 + tan(theta) u: var = dY0^2 + 2 u (1 + tan^2) cov + u^2 (1 +
    /// tan^2)^2 dTheta^2
    const double dSlope{1. + square(std::tan(pars.theta))};
    for (const double u : {-200., 0., 150., 600.}) {
      const double expected{square(pars.dY0) +
                            2. * u * dSlope * pars.covY0Theta +
                            square(u * dSlope * pars.dTheta)};
      CHECK_CLOSE_REL(line.variance(u), expected, 1.e-9);
    }
  }
}

/// The pair line of two tubes of a rotated chamber, on x = 0: at the drift
/// radius of every tube of the chamber, for any rotation (about z up to 30
/// degrees, about x and y up to 6 degrees) and any x of the muon
BOOST_AUTO_TEST_CASE(GpfMakeLine2DRotatedChamber) {
  RandomEngine rng{811};
  std::uniform_real_distribution<double> uni{-1., 1.};
  double maxDev{0.};
  int nChambers{0};
  for (int c = 0; c < 2000; ++c) {
    const SquareMatrix3 rot{SquareMatrix3{AngleAxis3(0.5 * uni(rng), Vector3::UnitZ()) *
                                          AngleAxis3(0.1 * uni(rng), Vector3::UnitY()) *
                                          AngleAxis3(0.1 * uni(rng), Vector3::UnitX())}};
    const Vector3 wire{rot.col(0)}, toNext{rot.col(1)}, normal{rot.col(2)};
    const Vector3 centre{0., 200. * uni(rng), 0.};
    /// A muon line with any x0 and tanAlpha
    const Vector3 lineP{400. * uni(rng), centre.y() + 50. * uni(rng), 0.};
    const Vector3 lineD{Vector3{0.3 * uni(rng), 0.8 * uni(rng), 1.}.normalized()};
    std::vector<FitTestSpacePoint> tubes{};
    for (int l = 0; l < 8; ++l) {
      const Vector3 inLayer{centre + (l - 3.5) * 26._mm * normal};
      const Vector3 cross{lineP + (inLayer - lineP).dot(normal) / lineD.dot(normal) * lineD};
      const double k{std::round((cross - inLayer).dot(toNext) / 30._mm)};
      /// The tube's point in the chamber's centre plane (x of the chamber 0)
      Vector3 pos{inLayer + k * 30._mm * toNext};
      pos -= pos.dot(wire) * wire;
      const Vector3 n{wire.cross(lineD)};
      const double r{std::abs((pos - lineP).dot(n)) / n.norm()};
      if (r < 14.6_mm) {
        tubes.push_back(rotatedTube(rot, pos, r, 0.1_mm));
      }
    }
    if (tubes.size() < 4u) {
      continue;
    }
    ++nChambers;
    /// The tangent with the smallest distance mismatch
    double best{1.e30};
    for (const TangentAmbi ambi :
         {TangentAmbi::RR, TangentAmbi::RL, TangentAmbi::LR, TangentAmbi::LL}) {
      const LinearFit2D line{makeLine2D(
          CompositeSpacePointLineSeeder::constructTangentSeed(tubes.back(), tubes.front(), ambi))};
      const Vector3 linePos{0., line(0.), 0.};
      const Vector3 lineDir{Vector3{0., line.slope, 1.}.normalized()};
      double worst{0.};
      for (const FitTestSpacePoint& tube : tubes) {
        const Vector3 n{tube.sensorDirection().cross(lineDir)};
        worst = std::max(worst, std::abs(std::abs((tube.localPosition() - linePos).dot(n)) /
                                         n.norm() - tube.driftRadius()));
      }
      best = std::min(best, worst);
    }
    maxDev = std::max(maxDev, best);
  }
  BOOST_TEST_MESSAGE("rotated chambers: " << nChambers << ", max |distance - r| " << maxDev);
  BOOST_CHECK_GT(nChambers, 1000);
  BOOST_CHECK_LT(maxDev, 1.e-9);
}

/// The bound of the spread in y of the lines compatible with a hit, around its
/// stored point: a tube's disc stretched by 1 / w_x, a strip's bending variance
/// plus its length seen in y
BOOST_AUTO_TEST_CASE(GpfBendingSpreadBound) {
  const FitTestSpacePoint straw{Vector3{10., 120., 30.}, 7._mm, 0.1_mm};
  CHECK_CLOSE_REL(bendingSpreadBound(straw), 0.01 + 49., 1.e-9);
  const double angle{0.2};
  const Vector3 rotWire{std::cos(angle), std::sin(angle), 0.};
  const FitTestSpacePoint rotStraw{Vector3{10., 120., 30.}, rotWire, 7._mm, 0.1_mm};
  CHECK_CLOSE_REL(bendingSpreadBound(rotStraw), (0.01 + 49.) / square(std::cos(angle)), 1.e-9);
  /// A combined strip and a 1D strip along x: the bending variance
  const FitTestSpacePoint combined{Vector3{-50., 20., 400.}, Vector3::UnitX(),
                                   Vector3::UnitY(), 5._mm, 0.5_mm};
  CHECK_CLOSE_REL(bendingSpreadBound(combined), 0.25, 1.e-9);
  FitTestSpacePoint etaStrip{Vector3{0., 20., 400.}, Vector3::UnitX(),
                             Vector3::UnitY(), 0., 0.5_mm};
  etaStrip.setStripHalfLength(1._m);
  CHECK_CLOSE_REL(bendingSpreadBound(etaStrip), 0.25, 1.e-9);
  /// A stereo strip at angle a: its half-length L along it, seen in y
  FitTestSpacePoint stereo{Vector3{0., 20., 400.}, rotWire,
                           Vector3{-std::sin(angle), std::cos(angle), 0.}, 0., 0.5_mm};
  stereo.setStripHalfLength(1._m);
  CHECK_CLOSE_REL(bendingSpreadBound(stereo),
                  0.25 + square(std::sin(angle) * 1._m), 1.e-9);
}

/// The y, in a sensor's layer, of the sensor crossing a line: a wire or a 1D
/// strip through the line, stored at any point along it, is found at its
/// stored y; a 2D hit is a point, at the line's y
BOOST_AUTO_TEST_CASE(GpfSensorCrossing2D) {
  RandomEngine rng{812};
  std::uniform_real_distribution<double> uni{-1., 1.};
  double maxDev{0.};
  for (int n = 0; n < 10000; ++n) {
    const SquareMatrix3 rot{randomRotation(rng, 0.6)};
    const Vector2 slopes{0.3 * uni(rng), uni(rng)};
    const Vector3 lineDir{slopes.x(), slopes.y(), 1.};
    const Vector3 onLine{300. * uni(rng), 2000. * uni(rng), 300. * uni(rng)};
    /// The sensor through the line's point, stored up to 1 m away along it
    const Vector3 stored{onLine + 1000. * uni(rng) * rot.col(0)};
    const Vector2 linePoint{(onLine + (stored.z() - onLine.z()) * lineDir).head<2>()};
    const bool tube{n % 2 == 0};
    FitTestSpacePoint sensor{tube ? rotatedTube(rot, stored, 0., 0.1_mm)
                                  : FitTestSpacePoint{stored, rot.col(0), rot.col(1), 0., 0.5_mm}};
    maxDev = std::max(maxDev, std::abs(sensorCrossing2D(sensor, linePoint, slopes) - stored.y()));
  }
  BOOST_TEST_MESSAGE("sensorCrossing2D: max deviation " << maxDev << " mm");
  BOOST_CHECK_LT(maxDev, 1.e-8);
  const FitTestSpacePoint combined{Vector3{-50., 20., 400.}, Vector3::UnitX(),
                                   Vector3::UnitY(), 5._mm, 0.5_mm};
  CHECK_CLOSE_ABS(sensorCrossing2D(combined, Vector2{3., 7.}, Vector2{0.1, 0.2}), 7., 1.e-12);
}

/// The variance of a strip's y residual at fixed depth: the bending variance for
/// a strip along x in a plane of constant z, at any slope; the length seen in y
/// for a stereo strip; for a plane tilted about x by b, (cos b - s sin b)^2
BOOST_AUTO_TEST_CASE(GpfStripResidualVariance2D) {
  FitTestSpacePoint etaStrip{Vector3{0., 20., 400.}, Vector3::UnitX(),
                             Vector3::UnitY(), 0., 0.5_mm};
  etaStrip.setStripHalfLength(1._m);
  for (const double slope : {0., 0.4, -1.2}) {
    CHECK_CLOSE_REL(stripResidualVariance2D(etaStrip, slope), 0.25, 1.e-9);
  }
  const double angle{0.2};
  FitTestSpacePoint stereo{Vector3{0., 20., 400.},
                           Vector3{std::cos(angle), std::sin(angle), 0.},
                           Vector3{-std::sin(angle), std::cos(angle), 0.}, 0., 0.5_mm};
  stereo.setStripHalfLength(1._m);
  CHECK_CLOSE_REL(stripResidualVariance2D(stereo, 0.7),
                  0.25 * square(std::cos(angle)) + square(std::sin(angle) * 1._m), 1.e-9);
  const double tilt{0.3};
  FitTestSpacePoint tilted{Vector3{0., 20., 400.}, Vector3::UnitX(),
                           Vector3{0., std::cos(tilt), std::sin(tilt)}, 0., 0.5_mm};
  tilted.setStripHalfLength(1._m);
  for (const double slope : {0., 0.4, -1.2}) {
    CHECK_CLOSE_REL(stripResidualVariance2D(tilted, slope),
                    0.25 * square(std::cos(tilt) - slope * std::sin(tilt)), 1.e-9);
  }
}

/// The line of two strips: through both points, with each point's variance at
/// its depth (two points fix the line)
BOOST_AUTO_TEST_CASE(GpfMakeStripLine2D) {
  const double angle{0.2};
  FitTestSpacePoint stereo{Vector3{30., 20., -100.},
                           Vector3{std::cos(angle), std::sin(angle), 0.},
                           Vector3{-std::sin(angle), std::cos(angle), 0.}, 0., 0.5_mm};
  stereo.setStripHalfLength(500._mm);
  const FitTestSpacePoint combined{Vector3{-50., 80., 300.}, Vector3::UnitX(),
                                   Vector3::UnitY(), 5._mm, 0.3_mm};
  const LinearFit2D line{makeStripLine2D(stereo, combined)};
  const double slope{60. / 400.};
  CHECK_CLOSE_REL(line.slope, slope, 1.e-9);
  CHECK_CLOSE_ABS(line(-100.), 20., 1.e-6);
  CHECK_CLOSE_ABS(line(300.), 80., 1.e-6);
  CHECK_CLOSE_REL(line.variance(-100.), stripResidualVariance2D(stereo, slope), 1.e-9);
  CHECK_CLOSE_REL(line.variance(300.), stripResidualVariance2D(combined, slope), 1.e-9);
}

/// Pull squared of a hit from a 2D line: a strip by its y residual, a straw by
/// the line's distance from the wire against the drift radius
BOOST_AUTO_TEST_CASE(GpfPullSq2D) {
  LinearFit2D line{};
  line.point = Vector2{0., 2.};
  line.slope = 0.1;
  line.varIntercept = 0.04;
  /// Strip at z = 100: the line is at y = 12, the hit at 15
  const FitTestSpacePoint stripSp{Vector3{0., 15., 100.}, Vector3::UnitX(),
                                  Vector3::UnitY(), 0., 0.5_mm};
  CHECK_CLOSE_REL(pullSq2D(line, stripSp), 9. / (0.25 + 0.04),
                  1.e-9);
  /// Straw at (z, y) = (0, 10) of radius 5, line through the origin with slope
  /// 3/4 (cos = 4/5): the distance to the wire is 8, the residual 3; the line's
  /// uncertainty in y counts by cos^2 across the line
  LinearFit2D tilted{};
  tilted.slope = 0.75;
  tilted.varIntercept = 0.25;
  const FitTestSpacePoint straw{Vector3{0., 10., 0.}, 5._mm, 0.2_mm};
  CHECK_CLOSE_REL(pullSq2D(tilted, straw),
                  9. / (0.04 + 0.25 * 0.64), 1.e-9);
  /// A line tangent to the drift circle
  const FitTestSpacePoint tangent{Vector3{0., 10., 0.}, 8._mm, 0.2_mm};
  CHECK_CLOSE_ABS(pullSq2D(tilted, tangent), 0., 1.e-12);
}

/// Strips and tubes rotated about all axes (up to 0.6 rad): the pull of a hit
/// from the line on x = 0 has unit spread. A strip's true crossing point is
/// drawn in its plane from its measurement errors (solving the plane equations
/// independently of the covariance formula); a tube's wire is placed at its
/// drift radius from a true line with any x.
BOOST_AUTO_TEST_CASE(GpfPullSq2DRotatedSensors) {
  std::mt19937 rng{2412};
  std::uniform_real_distribution<double> uni{-1., 1.};
  std::normal_distribution<double> gauss{0., 1.};
  auto rotation = [&]() {
    return SquareMatrix3{AngleAxis3(0.6 * uni(rng), Vector3::UnitZ()) *
                         AngleAxis3(0.6 * uni(rng), Vector3::UnitY()) *
                         AngleAxis3(0.6 * uni(rng), Vector3::UnitX())};
  };
  constexpr int nTrials{20000};
  for (const int kind : {0, 1, 2}) {
    BOOST_TEST_CONTEXT((kind == 0 ? "1D strip" : kind == 1 ? "2D strip" : "tube")) {
      double sumSq{0.}, maxDist{0.};
      for (int n = 0; n < nTrials; ++n) {
        const SquareMatrix3 rot{rotation()};
        const Vector3 centre{100. * uni(rng), 500. * uni(rng), 300. * uni(rng)};
        LinearFit2D line{};
        line.slope = 1.5 * uni(rng);
        line.point = Vector2{0., 400. * uni(rng)};
        if (kind == 2) {
          /// The true line: on x = 0 in the bending view, any x0 and tanAlpha
          /// do not matter for wires; the wire at distance r from it
          const Vector3 wire{rot.col(0)};
          const Vector3 dir{Vector3{0., line.slope, 1.}.normalized()};
          const Vector3 normal{wire.cross(dir).normalized()};
          const double r{14. * std::abs(uni(rng))};
          const Vector3 onLine{0., line(centre.z()), centre.z()};
          /// a point of the wire at distance r, slid along the wire
          const Vector3 wirePos{onLine + r * normal + 200. * uni(rng) * wire};
          const FitTestSpacePoint tube{rotatedTube(rot, wirePos, r, 0.1_mm)};
          maxDist = std::max(maxDist, pullSq2D(line, tube));
          continue;
        }
        const double sigB{0.5_mm};
        const double sigN{kind == 0 ? 1._m : 5._mm};
        /// A 2D hit's second strip: not always perpendicular to the first
        const Vector3 secondDir{kind == 0 ? rot.col(1)
            : Vector3{(rot.col(1) + 0.3 * uni(rng) * rot.col(0)).normalized()}};
        FitTestSpacePoint strip{centre, rot.col(0), Vector3::UnitY(),
                                kind == 1 ? sigN : 0., sigB};
        strip.setToNextSensor(secondDir);
        if (kind == 0) {
          strip.setStripHalfLength(sigN);
        }
        const Vector3& normal{strip.planeNormal()};
        /// The measured directions: across the strip, and across the second
        /// strip of a 2D hit or along the strip of a 1D hit
        const Vector3 measured{normal.cross(strip.sensorDirection()).normalized()};
        const Vector3 second{kind == 1 ? Vector3{normal.cross(secondDir).normalized()}
                                       : strip.sensorDirection()};
        /// The true crossing: the offsets from the reported point that the
        /// measurement errors allow, in the strip's plane
        SquareMatrix3 eqs{};
        eqs.row(0) = measured.transpose();
        eqs.row(1) = second.transpose();
        eqs.row(2) = normal.transpose();
        const Vector3 offset{eqs.inverse() *
                             Vector3{sigB * gauss(rng), sigN * gauss(rng), 0.}};
        const Vector3 trueCross{centre + offset};
        /// The true line through the crossing with the line's slope
        LinearFit2D truth{line};
        truth.point = Vector2{trueCross.z(), trueCross.y()};
        sumSq += pullSq2D(truth, strip);
      }
      if (kind == 2) {
        BOOST_CHECK_LT(maxDist, 1.e-12);
      } else {
        BOOST_CHECK_CLOSE(std::sqrt(sumSq / nTrials), 1., 2.);
      }
    }
  }
}

/// The beam spot straw: wire in the bucket plane, along the beam axis in the
/// barrel and along the line's slopes in the endcap; the measured quantities of
/// a straw of radius 0
BOOST_AUTO_TEST_CASE(GpfBeamspotStrawGeometry) {
  const BeamspotInfo bs{};
  for (const BeamspotCase& c : beamspotCases()) {
    BOOST_TEST_CONTEXT(c.name) {
      const Transform3 toLocal{c.toGlobal.inverse()};
      const Vector2 slopes{pointingSlopes(bs, toLocal)};
      const BeamspotStraw straw{bs, toLocal, c.deviation, slopes, 3.};
      BOOST_CHECK(straw.localPosition().isApprox(toLocal * bs.position));
      CHECK_CLOSE_ABS(straw.sensorDirection().norm(), 1., 1.e-12);
      CHECK_CLOSE_ABS(straw.sensorDirection().z(), 0., 1.e-12);
      BOOST_CHECK(straw.toNextSensor().isApprox(
          Vector3::UnitZ().cross(straw.sensorDirection())));
      BOOST_CHECK(straw.planeNormal().isApprox(Vector3::UnitZ()));
      BOOST_CHECK(straw.isStraw() && !straw.hasTime());
      BOOST_CHECK(straw.measuresLoc1() && !straw.measuresLoc0());
      CHECK_CLOSE_ABS(straw.driftRadius(), 0., 1.e-12);
      BOOST_CHECK(straw.slopes().isApprox(slopes));
      CHECK_CLOSE_REL(straw.covariance()[toUnderlying(ResidualIdx::bending)],
                      square(bs.radius), 1.e-12);
      /// The wire: the shift of the line in the plane when it is moved along
      /// the beam
      const Vector3 axis{toLocal.linear() * bs.direction};
      const Vector2 shift{axis.head<2>() - axis.z() * slopes};
      CHECK_CLOSE_ABS(
          std::abs(straw.sensorDirection().head<2>().dot(shift.normalized())),
          1., 1.e-12);
      if (c.name == "barrel") {
        CHECK_CLOSE_ABS(std::abs(straw.sensorDirection().y()), 1., 1.e-12);
      } else if (c.name.starts_with("endcap")) {
        /// Radial: along the slopes of the line
        CHECK_CLOSE_ABS(std::abs(straw.sensorDirection().head<2>().dot(
                            slopes.normalized())),
                        1., 1.e-12);
      }
    }
  }
  /// A line parallel to the beam (never a muon): a valid wire all the same
  const Transform3 endcap{beamspotCases()[1].toGlobal.inverse()};
  const BeamspotStraw parallel{bs, endcap, 0., Vector2::Zero(), 3.};
  CHECK_CLOSE_ABS(parallel.sensorDirection().norm(), 1., 1.e-12);
  BOOST_CHECK(std::isfinite(
      parallel.covariance()[toUnderlying(ResidualIdx::nonBending)]));
}

/// The beam spot seen in the bucket plane along the line, against a Monte Carlo
/// of beam spot points (also off the origin and tilted): the variance along the
/// wire (extentNSigma 1, no deviation), across it (the radius with the straw's
/// slope factor), no correlation
BOOST_AUTO_TEST_CASE(GpfBeamspotStrawCovariance) {
  RandomEngine rng{2202};
  constexpr int nPoints{200000};
  for (const BeamspotInfo& bs : {BeamspotInfo{}, displacedBeamspot()}) {
    BeamspotSampler sample{bs};
    for (const BeamspotCase& c : beamspotCases()) {
      BOOST_TEST_CONTEXT(c.name) {
        const Transform3 toLocal{c.toGlobal.inverse()};
        const Vector2 slopes{pointingSlopes(bs, toLocal)};
        const BeamspotStraw straw{bs, toLocal, 0., slopes, 1.};
        const Vector3& centre{straw.localPosition()};
        const Vector2 wire{straw.sensorDirection().head<2>()};
        const Vector2 across{straw.toNextSensor().head<2>()};
        double sumAlong{0.}, sumAcross{0.}, sumCross{0.};
        for (int i = 0; i < nPoints; ++i) {
          /// The point moved along the line onto the plane of the straw
          const Vector3 point{toLocal * sample(rng)};
          const Vector2 inPlane{point.head<2>() -
                                (point.z() - centre.z()) * slopes -
                                centre.head<2>()};
          sumAlong += square(inPlane.dot(wire));
          sumAcross += square(inPlane.dot(across));
          sumCross += inPlane.dot(wire) * inPlane.dot(across);
        }
        const double varAlong{sumAlong / nPoints};
        const double varAcross{sumAcross / nPoints};
        BOOST_TEST_MESSAGE(
            c.name
            << ": along " << std::sqrt(varAlong) << " mm (straw "
            << std::sqrt(
                   straw.covariance()[toUnderlying(ResidualIdx::nonBending)])
            << "), across " << std::sqrt(varAcross) << " mm (straw "
            << std::sqrt(measurementRow(straw, ResidualIdx::bending, slopes).second)
            << ")");
        CHECK_CLOSE_REL(
            straw.covariance()[toUnderlying(ResidualIdx::nonBending)], varAlong,
            0.015);
        CHECK_CLOSE_REL(measurementRow(straw, ResidualIdx::bending, slopes).second,
                        varAcross, 0.015);
        CHECK_CLOSE_ABS(sumCross / nPoints / std::sqrt(varAlong * varAcross),
                        0., 0.01);
        /// The hard half-length: extentNSigma of the spread, the deviation in
        /// quadrature scaled by the shift per unit move along the beam
        const Vector3 axis{toLocal.linear() * bs.direction};
        const double shiftSq{
            (axis.head<2>() - axis.z() * slopes).squaredNorm()};
        const BeamspotStraw bounded{bs, toLocal, c.deviation, slopes, 3.};
        CHECK_CLOSE_REL(
            bounded.covariance()[toUnderlying(ResidualIdx::nonBending)],
            9. * straw.covariance()[toUnderlying(ResidualIdx::nonBending)] +
                square(c.deviation) * shiftSq,
            1.e-9);
      }
    }
  }
}

/// Lines known only in the bending plane against the beam spot, where the
/// region is known by hand: in the barrel (wire along y) the half-length is
/// independent of the line's slope; in the endcap (wire radial) the beam's part
/// of it scales with the line's |tanBeta|
BOOST_AUTO_TEST_CASE(GpfBeamspotStrawIsCrossedBy) {
  const BeamspotInfo bs{};
  const double extentNSigma{3.}, lineNSigma{2.}, lineVar{100.};
  /// A line of the given slope at a given offset in y from the beam spot, at
  /// its depth
  auto lineAt = [&](const BeamspotStraw& straw, const double slope,
                    const double offset) {
    LinearFit2D line{};
    line.point =
        Vector2{straw.localPosition().z(), straw.localPosition().y() + offset};
    line.slope = slope;
    line.varIntercept = lineVar;
    return line;
  };
  for (const BeamspotCase& c : beamspotCases()) {
    if (c.name == "tilted") {
      continue;
    }
    BOOST_TEST_CONTEXT(c.name) {
      const Transform3 toLocal{c.toGlobal.inverse()};
      const Vector2 slopes{pointingSlopes(bs, toLocal)};
      const BeamspotStraw straw{bs, toLocal, c.deviation, slopes, extentNSigma};
      const double tanBeta{slopes.y()};
      const double beamHalfLength{
          std::hypot(extentNSigma * bs.length, c.deviation)};
      for (const double slope : {tanBeta, tanBeta + 0.05, tanBeta - 0.05}) {
        double halfWidth{lineNSigma * std::sqrt(lineVar)};
        if (c.name == "barrel") {
          /// Along y: the length and the radius times tanBeta, the deviation in
          /// quadrature
          halfWidth +=
              std::sqrt(square(extentNSigma) *
                            (square(bs.length) + square(bs.radius * tanBeta)) +
                        square(c.deviation));
        } else {
          /// Along y (radial): the radius, and the beam's half-length times
          /// |tanBeta|
          halfWidth += std::sqrt(square(extentNSigma * bs.radius) +
                                 square(beamHalfLength * tanBeta)) +
                       beamHalfLength * (std::abs(slope) - std::abs(tanBeta));
        }
        BOOST_TEST_CONTEXT("slope " << slope) {
          for (const double sign : {-1., 1.}) {
            BOOST_CHECK(straw.isCrossedBy(
                lineAt(straw, slope, sign * (halfWidth - 1.e-3)), lineNSigma));
            BOOST_CHECK(!straw.isCrossedBy(
                lineAt(straw, slope, sign * (halfWidth + 1.e-3)), lineNSigma));
          }
        }
      }
    }
  }
}

/// Lines from beam spot points (exact lines, no uncertainty), of the straw's
/// slopes or of slopes nearby: with 3 sigma along and across, at least 99% of
/// them cross the straw
BOOST_AUTO_TEST_CASE(GpfBeamspotStrawAcceptance) {
  RandomEngine rng{2302};
  constexpr int nLines{20000};
  for (const BeamspotInfo& bs : {BeamspotInfo{}, displacedBeamspot()}) {
    BeamspotSampler sample{bs};
    for (const BeamspotCase& c : beamspotCases()) {
      const Transform3 toLocal{c.toGlobal.inverse()};
      const Vector2 slopes{pointingSlopes(bs, toLocal)};
      const BeamspotStraw straw{bs, toLocal, 0., slopes, 3.};
      for (const double dSlope : {0., 0.05, -0.05}) {
        BOOST_TEST_CONTEXT(c.name << ", slope change " << dSlope) {
          const Vector2 lineSlopes{slopes.x(), slopes.y() + dSlope};
          int nCrossed{0};
          for (int i = 0; i < nLines; ++i) {
            const Vector3 point{toLocal * sample(rng)};
            LinearFit2D line{};
            line.point = Vector2{point.z(), point.y()};
            line.slope = lineSlopes.y();
            nCrossed += straw.isCrossedBy(line, 3.);
          }
          BOOST_TEST_MESSAGE(c.name << ", slope change " << dSlope << ": "
                                    << 1. * nCrossed / nLines
                                    << " of the lines cross the straw");
          BOOST_CHECK_GE(1. * nCrossed / nLines, 0.99);
          /// A line far from it is not
          LinearFit2D far{};
          far.point = Vector2{straw.localPosition().z(),
                              straw.localPosition().y() + 5._m};
          far.slope = lineSlopes.y();
          BOOST_CHECK(!straw.isCrossedBy(far, 3.));
        }
      }
    }
  }
}

/// The window of the second hits of a pair: a second hit makes a pair line
/// crossing the beam spot exactly when it lies inside it (the line's
/// uncertainty at the beam spot from the first hit's disc and the largest sigma
/// of the second layer, as pairWindow assumes)
BOOST_AUTO_TEST_CASE(GpfBeamspotStrawPairWindow) {
  const BeamspotInfo bs{};
  const double lineNSigma{2.}, maxSigma{15._mm};
  const double zFirst{-150._mm}, zSecond{150._mm};
  for (const BeamspotCase& c : beamspotCases()) {
    const Transform3 toLocal{c.toGlobal.inverse()};
    const Vector2 slopes{pointingSlopes(bs, toLocal)};
    const BeamspotStraw straw{bs, toLocal, c.deviation, slopes, 3.};
    const double zBs{straw.localPosition().z()};
    for (const double yFirst : {0., 200._mm, -500._mm}) {
      BOOST_TEST_CONTEXT(c.name << ", first hit at y " << yFirst) {
        const FitTestSpacePoint first{Vector3{0., yFirst, zFirst}, 10._mm, 0.1_mm};
        const auto [centre, halfWidth]{
            straw.pairWindow(first, zSecond, maxSigma, lineNSigma)};
        BOOST_CHECK_GT(halfWidth, 0.);
        /// The line through the two hits, its uncertainty at the beam spot's
        /// depth
        const double t{(zBs - zFirst) / (zSecond - zFirst)};
        const double varAtBs{bendingSpreadBound(first) * square(1. - t) +
                             square(maxSigma * t)};
        int nInside{0}, nMismatched{0};
        constexpr int nSteps{4000};
        for (int i = 0; i <= nSteps; ++i) {
          const double ySecond{centre + halfWidth * (-3. + 6. * i / nSteps)};
          LinearFit2D line{};
          line.slope = (ySecond - yFirst) / (zSecond - zFirst);
          line.point = Vector2{zBs, yFirst + line.slope * (zBs - zFirst)};
          line.varIntercept = varAtBs;
          const double distance{std::abs(ySecond - centre)};
          /// Away from the edges by a relative 1e-6
          if (std::abs(distance - halfWidth) < 1.e-6 * halfWidth) {
            continue;
          }
          const bool inside{distance < halfWidth};
          nInside += inside;
          nMismatched += (inside != straw.isCrossedBy(line, lineNSigma));
        }
        BOOST_CHECK_GT(nInside, nSteps / 4);
        BOOST_CHECK_EQUAL(nMismatched, 0);
      }
    }
  }
}

/// The beam spot straw in a 3D fit: a line through the beam spot and exact tube
/// hits keeps its parameters; across the wire the beam spot measures the line
/// with sigma = radius times the slope factor (two-point lever arm with the
/// bucket's x extent)
BOOST_AUTO_TEST_CASE(GpfBeamspotStrawInFit) {
  const BeamspotInfo bs{};
  for (const BeamspotCase& c : beamspotCases()) {
    BOOST_TEST_CONTEXT(c.name) {
      const Transform3 toLocal{c.toGlobal.inverse()};
      const Vector2 slopes{pointingSlopes(bs, toLocal)};
      /// The line from the beam spot through the bucket centre (the local
      /// origin)
      const Vector4 truth{lineParameters(0., 0., slopes.x(), slopes.y())};
      LineMoments3D moments{};
      for (const double z : {-200., -170., -140., 140., 170., 200.}) {
        addHitToFit(moments, FitTestSpacePoint{pointOn(truth, z), 0., 0.1_mm},
                    slopes);
      }
      const double sigmaCentre{500._mm};
      moments.add(Vector3::Zero(), Vector3::UnitX(), square(sigmaCentre));
      /// The tubes measure y only and the bucket x at one depth: x needs the
      /// beam spot
      BOOST_CHECK(!moments.fit().has_value());
      const BeamspotStraw straw{bs, toLocal, c.deviation, slopes, 3.};
      addHitToFit(moments, straw, slopes);
      const auto fit{moments.fit()};
      BOOST_REQUIRE(fit.has_value());
      BOOST_CHECK(fit->parameters().isApprox(truth, 1.e-9) ||
                  (fit->parameters() - truth).norm() < 1.e-9);
      /// The residual of the beam spot straw is zero
      const HitResidual res{residual(*fit, straw)};
      CHECK_CLOSE_ABS(res.residual[toUnderlying(ResidualIdx::bending)], 0.,
                      1.e-6);
      /// The line's uncertainty across the wire at the beam spot: at most the
      /// beam spot's
      const Vector2 across{straw.toNextSensor().head<2>()};
      BOOST_CHECK_LE(
          fit->covariance(across, straw.localPosition().z()),
          measurementRow(straw, ResidualIdx::bending, slopes).second * (1. + 1.e-9));
    }
  }
}

/// Line in 3D: direction, position and the covariance of its position along
/// transverse directions, against the Jacobian of the position in the
/// parameters
BOOST_AUTO_TEST_CASE(GpfLinearFit3DPositionAndCovariance) {
  const Vector4 truth{lineParameters(10., -20., 0.1, -0.3)};
  LineMoments3D moments{};
  /// Tubes (y) at seven depths, strips (x) at two, one stereo strip
  for (int i = -3; i <= 3; ++i) {
    moments.add(pointOn(truth, 100. * i), Vector3::UnitY(), 0.01);
  }
  moments.add(pointOn(truth, -350.), Vector3::UnitX(), 100.);
  moments.add(pointOn(truth, 350.), Vector3::UnitX(), 100.);
  moments.add(pointOn(truth, 0.), Vector3{std::cos(0.1), std::sin(0.1), 0.},
              4.);
  const auto fit{moments.fit()};
  BOOST_REQUIRE(fit.has_value());
  BOOST_CHECK((fit->parameters() - truth).norm() < 1.e-9);
  BOOST_CHECK(fit->direction().isApprox(Vector3{0.1, -0.3, 1.}.normalized()));
  BOOST_CHECK(
      fit->position(250.).isApprox(Vector3{10. + 25., -20. - 75., 250.}));
  const auto& cov{fit->covariance()};
  BOOST_CHECK(cov.isApprox(cov.transpose()));
  for (const double z : {-400., 0., 123., 800.}) {
    /// The position at z along d: d.x (x0 + z tanAlpha) + d.y (y0 + z tanBeta)
    auto gradient = [&](const Vector2& d) {
      Vector4 g{};
      g[toUnderlying(ParIndex::x0)] = d.x();
      g[toUnderlying(ParIndex::y0)] = d.y();
      g[toUnderlying(ParIndex::phi)] = d.x() * z;
      g[toUnderlying(ParIndex::theta)] = d.y() * z;
      return g;
    };
    const Vector2 dirA{Vector2{1., 2.}.normalized()};
    const Vector2 dirB{Vector2{-0.3, 1.}.normalized()};
    const Vector4 gA{gradient(dirA)}, gB{gradient(dirB)};
    CHECK_CLOSE_REL(
        fit->covariance(AxisDirection::AxisX, z),
        gradient(Vector2::UnitX()).dot(cov * gradient(Vector2::UnitX())),
        1.e-9);
    CHECK_CLOSE_REL(
        fit->covariance(AxisDirection::AxisY, z),
        gradient(Vector2::UnitY()).dot(cov * gradient(Vector2::UnitY())),
        1.e-9);
    CHECK_CLOSE_REL(fit->covariance(dirA, z), gA.dot(cov * gA), 1.e-9);
    const SquareMatrix2 covAB{fit->covariance(dirA, dirB, z)};
    CHECK_CLOSE_REL(covAB(0, 0), gA.dot(cov * gA), 1.e-9);
    CHECK_CLOSE_REL(covAB(1, 1), gB.dot(cov * gB), 1.e-9);
    CHECK_CLOSE_REL(covAB(0, 1), gA.dot(cov * gB), 1.e-9);
    CHECK_CLOSE_REL(covAB(1, 0), covAB(0, 1), 1.e-12);
  }
  /// Only y measured: x undetermined, no fit
  LineMoments3D onlyY{};
  for (int i = -3; i <= 3; ++i) {
    onlyY.add(pointOn(truth, 100. * i), Vector3::UnitY(), 0.01);
  }
  BOOST_CHECK(!onlyY.fit().has_value());
}

/// The fit with Gaussian measurements: pulls of the four parameters, and the
/// spread of the position at a depth against its covariance
BOOST_AUTO_TEST_CASE(GpfLineMoments3DPulls) {
  RandomEngine rng{2402};
  normal_t gaus{0., 1.};
  const Vector4 truth{lineParameters(10., -20., 0.1, -0.3)};
  constexpr int nToys{5000};
  Vector4 sum{Vector4::Zero()}, sumSq{Vector4::Zero()};
  const Vector2 stereo{std::cos(0.1), std::sin(0.1)};
  for (int t = 0; t < nToys; ++t) {
    LineMoments3D moments{};
    for (int i = -3; i <= 3; ++i) {
      moments.add(pointOn(truth, 100. * i) + 0.1 * gaus(rng) * Vector3::UnitY(),
                  Vector3::UnitY(), 0.01);
    }
    for (const double z : {-350., 350.}) {
      moments.add(pointOn(truth, z) + 10. * gaus(rng) * Vector3::UnitX(),
                  Vector3::UnitX(), 100.);
    }
    const Vector3 stereoDir{stereo.x(), stereo.y(), 0.};
    moments.add(pointOn(truth, 0.) + 2. * gaus(rng) * stereoDir, stereoDir, 4.);
    const auto fit{moments.fit()};
    BOOST_REQUIRE(fit.has_value());
    const Vector4 pull{
        (fit->parameters() - truth)
            .cwiseQuotient(fit->covariance().diagonal().cwiseSqrt())};
    sum += pull;
    sumSq += pull.cwiseAbs2();
  }
  for (int k = 0; k < 4; ++k) {
    BOOST_TEST_MESSAGE("parameter " << k << ": pull mean " << sum[k] / nToys
                                    << ", rms " << std::sqrt(sumSq[k] / nToys));
    BOOST_TEST_CONTEXT("parameter " << k) {
      CHECK_CLOSE_ABS(sum[k] / nToys, 0., 0.05);
      CHECK_CLOSE_REL(std::sqrt(sumSq[k] / nToys), 1., 0.03);
    }
  }
}

/// A measurement added to a fitted line (Kalman update) gives the fit of all
/// the measurements
BOOST_AUTO_TEST_CASE(GpfLinearFit3DAdd) {
  RandomEngine rng{2502};
  normal_t gaus{0., 1.};
  const Vector4 truth{lineParameters(-5., 30., -0.05, 0.4)};
  struct Measurement {
    Vector3 point{};
    Vector3 direction{};
    double variance{};
  };
  std::vector<Measurement> measurements{};
  for (int i = 0; i < 10; ++i) {
    const double z{-450. + 100. * i};
    const double angle{0.3 * i};
    const Vector3 dir{std::cos(angle), std::sin(angle), 0.};
    const double variance{0.5 + 0.3 * i};
    measurements.push_back(
        {pointOn(truth, z) + std::sqrt(variance) * gaus(rng) * dir, dir,
         variance});
  }
  LineMoments3D all{}, first{};
  for (const auto& [i, m] : enumerate(measurements)) {
    all.add(m.point, m.direction, m.variance);
    if (i < 6) {
      first.add(m.point, m.direction, m.variance);
    }
  }
  const auto fitAll{all.fit()};
  auto fitFirst{first.fit()};
  BOOST_REQUIRE(fitAll.has_value() && fitFirst.has_value());
  for (std::size_t i = 6; i < measurements.size(); ++i) {
    fitFirst->add(measurements[i].point, measurements[i].direction,
                  measurements[i].variance);
  }
  BOOST_CHECK((fitFirst->parameters() - fitAll->parameters()).norm() < 1.e-8);
  BOOST_CHECK(fitFirst->covariance().isApprox(fitAll->covariance(), 1.e-8));
}

/// The line in another frame: the same points, the covariance by the numerical
/// Jacobian, the round trip; no line parallel to the new plane
BOOST_AUTO_TEST_CASE(GpfLinearFit3DTransformed) {
  const Vector4 truth{lineParameters(10., -20., 0.1, -0.3)};
  const LinearFit3D line{exactLine(truth, 4.)};
  Transform3 toFrame{Transform3::Identity()};
  toFrame.rotate(AngleAxis3{0.3, Vector3{1., 2., 3.}.normalized()});
  toFrame.pretranslate(Vector3{100., -50., 2000.});
  const auto moved{line.transformed(toFrame)};
  BOOST_REQUIRE(moved.has_value());
  for (const double z : {-500., 0., 700.}) {
    const Vector3 point{toFrame * line.position(z)};
    BOOST_CHECK((moved->position(point.z()) - point).norm() <
                1.e-9 * (1. + point.norm()));
  }
  CHECK_CLOSE_ABS(
      std::abs(moved->direction().dot(toFrame.linear() * line.direction())), 1.,
      1.e-12);
  /// The Jacobian by central differences of the parameters
  SquareMatrix4 jacobian{SquareMatrix4::Zero()};
  for (int k = 0; k < 4; ++k) {
    const double step{k == toUnderlying(ParIndex::x0) ||
                              k == toUnderlying(ParIndex::y0)
                          ? 1.e-3
                          : 1.e-6};
    Vector4 up{truth}, down{truth};
    up[k] += step;
    down[k] -= step;
    const auto movedUp{exactLine(up).transformed(toFrame)};
    const auto movedDown{exactLine(down).transformed(toFrame)};
    BOOST_REQUIRE(movedUp.has_value() && movedDown.has_value());
    jacobian.col(k) =
        (movedUp->parameters() - movedDown->parameters()) / (2. * step);
  }
  const SquareMatrix4 expected{jacobian * line.covariance() *
                               jacobian.transpose()};
  BOOST_CHECK(moved->covariance().isApprox(expected, 1.e-5));
  /// Back to the first frame
  const auto back{moved->transformed(toFrame.inverse())};
  BOOST_REQUIRE(back.has_value());
  BOOST_CHECK((back->parameters() - truth).norm() < 1.e-9);
  BOOST_CHECK(back->covariance().isApprox(line.covariance(), 1.e-9));
  /// A line along z, in a frame whose z is perpendicular to it
  const LinearFit3D alongZ{exactLine(lineParameters(1., 2., 0., 0.))};
  Transform3 turned{Transform3::Identity()};
  turned.rotate(AngleAxis3{0.5 * std::numbers::pi, Vector3::UnitX()});
  BOOST_CHECK(!alongZ.transformed(turned).has_value());
}

/// A deviation of the line in one plane: fully correlated position and slope,
/// added to the covariance of that plane only
BOOST_AUTO_TEST_CASE(GpfLinearFit3DAddDeviation) {
  const LinearFit3D line{exactLine(lineParameters(10., -20., 0.1, -0.3))};
  const double position{5.}, slope{0.01}, zRef{200.};
  for (const AxisDirection axis :
       {AxisDirection::AxisX, AxisDirection::AxisY}) {
    const AxisDirection other{axis == AxisDirection::AxisX
                                  ? AxisDirection::AxisY
                                  : AxisDirection::AxisX};
    LinearFit3D deviated{line};
    deviated.addDeviation(axis, position, slope, zRef);
    BOOST_CHECK(deviated.parameters().isApprox(line.parameters()));
    for (const double z : {-300., 0., 200., 500.}) {
      CHECK_CLOSE_ABS(deviated.covariance(axis, z) - line.covariance(axis, z),
                      square(position + slope * (z - zRef)), 1.e-9);
      CHECK_CLOSE_REL(deviated.covariance(other, z), line.covariance(other, z),
                      1.e-12);
    }
  }
}

/// Printout: each parameter with its uncertainty
BOOST_AUTO_TEST_CASE(GpfLinearFit3DPrint) {
  const LinearFit3D line{exactLine(lineParameters(10., -20., 0.1, -0.3))};
  std::ostringstream ostr{};
  ostr << line;
  const std::string printed{ostr.str()};
  for (const std::string part :
       {"x0: 10.00 +- ", "y0: -20.00 +- ", "tanAlpha: 0.1000 +- ",
        "tanBeta: -0.3000 +- "}) {
    BOOST_CHECK_MESSAGE(printed.find(part) != std::string::npos,
                        printed << " misses " << part);
  }
}

/// The measured components of the hits, their directions and variances: for
/// sensors along x in planes of constant z, across the sensor with the straws'
/// slope factor (the sign of a straw's direction is a convention)
BOOST_AUTO_TEST_CASE(GpfMeasurementRow) {
  const Vector2 slopes{0.2, 0.5};
  /// Tube along x: y, the disc (drift radius and its uncertainty) times 1 +
  /// tanBeta^2
  const FitTestSpacePoint tube{Vector3{0., 10., 20.}, 4._mm, 0.1_mm};
  BOOST_CHECK(measures(tube, ResidualIdx::bending) &&
              !measures(tube, ResidualIdx::nonBending));
  const auto [tubeDir, tubeVar] = measurementRow(tube, ResidualIdx::bending, slopes);
  BOOST_CHECK(tubeDir.cwiseAbs().isApprox(Vector2::UnitY()));
  CHECK_CLOSE_REL(tubeVar, (0.01 + 16.) * (1. + 0.25), 1.e-9);
  CHECK_CLOSE_REL(measurementRow(tube, ResidualIdx::bending, Vector2::Zero()).second,
                  0.01 + 16., 1.e-9);
  /// Tube with a second coordinate along the wire: x, its own variance
  const FitTestSpacePoint twin{Vector3{0., 10., 20.}, 4._mm, 0.1_mm, 50._mm};
  BOOST_CHECK(measures(twin, ResidualIdx::nonBending));
  const auto [twinDir, twinVar] = measurementRow(twin, ResidualIdx::nonBending, slopes);
  BOOST_CHECK(twinDir.cwiseAbs().isApprox(Vector2::UnitX()));
  CHECK_CLOSE_REL(twinVar, 2500., 1.e-9);
  /// Wire rotated in the plane: across it, the slope across it in the slope
  /// factor
  const Vector3 wire{Vector3{1., 0.5, 0.}.normalized()};
  const FitTestSpacePoint rotated{Vector3{0., 10., 20.}, wire, 4._mm, 0.1_mm};
  const Vector2 acrossWire{Vector2{-wire.y(), wire.x()}};
  const auto [rotDir, rotVar] = measurementRow(rotated, ResidualIdx::bending, slopes);
  CHECK_CLOSE_ABS(std::abs(rotDir.dot(acrossWire)), 1., 1.e-12);
  CHECK_CLOSE_REL(rotVar, (0.01 + 16.) * (1. + square(acrossWire.dot(slopes))), 1.e-9);
  /// Combined strip: y across the eta strip, x across the second strip, no
  /// slope factor
  const FitTestSpacePoint combined{Vector3{0., 10., 20.}, Vector3::UnitX(),
                                   Vector3::UnitY(), 5._mm, 0.5_mm};
  BOOST_CHECK(measures(combined, ResidualIdx::bending) &&
              measures(combined, ResidualIdx::nonBending));
  const auto [bendDir, bendVar] = measurementRow(combined, ResidualIdx::bending, slopes);
  const auto [nonBendDir, nonBendVar] =
      measurementRow(combined, ResidualIdx::nonBending, slopes);
  BOOST_CHECK(bendDir.isApprox(Vector2::UnitY()));
  BOOST_CHECK(nonBendDir.cwiseAbs().isApprox(Vector2::UnitX()));
  CHECK_CLOSE_REL(bendVar, 0.25, 1.e-9);
  CHECK_CLOSE_REL(nonBendVar, 25., 1.e-9);
  /// Phi-only strip (along y): x, across its own strip
  const FitTestSpacePoint phiStrip{Vector3{0., 10., 20.}, Vector3::UnitY(),
                                   Vector3::UnitX(), 5._mm, 0.};
  BOOST_CHECK(!measures(phiStrip, ResidualIdx::bending) &&
              measures(phiStrip, ResidualIdx::nonBending));
  BOOST_CHECK(measurementRow(phiStrip, ResidualIdx::nonBending, slopes)
                  .first.cwiseAbs()
                  .isApprox(Vector2::UnitX()));
}

/// The measurement rows of rotated sensors (about all axes, up to 0.6 rad),
/// against the geometry: moving the line by v at the hit's depth changes a
/// tube's 3D distance from its wire by |n_xy| <row, v>, and a strip's offset of
/// the line's crossing with its plane, along the direction it measures, by
/// |row| <row, v>; the variance is the sensor's divided by that factor squared
BOOST_AUTO_TEST_CASE(GpfMeasurementRowRotatedSensors) {
  RandomEngine rng{813};
  std::uniform_real_distribution<double> uni{-1., 1.};
  double maxDev{0.};
  for (int n = 0; n < 6000; ++n) {
    const SquareMatrix3 rot{randomRotation(rng, 0.6)};
    const Vector2 slopes{0.3 * uni(rng), uni(rng)};
    const Vector3 lineDir{slopes.x(), slopes.y(), 1.};
    const Vector3 hitPos{300. * uni(rng), 2000. * uni(rng), 300. * uni(rng)};
    /// Two lines through the hit's depth, displaced by v from each other
    const Vector3 lineA{hitPos + Vector3{20. * uni(rng), 20. * uni(rng), 0.}};
    const Vector3 lineB{lineA + Vector3{5. * uni(rng), 5. * uni(rng), 0.}};
    const Vector2 v{(lineB - lineA).head<2>()};
    const int kind{n % 4};
    if (kind == 0) {
      const FitTestSpacePoint tube{rotatedTube(rot, hitPos, 3._mm, 0.1_mm)};
      const auto [row, variance] = measurementRow(tube, ResidualIdx::bending, slopes);
      const Vector3 normal{tube.sensorDirection().cross(lineDir).normalized()};
      const double scale{normal.head<2>().norm()};
      auto distance = [&](const Vector3& onLine) { return (onLine - hitPos).dot(normal); };
      maxDev = std::max(maxDev, std::abs(distance(lineB) - distance(lineA) -
                                         scale * row.dot(v)));
      maxDev = std::max(maxDev, std::abs(variance * square(scale) - (0.01 + 9.)) / 9.);
      continue;
    }
    /// Strips: 1D eta (kind 1), 1D phi (kind 2), combined (kind 3, both)
    const bool phi{kind == 2};
    FitTestSpacePoint strip{hitPos, phi ? rot.col(1) : rot.col(0),
                            phi ? rot.col(0) : rot.col(1), (phi || kind == 3) ? 2._mm : 0.,
                            phi ? 0. : 0.5_mm};
    const Vector3& planeNormal{strip.planeNormal()};
    for (const ResidualIdx idx : {ResidualIdx::bending, ResidualIdx::nonBending}) {
      if (!measures(strip, idx)) {
        continue;
      }
      const Vector3& stripDir{idx == ResidualIdx::nonBending && strip.measuresLoc1()
                                  ? strip.toNextSensor()
                                  : strip.sensorDirection()};
      const Vector3 measured{planeNormal.cross(stripDir)};
      /// Where each line crosses the sensor's plane, along the measured direction
      auto offset = [&](const Vector3& onLine) {
        const double lambda{(hitPos - onLine).dot(planeNormal) / lineDir.dot(planeNormal)};
        return (onLine + lambda * lineDir - hitPos).dot(measured);
      };
      const auto [row, variance] = measurementRow(strip, idx, slopes);
      const Vector2 fullRow{(measured - planeNormal * measured.dot(lineDir) /
                                            planeNormal.dot(lineDir)).head<2>()};
      maxDev = std::max(maxDev, std::abs(offset(lineB) - offset(lineA) - fullRow.dot(v)));
      maxDev = std::max(maxDev, std::abs(row.dot(fullRow) - fullRow.norm()));
      maxDev = std::max(maxDev, std::abs(variance * fullRow.squaredNorm() -
                                         strip.covariance()[toUnderlying(idx)]) /
                                    strip.covariance()[toUnderlying(idx)]);
    }
  }
  BOOST_TEST_MESSAGE("measurement rows of rotated sensors: max deviation " << maxDev);
  BOOST_CHECK_LT(maxDev, 1.e-9);
}

/// Hits added to a fit: exact tube wires (drift radius 0) and strips give the
/// line back, the same as their measurements added one by one
BOOST_AUTO_TEST_CASE(GpfAddHitToFit) {
  const Vector4 truth{lineParameters(10., -20., 0.1, -0.3)};
  const Vector2 slopes{0.1, -0.3};
  std::vector<FitTestSpacePoint> hits{};
  for (int i = -3; i <= 3; ++i) {
    hits.emplace_back(pointOn(truth, 50. * i), 0., 0.1_mm);
  }
  hits.emplace_back(pointOn(truth, -300.), Vector3::UnitX(), Vector3::UnitY(),
                    5._mm, 0.5_mm);
  hits.emplace_back(pointOn(truth, 300.), Vector3::UnitY(), Vector3::UnitX(),
                    5._mm, 0.);
  LineMoments3D moments{}, byHand{};
  for (const FitTestSpacePoint& hit : hits) {
    addHitToFit(moments, hit, slopes);
    for (const ResidualIdx idx :
         {ResidualIdx::bending, ResidualIdx::nonBending}) {
      if (measures(hit, idx)) {
        const auto [dir, variance] = measurementRow(hit, idx, slopes);
        byHand.add(hit.localPosition(), Vector3{dir.x(), dir.y(), 0.}, variance);
      }
    }
  }
  const auto fit{moments.fit()};
  const auto fitByHand{byHand.fit()};
  BOOST_REQUIRE(fit.has_value() && fitByHand.has_value());
  BOOST_CHECK((fit->parameters() - truth).norm() < 1.e-9);
  BOOST_CHECK(fit->covariance().isApprox(fitByHand->covariance(), 1.e-12));
  /// The same hits added to a fitted line
  LinearFit3D updated{exactLine(truth, 1.e4)};
  LineMoments3D withPrior{};
  for (const double z : {-300., -100., 100., 300.}) {
    withPrior.add(pointOn(truth, z), Vector3::UnitX(), 1.e4);
    withPrior.add(pointOn(truth, z), Vector3::UnitY(), 1.e4);
  }
  for (const FitTestSpacePoint& hit : hits) {
    addHitToFit(updated, hit, slopes);
    addHitToFit(withPrior, hit, slopes);
  }
  BOOST_CHECK(
      updated.covariance().isApprox(withPrior.fit()->covariance(), 1.e-8));
}

/// A line crosses a 1D sensor within its half-length plus nSigma of the line's
/// uncertainty along the sensor
BOOST_AUTO_TEST_CASE(GpfCrossesSensor) {
  const Vector4 truth{lineParameters(10., -20., 0.1, -0.3)};
  const LinearFit3D line{exactLine(truth, 25.)};
  const double nSigma{2.}, halfLength{500._mm}, z{100._mm};
  const Vector3 onLine{pointOn(truth, z)};
  const double angle{0.2};
  struct Sensor {
    std::string name{};
    Vector3 along{};
    Vector3 across{};
    bool phiOnly{false};
  };
  for (const Sensor& s :
       {Sensor{"eta strip", Vector3::UnitX(), Vector3::UnitY(), false},
        Sensor{"stereo strip", Vector3{std::cos(angle), std::sin(angle), 0.},
               Vector3{-std::sin(angle), std::cos(angle), 0.}, false},
        Sensor{"phi strip", Vector3::UnitY(), Vector3::UnitX(), true},
        Sensor{"tube", Vector3::UnitX(), Vector3::UnitY(), false}}) {
    BOOST_TEST_CONTEXT(s.name) {
      const double lineSigma{
          std::sqrt(line.covariance(Vector2{s.along.head<2>()}, z))};
      if (s.along.isApprox(Vector3::UnitX())) {
        CHECK_CLOSE_REL(lineSigma,
                        std::sqrt(line.covariance(AxisDirection::AxisX, z)),
                        1.e-12);
      }
      const double reach{halfLength + nSigma * lineSigma};
      for (const double sign : {-1., 1.}) {
        for (const auto& [factor, crossed] :
             {std::pair{1. - 1.e-6, true}, std::pair{1. + 1.e-6, false}}) {
          /// The sensor's centre, off the line along the sensor
          const Vector3 centre{onLine - sign * factor * reach * s.along};
          FitTestSpacePoint sensor{
              s.name == "tube" ? FitTestSpacePoint{centre, 3._mm, 0.1_mm}
                               : FitTestSpacePoint{centre, s.along, s.across,
                                                   s.phiOnly ? 1._mm : 0.,
                                                   s.phiOnly ? 0. : 1._mm}};
          sensor.setStripHalfLength(halfLength);
          BOOST_CHECK_EQUAL(crossesSensor(line, sensor, nSigma), crossed);
        }
      }
    }
  }
}

/// A line crosses a rotated 1D sensor (about all axes, up to 0.6 rad) exactly
/// within its half-length: its crossing with the sensor's plane, along the
/// sensor (an exact line, nSigma 0)
BOOST_AUTO_TEST_CASE(GpfCrossesSensorRotated) {
  RandomEngine rng{814};
  std::uniform_real_distribution<double> uni{-1., 1.};
  const Vector4 truth{lineParameters(10., -20., 0.1, -0.3)};
  const LinearFit3D line{exactLine(truth, 1.e-12)};
  const double halfLength{500._mm};
  int nWrong{0};
  for (int n = 0; n < 3000; ++n) {
    const SquareMatrix3 rot{randomRotation(rng, 0.6)};
    /// The line's crossing with the sensor's plane, and the sensor's centre
    /// along the sensor from it
    const Vector3 crossing{pointOn(truth, 300. * uni(rng))};
    const int kind{n % 3};
    const Vector3 along{kind == 2 ? rot.col(1) : rot.col(0)};
    for (const double sign : {-1., 1.}) {
      for (const auto& [factor, crossed] :
           {std::pair{1. - 1.e-6, true}, std::pair{1. + 1.e-6, false}}) {
        const Vector3 centre{crossing - sign * factor * halfLength * along};
        FitTestSpacePoint sensor{
            kind == 0 ? rotatedTube(rot, centre, 3._mm, 0.1_mm)
            : kind == 1 ? FitTestSpacePoint{centre, rot.col(0), rot.col(1), 0., 1._mm}
                        : FitTestSpacePoint{centre, rot.col(1), rot.col(0), 1._mm, 0.}};
        sensor.setStripHalfLength(halfLength);
        nWrong += (crossesSensor(line, sensor, 0.) != crossed);
      }
    }
  }
  BOOST_CHECK_EQUAL(nWrong, 0);
}

/// Residuals of hits against a line, with the line's uncertainty: by hand for a
/// tube and a combined strip; chi2 of independent hits distributed with nDof
/// degrees of freedom
BOOST_AUTO_TEST_CASE(GpfResidual) {
  const Vector4 truth{lineParameters(10., -20., 0.1, -0.3)};
  const LinearFit3D line{exactLine(truth, 4.)};
  constexpr auto iBend{toUnderlying(ResidualIdx::bending)};
  constexpr auto iNonBend{toUnderlying(ResidualIdx::nonBending)};
  const double z{150._mm};
  const Vector3 onLine{pointOn(truth, z)};
  /// Tube 3 mm above the line, drift radius 2 mm: the disc's variance with the
  /// slope factor
  const FitTestSpacePoint tube{onLine + Vector3{0., 3._mm, 0.}, 2._mm, 0.1_mm};
  const HitResidual tubeRes{residual(line, tube)};
  BOOST_CHECK_EQUAL(tubeRes.nDof, 1u);
  CHECK_CLOSE_ABS(std::abs(tubeRes.residual[iBend]), 3., 1.e-9);
  CHECK_CLOSE_ABS(tubeRes.residual[iNonBend], 0., 1.e-12);
  const double tubeVar{(0.01 + 4.) * (1. + 0.09) +
                       line.covariance(AxisDirection::AxisY, z)};
  CHECK_CLOSE_REL(tubeRes.covariance(iBend, iBend), tubeVar, 1.e-9);
  CHECK_CLOSE_REL(tubeRes.chi2(), 9. / tubeVar, 1.e-9);
  /// Combined strip off by (4, -2): both components, the line's 2x2 covariance
  const FitTestSpacePoint strip{onLine + Vector3{4._mm, -2._mm, 0.},
                                Vector3::UnitX(), Vector3::UnitY(), 5._mm,
                                0.5_mm};
  const HitResidual stripRes{residual(line, strip)};
  BOOST_CHECK_EQUAL(stripRes.nDof, 2u);
  const Vector2 slopes{0.1, -0.3};
  const Vector2 dirBend{measurementRow(strip, ResidualIdx::bending, slopes).first};
  const Vector2 dirNonBend{measurementRow(strip, ResidualIdx::nonBending, slopes).first};
  CHECK_CLOSE_ABS(stripRes.residual[iBend], -2., 1.e-9);
  CHECK_CLOSE_ABS(stripRes.residual[iNonBend], dirNonBend.dot(Vector2{4., -2.}),
                  1.e-9);
  SquareMatrix2 expected{SquareMatrix2::Zero()};
  expected(iBend, iBend) = 0.25 + line.covariance(dirBend, z);
  expected(iNonBend, iNonBend) = 25. + line.covariance(dirNonBend, z);
  expected(iBend, iNonBend) = expected(iNonBend, iBend) =
      line.covariance(dirBend, dirNonBend, z)(0, 1);
  BOOST_CHECK(stripRes.covariance.isApprox(expected, 1.e-9));
  const double det{expected.determinant()};
  const Vector2& r{stripRes.residual};
  const double chi2{(expected(1, 1) * square(r[0]) -
                     2. * expected(0, 1) * r[0] * r[1] +
                     expected(0, 0) * square(r[1])) /
                    det};
  CHECK_CLOSE_REL(stripRes.chi2(), chi2, 1.e-9);
  /// Phi-only strip: the non-bending component only
  const FitTestSpacePoint phiStrip{onLine + Vector3{4._mm, 0., 0.},
                                   Vector3::UnitY(), Vector3::UnitX(), 5._mm,
                                   0.};
  const HitResidual phiRes{residual(line, phiStrip)};
  BOOST_CHECK_EQUAL(phiRes.nDof, 1u);
  CHECK_CLOSE_ABS(std::abs(phiRes.residual[iNonBend]), 4., 1.e-9);
  CHECK_CLOSE_ABS(phiRes.residual[iBend], 0., 1.e-12);

  /// Lines fitted to Gaussian hits, against a new hit: mean chi2 = nDof
  RandomEngine rng{2602};
  normal_t gaus{0., 1.};
  constexpr int nToys{20000};
  double sumTube{0.}, sumStrip{0.};
  for (int t = 0; t < nToys; ++t) {
    LineMoments3D moments{};
    for (int i = -3; i <= 3; ++i) {
      moments.add(pointOn(truth, 50. * i) + 0.1 * gaus(rng) * Vector3::UnitY(),
                  Vector3::UnitY(), 0.01);
    }
    for (const double zx : {-300., 300.}) {
      moments.add(pointOn(truth, zx) + 3. * gaus(rng) * Vector3::UnitX(),
                  Vector3::UnitX(), 9.);
    }
    const auto fit{moments.fit()};
    BOOST_REQUIRE(fit.has_value());
    /// A drift radius error is across the line: in y, times sqrt(1 + tanBeta^2)
    const FitTestSpacePoint newTube{
        pointOn(truth, 500.) +
            0.1 * std::sqrt(1.09) * gaus(rng) * Vector3::UnitY(),
        0., 0.1_mm};
    sumTube += residual(*fit, newTube).chi2();
    const FitTestSpacePoint newStrip{
        pointOn(truth, 600.) + Vector3{5. * gaus(rng), 0.5 * gaus(rng), 0.},
        Vector3::UnitX(), Vector3::UnitY(), 5._mm, 0.5_mm};
    sumStrip += residual(*fit, newStrip).chi2();
  }
  BOOST_TEST_MESSAGE("mean chi2: tube " << sumTube / nToys
                                        << ", combined strip "
                                        << sumStrip / nToys);
  CHECK_CLOSE_REL(sumTube / nToys, 1., 0.04);
  CHECK_CLOSE_REL(sumStrip / nToys, 2., 0.04);
}

/// Residuals of hits of rotated chambers (about all axes, up to 0.6 rad) against
/// an exact line: a tube's residual, scaled to the 3D distance from its wire
/// (stored anywhere along it), is its drift radius; smeared strips (1D eta and
/// phi, combined) have chi2 per degree of freedom 1
BOOST_AUTO_TEST_CASE(GpfResidualRotatedSensors) {
  RandomEngine rng{815};
  std::uniform_real_distribution<double> uni{-1., 1.};
  normal_t gaus{0., 1.};
  const double sigTube{0.1_mm}, sigStrip{0.3_mm}, halfLength{500._mm};
  double maxTube{0.}, sumChi2{0.}, nDof{0.};
  for (int c = 0; c < 3000; ++c) {
    const SquareMatrix3 rot{randomRotation(rng, 0.6)};
    const Vector3 ex{rot.col(0)}, ey{rot.col(1)}, ez{rot.col(2)};
    const Vector4 truth{lineParameters(300. * uni(rng), 3000. * uni(rng),
                                       0.3 * uni(rng), uni(rng))};
    const Vector3 lineP{pointOn(truth, 0.)};
    const Vector3 lineD{pointOn(truth, 1.) - lineP};
    const LinearFit3D line{exactLine(truth, 1.e-12)};
    const Vector3 centre{lineP + Vector3{200. * uni(rng), 50. * uni(rng), 0.}};
    for (int l = 0; l < 9; ++l) {
      const Vector3 planeP{centre + (l - 4.) * 40._mm * ez};
      const Vector3 cross{lineP + (planeP - lineP).dot(ez) / lineD.dot(ez) * lineD};
      if (l < 6) {
        /// A tube near the crossing, stored at a random point along its wire
        const Vector3 wireP{cross + 14._mm * uni(rng) * ey};
        const Vector3 n{ex.cross(lineD)};
        const double r{std::abs((wireP - lineP).dot(n)) / n.norm()};
        const FitTestSpacePoint tube{
            rotatedTube(rot, wireP + 800. * uni(rng) * ex, r, sigTube)};
        const HitResidual res{residual(line, tube)};
        /// The covariance is the disc over |n_xy|^2 (the line's is negligible)
        const double distance{std::abs(res.residual[toUnderlying(ResidualIdx::bending)]) *
                              std::sqrt((square(sigTube) + square(r)) /
                                        res.covariance(1, 1))};
        maxTube = std::max(maxTube, std::abs(distance - r));
        continue;
      }
      const bool phi{l == 7}, combined{l == 8};
      const Vector3 stripDir{phi ? ey : ex};
      const Vector3 toNext{phi ? ex : ey};
      const double alongTrue{combined ? 0. : halfLength * uni(rng)};
      Vector3 pos{cross - alongTrue * stripDir +
                  sigStrip * gaus(rng) * ez.cross(stripDir)};
      if (combined) {
        pos += sigStrip * gaus(rng) * ez.cross(toNext);
      }
      FitTestSpacePoint strip{pos, stripDir, toNext,
                              (phi || combined) ? sigStrip : 0., phi ? 0. : sigStrip};
      if (!combined) {
        strip.setStripHalfLength(halfLength);
      }
      const HitResidual res{residual(line, strip)};
      sumChi2 += res.chi2();
      nDof += res.nDof;
    }
  }
  BOOST_TEST_MESSAGE("rotated sensors: max |tube distance - r| " << maxTube
                     << " mm, strip chi2 per dof " << sumChi2 / nDof);
  BOOST_CHECK_LT(maxTube, 1.e-9);
  CHECK_CLOSE_REL(sumChi2 / nDof, 1., 0.04);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
