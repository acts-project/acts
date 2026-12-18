// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/StripSpacePointCalibrationDetails.hpp"
#include "Acts/Seeding/SpacePointKalmanFilter.hpp"
#include "Acts/SpacePointFormation/detail/StripSpacePointCalibrationImpl.hpp"

#include <array>
#include <cmath>
#include <numbers>
#include <optional>
#include <ostream>
#include <utility>
#include <vector>

using namespace Acts;
using namespace Acts::UnitLiterals;
using namespace Acts::Experimental;

namespace {

/// Helix from the beamline in a uniform field along z.
struct Helix {
  double pT = 1_GeV;
  double eta = 0.5;
  double phi0 = 0.3;
  double q = 1;
  double z0 = 10_mm;
  double bz = 2_T;

  double radius() const { return pT / (std::abs(q) * bz); }
  /// +1 counter-clockwise, -1 clockwise
  double helicity() const { return q * bz > 0 ? -1. : 1.; }
  double cotTheta() const { return std::sinh(eta); }

  /// at transverse arc length s
  Vector3 position(double s) const {
    const double R = radius();
    const double h = helicity();
    const double phi = phi0 + h * s / R;
    return {h * R * (std::sin(phi) - std::sin(phi0)),
            -h * R * (std::cos(phi) - std::cos(phi0)), z0 + s * cotTheta()};
  }
  /// transverse direction at transverse arc length s
  double phi(double s) const { return phi0 + helicity() * s / radius(); }

  double sAtRadius(double rho) const {
    return 2 * radius() * std::asin(rho / (2 * radius()));
  }
  double sAtZ(double z) const { return (z - z0) / cotTheta(); }
};

struct HelixCase {
  double pT;
  double eta;
  double q;
  bool discs;
};

[[maybe_unused]] std::ostream& operator<<(std::ostream& os,
                                          const HelixCase& c) {
  return os << "pT " << c.pT << " eta " << c.eta << " q " << c.q
            << (c.discs ? " discs" : " barrel");
}

constexpr std::array<double, 5> kBarrelRadii = {34, 99, 160, 228, 291};
constexpr std::array<double, 5> kDiscZ = {300, 400, 550, 700, 900};

/// Space points along the helix, inwards as GBTS fits, and the arc length at
/// the innermost one.
std::pair<std::vector<SpacePointKalmanFilterInput>, double> helixInputs(
    const Helix& h, bool discs) {
  std::vector<SpacePointKalmanFilterInput> out;
  double s = 0;
  for (const double w : discs ? kDiscZ : kBarrelRadii) {
    s = discs ? h.sAtZ(w) : h.sAtRadius(w);
    const Vector3 p = h.position(s);
    out.insert(out.begin(), {.x = static_cast<float>(p.x()),
                             .y = static_cast<float>(p.y()),
                             .z = static_cast<float>(p.z()),
                             .r = static_cast<float>(std::hypot(p.x(), p.y())),
                             .measuresR = discs,
                             .stripHalfVector = std::nullopt});
  }
  return {out, discs ? h.sAtZ(kDiscZ.front()) : h.sAtRadius(kBarrelRadii[0])};
}

SpacePointKalmanFilter::State fit(
    const SpacePointKalmanFilter& filter,
    const std::vector<SpacePointKalmanFilterInput>& nodes,
    const SpacePointKalmanFilterStep& step) {
  SpacePointKalmanFilter::State state = filter.initialize(nodes[0], nodes[1]);
  for (std::size_t k = 1; k < nodes.size(); ++k) {
    const auto p = filter.predict(state, nodes[k], step);
    BOOST_REQUIRE(p.ok());
    state = filter.apply(*p);
  }
  return state;
}

constexpr auto kBz = static_cast<float>(2_T);
constexpr float kRadLen = 0.025f;

const std::vector<HelixCase> kHelixCases = {
    {0.6_GeV, 0.2, 1, false}, {0.6_GeV, 0.2, -1, false},
    {1_GeV, 1.2, 1, false},   {10_GeV, -0.8, -1, false},
    {0.8_GeV, 2.2, 1, true},  {5_GeV, 2.6, -1, true},
};

}  // namespace

BOOST_AUTO_TEST_SUITE(SeedingSuite)

// A noise-free helix gives back its parameters at the innermost space point.
BOOST_DATA_TEST_CASE(HelixParameters, boost::unit_test::data::make(kHelixCases),
                     c) {
  const Helix h{.pT = c.pT, .eta = c.eta, .q = c.q};
  const auto [nodes, s] = helixInputs(h, c.discs);
  const SpacePointKalmanFilter filter({});
  const auto par =
      filter.parameters(fit(filter, nodes, {.bz = kBz, .radLen = kRadLen}));

  BOOST_CHECK_SMALL(
      (par.position.template cast<double>() - h.position(s)).norm(), 0.1_mm);
  // the fit runs inwards, against the helix
  const double phi = std::atan2(-par.direction.y(), -par.direction.x());
  BOOST_CHECK_SMALL(std::remainder(phi - h.phi(s), 2 * std::numbers::pi), 1e-3);
  BOOST_CHECK_CLOSE(par.cotTheta, h.cotTheta(), 0.5);
  // one linearised pass from q/pT = 0; the discs have a short lever arm
  BOOST_CHECK_CLOSE(par.qOverPt, h.q / h.pT, 5.);
}

// A fit carried back to the outermost space point starts a new fit there with
// its direction and q/pT: a second linearised pass, closer to the helix.
BOOST_DATA_TEST_CASE(InitializeStateFromAFit,
                     boost::unit_test::data::make(kHelixCases), c) {
  const Helix h{.pT = c.pT, .eta = c.eta, .q = c.q};
  const auto [nodes, s] = helixInputs(h, c.discs);
  const SpacePointKalmanFilter filter({});
  const SpacePointKalmanFilterStep step{.bz = kBz, .radLen = kRadLen};
  const SpacePointKalmanFilter::State first = fit(filter, nodes, step);

  SpacePointKalmanFilter::State back = first;
  for (std::size_t k = nodes.size() - 1; k-- > 0;) {
    const auto p = filter.predict(back, nodes[k], {.bz = kBz});
    BOOST_REQUIRE(p.ok());
    back = p->state;
  }
  SpacePointKalmanFilter::State state = filter.initializeState(back, nodes[0]);
  BOOST_CHECK_EQUAL(state.transverse[2], first.transverse[2]);
  BOOST_CHECK_EQUAL(state.longitudinal[1], first.longitudinal[1]);
  BOOST_CHECK(state.transverseCov ==
              filter.initialize(nodes[0], nodes[1]).transverseCov);
  for (std::size_t k = 1; k < nodes.size(); ++k) {
    const auto p = filter.predict(state, nodes[k], step);
    BOOST_REQUIRE(p.ok());
    state = filter.apply(*p);
  }

  const double qOverPt = h.q / h.pT;
  BOOST_CHECK_LE(std::abs(filter.parameters(state).qOverPt - qOverPt),
                 std::abs(filter.parameters(first).qOverPt - qOverPt));
  BOOST_CHECK_CLOSE(filter.parameters(state).qOverPt, qOverPt, 1.);
}

// A strip space point at the centre of its strips lands where the helix
// crosses the stereo pair, with the fitted state stepped to it; a state that
// knows its direction less well leaves it a larger error along the strip.
BOOST_AUTO_TEST_CASE(CalibrateStripOnTheHelix) {
  constexpr double kGap = 2_mm;
  constexpr double kHalfStereo = 13e-3;
  constexpr float kHalfLength = 24.f;
  constexpr double kAlong = 10_mm;

  const Helix h;
  const auto [nodes, s] = helixInputs(h, false);
  const SpacePointKalmanFilter filter({});
  const SpacePointKalmanFilterStep step{.bz = kBz, .radLen = kRadLen};
  const std::vector<SpacePointKalmanFilterInput> head(nodes.begin(),
                                                      nodes.end() - 1);
  const SpacePointKalmanFilter::State state = fit(filter, head, step);

  // the outer sensor at the innermost radius, the inner one a gap below it
  const Vector3 outer = h.position(s);
  const Vector3 inner = h.position(h.sAtRadius(kBarrelRadii[0] - kGap));
  const double phi = std::atan2(outer.y(), outer.x());
  const Vector3 across(-std::sin(phi), std::cos(phi), 0);
  const Vector3 outerAxis =
      std::sin(kHalfStereo) * across + std::cos(kHalfStereo) * Vector3::UnitZ();
  const Vector3 innerAxis = -std::sin(kHalfStereo) * across +
                            std::cos(kHalfStereo) * Vector3::UnitZ();
  // the helix crosses both strips kAlong from their centres
  const Vector3 outerCenter = outer - kAlong * outerAxis;
  const Vector3 innerCenter = inner - kAlong * innerAxis;
  const auto toArray = [](const Vector3& v) {
    return std::array<float, 3>{static_cast<float>(v.x()),
                                static_cast<float>(v.y()),
                                static_cast<float>(v.z())};
  };
  const OuterStripSpacePointCalibrationDetailsDerived pair =
      Acts::detail::deriveOuterStripSpacePointCalibrationDetails(
          toArray(kHalfLength * innerAxis), toArray(kHalfLength * outerAxis),
          toArray(outerCenter - innerCenter), toArray(outerCenter));

  SpacePointKalmanFilterInput nominal = nodes.back();
  nominal.x = static_cast<float>(outerCenter.x());
  nominal.y = static_cast<float>(outerCenter.y());
  nominal.z = static_cast<float>(outerCenter.z());
  nominal.r = static_cast<float>(std::hypot(outerCenter.x(), outerCenter.y()));
  nominal.stripHalfVector = toArray(kHalfLength * outerAxis);

  const auto prediction = filter.predict(state, nominal, step);
  BOOST_REQUIRE(prediction.ok());
  const SpacePointKalmanFilter::State& stepped = prediction->state;
  const SpacePointKalmanFilterInput calibrated =
      filter.calibrateStrip(stepped, nominal, pair, 1.1f);
  BOOST_CHECK_SMALL(
      (Vector3(calibrated.x, calibrated.y, calibrated.z) - outer).norm(),
      0.3_mm);
  BOOST_CHECK_LT(calibrated.stripLengthFraction,
                 std::numbers::inv_sqrt3_v<float>);

  SpacePointKalmanFilter::State unsure = stepped;
  unsure.transverseCov[3] *= 100;
  BOOST_CHECK_GT(
      filter.calibrateStrip(unsure, nominal, pair, 1.1f).stripLengthFraction,
      calibrated.stripLengthFraction);
}

// The gate is the caller's: an outlier shows in the chi2 of the prediction.
BOOST_AUTO_TEST_CASE(OutlierChi2) {
  const Helix h;
  const auto [nodes, s] = helixInputs(h, false);
  const SpacePointKalmanFilter filter({});
  const SpacePointKalmanFilterStep step{.bz = kBz, .radLen = kRadLen};
  const std::vector<SpacePointKalmanFilterInput> head(nodes.begin(),
                                                      nodes.end() - 1);
  const auto state = fit(filter, head, step);

  auto shifted = nodes.back();
  shifted.z += static_cast<float>(10_mm);
  const auto good = filter.predict(state, nodes.back(), step);
  const auto bad = filter.predict(state, shifted, step);
  BOOST_REQUIRE(good.ok() && bad.ok());
  BOOST_CHECK_LT(good->chi2Longitudinal(), 1.);
  BOOST_CHECK_GT(bad->chi2Longitudinal(), 100.);
  BOOST_CHECK_EQUAL(bad->chi2Transverse(), good->chi2Transverse());
}

// A track turning past 90 degrees to the frame has no prediction.
BOOST_AUTO_TEST_CASE(TurnPastFrame) {
  SpacePointKalmanFilterInput outer;
  outer.x = outer.r = 100;
  SpacePointKalmanFilterInput inner;
  inner.x = inner.r = 50;
  const SpacePointKalmanFilter filter({});
  SpacePointKalmanFilter::State state = filter.initialize(outer, inner);
  state.transverse[1] = 0.9f;
  state.transverse[2] = static_cast<float>(1 / 0.1_GeV);
  BOOST_CHECK(!filter.predict(state, inner, {.bz = kBz}).ok());
}

BOOST_AUTO_TEST_SUITE_END()
