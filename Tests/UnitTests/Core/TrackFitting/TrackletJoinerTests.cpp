// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/TrackContainer.hpp"
#include "Acts/EventData/TrackStatePropMask.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Surfaces/PerigeeSurface.hpp"
#include "Acts/TrackFitting/GainMatrixSmoother.hpp"
#include "Acts/TrackFitting/KalmanFitterError.hpp"
#include "Acts/TrackFitting/MbfSmoother.hpp"
#include "Acts/TrackFitting/TrackletJoiner.hpp"
#include "Acts/TrackFitting/detail/TrackletJoining.hpp"
#include "ActsTests/CommonHelpers/FloatComparisons.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <map>
#include <vector>

namespace {

using namespace Acts;

const GeometryContext gctx = GeometryContext::dangerouslyDefaultConstruct();

constexpr std::size_t kDim = eBoundSize;
const std::array<BoundIndices, 2> kProjector{eBoundLoc0, eBoundLoc1};

/// One node of a linear-Gaussian model: transport from its parent, process
/// noise, and an optional two-dimensional measurement of (loc0, loc1).
struct Node {
  int parent = -1;  // -1: the node carries the prior
  BoundMatrix F = BoundMatrix::Identity();
  BoundMatrix Q = BoundMatrix::Zero();
  bool hasMeasurement = false;
  Vector2 y = Vector2::Zero();
  SquareMatrix2 V = SquareMatrix2::Identity();
};

BoundMatrix makeJacobian(double scale) {
  BoundMatrix f = BoundMatrix::Identity();
  f(eBoundLoc0, eBoundDir0) = 0.3 * scale;
  f(eBoundLoc1, eBoundDir1) = 0.2 * scale;
  f(eBoundDir0, eBoundQOverP) = 0.1 * scale;
  f(eBoundLoc0, eBoundQOverP) = 0.05 * scale;
  f(eBoundTime, eBoundLoc1) = 0.1 * scale;
  return f;
}

BoundMatrix makeNoise(double scale) {
  BoundVector d;
  d << 1e-3, 1e-3, 1e-4, 1e-4, 1e-5, 1e-3;
  return (d * scale).asDiagonal();
}

const BoundVector kPriorMean = [] {
  BoundVector m;
  m << 0.1, -0.2, 1.3, 0.7, 0.05, 0.0;
  return m;
}();

const BoundMatrix kPriorCov = [] {
  BoundVector d;
  d << 0.04, 0.09, 0.01, 0.01, 1e-4, 0.02;
  return BoundMatrix(d.asDiagonal());
}();

Matrix<2, kDim> projector() {
  Matrix<2, kDim> h = Matrix<2, kDim>::Zero();
  h(0, eBoundLoc0) = 1;
  h(1, eBoundLoc1) = 1;
  return h;
}

/// Variants of the model
enum class Variant {
  /// nodes 0 to 3 are the first tracklet in filter order, node 0 carries the
  /// prior and is the shared state; nodes 4 to 6 are the second tracklet,
  /// filtered from node 0. Nodes 1 and 5 are holes.
  Base,
  /// Base plus node 7, a hole after the last measurement of the first
  /// tracklet. It has no smoothed component, as after `smoothTrack`.
  TrailingHole,
  /// Base plus node 7, a hole before the first measurement. It carries the
  /// prior, node 0 is transported from it, and node 0 stays the shared state.
  StemHole,
  /// Only node 0 belongs to the first tracklet; nodes 1 to 3 are unobserved.
  SingleMeasurement,
};

/// The model
std::vector<Node> makeModel(Variant variant) {
  std::vector<Node> nodes(7);
  const SquareMatrix2 v = Vector2(4e-3, 9e-3).asDiagonal();

  nodes[0] = {-1,   BoundMatrix::Identity(), BoundMatrix::Zero(),
              true, Vector2(0.12, -0.23),    v};
  nodes[1] = {0, makeJacobian(1.0), makeNoise(1.0), false, Vector2::Zero(), v};
  nodes[2] = {1,    makeJacobian(0.8),   makeNoise(1.5),
              true, Vector2(0.55, -0.1), v};
  nodes[3] = {2,    makeJacobian(1.2),  makeNoise(0.7),
              true, Vector2(0.9, 0.05), v};
  nodes[4] = {0,    makeJacobian(-1.1),    makeNoise(1.2),
              true, Vector2(-0.25, -0.35), v};
  nodes[5] = {4, makeJacobian(-0.9), makeNoise(0.9), false, Vector2::Zero(), v};
  nodes[6] = {5,    makeJacobian(-1.3),  makeNoise(1.1),
              true, Vector2(-0.7, -0.5), v};

  if (variant == Variant::TrailingHole) {
    nodes.push_back(
        {3, makeJacobian(0.9), makeNoise(1.3), false, Vector2::Zero(), v});
  } else if (variant == Variant::StemHole) {
    // the stem hole carries the prior, node 0 is transported from it
    nodes.push_back({-1, BoundMatrix::Identity(), BoundMatrix::Zero(), false,
                     Vector2::Zero(), v});
    nodes[0].parent = 7;
    nodes[0].F = makeJacobian(0.7);
    nodes[0].Q = makeNoise(0.8);
  } else if (variant == Variant::SingleMeasurement) {
    nodes[2].hasMeasurement = false;
    nodes[3].hasMeasurement = false;
  }
  return nodes;
}

/// Dense joint posterior of all nodes given all measurements and the prior.
std::pair<DynamicVector, DynamicMatrix> densePosterior(
    const std::vector<Node>& nodes) {
  const std::size_t n = nodes.size();
  const std::size_t dim = n * kDim;

  DynamicMatrix a = DynamicMatrix::Zero(dim, dim);
  DynamicMatrix w = DynamicMatrix::Zero(dim, dim);
  DynamicVector c = DynamicVector::Zero(dim);
  for (std::size_t i = 0; i < n; ++i) {
    const Node& node = nodes[i];
    if (node.parent < 0) {
      w.block<kDim, kDim>(i * kDim, i * kDim) = kPriorCov;
      c.segment<kDim>(i * kDim) = kPriorMean;
    } else {
      a.block<kDim, kDim>(i * kDim, node.parent * kDim) = node.F;
      w.block<kDim, kDim>(i * kDim, i * kDim) = node.Q;
    }
  }

  const DynamicMatrix g = (DynamicMatrix::Identity(dim, dim) - a).inverse();
  const DynamicVector priorMean = g * c;
  const DynamicMatrix priorCov = g * w * g.transpose();

  DynamicMatrix information = priorCov.inverse();
  DynamicVector informationVector = information * priorMean;
  const Matrix<2, kDim> h = projector();
  for (std::size_t i = 0; i < n; ++i) {
    const Node& node = nodes[i];
    if (!node.hasMeasurement) {
      continue;
    }
    const SquareMatrix2 vInv = node.V.inverse();
    information.block<kDim, kDim>(i * kDim, i * kDim) +=
        h.transpose() * vInv * h;
    informationVector.segment<kDim>(i * kDim) += h.transpose() * vInv * node.y;
  }

  const DynamicMatrix cov = information.inverse();
  const DynamicVector mean = cov * informationVector;
  return {mean, cov};
}

using Container = TrackContainer<VectorTrackContainer, VectorMultiTrajectory,
                                 detail::ValueHolder>;

/// Append one filtered state to a track, the way the CKF stores it.
std::size_t appendState(Container::TrackProxy& track, const Node& node,
                        const BoundVector& prevMean, const BoundMatrix& prevCov,
                        TrackStatePropMask mask = TrackStatePropMask::All) {
  auto ts = track.appendTrackState(mask);
  ts.jacobian() = node.F;

  const BoundVector predicted = node.parent < 0 ? prevMean : node.F * prevMean;
  const BoundMatrix predictedCov =
      node.parent < 0 ? prevCov
                      : node.F * prevCov * node.F.transpose() + node.Q;
  ts.predicted() = predicted;
  ts.predictedCovariance() = predictedCov;

  if (node.hasMeasurement) {
    ts.typeFlags().setIsMeasurement();
    ts.allocateCalibrated(2);
    ts.calibrated<2>() = node.y;
    ts.calibratedCovariance<2>() = node.V;
    ts.setProjectorSubspaceIndices(kProjector);

    const Matrix<2, kDim> h = projector();
    const SquareMatrix2 s = h * predictedCov * h.transpose() + node.V;
    const Matrix<kDim, 2> k = predictedCov * h.transpose() * s.inverse();
    ts.filtered() = predicted + k * (node.y - h * predicted);
    ts.filteredCovariance() = (BoundMatrix::Identity() - k * h) * predictedCov;
  } else {
    ts.typeFlags().setIsHole();
    ts.filtered() = predicted;
    ts.filteredCovariance() = predictedCov;
  }
  return ts.index();
}

struct Tracklets {
  Container::TrackProxy first;
  Container::TrackStateProxy shared;
  Container::TrackProxy second;
  /// node of each track state index
  std::map<std::size_t, std::size_t> nodeOfState;
  /// states that must stay without smoothed parameters
  std::vector<std::size_t> unsmoothed;
};

/// Build the first tracklet, smooth it from its last measurement as
/// `smoothTrack` does, and build the second tracklet from the smoothed
/// shared state, which is the first measurement.
template <typename first_smoother_t = MbfSmoother>
Tracklets buildTracklets(Container& tc, const std::vector<Node>& nodes,
                         Variant variant) {
  std::map<std::size_t, std::size_t> nodeOfState;
  std::vector<std::size_t> unsmoothed;

  auto first = tc.makeTrack();
  BoundVector mean = kPriorMean;
  BoundMatrix cov = kPriorCov;
  std::vector<std::size_t> firstNodes = {0, 1, 2, 3};
  if (variant == Variant::TrailingHole) {
    firstNodes.push_back(7);
  } else if (variant == Variant::StemHole) {
    firstNodes.insert(firstNodes.begin(), 7);
  } else if (variant == Variant::SingleMeasurement) {
    firstNodes = {0};
  }
  std::size_t lastMeasurement = kTrackIndexInvalid;
  std::size_t sharedIndex = kTrackIndexInvalid;
  for (std::size_t node : firstNodes) {
    // a trailing hole is created without a smoothed component, as the CKF
    // does for every state
    const bool trailing = (variant == Variant::TrailingHole && node == 7);
    const std::size_t index = appendState(
        first, nodes[node], mean, cov,
        trailing ? (TrackStatePropMask::Predicted |
                    TrackStatePropMask::Filtered | TrackStatePropMask::Jacobian)
                 : TrackStatePropMask::All);
    nodeOfState[index] = node;
    auto ts = first.outermostTrackState();
    mean = ts.filtered();
    cov = ts.filteredCovariance();
    if (nodes[node].hasMeasurement) {
      lastMeasurement = index;
      if (sharedIndex == kTrackIndexInvalid) {
        sharedIndex = index;
      }
    }
    if (trailing) {
      unsmoothed.push_back(index);
    }
  }
  first.linkForward();
  BOOST_REQUIRE(
      first_smoother_t{}(gctx, tc.trackStateContainer(), lastMeasurement).ok());

  auto shared = tc.trackStateContainer().getTrackState(sharedIndex);
  BOOST_REQUIRE(shared.hasSmoothed());
  BOOST_REQUIRE(shared.typeFlags().isMeasurement());

  auto second = tc.makeTrack();
  mean = shared.smoothed();
  cov = shared.smoothedCovariance();
  for (std::size_t node = 4; node < 7; ++node) {
    const std::size_t index = appendState(second, nodes[node], mean, cov);
    nodeOfState[index] = node;
    auto ts = second.outermostTrackState();
    mean = ts.filtered();
    cov = ts.filteredCovariance();
  }

  return {first, shared, second, nodeOfState, unsmoothed};
}

/// What the join may change on the first tracklet
struct FirstSnapshot {
  std::vector<std::optional<std::pair<BoundVector, BoundMatrix>>> smoothed;
  std::size_t previous = kTrackIndexInvalid;
  BoundMatrix jacobian = BoundMatrix::Zero();
  std::size_t tip = kTrackIndexInvalid;
  std::size_t stem = kTrackIndexInvalid;
  double chi2 = 0;
  std::size_t nMeasurements = 0;

  explicit FirstSnapshot(const Tracklets& t)
      : previous(t.shared.previous()),
        jacobian(t.shared.jacobian()),
        tip(t.first.tipIndex()),
        stem(t.first.stemIndex()),
        chi2(t.first.chi2()),
        nMeasurements(t.first.nMeasurements()) {
    for (const auto& ts : t.first.trackStatesReversed()) {
      if (ts.hasSmoothed()) {
        smoothed.emplace_back(std::in_place, ts.smoothed(),
                              ts.smoothedCovariance());
      } else {
        smoothed.emplace_back(std::nullopt);
      }
    }
  }

  bool operator==(const FirstSnapshot&) const = default;
};

/// Check one smoothed state against the dense joint posterior
template <typename track_state_proxy_t>
void checkStateAgainstDense(const track_state_proxy_t& ts, std::size_t node,
                            const DynamicVector& mean, const DynamicMatrix& cov,
                            double tol) {
  BOOST_REQUIRE(ts.hasSmoothed());
  const BoundVector expMean = mean.segment<kDim>(node * kDim);
  const BoundMatrix expCov = cov.block<kDim, kDim>(node * kDim, node * kDim);
  CHECK_CLOSE_ABS(ts.smoothed(), expMean, tol);
  CHECK_CLOSE_ABS(ts.smoothedCovariance(), expCov, tol);
  // the covariance is symmetric
  const BoundMatrix asym =
      ts.smoothedCovariance() - ts.smoothedCovariance().transpose();
  BOOST_CHECK_LT(asym.cwiseAbs().maxCoeff(), 1e-15);
}

/// Check every state of a joined track against the dense joint posterior.
/// States listed as unsmoothed must have no smoothed component.
void checkJoinedAgainstDense(const Container::TrackProxy& joined,
                             const std::map<std::size_t, std::size_t>& nodeOf,
                             const std::vector<std::size_t>& unsmoothed,
                             const std::vector<Node>& nodes, double tol,
                             std::size_t expectedStates) {
  const auto [mean, cov] = densePosterior(nodes);
  std::size_t count = 0;
  for (const auto& ts : joined.trackStatesReversed()) {
    ++count;
    if (std::find(unsmoothed.begin(), unsmoothed.end(), ts.index()) !=
        unsmoothed.end()) {
      BOOST_CHECK(!ts.hasSmoothed());
      continue;
    }
    BOOST_REQUIRE(nodeOf.contains(ts.index()));
    checkStateAgainstDense(ts, nodeOf.at(ts.index()), mean, cov, tol);
  }
  BOOST_CHECK_EQUAL(count, expectedStates);
}

/// Join in place and check against the dense posterior
template <typename smoother_t>
Tracklets joinAndCheck(Container& tc, Variant variant) {
  const auto nodes = makeModel(variant);
  auto tracklets = buildTracklets(tc, nodes, variant);
  TrackletJoiner joiner;
  BOOST_REQUIRE(joiner
                    .joinInPlace(gctx, tracklets.first, tracklets.shared,
                                 tracklets.second, smoother_t{})
                    .ok());
  // states before the shared state leave the chain in the link
  const std::size_t onChain = variant == Variant::StemHole ? 7 : nodes.size();
  checkJoinedAgainstDense(tracklets.first, tracklets.nodeOfState,
                          tracklets.unsmoothed, nodes, 1e-9, onChain);
  return tracklets;
}

}  // namespace

namespace ActsTests {

BOOST_AUTO_TEST_SUITE(TrackFittingSuite)

using Smoothers = std::tuple<MbfSmoother, GainMatrixSmoother>;

BOOST_AUTO_TEST_CASE_TEMPLATE(PriorNodeStepEqualsSmoothingWithPriorAsState,
                              smoother_t, Smoothers) {
  // a segment smoothed on its own, plus one step onto its prior node, equals
  // the smoothing of a chain that holds the prior node as a state
  const auto nodes = makeModel(Variant::Base);
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto full = tc.makeTrack();
  BoundVector mean = kPriorMean;
  BoundMatrix cov = kPriorCov;
  std::vector<std::size_t> fullIndices;
  for (std::size_t i = 0; i < 4; ++i) {
    fullIndices.push_back(appendState(full, nodes[i], mean, cov));
    mean = full.outermostTrackState().filtered();
    cov = full.outermostTrackState().filteredCovariance();
  }
  // the segment of nodes 2 and 3, predicted from the filtered node 1
  auto prior = tc.trackStateContainer().getTrackState(fullIndices[1]);
  const BoundVector priorMean = prior.filtered();
  const BoundMatrix priorCov = prior.filteredCovariance();
  auto segment = tc.makeTrack();
  mean = priorMean;
  cov = priorCov;
  std::size_t segmentFirst = kTrackIndexInvalid;
  for (std::size_t i = 2; i < 4; ++i) {
    const std::size_t index = appendState(segment, nodes[i], mean, cov);
    if (i == 2) {
      segmentFirst = index;
    }
    mean = segment.outermostTrackState().filtered();
    cov = segment.outermostTrackState().filteredCovariance();
  }

  BOOST_REQUIRE(
      MbfSmoother()(gctx, tc.trackStateContainer(), full.tipIndex()).ok());
  BOOST_REQUIRE(
      smoother_t{}(gctx, tc.trackStateContainer(), segment.tipIndex()).ok());

  auto segmentFirstState = tc.trackStateContainer().getTrackState(segmentFirst);
  auto step =
      detail::smoothPriorNode(gctx, AnyConstTrackStateProxy{segmentFirstState},
                              detail::trackletStateParametrization(gctx, prior),
                              priorMean, priorCov, getDummyLogger());
  BOOST_REQUIRE(step.ok());
  CHECK_CLOSE_ABS(step->first, prior.smoothed(), 1e-10);
  CHECK_CLOSE_ABS(step->second, prior.smoothedCovariance(), 1e-10);

  // the segment states are smoothed as in the full chain
  std::vector<std::size_t> segmentIndices;
  for (const auto& ts : segment.trackStatesReversed()) {
    segmentIndices.push_back(ts.index());
  }
  for (std::size_t i = 0; i < 2; ++i) {
    auto a = tc.trackStateContainer().getTrackState(segmentIndices[i]);
    auto b = tc.trackStateContainer().getTrackState(fullIndices[3 - i]);
    CHECK_CLOSE_ABS(a.smoothed(), b.smoothed(), 1e-10);
    CHECK_CLOSE_ABS(a.smoothedCovariance(), b.smoothedCovariance(), 1e-10);
  }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(JoinInPlaceMatchesJointPosterior, smoother_t,
                              Smoothers) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto tracklets = joinAndCheck<smoother_t>(tc, Variant::Base);

  // the link: the chain runs through the shared state into the second
  // tracklet, the stitch jacobian is the inverse transport, the stem is the
  // innermost state of the second tracklet, and the forward links follow
  const BoundMatrix secondStart = makeModel(Variant::Base)[4].F;
  BOOST_CHECK_EQUAL(tracklets.shared.previous(),
                    tracklets.second.outermostTrackState().index());
  CHECK_CLOSE_ABS(tracklets.shared.jacobian(), secondStart.inverse(), 1e-12);
  BOOST_CHECK_EQUAL(tracklets.first.stemIndex(), tracklets.second.stemIndex());
  std::vector<std::size_t> backward;
  for (const auto& ts : tracklets.first.trackStatesReversed()) {
    backward.push_back(ts.index());
  }
  std::vector<std::size_t> forward;
  for (const auto& ts : tracklets.first.trackStates()) {
    forward.push_back(ts.index());
  }
  BOOST_REQUIRE_EQUAL(backward.size(), 7u);
  BOOST_REQUIRE_EQUAL(forward.size(), 7u);
  for (std::size_t i = 0; i < 7; ++i) {
    BOOST_CHECK_EQUAL(forward[i], backward[6 - i]);
  }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(JoinSkipsTrailingHoles, smoother_t, Smoothers) {
  // a hole after the last measurement has no smoothed component and stays
  // as it is; every other state matches the joint posterior
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto tracklets = joinAndCheck<smoother_t>(tc, Variant::TrailingHole);
  BOOST_REQUIRE_EQUAL(tracklets.unsmoothed.size(), 1u);
  BOOST_CHECK_EQUAL(tracklets.unsmoothed.front(), tracklets.first.tipIndex());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(JoinSmoothsStemStatesBeforeShared, smoother_t,
                              Smoothers) {
  // a hole before the first measurement gets a smoothing step from the
  // corrected shared state and matches the joint posterior; the link then
  // takes it off the chain, because the second tracklet covers that side
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto tracklets = joinAndCheck<smoother_t>(tc, Variant::StemHole);
  const auto nodes = makeModel(Variant::StemHole);
  const auto [mean, cov] = densePosterior(nodes);
  std::size_t stemIndex = kTrackIndexInvalid;
  for (const auto& [index, node] : tracklets.nodeOfState) {
    if (node == 7) {
      stemIndex = index;
    }
  }
  BOOST_REQUIRE_NE(stemIndex, kTrackIndexInvalid);
  checkStateAgainstDense(tc.trackStateContainer().getTrackState(stemIndex), 7,
                         mean, cov, 1e-9);
  // off the chain: the shared state now links into the second tracklet
  BOOST_CHECK_NE(tracklets.shared.previous(), stemIndex);
}

BOOST_AUTO_TEST_CASE(JoinCopyLeavesInputsUntouched) {
  const auto nodes = makeModel(Variant::Base);
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto tracklets = buildTracklets(tc, nodes, Variant::Base);
  const BoundVector sharedBefore = tracklets.shared.smoothed();
  const std::size_t firstStates = tracklets.first.nTrackStates();
  const std::size_t secondStates = tracklets.second.nTrackStates();
  const std::size_t tracksBefore = tc.size();

  TrackletJoiner joiner;
  auto joined = joiner.joinCopy(gctx, tc, tracklets.first, tracklets.shared,
                                tracklets.second);
  BOOST_REQUIRE(joined.ok());

  // the copy has new state indices: the joined chain reads the first
  // tracklet from its tip, then the second tracklet from its start
  std::vector<std::size_t> order;
  for (const auto& ts : tracklets.first.trackStatesReversed()) {
    order.push_back(tracklets.nodeOfState.at(ts.index()));
  }
  std::vector<std::size_t> secondOrder;
  for (const auto& ts : tracklets.second.trackStatesReversed()) {
    secondOrder.push_back(tracklets.nodeOfState.at(ts.index()));
  }
  order.insert(order.end(), secondOrder.rbegin(), secondOrder.rend());
  std::map<std::size_t, std::size_t> nodeOfCopy;
  std::size_t pos = 0;
  for (const auto& ts : joined->trackStatesReversed()) {
    nodeOfCopy[ts.index()] = order.at(pos++);
  }
  checkJoinedAgainstDense(*joined, nodeOfCopy, {}, nodes, 1e-9, nodes.size());

  CHECK_CLOSE_ABS(tracklets.shared.smoothed(), sharedBefore, 0.);
  BOOST_CHECK_EQUAL(tracklets.first.nTrackStates(), firstStates);
  BOOST_CHECK_EQUAL(tracklets.second.nTrackStates(), secondStates);
  // one joined track added, the shell of the second copy removed
  BOOST_CHECK_EQUAL(tc.size(), tracksBefore + 1);
  BOOST_CHECK_EQUAL(joined->nTrackStates(), firstStates + secondStates);
}

BOOST_AUTO_TEST_CASE(ConditioningRejectsStateOffTheChain) {
  const auto nodes = makeModel(Variant::Base);
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto tracklets = buildTracklets(tc, nodes, Variant::Base);
  auto res = detail::conditionSmoothedStatesOnSharedState(
      gctx, tc.trackStateContainer(), tracklets.second.tipIndex(),
      tracklets.first.tipIndex(), tracklets.shared.smoothed(),
      tracklets.shared.smoothedCovariance(), getDummyLogger());
  BOOST_CHECK(!res.ok());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(ConditioningPreservesFilterHistory,
                              first_smoother_t, Smoothers) {
  for (const auto variant : {Variant::Base, Variant::SingleMeasurement}) {
    const auto nodes = makeModel(variant);
    Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
    auto t = buildTracklets<first_smoother_t>(tc, nodes, variant);
    std::map<std::size_t, std::pair<BoundVector, BoundMatrix>> predicted;
    std::map<std::size_t, std::pair<BoundVector, BoundMatrix>> filtered;
    for (const auto& ts : t.first.trackStatesReversed()) {
      predicted[ts.index()] = {ts.predicted(), ts.predictedCovariance()};
      filtered[ts.index()] = {ts.filtered(), ts.filteredCovariance()};
    }
    BOOST_REQUIRE(
        TrackletJoiner{}.joinInPlace(gctx, t.first, t.shared, t.second).ok());
    checkJoinedAgainstDense(t.first, t.nodeOfState, {}, nodes, 1e-9,
                            variant == Variant::Base ? 7 : 4);
    for (const auto& [index, estimate] : filtered) {
      auto ts = tc.trackStateContainer().getTrackState(index);
      CHECK_CLOSE_ABS(ts.filtered(), estimate.first, 0.);
      CHECK_CLOSE_ABS(ts.filteredCovariance(), estimate.second, 0.);
      CHECK_CLOSE_ABS(ts.predicted(), predicted.at(index).first, 0.);
      CHECK_CLOSE_ABS(ts.predictedCovariance(), predicted.at(index).second, 0.);
    }
  }
}

BOOST_AUTO_TEST_CASE(JoinBuildsMissingForwardLinks) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto t = buildTracklets(tc, makeModel(Variant::Base), Variant::Base);
  // appendTrackState and the smoothers do not create forward links.
  for (auto ts : t.first.trackStatesReversed()) {
    ts.component<TrackIndexType>(detail_tp::kNextKey) = kTrackIndexInvalid;
  }
  t.first.stemIndex() = kTrackIndexInvalid;
  BOOST_REQUIRE(
      TrackletJoiner{}.joinInPlace(gctx, t.first, t.shared, t.second).ok());
  std::vector<std::size_t> backward;
  for (const auto& ts : t.first.trackStatesReversed()) {
    backward.push_back(ts.index());
  }
  std::vector<std::size_t> forward;
  for (const auto& ts : t.first.trackStates()) {
    forward.push_back(ts.index());
  }
  std::ranges::reverse(backward);
  BOOST_CHECK_EQUAL_COLLECTIONS(forward.begin(), forward.end(),
                                backward.begin(), backward.end());
}

BOOST_AUTO_TEST_CASE(JoinEmptySecondPassKeepsStatesAndTargetEstimate) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto t = buildTracklets(tc, makeModel(Variant::Base), Variant::Base);
  auto second = tc.makeTrack();
  second.copyFromWithoutStates(t.first);
  const auto target = Surface::makeShared<PerigeeSurface>(Vector3::Zero());
  second.setReferenceSurface(target);
  second.parameters() = kPriorMean;
  second.covariance() = kPriorCov;
  const auto tip = t.first.tipIndex();
  const auto stem = t.first.stemIndex();
  std::vector<std::pair<BoundVector, BoundMatrix>> before;
  for (const auto& ts : t.first.trackStatesReversed()) {
    before.emplace_back(ts.smoothed(), ts.smoothedCovariance());
  }
  TrackletJoiner joiner;
  auto copy = joiner.joinCopy(gctx, tc, t.first, t.shared, second);
  BOOST_REQUIRE(copy.ok());
  BOOST_REQUIRE(joiner.joinInPlace(gctx, t.first, t.shared, second).ok());
  BOOST_CHECK_EQUAL(t.first.tipIndex(), tip);
  BOOST_CHECK_EQUAL(t.first.stemIndex(), stem);
  for (const auto& joined : {t.first, *copy}) {
    BOOST_CHECK_EQUAL(&joined.referenceSurface(), target.get());
    CHECK_CLOSE_ABS(joined.parameters(), kPriorMean, 0.);
    CHECK_CLOSE_ABS(joined.covariance(), kPriorCov, 0.);
    BOOST_REQUIRE_EQUAL(joined.nTrackStates(), before.size());
    std::size_t i = 0;
    for (const auto& ts : joined.trackStatesReversed()) {
      CHECK_CLOSE_ABS(ts.smoothed(), before[i].first, 0.);
      CHECK_CLOSE_ABS(ts.smoothedCovariance(), before[i].second, 0.);
      ++i;
    }
  }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(JoinVisitMatchesJoinCopyAndRestores, smoother_t,
                              Smoothers) {
  for (const auto variant :
       {Variant::Base, Variant::TrailingHole, Variant::StemHole}) {
    BOOST_TEST_CONTEXT("variant " << static_cast<int>(variant)) {
      const auto nodes = makeModel(variant);
      Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
      auto t = buildTracklets(tc, nodes, variant);
      auto expected = TrackletJoiner{}.joinCopy(gctx, tc, t.first, t.shared,
                                                t.second, smoother_t{});
      BOOST_REQUIRE(expected.ok());
      const FirstSnapshot before(t);

      // the visitor copies the joined track out, as a track finder does
      Container out{VectorTrackContainer{}, VectorMultiTrajectory{}};
      BOOST_REQUIRE(
          TrackletJoiner{}
              .joinVisit(
                  gctx, t.first, t.shared, t.second,
                  [&](auto& joined) { out.makeTrack().copyFrom(joined); },
                  smoother_t{})
              .ok());
      BOOST_REQUIRE_EQUAL(out.size(), 1u);
      auto joined = out.getTrack(0);
      BOOST_CHECK_EQUAL(joined.nTrackStates(), expected->nTrackStates());
      BOOST_CHECK_EQUAL(joined.nMeasurements(), expected->nMeasurements());
      auto e = expected->trackStatesReversed().begin();
      for (const auto& ts : joined.trackStatesReversed()) {
        BOOST_CHECK_EQUAL(ts.hasSmoothed(), (*e).hasSmoothed());
        if (ts.hasSmoothed()) {
          CHECK_CLOSE_ABS(ts.smoothed(), (*e).smoothed(), 0.);
          CHECK_CLOSE_ABS(ts.smoothedCovariance(), (*e).smoothedCovariance(),
                          0.);
        }
        CHECK_CLOSE_ABS(ts.jacobian(), (*e).jacobian(), 0.);
        ++e;
      }

      BOOST_CHECK(FirstSnapshot(t) == before);
    }
  }
}

BOOST_AUTO_TEST_CASE(JoinVisitRestoresUnlinkedStatesOnException) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto t = buildTracklets(tc, makeModel(Variant::StemHole), Variant::StemHole);
  auto stem = tc.trackStateContainer().getTrackState(t.shared.previous());
  stem.unset(TrackStatePropMask::Smoothed);
  for (auto ts : t.first.trackStatesReversed()) {
    ts.component<TrackIndexType>(detail_tp::kNextKey) = kTrackIndexInvalid;
  }
  t.first.stemIndex() = kTrackIndexInvalid;
  BOOST_CHECK_THROW((void)TrackletJoiner{}.joinVisit(
                        gctx, t.first, t.shared, t.second,
                        [](auto&) { throw std::runtime_error("visitor"); }),
                    std::runtime_error);
  BOOST_CHECK_EQUAL(t.first.stemIndex(), kTrackIndexInvalid);
  BOOST_CHECK(!stem.hasSmoothed());
  for (const auto& ts : t.first.trackStatesReversed()) {
    BOOST_CHECK_EQUAL(ts.component<TrackIndexType>(detail_tp::kNextKey),
                      kTrackIndexInvalid);
  }
}

BOOST_AUTO_TEST_CASE(JoinVisitPreservesAliasedFilterHistory) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto t = buildTracklets(tc, makeModel(Variant::StemHole), Variant::StemHole);
  auto stem = tc.trackStateContainer().getTrackState(t.shared.previous());
  stem.shareFrom(TrackStatePropMask::Filtered, TrackStatePropMask::Smoothed);
  const BoundVector mean = stem.filtered();
  const BoundMatrix cov = stem.filteredCovariance();
  BOOST_REQUIRE(TrackletJoiner{}
                    .joinVisit(gctx, t.first, t.shared, t.second,
                               [&](auto&) {
                                 CHECK_CLOSE_ABS(stem.filtered(), mean, 0.);
                                 CHECK_CLOSE_ABS(stem.filteredCovariance(), cov,
                                                 0.);
                               })
                    .ok());
  CHECK_CLOSE_ABS(stem.filtered(), mean, 0.);
  CHECK_CLOSE_ABS(stem.filteredCovariance(), cov, 0.);
}

BOOST_AUTO_TEST_CASE(JoinVisitRestoresOnFailure) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto t = buildTracklets(tc, makeModel(Variant::Base), Variant::Base);
  const FirstSnapshot before(t);
  // a second tracklet whose first state cannot be smoothed onto the prior
  auto secondStart = t.second.outermostTrackState();
  for (auto ts : t.second.trackStatesReversed()) {
    secondStart = ts;
  }
  secondStart.predictedCovariance() = -BoundMatrix::Identity();
  bool visited = false;
  BOOST_CHECK(!TrackletJoiner{}
                   .joinVisit(gctx, t.first, t.shared, t.second,
                              [&](auto&) { visited = true; })
                   .ok());
  BOOST_CHECK(!visited);
  BOOST_CHECK(FirstSnapshot(t) == before);
}

BOOST_AUTO_TEST_CASE(ConditioningRejectsMissingPrediction) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto t = buildTracklets(tc, makeModel(Variant::Base), Variant::Base);
  t.shared.unset(TrackStatePropMask::Predicted);
  BOOST_CHECK(!detail::conditionSmoothedStatesOnSharedState(
                   gctx, tc.trackStateContainer(), t.shared.index(),
                   t.first.tipIndex(), t.shared.smoothed(),
                   t.shared.smoothedCovariance(), getDummyLogger())
                   .ok());
}

BOOST_AUTO_TEST_CASE(LinkOnlyJoinsUnsmoothedTracklets) {
  const auto nodes = makeModel(Variant::Base);
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  constexpr auto mask =
      TrackStatePropMask::Predicted | TrackStatePropMask::Filtered |
      TrackStatePropMask::Jacobian | TrackStatePropMask::Calibrated;

  // filtered tracklets without smoothed states, as from a filter without a
  // smoother
  std::map<std::size_t, BoundVector> filteredOfNode;
  auto appendTracklet = [&](Container::TrackProxy& track,
                            std::initializer_list<std::size_t> trackletNodes,
                            BoundVector mean, BoundMatrix cov) {
    for (std::size_t node : trackletNodes) {
      appendState(track, nodes[node], mean, cov, mask);
      auto ts = track.outermostTrackState();
      mean = ts.filtered();
      cov = ts.filteredCovariance();
      filteredOfNode[node] = mean;
    }
  };
  auto first = tc.makeTrack();
  appendTracklet(first, {0, 1, 2, 3}, kPriorMean, kPriorCov);
  first.linkForward();
  auto shared = *std::ranges::next(first.trackStatesReversed().begin(), 3);
  BOOST_REQUIRE(shared.typeFlags().isMeasurement());
  auto second = tc.makeTrack();
  appendTracklet(second, {4, 5, 6}, shared.filtered(),
                 shared.filteredCovariance());

  // the default joiner needs a smoothed first tracklet
  BOOST_CHECK(!TrackletJoiner{}.joinCopy(gctx, tc, first, shared, second).ok());

  TrackletJoiner::Config cfg;
  cfg.smoothSecond = false;
  cfg.conditionFirst = false;
  const TrackletJoiner linker(cfg);
  auto copy = linker.joinCopy(gctx, tc, first, shared, second);
  BOOST_REQUIRE(copy.ok());
  BOOST_REQUIRE(linker.joinInPlace(gctx, first, shared, second).ok());

  // the first tracklet from its tip, then the second tracklet from its start
  const std::vector<std::size_t> order = {3, 2, 1, 0, 4, 5, 6};
  for (const auto& joined : {first, *copy}) {
    std::vector<std::size_t> backward;
    std::size_t i = 0;
    for (const auto& ts : joined.trackStatesReversed()) {
      BOOST_REQUIRE_LT(i, order.size());
      BOOST_CHECK(!ts.hasSmoothed());
      CHECK_CLOSE_ABS(ts.filtered(), filteredOfNode.at(order[i]), 0.);
      backward.push_back(ts.index());
      ++i;
    }
    BOOST_CHECK_EQUAL(i, order.size());
    std::vector<std::size_t> forward;
    for (const auto& ts : joined.trackStates()) {
      forward.push_back(ts.index());
    }
    std::ranges::reverse(backward);
    BOOST_CHECK_EQUAL_COLLECTIONS(forward.begin(), forward.end(),
                                  backward.begin(), backward.end());
  }
}

BOOST_AUTO_TEST_CASE(RejectOverflowInTrackletUpdates) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto t = buildTracklets(tc, makeModel(Variant::Base), Variant::Base);
  const BoundMatrix identity = BoundMatrix::Identity();
  t.shared.predictedCovariance() = identity;
  t.shared.smoothedCovariance() = identity;
  t.shared.jacobian() = identity;
  BoundVector large = BoundVector::Zero();
  large[eBoundLoc0] = std::numeric_limits<double>::max();
  t.shared.smoothed() = large;
  t.shared.predicted() = -large;
  const AnyConstTrackStateProxy shared{t.shared};
  const auto checkFailed = [](const auto& result) {
    BOOST_REQUIRE(!result.ok());
    BOOST_CHECK(result.error() == KalmanFitterError::SmoothFailed);
  };
  checkFailed(detail::smoothPriorNode(
      gctx, shared, BoundParametrization::globalSpherical(),
      BoundVector::Zero(), identity, getDummyLogger()));
  checkFailed(detail::makeSharedStateCondition(gctx, shared, -large, identity,
                                               getDummyLogger()));

  // Now the residual is finite, but adding the correction overflows.
  t.shared.predicted().setZero();
  checkFailed(detail::smoothPriorNode(gctx, shared,
                                      BoundParametrization::globalSpherical(),
                                      large, identity, getDummyLogger()));
  detail::SharedStateCondition condition;
  condition.u = large;
  BoundMatrix psi = BoundMatrix::Zero();
  checkFailed(detail::conditionTrackState(
      gctx, AnyMutableTrackStateProxy{t.shared}, identity, identity, psi,
      condition, getDummyLogger()));
  BOOST_CHECK_EQUAL(t.shared.smoothed(), large);
  BOOST_CHECK_EQUAL(t.shared.smoothedCovariance(), identity);
  BOOST_CHECK(psi.isZero());
}

BOOST_AUTO_TEST_CASE(RejectInvalidCovariances) {
  Container tc{VectorTrackContainer{}, VectorMultiTrajectory{}};
  auto t = buildTracklets(tc, makeModel(Variant::Base), Variant::Base);
  for (double variance : {0., -1., std::numeric_limits<double>::quiet_NaN(),
                          std::numeric_limits<double>::infinity()}) {
    BoundMatrix cov = BoundMatrix::Identity();
    cov(eBoundLoc0, eBoundLoc0) = variance;
    t.shared.smoothedCovariance() = cov;
    t.shared.predictedCovariance() = cov;
    BOOST_CHECK(!detail::makeSharedStateCondition(
                     gctx, AnyConstTrackStateProxy{t.shared}, kPriorMean,
                     kPriorCov, getDummyLogger())
                     .ok());
    BOOST_CHECK(
        !detail::smoothPriorNode(gctx, AnyConstTrackStateProxy{t.shared},
                                 BoundParametrization::globalSpherical(),
                                 kPriorMean, kPriorCov, getDummyLogger())
             .ok());
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
