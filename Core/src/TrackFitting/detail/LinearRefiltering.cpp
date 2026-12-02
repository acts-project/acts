// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/TrackFitting/detail/LinearRefiltering.hpp"

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/MeasurementHelpers.hpp"
#include "Acts/EventData/TrackParameterHelpers.hpp"
#include "Acts/EventData/TrackStatePropMask.hpp"
#include "Acts/TrackFitting/KalmanFitterError.hpp"
#include "Acts/TrackFitting/detail/SmoothedConditioning.hpp"
#include "Acts/Utilities/detail/EigenCompat.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace Acts::detail {

namespace {

/// The update terms of a measurement: `S^-1`, `K` and the predicted residual
/// in the leading `dim` rows and columns
struct Gain {
  std::array<std::uint8_t, eBoundSize> indices{};
  std::size_t dim = 0;
  BoundMatrix sInv = BoundMatrix::Zero();
  BoundMatrix k = BoundMatrix::Zero();
  BoundVector r = BoundVector::Zero();
};

struct FilterStep {
  BoundVector predicted = BoundVector::Zero();
  BoundMatrix predictedCovariance = BoundMatrix::Zero();
  BoundVector filtered = BoundVector::Zero();
  BoundMatrix filteredCovariance = BoundMatrix::Zero();
  Gain gain;
  double chi2 = 0;
  bool hasChi2 = false;
};

BoundVector filteredMean(const AnyMutableTrackStateProxy& ts) {
  return ts.hasFiltered() ? BoundVector(ts.filtered())
                          : BoundVector(ts.predicted());
}

BoundMatrix filteredCovariance(const AnyMutableTrackStateProxy& ts) {
  return ts.hasFiltered() ? BoundMatrix(ts.filteredCovariance())
                          : BoundMatrix(ts.predictedCovariance());
}

template <std::size_t N>
Gain makeGain(const AnyMutableTrackStateProxy& ts, const BoundVector& predicted,
              const BoundMatrix& pp) {
  const auto subspace = ts.template projectorSubspaceHelper<N>();
  const auto& indices = subspace.indices();
  Gain gain;
  gain.dim = N;
  std::ranges::copy(indices, gain.indices.begin());
  const SquareMatrix<N> sInv =
      (subspace.projectMatrix(pp) + ts.template calibratedCovariance<N>())
          .inverse();
  gain.sInv.template topLeftCorner<N, N>() = sInv;
  gain.k.template leftCols<N>() = pp(EigenCompat::all, indices) * sInv;
  gain.r.template head<N>() =
      ts.template calibrated<N>() - subspace.projectVector(predicted);
  return gain;
}

Gain makeGain(const AnyMutableTrackStateProxy& ts, const BoundVector& predicted,
              const BoundMatrix& pp) {
  Gain gain;
  visit_measurement(ts.calibratedSize(),
                    [&]<std::size_t N>(std::integral_constant<std::size_t, N>) {
                      gain = makeGain<N>(ts, predicted, pp);
                    });
  return gain;
}

/// The update of a measurement state with its gain
template <std::size_t N>
void update(const Gain& gain, FilterStep& step) {
  const std::array<std::uint8_t, N> indices = [&] {
    std::array<std::uint8_t, N> out{};
    std::copy_n(gain.indices.begin(), N, out.begin());
    return out;
  }();
  const BoundMatrix& pp = step.predictedCovariance;
  const auto k = gain.k.template leftCols<N>();
  step.filtered =
      normalizeBoundParameters(step.predicted + k * gain.r.template head<N>());
  step.filteredCovariance = pp - k * pp(indices, EigenCompat::all);
}

/// The MBF backward step through the update of a measurement state,
/// `Lambda~ = H^T S^-1 H + C^T Lambda^ C`, `lambda~ = -H^T S^-1 r + C^T
/// lambda^`, with `C = I - K H` applied as a rank-N update
template <std::size_t N>
void backwardThroughUpdate(const Gain& gain, BoundMatrix& bigLambda,
                           BoundVector& smallLambda) {
  std::array<std::uint8_t, N> indices{};
  std::copy_n(gain.indices.begin(), N, indices.begin());
  const auto k = gain.k.template leftCols<N>();
  const auto sInv = gain.sInv.template topLeftCorner<N, N>();
  const Matrix<eBoundSize, N> a = bigLambda * k;
  const SquareMatrix<N> kta = k.transpose() * a;
  bigLambda(EigenCompat::all, indices) -= a;
  bigLambda(indices, EigenCompat::all) -= a.transpose();
  bigLambda(indices, indices) += kta + sInv;
  const Vector<N> ktl = k.transpose() * smallLambda;
  smallLambda(indices) -= ktl + sInv * gain.r.template head<N>();
}

}  // namespace

Result<double> refilterWithOutliers(std::span<AnyMutableTrackStateProxy> states,
                                    std::span<const std::size_t> rejectedIn,
                                    const Logger& logger) {
  std::vector<std::size_t> rejected(rejectedIn.begin(), rejectedIn.end());
  std::ranges::sort(rejected);
  if (rejected.empty()) {
    return 0.;
  }
  const auto isRejected = [&](std::size_t j) {
    return std::ranges::binary_search(rejected, j);
  };
  const auto isMeasurementAfter = [&](std::size_t j) {
    return states[j].typeFlags().isMeasurement() && !isRejected(j);
  };

  std::size_t nSmoothed = states.size();
  while (nSmoothed > 0 && !states[nSmoothed - 1].hasSmoothed()) {
    --nSmoothed;
  }
  const std::size_t first = rejected.front();
  if (rejected.back() >= nSmoothed) {
    ACTS_DEBUG("A rejected state is after the last smoothed state");
    return KalmanFitterError::SmoothFailed;
  }
  for (std::size_t j = 0; j < states.size(); ++j) {
    const AnyMutableTrackStateProxy& ts = states[j];
    const bool needsJacobian = j > 0 && (j > first || j < nSmoothed);
    if (!ts.hasPredicted() || (j < nSmoothed && !ts.hasSmoothed()) ||
        (needsJacobian && !ts.hasJacobian())) {
      ACTS_DEBUG("State " << ts.index()
                          << " lacks predicted, smoothed or jacobian");
      return KalmanFitterError::SmoothFailed;
    }
  }

  // forward: the filter from the first rejected state on
  std::vector<FilterStep> steps(states.size() - first);
  for (std::size_t j = first; j < states.size(); ++j) {
    const AnyMutableTrackStateProxy& ts = states[j];
    FilterStep& step = steps[j - first];
    if (j == first) {
      step.predicted = ts.predicted();
      step.predictedCovariance = ts.predictedCovariance();
    } else {
      const AnyMutableTrackStateProxy& prev = states[j - 1];
      const FilterStep& prevStep = steps[j - 1 - first];
      const BoundMatrix f = ts.jacobian();
      step.predicted = normalizeBoundParameters(
          ts.predicted() +
          f * subtractBoundParameters(prevStep.filtered, filteredMean(prev)));
      step.predictedCovariance =
          ts.predictedCovariance() +
          f * (prevStep.filteredCovariance - filteredCovariance(prev)) *
              f.transpose();
    }
    step.filtered = step.predicted;
    step.filteredCovariance = step.predictedCovariance;
    const bool measurement = isMeasurementAfter(j);
    if (ts.hasCalibrated() &&
        (measurement || ts.typeFlags().isOutlier() || isRejected(j))) {
      step.gain = makeGain(ts, step.predicted, step.predictedCovariance);
      const auto n = static_cast<Eigen::Index>(step.gain.dim);
      const auto r = step.gain.r.head(n);
      step.chi2 = r.dot(step.gain.sInv.topLeftCorner(n, n) * r);
      step.hasChi2 = true;
      if (measurement) {
        visit_measurement(
            step.gain.dim,
            [&]<std::size_t N>(std::integral_constant<std::size_t, N>) {
              update<N>(step.gain, step);
            });
      }
    }
    if (!step.filtered.allFinite() || !step.filteredCovariance.allFinite() ||
        !step.predictedCovariance.allFinite() || !std::isfinite(step.chi2)) {
      ACTS_DEBUG("Filtered state " << ts.index() << " is not finite");
      return KalmanFitterError::SmoothFailed;
    }
  }

  // backward: the MBF smoother over all smoothed states
  std::vector<SmoothedUpdate> smoothed;
  smoothed.reserve(nSmoothed);
  BoundMatrix bigLambda = BoundMatrix::Zero();
  BoundVector smallLambda = BoundVector::Zero();
  for (std::size_t j = nSmoothed; j-- > 0;) {
    const AnyMutableTrackStateProxy& ts = states[j];
    const bool refiltered = j >= first;
    const BoundVector xf =
        refiltered ? steps[j - first].filtered : filteredMean(ts);
    const BoundMatrix pf = refiltered ? steps[j - first].filteredCovariance
                                      : filteredCovariance(ts);
    const BoundVector xs = normalizeBoundParameters(xf - pf * smallLambda);
    const BoundMatrix pfLambda = pf * bigLambda;
    const BoundMatrix ps = pf - pfLambda * pf;
    if (!xs.allFinite() || !ps.allFinite()) {
      ACTS_DEBUG("Smoothed state " << ts.index() << " is not finite");
      return KalmanFitterError::SmoothFailed;
    }
    smoothed.push_back({ts, xs, ps});
    if (j == 0) {
      break;
    }
    if (isMeasurementAfter(j)) {
      const Gain gain =
          refiltered ? steps[j - first].gain
                     : makeGain(ts, ts.predicted(), ts.predictedCovariance());
      visit_measurement(
          gain.dim, [&]<std::size_t N>(std::integral_constant<std::size_t, N>) {
            backwardThroughUpdate<N>(gain, bigLambda, smallLambda);
          });
    }
    const BoundMatrix f = ts.jacobian();
    bigLambda = (f.transpose() * bigLambda * f).eval();
    smallLambda = (f.transpose() * smallLambda).eval();
  }

  // write
  double chi2Change = 0;
  for (std::size_t j = first; j < states.size(); ++j) {
    AnyMutableTrackStateProxy ts = states[j];
    const FilterStep& step = steps[j - first];
    if (ts.typeFlags().isMeasurement()) {
      chi2Change -= ts.chi2();
    }
    if (isRejected(j)) {
      ts.typeFlags().setIsOutlier();
    }
    ts.predicted() = step.predicted;
    ts.predictedCovariance() = step.predictedCovariance;
    if (ts.typeFlags().isMeasurement()) {
      if (!ts.hasFiltered()) {
        ts.addComponents(TrackStatePropMask::Filtered);
      } else if (ts.filtered().data() == ts.predicted().data()) {
        ts.unset(TrackStatePropMask::Filtered);
        ts.addComponents(TrackStatePropMask::Filtered);
      }
      ts.filtered() = step.filtered;
      ts.filteredCovariance() = step.filteredCovariance;
    } else if (ts.hasFiltered() &&
               ts.filtered().data() != ts.predicted().data()) {
      ts.filtered() = step.predicted;
      ts.filteredCovariance() = step.predictedCovariance;
    }
    if (step.hasChi2) {
      ts.chi2() = static_cast<float>(step.chi2);
    }
    if (ts.typeFlags().isMeasurement()) {
      chi2Change += ts.chi2();
    }
  }
  commitSmoothedUpdates(smoothed);
  return chi2Change;
}

}  // namespace Acts::detail
