// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/MeasurementHelpers.hpp"
#include "Acts/EventData/SubspaceHelpers.hpp"

#include <concepts>
#include <cstdint>
#include <ranges>
#include <type_traits>
#include <utility>

namespace Acts::detail {

/// The parameter vector type of a measurement like type
/// @tparam T the measurement like type
template <typename T>
using MeasurementParametersType =
    std::decay_t<decltype(std::declval<const T&>().parameters())>;

/// The covariance matrix type of a measurement like type
/// @tparam T the measurement like type
template <typename T>
using MeasurementCovarianceType =
    std::decay_t<decltype(std::declval<const T&>().covariance())>;

/// Requirements on a calibrated measurement in a subspace of the bound
/// parameter space.
///
/// The track state creator uses such a value as is: it computes the chi2 from
/// it and writes it to the calibrated slot of the track state. The concept only
/// checks the shape, so it cannot tell a calibrated measurement from an
/// uncalibrated one. Calibration is the responsibility of `calibrate` in the
/// derived creator.
///
/// The dimension may be known at compile time or only at runtime, see
/// @c StaticCalibratedMeasurementConcept.
///
/// @tparam T the measurement like type
template <typename T>
concept CalibratedMeasurementConcept = requires(const T& measurement) {
  /// The measurement dimension
  { measurement.size() } -> std::integral;
  /// The bound parameters the measurement constrains, exactly `size()` of
  /// them
  { measurement.subspaceIndices() } -> std::ranges::sized_range;
  /// The measured values
  { measurement.parameters() };
  /// The covariance of the measured values
  { measurement.covariance() };

  requires std::convertible_to<
      std::ranges::range_value_t<decltype(measurement.subspaceIndices())>,
      std::uint8_t>;
  // Eigen types, so that they can be evaluated and passed to the Eigen math
  requires std::derived_from<MeasurementParametersType<T>,
                             Eigen::MatrixBase<MeasurementParametersType<T>>>;
  requires std::derived_from<MeasurementCovarianceType<T>,
                             Eigen::MatrixBase<MeasurementCovarianceType<T>>>;
  requires MeasurementParametersType<T>::ColsAtCompileTime == 1;
  requires MeasurementParametersType<T>::RowsAtCompileTime ==
               MeasurementCovarianceType<T>::RowsAtCompileTime;
};

/// A calibrated measurement whose dimension is known at compile time.
///
/// Algorithms can use this to skip the runtime dispatch over the measurement
/// dimension.
///
/// @tparam measurement_t the measurement type
template <typename measurement_t>
concept StaticCalibratedMeasurementConcept =
    CalibratedMeasurementConcept<measurement_t> &&
    (MeasurementParametersType<measurement_t>::RowsAtCompileTime !=
     Eigen::Dynamic);

/// Write a calibrated measurement into a track state.
///
/// @note The projector is serialized including its unused slots, so the
///       subspace indices have to be exactly `size()` and not padded.
///
/// @tparam measurement_t the calibrated measurement type
/// @tparam track_state_proxy_t the track state proxy type
///
/// @param measurement the calibrated measurement
/// @param trackState the track state to write to
template <CalibratedMeasurementConcept measurement_t,
          typename track_state_proxy_t>
void fillTrackStateCalibrated(const measurement_t& measurement,
                              track_state_proxy_t trackState) {
  if constexpr (StaticCalibratedMeasurementConcept<measurement_t>) {
    trackState.allocateCalibrated(measurement.parameters().eval(),
                                  measurement.covariance().eval());
  } else {
    visit_measurement(
        measurement.parameters(), measurement.covariance(), measurement.size(),
        [&trackState](const auto& parameters, const auto& covariance) {
          trackState.allocateCalibrated(parameters.eval(), covariance.eval());
        });
  }
  trackState.setProjectorSubspaceIndices(measurement.subspaceIndices());
}

/// Local chi2 contribution of a calibrated measurement with respect to the
/// predicted bound parameters.
///
/// A dimension which is only known at runtime is dispatched onto a statically
/// sized instantiation, so that nothing is copied and Eigen never allocates.
///
/// @tparam measurement_t the calibrated measurement type
///
/// @param measurement the calibrated measurement
/// @param predicted the predicted bound parameters
/// @param predictedCovariance the predicted bound parameters covariance
///
/// @return the local chi2 contribution
template <CalibratedMeasurementConcept measurement_t>
double predictedChi2(const measurement_t& measurement,
                     const BoundVector& predicted,
                     const BoundMatrix& predictedCovariance) {
  const auto calculate =
      [&]<typename calibrated_t, typename covariance_t>(
          const Eigen::MatrixBase<calibrated_t>& calibrated,
          const Eigen::MatrixBase<covariance_t>& calibratedCovariance) {
        constexpr int kMeasurementSize = calibrated_t::RowsAtCompileTime;
        static_assert(kMeasurementSize != Eigen::Dynamic,
                      "Measurement dimension must be known at compile time");

        const FixedBoundSubspaceHelper<kMeasurementSize> subspaceHelper(
            measurement.subspaceIndices());

        const Vector<kMeasurementSize> residuals =
            calibrated - subspaceHelper.projectVector(predicted);

        return (residuals.transpose() *
                (calibratedCovariance +
                 subspaceHelper.projectMatrix(predictedCovariance))
                    .inverse() *
                residuals)
            .eval()(0, 0);
      };

  if constexpr (StaticCalibratedMeasurementConcept<measurement_t>) {
    return calculate(measurement.parameters(), measurement.covariance());
  } else {
    return visit_measurement(measurement.parameters(), measurement.covariance(),
                             measurement.size(), calculate);
  }
}

}  // namespace Acts::detail
