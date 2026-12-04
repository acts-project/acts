// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/MeasurementHelpers.hpp"
#include "Acts/EventData/Types.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <ranges>
#include <type_traits>
#include <utility>

namespace Acts::detail {

/// Call @p lambda with the measurement dimension as an integral constant. This
/// only dispatches at runtime if the measurement type does not fix the
/// dimension.
/// @tparam measurement_t the calibrated measurement type
/// @param size the measurement dimension
/// @param lambda the generic lambda to call
template <typename measurement_t, typename lambda_t>
void visitMeasurementDimension(std::size_t size, lambda_t&& lambda) {
  constexpr int kSize =
      std::decay_t<decltype(std::declval<const measurement_t&>()
                                .parameters())>::RowsAtCompileTime;
  if constexpr (kSize != Eigen::Dynamic) {
    assert(size == kSize && "Measurement does not match its subspace");
    lambda(std::integral_constant<std::size_t, kSize>{});
  } else {
    visit_measurement(size, lambda);
  }
}

/// Copy @p indices, which must have @p kSize elements, to a fixed size array
template <std::size_t kSize, typename indices_t>
SubspaceIndices<kSize> fixedSubspaceIndices(const indices_t& indices) {
  assert(indices.size() == kSize && "Subspace does not match the dimension");
  SubspaceIndices<kSize> result{};
  std::ranges::copy_n(std::ranges::begin(indices), kSize, result.begin());
  return result;
}

/// Write a calibrated measurement into a track state.
/// @param measurement the calibrated measurement
/// @param subspaceIndices the bound parameters the measurement constrains
/// @param trackState the track state to write to
template <typename measurement_t, typename indices_t,
          typename track_state_proxy_t>
void fillTrackStateCalibrated(const measurement_t& measurement,
                              const indices_t& subspaceIndices,
                              track_state_proxy_t trackState) {
  visitMeasurementDimension<measurement_t>(
      subspaceIndices.size(), [&](auto dimension) {
        constexpr int kSize = decltype(dimension)::value;
        trackState.allocateCalibrated(
            measurement.parameters().template head<kSize>().eval(),
            measurement.covariance()
                .template topLeftCorner<kSize, kSize>()
                .eval());
        trackState.setProjectorSubspaceIndices(
            fixedSubspaceIndices<kSize>(subspaceIndices));
      });
}

}  // namespace Acts::detail
