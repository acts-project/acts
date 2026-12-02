// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s)
#include "detray/core/any_detector.hpp"
#include "detray/core/concepts.hpp"
#include "detray/io/frontend/any_detector_reader.hpp"
#include "detray/io/frontend/detector_reader.hpp"
#include "detray/io/frontend/detector_reader_config.hpp"
#include "detray/io/frontend/payloads.hpp"
#include "detray/utils/grid/grid_bins.hpp"
#include "detray/utils/type_list.hpp"

// Vecmem include(s)
#include <vecmem/memory/memory_resource.hpp>

// System include(s)
#include <algorithm>
#include <cstddef>
#include <utility>

namespace detray::io {

namespace detail {

/// Bin capacity of a grid bin type: @c N for static arrays, otherwise 0
///
/// @tparam bin_t the grid bin type
/// @{
template <typename bin_t>
inline constexpr std::size_t bin_capacity_v = 0u;

template <typename entry_t, std::size_t N>
inline constexpr std::size_t bin_capacity_v<bins::static_array<entry_t, N>> = N;
/// @}

/// @tparam accel_t the acceleration structure type
///
/// @returns the bin capacity of @p accel_t (0 if it is not a grid or if the
/// bin capacity is dynamic)
template <typename accel_t>
consteval std::size_t accel_bin_capacity() {
  if constexpr (requires { typename accel_t::bin_type; }) {
    return bin_capacity_v<typename accel_t::bin_type>;
  } else {
    return 0u;
  }
}

/// @tparam accel_ts the acceleration structure types of a detector
///
/// @returns the bin capacity of the surface grids in a list of acceleration
/// structure types: 0 for dynamic bin capacity (see @c read_detector)
template <typename... accel_ts>
consteval std::size_t surface_grid_capacity(types::list<accel_ts...>*) {
  return std::max({std::size_t{0u}, accel_bin_capacity<accel_ts>()...});
}

}  // namespace detail

/// Definition of @c read_any_detector: Including this header instantiates the
/// detector reader in the including translation unit.
template <concepts::detector detector_t>
detray::name_map read_any_detector(any_detector& detector,
                                   vecmem::memory_resource& resc,
                                   const detector_reader_config& cfg,
                                   detector_payload& payload) noexcept(false) {
  // All data comes from the payload
  detector_reader_config payload_cfg{cfg};
  payload_cfg.m_files.clear();

  // The surface grid type in the payload depends on the bin capacity
  constexpr std::size_t grid_capacity{detail::surface_grid_capacity(
      static_cast<typename detector_t::accel::type_list*>(nullptr))};

  auto det = detray::io::read_detector<detector_t, grid_capacity>(
      resc, payload_cfg, payload);
  detector.set<detector_t>(std::move(det.first));

  return std::move(det.second);
}

}  // namespace detray::io
