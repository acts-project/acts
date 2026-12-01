// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>

#include "traccc/seeding/device/impl/hough_seeding_utilities.ipp"
#include "traccc/seeding/device/impl/wedge_hit_lists.ipp"

namespace traccc::device {

inline constexpr unsigned int hits_per_peak_cache = 32u;

inline std::uint64_t wedge_hit_id_capacity(const unsigned int n_wedges,
                                           const unsigned int n_spacepoints) {
  return static_cast<std::uint64_t>(n_wedges) * n_spacepoints;
}

template <typename view_t>
TRACCC_HOST_DEVICE inline auto hit_buffer_slice(view_t& buffer,
                                                const std::size_t offset,
                                                const std::size_t size) {
  using size_type = typename view_t::size_type;
  assert(offset <= buffer.capacity() && size <= buffer.capacity() - offset);
  return std::remove_const_t<view_t>{static_cast<size_type>(size),
                                     buffer.ptr() + offset};
}

template <typename view_t>
TRACCC_HOST_DEVICE inline auto cached_hits_for_peak(view_t& cached_hits,
                                                    const global_index_t peak) {
  const auto offset = static_cast<std::size_t>(peak) * hits_per_peak_cache;
  return hit_buffer_slice(cached_hits, offset, hits_per_peak_cache);
}

// Each subgroup owns one peak. All lanes participate, and tail lanes vote
// false.
template <typename subgroup_t>
TRACCC_HOST_DEVICE inline unsigned int collect_wedge_hits(
    const global_index_t peak, const subgroup_t& subgroup,
    const unsigned int n_cols, const unsigned int n_rows,
    const vecmem::data::jagged_vector_view<const global_index_t>&
        peak_bins_view,
    const vecmem::data::vector_view<const scalar>& edges_x_view,
    const vecmem::data::vector_view<const scalar>& edges_y_view,
    const vecmem::data::vector_view<const scalar>& radius_view,
    const vecmem::data::vector_view<const scalar>& phi_view,
    const vecmem::data::vector_view<const scalar>& bfield_z_view,
    const vecmem::data::vector_view<const global_index_t>&
        wedge_hit_counts_view,
    const vecmem::data::vector_view<const global_index_t>& wedge_hit_ids_view,
    vecmem::data::vector_view<global_index_t>& output_view) {
  const vecmem::jagged_device_vector<const global_index_t> peak_bins(
      peak_bins_view);
  const auto [wedge, peak_in_wedge] =
      get_wedge_element<global_index_t>(peak, peak_bins);
  const auto [col, row] =
      get_col_row(peak_bins[wedge][peak_in_wedge], n_cols, n_rows);
  const vecmem::device_vector<const scalar> edges_x(edges_x_view);
  const vecmem::device_vector<const scalar> edges_y(edges_y_view);
  const vecmem::device_vector<const scalar> radius(radius_view);
  const vecmem::device_vector<const scalar> phi(phi_view);
  const vecmem::device_vector<const scalar> bfield_z(bfield_z_view);
  const scalar min_x = edges_x[col];
  const scalar max_x = edges_x[col + 1u];
  const scalar min_y = edges_y[row];
  const scalar max_y = edges_y[row + 1u];
  const vecmem::device_vector<const global_index_t> wedge_hit_counts(
      wedge_hit_counts_view);
  const unsigned int wedge_count = wedge_hit_counts[wedge];
  const auto wedge_offset = static_cast<std::size_t>(wedge) * radius.capacity();
  const vecmem::device_vector<const global_index_t> wedge_hits(
      hit_buffer_slice(wedge_hit_ids_view, wedge_offset, wedge_count));
  vecmem::device_vector<global_index_t> output(output_view);
  const unsigned int subgroup_size = subgroup.size();
  const unsigned int lane = subgroup.lane_id();

  unsigned int found = 0u;
  for (std::size_t base = 0u; base < wedge_count; base += subgroup_size) {
    const auto index = base + lane;
    const bool in_range = index < wedge_count;
    const auto hit = in_range ? wedge_hits[index] : 0u;
    const bool matches =
        in_range && contributes_to_peak(min_x, max_x, min_y, max_y, radius[hit],
                                        phi[hit], bfield_z[hit]);
    const auto [rank, count] = subgroup.rank_and_count(matches);
    if (matches) {
      const auto position = found + rank;
      if (position < output.capacity()) {
        output[position] = hit;
      }
    }
    found += count;
  }
  return found;
}

}  // namespace traccc::device
