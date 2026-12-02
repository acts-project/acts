// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "traccc/seeding/device/impl/hough_seeding_utilities.ipp"
#include "traccc/seeding/device/impl/wedge_hit_lists.ipp"

#include <cassert>
#include <cstddef>
#include <cstdint>

namespace traccc::device {

inline constexpr unsigned int hits_per_peak_cache = 32u;

struct contributing_hit_search {
  unsigned int n_cols;
  unsigned int n_rows;
  unsigned int n_peaks;
  vecmem::data::jagged_vector_view<const global_index_t> peak_bins;
  vecmem::data::vector_view<const unsigned int> nn_outcome;
  vecmem::data::vector_view<const scalar> edges_x;
  vecmem::data::vector_view<const scalar> edges_y;
  vecmem::data::vector_view<const scalar> radius;
  vecmem::data::vector_view<const scalar> phi;
  vecmem::data::vector_view<const scalar> bfield_z;
  vecmem::data::vector_view<global_index_t> wedge_hit_counts;
  vecmem::data::vector_view<global_index_t> wedge_hit_ids;
  vecmem::data::vector_view<global_index_t> cached_hits;
};

inline std::uint64_t wedge_hit_id_capacity(unsigned int n_wedges,
                                          unsigned int n_spacepoints) {
  return static_cast<std::uint64_t>(n_wedges) * n_spacepoints;
}

TRACCC_HOST_DEVICE inline vecmem::data::vector_view<global_index_t>
hit_buffer_slice(const vecmem::data::vector_view<global_index_t>& buffer,
                 std::size_t offset, std::size_t size) {
  using size_type = vecmem::data::vector_view<global_index_t>::size_type;
  assert(offset <= buffer.capacity() && size <= buffer.capacity() - offset);
  return vecmem::data::vector_view<global_index_t>{
      static_cast<size_type>(size), buffer.ptr() + offset};
}

template <typename payload_t>
inline contributing_hit_search make_contributing_hit_search(
    const payload_t& payload) {
  const unsigned int n_wedges = payload.config.n_wedges;
  const auto wedge_ids_size =
      wedge_hit_id_capacity(n_wedges, payload.spacepoint_r.capacity());
  const auto cached_hits_size =
      static_cast<std::size_t>(payload.n_images) * hits_per_peak_cache;
  // Scratch stores wedge counts, then fixed-stride hit lists, then peak caches.
  return {payload.config.n_cols,
          payload.config.n_rows,
          payload.n_images,
          payload.global_index,
          payload.nn_outcome,
          payload.edges_x,
          payload.edges_y,
          payload.spacepoint_r,
          payload.spacepoint_phi,
          payload.spacepoint_bfield_z,
          hit_buffer_slice(payload.scratch, 0u, n_wedges),
          hit_buffer_slice(payload.scratch, n_wedges, wedge_ids_size),
          hit_buffer_slice(payload.scratch, n_wedges + wedge_ids_size,
                           cached_hits_size)};
}

TRACCC_HOST_DEVICE inline vecmem::data::vector_view<global_index_t>
cached_hits_for_peak(const contributing_hit_search& search,
                     global_index_t peak) {
  return hit_buffer_slice(search.cached_hits,
                          static_cast<std::size_t>(peak) * hits_per_peak_cache,
                          hits_per_peak_cache);
}

// Each subgroup owns one peak. All lanes participate, and tail lanes vote false.
template <typename subgroup_t>
TRACCC_HOST_DEVICE inline unsigned int collect_wedge_hits(
    const contributing_hit_search& search, global_index_t peak,
    const subgroup_t& subgroup,
    const vecmem::data::vector_view<global_index_t>& output_view) {
  const vecmem::jagged_device_vector<const global_index_t> peak_bins(
      search.peak_bins);
  const auto [wedge, peak_in_wedge] =
      get_wedge_element<global_index_t>(peak, peak_bins);
  const auto [col, row] = get_col_row(
      peak_bins[wedge][peak_in_wedge], search.n_cols, search.n_rows);
  const vecmem::device_vector<const scalar> edges_x(search.edges_x);
  const vecmem::device_vector<const scalar> edges_y(search.edges_y);
  const vecmem::device_vector<const scalar> radius(search.radius);
  const vecmem::device_vector<const scalar> phi(search.phi);
  const vecmem::device_vector<const scalar> bfield_z(search.bfield_z);
  const scalar min_x = edges_x[col];
  const scalar max_x = edges_x[col + 1u];
  const scalar min_y = edges_y[row];
  const scalar max_y = edges_y[row + 1u];
  const vecmem::device_vector<const global_index_t> wedge_hit_counts(
      search.wedge_hit_counts);
  const unsigned int wedge_count = wedge_hit_counts[wedge];
  const auto wedge_offset = static_cast<std::size_t>(wedge) * radius.capacity();
  const vecmem::device_vector<const global_index_t> wedge_hits(
      hit_buffer_slice(search.wedge_hit_ids, wedge_offset, wedge_count));
  vecmem::device_vector<global_index_t> output(output_view);
  const unsigned int subgroup_size = subgroup.size();
  const unsigned int lane = subgroup.lane_id();

  unsigned int found = 0u;
  for (std::size_t base = 0u; base < wedge_count; base += subgroup_size) {
    const auto index = base + lane;
    const bool in_range = index < wedge_count;
    const auto hit = in_range ? wedge_hits[index] : 0u;
    const bool matches =
        in_range &&
        contributes_to_peak(min_x, max_x, min_y, max_y, radius[hit], phi[hit],
                             bfield_z[hit]);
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
