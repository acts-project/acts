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

#include <cstddef>
#include <cstdint>

namespace traccc::device {

inline constexpr unsigned int hits_per_peak_cache = 32u;

struct contributing_hit_search {
  unsigned int n_cols;
  unsigned int n_rows;
  unsigned int n_peaks;
  unsigned int n_spacepoints;
  vecmem::data::jagged_vector_view<const global_index_t> peak_bins;
  const unsigned int* nn_outcome;
  const scalar* edges_x;
  const scalar* edges_y;
  const scalar* radius;
  const scalar* phi;
  const scalar* bfield_z;
  global_index_t* wedge_hit_counts;
  global_index_t* wedge_hit_ids;
  global_index_t* cached_hits;
};

inline std::uint64_t wedge_hit_id_capacity(unsigned int n_wedges,
                                          unsigned int n_spacepoints) {
  return static_cast<std::uint64_t>(n_wedges) * n_spacepoints;
}

template <typename payload_t>
inline contributing_hit_search make_contributing_hit_search(
    const payload_t& payload) {
  const unsigned int n_spacepoints = payload.spacepoint_r.capacity();
  // Scratch stores wedge counts, then fixed-stride hit lists, then peak caches.
  auto* const wedge_hit_counts = payload.scratch.ptr();
  auto* const wedge_hit_ids = wedge_hit_counts + payload.config.n_wedges;
  auto* const cached_hits =
      wedge_hit_ids +
      wedge_hit_id_capacity(payload.config.n_wedges, n_spacepoints);
  return {payload.config.n_cols,
          payload.config.n_rows,
          payload.n_images,
          n_spacepoints,
          payload.global_index,
          payload.nn_outcome.ptr(),
          payload.edges_x.ptr(),
          payload.edges_y.ptr(),
          payload.spacepoint_r.ptr(),
          payload.spacepoint_phi.ptr(),
          payload.spacepoint_bfield_z.ptr(),
          wedge_hit_counts,
          wedge_hit_ids,
          cached_hits};
}

// Each subgroup owns one peak. All lanes participate, and tail lanes vote false.
template <typename subgroup_t>
TRACCC_HOST_DEVICE inline unsigned int collect_wedge_hits(
    const contributing_hit_search& search, global_index_t peak,
    const subgroup_t& subgroup, global_index_t* output,
    unsigned int output_capacity) {
  const vecmem::jagged_device_vector<const global_index_t> peak_bins(
      search.peak_bins);
  const auto [wedge, peak_in_wedge] =
      get_wedge_element<global_index_t>(peak, peak_bins);
  const auto [col, row] = get_col_row(
      peak_bins[wedge][peak_in_wedge], search.n_cols, search.n_rows);
  const scalar min_x = search.edges_x[col];
  const scalar max_x = search.edges_x[col + 1u];
  const scalar min_y = search.edges_y[row];
  const scalar max_y = search.edges_y[row + 1u];
  const auto* const wedge_hits =
      search.wedge_hit_ids +
      static_cast<std::size_t>(wedge) * search.n_spacepoints;
  const unsigned int wedge_count = search.wedge_hit_counts[wedge];
  const unsigned int subgroup_size = subgroup.size();
  const unsigned int lane = subgroup.lane_id();

  unsigned int found = 0u;
  for (std::size_t base = 0u; base < wedge_count; base += subgroup_size) {
    const auto index = base + lane;
    const bool in_range = index < wedge_count;
    const auto hit = in_range ? wedge_hits[index] : 0u;
    const bool matches =
        in_range &&
        contributes_to_peak(min_x, max_x, min_y, max_y, search.radius[hit],
                             search.phi[hit], search.bfield_z[hit]);
    const auto [rank, count] = subgroup.rank_and_count(matches);
    if (matches) {
      const auto position = found + rank;
      if (position < output_capacity) {
        output[position] = hit;
      }
    }
    found += count;
  }
  return found;
}

}  // namespace traccc::device
