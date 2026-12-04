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
#include <utility>

#include "detray/geometry/tracking_surface.hpp"
#include "traccc/device/concepts/barrier.hpp"
#include "traccc/device/global_index.hpp"
#include "traccc/edm/spacepoint_collection.hpp"
#include "traccc/seeding/device/impl/hough_seeding_utilities.ipp"
#include "vecmem/memory/device_atomic_ref.hpp"

namespace traccc::device {

TRACCC_HOST_DEVICE inline std::pair<unsigned int, unsigned int> hough_phi_bins(
    scalar lo, scalar hi, const scalar min_phi, const scalar max_phi,
    const unsigned int n_rows) {
  if (lo > hi) {
    std::swap(lo, hi);
  }
  if (!(lo >= min_phi && hi <= max_phi)) {
    return {0u, 0u};
  }

  const unsigned int first = quant(min_phi, max_phi, n_rows, lo);
  const unsigned int upper = quant(min_phi, max_phi, n_rows, hi) + 1u;
  const unsigned int last = upper < n_rows ? upper : n_rows;
  assert(first <= last);
  return {first, last};
}

template <typename T>
TRACCC_HOST_DEVICE inline void fill_hough_plane(
    const global_index_t globalIndex, const global_index_t n_wedges,
    const global_index_t n_cols, const global_index_t n_rows,
    const edm::spacepoint_collection::const_view::size_type n_spacepoints,
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_wedge_association_view,
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_detector_id_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_r_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_phi_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_bfield_z_view,
    const vecmem::data::vector_view<const scalar>& edges_x_view,
    const vecmem::data::vector_view<const scalar>& edges_y_view,
    vecmem::data::vector_view<unsigned long long>& bins_view) {
  if (globalIndex >= n_spacepoints) {
    return;
  }

  const vecmem::device_vector<const unsigned long long>
      spacepoint_wedge_association(spacepoint_wedge_association_view);
  const vecmem::device_vector<const unsigned long long> spacepoint_detector_id(
      spacepoint_detector_id_view);
  const vecmem::device_vector<const scalar> spacepoint_r(spacepoint_r_view);
  const vecmem::device_vector<const scalar> spacepoint_phi(spacepoint_phi_view);
  const vecmem::device_vector<const scalar> spacepoint_bfield_z(
      spacepoint_bfield_z_view);
  vecmem::device_vector<unsigned long long> bins(bins_view);

  // skip if it does not contribute
  if (spacepoint_wedge_association[globalIndex] == 0ULL) {
    return;
  }

  const vecmem::device_vector<const scalar> edges_x(edges_x_view);
  const vecmem::device_vector<const scalar> edges_y(edges_y_view);

  const unsigned long long slice = spacepoint_wedge_association[globalIndex];
  const unsigned long long layer_bit = spacepoint_detector_id[globalIndex];

  // Fill the planes

  // reuse the computation of the transform from the previous bin (right ->
  // left edge)
  scalar left_ht =
      transform(edges_x[0], spacepoint_r[globalIndex],
                spacepoint_phi[globalIndex], spacepoint_bfield_z[globalIndex]);

  for (unsigned int x_idx(0); x_idx < n_cols; ++x_idx) {
    const scalar right_ht = transform(
        edges_x[x_idx + 1], spacepoint_r[globalIndex],
        spacepoint_phi[globalIndex], spacepoint_bfield_z[globalIndex]);
    const auto [first, last] =
        hough_phi_bins(left_ht, right_ht, edges_y[0], edges_y[n_rows], n_rows);
    left_ht = right_ht;
    if (last == first) {
      continue;
    }
    const unsigned int diff_phi = last - first;

    // loop on wedges
    for (unsigned int wedge_idx(0); wedge_idx < n_wedges; ++wedge_idx) {
      if ((slice & (1ULL << wedge_idx)) == 0ULL) {
        continue;
      }
      const unsigned int offset = wedge_idx * n_cols * n_rows + x_idx * n_rows;

      if (diff_phi < n_rows / 2) {
        for (unsigned int y_idx(first); y_idx < last; ++y_idx) {
          vecmem::device_atomic_ref<unsigned long long> a2(
              bins[offset + y_idx]);
          a2.fetch_or(layer_bit);
        }
      } else {
        for (unsigned int y_idx(0); y_idx < first; ++y_idx) {
          vecmem::device_atomic_ref<unsigned long long> a2(
              bins[offset + y_idx]);
          a2.fetch_or(layer_bit);
        }
        for (unsigned int y_idx(last); y_idx < n_rows; ++y_idx) {
          vecmem::device_atomic_ref<unsigned long long> a2(
              bins[offset + y_idx]);
          a2.fetch_or(layer_bit);
        }
      }  // checks on diff_phi
    }  // loop on planes
  }  // loop on x bins
}

template <typename atomic_or_t>
TRACCC_HOST_DEVICE inline void accumulate_hough_phi_bins(
    const unsigned int first, const unsigned int last,
    const unsigned int tile_begin, const unsigned long long layer_bit,
    vecmem::device_vector<unsigned long long>& tile,
    const atomic_or_t& atomic_or) {
  const unsigned int tile_end = tile_begin + tile.capacity();
  const unsigned int begin = first > tile_begin ? first : tile_begin;
  const unsigned int end = last < tile_end ? last : tile_end;
  for (unsigned int bin = begin; bin < end; ++bin) {
    atomic_or(tile[bin - tile_begin], layer_bit);
  }
}

/// One block owns the output bins in this wedge, column, and phi interval.
template <concepts::barrier barrier_t, typename atomic_or_t>
TRACCC_HOST_DEVICE inline void fill_hough_plane_tile(
    const unsigned int wedge, const unsigned int x_idx,
    const unsigned int tile_begin, const unsigned int n_cols,
    const unsigned int n_rows,
    const edm::spacepoint_collection::const_view::size_type n_spacepoints,
    const unsigned int local_index, const unsigned int block_size,
    const barrier_t& barrier, const atomic_or_t& atomic_or,
    const vecmem::data::vector_view<const global_index_t>& wedge_counts_view,
    const vecmem::data::vector_view<const global_index_t>& wedge_hits_view,
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_detector_id_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_r_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_phi_view,
    const vecmem::data::vector_view<const scalar>& spacepoint_bfield_z_view,
    const vecmem::data::vector_view<const scalar>& edges_x_view,
    const vecmem::data::vector_view<const scalar>& edges_y_view,
    vecmem::data::vector_view<unsigned long long>& tile_view,
    vecmem::data::vector_view<unsigned long long>& bins_view) {
  const vecmem::device_vector<const global_index_t> wedge_counts(
      wedge_counts_view);
  const unsigned int hit_count = wedge_counts[wedge];
  if (hit_count == 0u) {
    return;
  }
  assert(hit_count <= n_spacepoints);

  vecmem::device_vector<unsigned long long> tile(tile_view);
  for (unsigned int i = local_index; i < tile.capacity(); i += block_size) {
    tile[i] = 0ULL;
  }
  barrier.blockBarrier();

  const vecmem::device_vector<const global_index_t> wedge_hits(wedge_hits_view);
  const vecmem::device_vector<const unsigned long long> detector_ids(
      spacepoint_detector_id_view);
  const vecmem::device_vector<const scalar> radius(spacepoint_r_view);
  const vecmem::device_vector<const scalar> phi(spacepoint_phi_view);
  const vecmem::device_vector<const scalar> bfield_z(spacepoint_bfield_z_view);
  const vecmem::device_vector<const scalar> edges_x(edges_x_view);
  const vecmem::device_vector<const scalar> edges_y(edges_y_view);
  const scalar left = edges_x[x_idx];
  const scalar right = edges_x[x_idx + 1u];
  const scalar min_phi = edges_y[0];
  const scalar max_phi = edges_y[n_rows];
  const auto wedge_offset = static_cast<std::size_t>(wedge) * n_spacepoints;

  for (std::size_t i = local_index; i < hit_count; i += block_size) {
    const global_index_t hit = wedge_hits[wedge_offset + i];
    const unsigned long long layer_bit = detector_ids[hit];
    const scalar r = radius[hit];
    const scalar hit_phi = phi[hit];
    const scalar field = bfield_z[hit];
    const auto [first, last] = hough_phi_bins(
        transform(left, r, hit_phi, field), transform(right, r, hit_phi, field),
        min_phi, max_phi, n_rows);
    if (last == first) {
      continue;
    }

    if (last - first < n_rows / 2u) {
      accumulate_hough_phi_bins(first, last, tile_begin, layer_bit, tile,
                                atomic_or);
    } else {
      accumulate_hough_phi_bins(0u, first, tile_begin, layer_bit, tile,
                                atomic_or);
      accumulate_hough_phi_bins(last, n_rows, tile_begin, layer_bit, tile,
                                atomic_or);
    }
  }
  barrier.blockBarrier();

  vecmem::device_vector<unsigned long long> bins(bins_view);
  const auto tile_offset =
      (static_cast<std::size_t>(wedge) * n_cols + x_idx) * n_rows + tile_begin;
  for (unsigned int i = local_index; i < tile.capacity(); i += block_size) {
    const unsigned long long mask = tile[i];
    if (mask != 0ULL) {
      bins[tile_offset + i] |= mask;
    }
  }
}

}  // namespace traccc::device
