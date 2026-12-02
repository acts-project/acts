// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Library include(s).
#include "../utils/cuda_error_handling.hpp"
#include "../utils/global_index.hpp"
#include "../utils/magnetic_field_types.hpp"
#include "../utils/utils.hpp"
#include "traccc/cuda/seeding/hough_transform_seeding_algorithm.hpp"
#include "traccc/device/global_index.hpp"

// System include(s).
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace traccc::cuda {
namespace kernels {

__global__ void define_plane_edges(const traccc::hough_seeding_config config,
                                   const unsigned int n_cols,
                                   const unsigned int n_rows,
                                   vecmem::data::vector_view<scalar> edges_x,
                                   vecmem::data::vector_view<scalar> edges_y) {
  scalar steps_x = (config.max_range_x - config.min_range_x) / n_cols;
  scalar steps_y = (config.max_range_y - config.min_range_y) / n_rows;
  device::define_plane_edges(details::global_index1(), n_cols, n_rows, steps_x,
                             config.min_range_x, steps_y, config.min_range_y,
                             edges_x, edges_y);
}

template <typename bfield_t>
__global__ void precompute_spacepoint_variables(
    const traccc::hough_seeding_config config, const bfield_t bfield,
    const unsigned int n_wedges,
    const vecmem::data::vector_view<const scalar> wedges,
    const unsigned int invalid_shift,
    const vecmem::data::vector_view<const unsigned int> shift_map,
    const edm::measurement_collection::const_view measurements,
    const edm::spacepoint_collection::const_view::size_type n_spacepoints,
    const edm::spacepoint_collection::const_view spacepoints,
    vecmem::data::vector_view<unsigned long long> spacepoint_wedge_association,
    vecmem::data::vector_view<unsigned long long> spacepoint_detector_id,
    vecmem::data::vector_view<scalar> spacepoint_r,
    vecmem::data::vector_view<scalar> spacepoint_phi,
    vecmem::data::vector_view<scalar> spacepoint_bfield_z) {
  device::precompute_spacepoint_variables<bfield_t>(
      details::global_index1(), bfield, n_wedges, wedges, invalid_shift,
      shift_map, measurements, n_spacepoints, spacepoints,
      config.interaction_center, config.interaction_window, config.eta_width,
      config.module_veto, spacepoint_wedge_association, spacepoint_detector_id,
      spacepoint_r, spacepoint_phi, spacepoint_bfield_z);
}

template <typename T>
__global__ void fill_hough_plane(
    const traccc::hough_seeding_config config,
    const edm::spacepoint_collection::const_view::size_type n_spacepoints,
    const vecmem::data::vector_view<const unsigned long long>
        spacepoint_wedge_association,
    const vecmem::data::vector_view<const unsigned long long>
        spacepoint_detector_id,
    const vecmem::data::vector_view<const scalar> spacepoint_r,
    const vecmem::data::vector_view<const scalar> spacepoint_phi,
    const vecmem::data::vector_view<const scalar> spacepoint_bfield_z,
    const vecmem::data::vector_view<const scalar> edges_x,
    const vecmem::data::vector_view<const scalar> edges_y,
    vecmem::data::vector_view<unsigned long long> bins) {
  device::fill_hough_plane<T>(
      details::global_index1(), config.n_wedges, config.n_cols, config.n_rows,
      n_spacepoints, spacepoint_wedge_association, spacepoint_detector_id,
      spacepoint_r, spacepoint_phi, spacepoint_bfield_z, edges_x, edges_y,
      bins);
}

__global__ void count_bits(
    const traccc::device::global_index_t n_entries,
    const vecmem::data::vector_view<const unsigned long long> bits,
    vecmem::data::vector_view<unsigned short> entries) {
  device::count_bits(details::global_index1(), n_entries, bits, entries);
}

__global__ void count_maxima(
    const traccc::hough_seeding_config config,
    const vecmem::data::vector_view<const unsigned short> houghplanes,
    const vecmem::data::vector_view<const unsigned short> thresholds,
    vecmem::data::vector_view<unsigned int> count_vector) {
  device::count_maxima(details::global_index1(), config.n_wedges, config.n_cols,
                       config.n_rows, houghplanes, thresholds, count_vector);
}

__global__ void find_maxima(
    const traccc::hough_seeding_config config,
    const vecmem::data::vector_view<const unsigned short> houghplanes,
    const vecmem::data::vector_view<const unsigned short> thresholds,
    vecmem::data::jagged_vector_view<traccc::device::global_index_t>
        global_indexes) {
  device::find_maxima(details::global_index1(), config.n_wedges, config.n_cols,
                      config.n_rows, houghplanes, thresholds, global_indexes);
}

__global__ void take_pictures(
    const traccc::hough_seeding_config config,
    const vecmem::data::vector_view<const unsigned short> houghplanes,
    const vecmem::data::vector_view<const scalar> edges_x,
    const vecmem::data::jagged_vector_view<const traccc::device::global_index_t>
        global_indexes,
    const unsigned int n_maxima,
    vecmem::data::jagged_vector_view<scalar> images,
    vecmem::data::vector_view<scalar> maxima_x) {
  device::take_pictures(blockIdx.x,
                        threadIdx.y,  // cols
                        threadIdx.x,  // rows
                        config.n_cols, config.n_rows, n_maxima, houghplanes,
                        edges_x, global_indexes, images, maxima_x);
}

__global__ void evaluate_nn(
    const unsigned int n_images,
    const vecmem::data::jagged_vector_view<const scalar> images,
    const vecmem::data::vector_view<const scalar> maxima_x,
    vecmem::data::vector_view<unsigned int> nn_outcome) {
  device::evaluate_nn(details::global_index1(), n_images, images, maxima_x,
                      nn_outcome);
}

__global__ void count_contributing_hits(
    const traccc::hough_seeding_config config, const unsigned int n_images,
    const vecmem::data::vector_view<const scalar> edges_x,
    const vecmem::data::vector_view<const scalar> edges_y,
    const vecmem::data::vector_view<const scalar> spacepoint_r,
    const vecmem::data::vector_view<const scalar> spacepoint_phi,
    const vecmem::data::vector_view<const scalar> spacepoint_bfield_z,
    const vecmem::data::vector_view<const unsigned long long>
        spacepoint_wedge_association,
    const vecmem::data::jagged_vector_view<const traccc::device::global_index_t>
        global_index,
    const vecmem::data::vector_view<const unsigned int> nn_outcome,
    vecmem::data::vector_view<unsigned int> count_vector) {
  device::count_contributing_hits(
      details::global_index1(), config.n_cols, config.n_rows, n_images, edges_x,
      edges_y, spacepoint_r, spacepoint_phi, spacepoint_bfield_z,
      spacepoint_wedge_association, global_index, nn_outcome, count_vector);
}

__global__ void find_contributing_hits(
    const traccc::hough_seeding_config config, const unsigned int n_images,
    const vecmem::data::vector_view<const scalar> edges_x,
    const vecmem::data::vector_view<const scalar> edges_y,
    const vecmem::data::vector_view<const scalar> spacepoint_r,
    const vecmem::data::vector_view<const scalar> spacepoint_phi,
    const vecmem::data::vector_view<const scalar> spacepoint_bfield_z,
    const vecmem::data::vector_view<const unsigned long long>
        spacepoint_wedge_association,
    const vecmem::data::jagged_vector_view<const traccc::device::global_index_t>
        global_index,
    const vecmem::data::vector_view<const unsigned int> nn_outcome,
    vecmem::data::jagged_vector_view<traccc::device::global_index_t> hits) {
  device::find_contributing_hits(
      details::global_index1(), config.n_cols, config.n_rows, n_images, edges_x,
      edges_y, spacepoint_r, spacepoint_phi, spacepoint_bfield_z,
      spacepoint_wedge_association, global_index, nn_outcome, hits);
}

constexpr unsigned int hits_per_peak_cache = 32u;
constexpr unsigned int wedge_list_threads = 256u;
constexpr unsigned int hit_search_threads = 128u;
constexpr unsigned int hit_search_warp_size = 32u;
constexpr unsigned int peaks_per_block =
    hit_search_threads / hit_search_warp_size;
constexpr unsigned int full_warp_mask = 0xffffffffu;

struct contributing_hit_search {
  unsigned int n_cols;
  unsigned int n_rows;
  unsigned int n_peaks;
  unsigned int n_spacepoints;
  vecmem::data::jagged_vector_view<const device::global_index_t> peak_bins;
  const unsigned int* nn_outcome;
  const scalar* edges_x;
  const scalar* edges_y;
  const scalar* radius;
  const scalar* phi;
  const scalar* bfield_z;
  device::global_index_t* wedge_hit_counts;
  device::global_index_t* wedge_hit_ids;
  device::global_index_t* cached_hits;
};

inline std::uint64_t wedge_hit_id_capacity(unsigned int n_wedges,
                                          unsigned int n_spacepoints) {
  return static_cast<std::uint64_t>(n_wedges) * n_spacepoints;
}

template <typename Payload>
contributing_hit_search make_contributing_hit_search(const Payload& payload) {
  const unsigned int n_spacepoints = payload.spacepoint_r.capacity();
  // Each wedge reserves n_spacepoints slots. Its count tracks the used prefix.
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

// Each block compacts one wedge into its own slice in increasing hit-ID order.
__global__ void build_wedge_hit_lists(
    const unsigned long long* wedge_masks, unsigned int n_spacepoints,
    device::global_index_t* wedge_hit_counts,
    device::global_index_t* wedge_hit_ids) {
  constexpr unsigned int warp_size = 32u;
  static_assert(wedge_list_threads % warp_size == 0u);
  constexpr unsigned int warps_per_block = wedge_list_threads / warp_size;
  __shared__ unsigned int warp_counts[warps_per_block];

  const unsigned int wedge = blockIdx.x;
  const unsigned long long wedge_bit = 1ULL << wedge;
  auto* const output =
      wedge_hit_ids + static_cast<std::size_t>(wedge) * n_spacepoints;
  const unsigned int warp = threadIdx.x / warp_size;
  const unsigned int lane = threadIdx.x % warp_size;
  const unsigned int earlier_lanes = (1u << lane) - 1u;

  unsigned int written = 0u;
  for (std::size_t base = 0u; base < n_spacepoints; base += wedge_list_threads) {
    const auto hit = base + threadIdx.x;
    const bool keep =
        hit < n_spacepoints && (wedge_masks[hit] & wedge_bit) != 0ULL;
    const unsigned int votes = __ballot_sync(full_warp_mask, keep);
    if (lane == 0u) {
      warp_counts[warp] = __popc(votes);
    }
    __syncthreads();

    unsigned int warp_offset = 0u;
    unsigned int tile_count = 0u;
#pragma unroll
    for (unsigned int w = 0u; w < warps_per_block; ++w) {
      if (w == warp) {
        warp_offset = tile_count;
      }
      tile_count += warp_counts[w];
    }

    if (keep) {
      const unsigned int rank = warp_offset + __popc(votes & earlier_lanes);
      output[written + rank] = static_cast<device::global_index_t>(hit);
    }
    written += tile_count;
    // Finish reading the counts before the next tile overwrites them.
    __syncthreads();
  }
  if (threadIdx.x == 0u) {
    wedge_hit_counts[wedge] = written;
  }
}

// All lanes participate. Tail lanes vote false, and each warp owns its output.
__device__ unsigned int collect_wedge_hits(
    const contributing_hit_search& search, device::global_index_t peak,
    unsigned int lane, device::global_index_t* output,
    unsigned int output_capacity) {
  const vecmem::jagged_device_vector<const device::global_index_t> peak_bins(
      search.peak_bins);
  const auto [wedge, peak_in_wedge] =
      device::get_wedge_element<device::global_index_t>(peak, peak_bins);
  const auto [col, row] = device::get_col_row(
      peak_bins[wedge][peak_in_wedge], search.n_cols, search.n_rows);
  const scalar min_x = search.edges_x[col];
  const scalar max_x = search.edges_x[col + 1u];
  const scalar min_y = search.edges_y[row];
  const scalar max_y = search.edges_y[row + 1u];
  const auto* const wedge_hits =
      search.wedge_hit_ids +
      static_cast<std::size_t>(wedge) * search.n_spacepoints;
  const unsigned int wedge_count = search.wedge_hit_counts[wedge];
  const unsigned int earlier_lanes = (1u << lane) - 1u;

  unsigned int found = 0u;
  for (std::size_t base = 0u; base < wedge_count; base += hit_search_warp_size) {
    const auto index = base + lane;
    const bool in_range = index < wedge_count;
    const auto hit = in_range ? wedge_hits[index] : 0u;
    const bool matches =
        in_range &&
        device::contributes_to_peak(min_x, max_x, min_y, max_y,
                                    search.radius[hit], search.phi[hit],
                                    search.bfield_z[hit]);
    const unsigned int votes = __ballot_sync(full_warp_mask, matches);
    if (matches) {
      const auto position = found + __popc(votes & earlier_lanes);
      if (position < output_capacity) {
        output[position] = hit;
      }
    }
    found += __popc(votes);
  }
  return found;
}

__global__ void count_and_cache_contributing_hits(
    const contributing_hit_search search,
    vecmem::data::vector_view<unsigned int> counts) {
  const unsigned int peak =
      blockIdx.x * peaks_per_block + threadIdx.x / hit_search_warp_size;
  if (peak >= search.n_peaks) {
    return;
  }
  const unsigned int lane = threadIdx.x % hit_search_warp_size;
  unsigned int found = 0u;
  if (search.nn_outcome[peak] != 0u) {
    auto* const cached =
        search.cached_hits + static_cast<std::size_t>(peak) * hits_per_peak_cache;
    found = collect_wedge_hits(search, peak, lane, cached, hits_per_peak_cache);
  }
  if (lane == 0u) {
    counts.ptr()[peak] = found;
  }
}

__global__ void write_contributing_hits(
    const contributing_hit_search search,
    vecmem::data::jagged_vector_view<device::global_index_t> hits_view) {
  const unsigned int peak =
      blockIdx.x * peaks_per_block + threadIdx.x / hit_search_warp_size;
  if (peak >= search.n_peaks) {
    return;
  }
  vecmem::jagged_device_vector<device::global_index_t> hits(hits_view);
  auto output = hits[peak];
  const unsigned int count = output.capacity();
  if (count == 0u) {
    return;
  }
  const unsigned int lane = threadIdx.x % hit_search_warp_size;
  if (count <= hits_per_peak_cache) {
    if (lane < count) {
      const auto* const cached =
          search.cached_hits +
          static_cast<std::size_t>(peak) * hits_per_peak_cache;
      output[lane] = cached[lane];
    }
    return;
  }

  // Replay only this peak in its wedge and write the full, ordered row.
  [[maybe_unused]] const auto found =
      collect_wedge_hits(search, peak, lane, output.data(), count);
  assert(found == count);
}

__global__ void compute_cottheta_matrix(
    const unsigned int n_images, const scalar z_window,
    const edm::spacepoint_collection::const_view spacepoints,
    const vecmem::data::vector_view<const scalar> spacepoint_r,
    const vecmem::data::vector_view<const unsigned int> nn_outcome,
    const vecmem::data::jagged_vector_view<const traccc::device::global_index_t>
        hits,
    vecmem::data::jagged_vector_view<scalar> cot_theta_matrix) {
  device::compute_cottheta_matrix(blockIdx.x,
                                  threadIdx.y,  // cols
                                  threadIdx.x,  // rows
                                  n_images, z_window, spacepoints, spacepoint_r,
                                  nn_outcome, hits, cot_theta_matrix);
}

__global__ void select_hits(
    const unsigned int n_images,
    const vecmem::data::vector_view<const unsigned int> nn_outcome,
    const vecmem::data::jagged_vector_view<const unsigned int> hits,
    const vecmem::data::jagged_vector_view<const scalar> cot_theta_matrix,
    vecmem::data::jagged_vector_view<unsigned int> indexes,
    vecmem::data::vector_view<scalar> mode_values,
    vecmem::data::vector_view<unsigned int> n_filtered_hits,
    vecmem::data::vector_view<unsigned int> hit_indexes) {
  device::select_hits(details::global_index1(), n_images, nn_outcome, hits,
                      cot_theta_matrix, indexes, mode_values, n_filtered_hits,
                      hit_indexes);
}

__global__ void make_seeds(
    const unsigned int n_images,
    const vecmem::data::vector_view<const scalar> spacepoints_r,
    const vecmem::data::vector_view<const unsigned int> nn_outcome,
    const vecmem::data::jagged_vector_view<const traccc::device::global_index_t>
        hits,
    const vecmem::data::jagged_vector_view<const scalar> cot_theta_matrix,
    const vecmem::data::vector_view<const scalar> mode_values,
    const vecmem::data::vector_view<const unsigned int> best_matches,
    vecmem::data::jagged_vector_view<traccc::device::global_index_t>
        filtered_hits,
    edm::seed_collection::view seeds) {
  device::make_seeds(details::global_index1(), n_images, spacepoints_r,
                     nn_outcome, hits, cot_theta_matrix, mode_values,
                     best_matches, filtered_hits, seeds);
}
}  // namespace kernels

hough_transform_seeding_algorithm::hough_transform_seeding_algorithm(
    const traccc::memory_resource& mr, const vecmem::copy& copy,
    const stream_wrapper& str, const hough_seeding_config& seeding_config,
    std::unique_ptr<const Logger> logger, await_function_type await_func)
    : device::hough_transform_seeding_algorithm(mr, copy, seeding_config,
                                                std::move(logger)),
      cuda::algorithm_base{str, std::move(await_func)} {}

void hough_transform_seeding_algorithm::define_plane_edges_kernel(
    const define_plane_edges_kernel_payload& payload) const {
  unsigned int maxValues =
      std::max(payload.config.n_cols, payload.config.n_rows);
  const unsigned int n_threads = 128;
  const unsigned int n_blocks = (maxValues + n_threads - 1) / n_threads;
  kernels::define_plane_edges<<<n_blocks, n_threads, 0,
                                details::get_stream(stream())>>>(
      payload.config, payload.config.n_cols, payload.config.n_rows,
      payload.edges_x, payload.edges_y);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::precompute_spacepoint_variables_kernel(
    const precompute_spacepoint_variables_payload& payload) const {
  const unsigned int n_threads = 256;
  const unsigned int n_blocks =
      (payload.n_spacepoints + n_threads - 1) / n_threads;
  magnetic_field_visitor<bfield_type_list<scalar>>(
      payload.bfield, [&]<typename bfield_view_t>(const bfield_view_t& bfield) {
        kernels::precompute_spacepoint_variables<bfield_view_t>
            <<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
                payload.config, bfield, payload.config.n_wedges, payload.wedges,
                payload.invalid_shift, payload.shift_map, payload.measurements,
                payload.n_spacepoints, payload.spacepoints,
                payload.spacepoint_wedge_association,
                payload.spacepoint_detector_id, payload.spacepoint_r,
                payload.spacepoint_phi, payload.spacepoint_bfield_z);
      });
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::fill_hough_plane_kernel(
    const fill_hough_planes_kernel_payload& payload) const {
  const unsigned int n_threads = 256;
  const unsigned int n_blocks =
      (payload.n_spacepoints + n_threads - 1) / n_threads;
  kernels::fill_hough_plane<unsigned short>
      <<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
          payload.config, payload.n_spacepoints,
          payload.spacepoint_wedge_association, payload.spacepoint_detector_id,
          payload.spacepoint_r, payload.spacepoint_phi,
          payload.spacepoint_bfield_z, payload.edges_x, payload.edges_y,
          payload.bins);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::count_bits_kernel(
    const count_bits_kernel_payload& payload) const {
  const unsigned int n_threads = 256;
  const unsigned int n_blocks = (payload.n_entries + n_threads - 1) / n_threads;
  kernels::
      count_bits<<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
          payload.n_entries, payload.bits, payload.values);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::count_maxima_kernel(
    const count_maxima_payload& payload) const {
  const unsigned int n_threads = 256;
  const unsigned int n_blocks =
      (payload.config.n_cols * payload.config.n_rows + n_threads - 1) /
      n_threads;
  kernels::
      count_maxima<<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
          payload.config, payload.houghplanes, payload.thresholds,
          payload.count_vector);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::find_maxima_kernel(
    const find_maxima_payload& payload) const {
  const unsigned int n_threads = 256;
  const unsigned int n_blocks =
      (payload.config.n_cols * payload.config.n_rows + n_threads - 1) /
      n_threads;
  kernels::
      find_maxima<<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
          payload.config, payload.houghplanes, payload.thresholds,
          payload.global_index);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::take_picture_kernel(
    const take_picture_payload& payload) const {
  const dim3 n_threads(32, 32);
  const unsigned int n_blocks = payload.n_maxima;
  kernels::
      take_pictures<<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
          payload.config, payload.houghplanes, payload.edges_x,
          payload.global_index, payload.n_maxima, payload.images,
          payload.maxima_x);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::evaluate_nn_kernel(
    const evaluate_nn_payload& payload) const {
  const unsigned int n_threads = 256;
  const unsigned int n_blocks = (payload.n_images + n_threads - 1) / n_threads;
  kernels::
      evaluate_nn<<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
          payload.n_images, payload.images, payload.maxima_x,
          payload.nn_outcome);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

unsigned int hough_transform_seeding_algorithm::contributing_hits_scratch_size(
    unsigned int n_spacepoints, unsigned int n_peaks) const {
  const unsigned int n_wedges = m_config.n_wedges;
  if (n_wedges == 0u || n_wedges > 64u || n_spacepoints == 0u || n_peaks == 0u) {
    return 0u;
  }
  const std::uint64_t wedge_ids =
      kernels::wedge_hit_id_capacity(n_wedges, n_spacepoints);
  const std::uint64_t cached_ids =
      static_cast<std::uint64_t>(n_peaks) * kernels::hits_per_peak_cache;
  const std::uint64_t size = n_wedges + wedge_ids + cached_ids;
  if (size > std::numeric_limits<unsigned int>::max()) {
    return 0u;
  }
  return static_cast<unsigned int>(size);
}

void hough_transform_seeding_algorithm::count_contributing_hits_kernel(
    const count_contributing_hits_payload& payload) const {
  if (payload.n_images == 0u) {
    return;
  }
  if (payload.scratch.capacity() != 0u) {
    const auto search = kernels::make_contributing_hit_search(payload);
    const auto cuda_stream = details::get_stream(stream());
    kernels::build_wedge_hit_lists<<<payload.config.n_wedges,
                                     kernels::wedge_list_threads, 0,
                                     cuda_stream>>>(
        payload.spacepoint_wedge_association.ptr(), search.n_spacepoints,
        search.wedge_hit_counts, search.wedge_hit_ids);
    TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

    const unsigned int n_blocks =
        (payload.n_images - 1u) / kernels::peaks_per_block + 1u;
    kernels::count_and_cache_contributing_hits<<<n_blocks,
                                                 kernels::hit_search_threads,
                                                 0, cuda_stream>>>(
        search, payload.count_vector);
    TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
    return;
  }

  const unsigned int n_threads = 256;
  const unsigned int n_blocks = (payload.n_images - 1u) / n_threads + 1u;
  kernels::count_contributing_hits<<<n_blocks, n_threads, 0,
                                     details::get_stream(stream())>>>(
      payload.config, payload.n_images, payload.edges_x, payload.edges_y,
      payload.spacepoint_r, payload.spacepoint_phi, payload.spacepoint_bfield_z,
      payload.spacepoint_wedge_association, payload.global_index,
      payload.nn_outcome, payload.count_vector);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::find_contributing_hits_kernel(
    const find_contributing_hits_payload& payload) const {
  if (payload.n_images == 0u) {
    return;
  }
  if (payload.scratch.capacity() != 0u) {
    const unsigned int n_blocks =
        (payload.n_images - 1u) / kernels::peaks_per_block + 1u;
    kernels::write_contributing_hits<<<n_blocks, kernels::hit_search_threads, 0,
                                      details::get_stream(stream())>>>(
        kernels::make_contributing_hit_search(payload), payload.hits);
    TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
    return;
  }

  const unsigned int n_threads = 128;
  const unsigned int n_blocks = (payload.n_images - 1u) / n_threads + 1u;
  kernels::find_contributing_hits<<<n_blocks, n_threads, 0,
                                    details::get_stream(stream())>>>(
      payload.config, payload.n_images, payload.edges_x, payload.edges_y,
      payload.spacepoint_r, payload.spacepoint_phi, payload.spacepoint_bfield_z,
      payload.spacepoint_wedge_association, payload.global_index,
      payload.nn_outcome, payload.hits);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::compute_cottheta_matrix_kernel(
    const compute_cottheta_matrix_payload& payload) const {
  const unsigned int n_blocks = payload.n_images;
  const dim3 n_threads(payload.max_n_hits, payload.max_n_hits);
  kernels::compute_cottheta_matrix<<<n_blocks, n_threads, 0,
                                     details::get_stream(stream())>>>(
      payload.n_images, payload.z_window, payload.spacepoints,
      payload.spacepoint_r, payload.nn_outcome, payload.hits,
      payload.cot_theta_matrix);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::select_hits_kernel(
    const select_hits_payload& payload) const {
  const unsigned int n_threads = 128;
  const unsigned int n_blocks = (payload.n_images + n_threads - 1) / n_threads;
  kernels::
      select_hits<<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
          payload.n_images, payload.nn_outcome, payload.hits,
          payload.cot_theta_matrix, payload.indexes, payload.mode_values,
          payload.n_filtered_hits, payload.hit_indexes);
}

void hough_transform_seeding_algorithm::make_seeds_kernel(
    const make_seeds_payload& payload) const {
  const unsigned int n_threads = 128;
  const unsigned int n_blocks = (payload.n_images + n_threads - 1) / n_threads;
  kernels::
      make_seeds<<<n_blocks, n_threads, 0, details::get_stream(stream())>>>(
          payload.n_images, payload.spacepoints_r, payload.nn_outcome,
          payload.hits, payload.cot_theta_matrix, payload.mode_values,
          payload.best_matches, payload.filtered_hits, payload.seeds);
}

}  // namespace traccc::cuda
