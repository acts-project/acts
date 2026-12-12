// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Library include(s).
#include "../utils/barrier.hpp"
#include "../utils/cuda_error_handling.hpp"
#include "../utils/global_index.hpp"
#include "../utils/magnetic_field_types.hpp"
#include "../utils/sync.cuh"
#include "../utils/utils.hpp"
#include "traccc/cuda/seeding/hough_transform_seeding_algorithm.hpp"
#include "traccc/device/global_index.hpp"

// System include(s).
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

constexpr unsigned int hough_phi_tile_rows = 4096u;

struct shared_hough_or {
  __device__ void operator()(unsigned long long& bin,
                             const unsigned long long mask) const {
    atomicOr(&bin, mask);
  }
};

__global__ void fill_hough_plane_tiled(
    const unsigned int n_cols, const unsigned int n_rows,
    const edm::spacepoint_collection::const_view::size_type n_spacepoints,
    const vecmem::data::vector_view<const device::global_index_t>
        wedge_hit_counts,
    const vecmem::data::vector_view<const device::global_index_t> wedge_hit_ids,
    const vecmem::data::vector_view<const unsigned long long>
        spacepoint_detector_id,
    const vecmem::data::vector_view<const scalar> spacepoint_r,
    const vecmem::data::vector_view<const scalar> spacepoint_phi,
    const vecmem::data::vector_view<const scalar> spacepoint_bfield_z,
    const vecmem::data::vector_view<const scalar> edges_x,
    const vecmem::data::vector_view<const scalar> edges_y,
    vecmem::data::vector_view<unsigned long long> bins) {
  extern __shared__ unsigned long long tile_masks[];
  const unsigned int tile_begin = blockIdx.z * hough_phi_tile_rows;
  const unsigned int remaining = n_rows - tile_begin;
  const unsigned int tile_rows =
      remaining < hough_phi_tile_rows ? remaining : hough_phi_tile_rows;
  vecmem::data::vector_view<unsigned long long> tile(tile_rows, tile_masks);
  device::fill_hough_plane_tile(
      blockIdx.y, blockIdx.x, tile_begin, n_cols, n_rows, n_spacepoints,
      threadIdx.x, blockDim.x, barrier{}, shared_hough_or{}, wedge_hit_counts,
      wedge_hit_ids, spacepoint_detector_id, spacepoint_r, spacepoint_phi,
      spacepoint_bfield_z, edges_x, edges_y, tile, bins);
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

constexpr unsigned int wedge_list_threads = 256u;
constexpr unsigned int hit_search_threads = 128u;

struct hough_subgroup {
  static constexpr unsigned int width = 32u;

  __device__ constexpr unsigned int size() const { return width; }
  __device__ unsigned int id() const { return threadIdx.x / width; }
  __device__ unsigned int lane_id() const { return threadIdx.x % width; }
  __device__ void sync() const { __syncwarp(0xffffffffu); };

  __device__ device::subgroup_hit_count rank_and_count(
      const bool matches) const {
    const auto [count, rank] = warp_indexed_ballot_sync(matches);
    return {rank, count};
  }
};

static_assert(wedge_list_threads % hough_subgroup::width == 0u);
static_assert(hit_search_threads % hough_subgroup::width == 0u);
constexpr unsigned int peaks_per_block =
    hit_search_threads / hough_subgroup::width;

__global__ void build_wedge_hit_lists(
    const vecmem::data::vector_view<const unsigned long long> wedge_masks,
    vecmem::data::vector_view<device::global_index_t> wedge_hit_counts,
    vecmem::data::vector_view<device::global_index_t> wedge_hit_ids) {
  constexpr unsigned int subgroups = wedge_list_threads / hough_subgroup::width;
  __shared__ unsigned int subgroup_counts[subgroups];
  vecmem::data::vector_view<unsigned int> subgroup_counts_view(subgroups,
                                                               subgroup_counts);
  device::build_wedge_hit_lists<wedge_list_threads>(
      blockIdx.x, hough_subgroup{}, barrier{}, subgroup_counts_view,
      wedge_masks, wedge_hit_counts, wedge_hit_ids);
}

__global__ void count_contributing_hits(
    const unsigned int n_cols, const unsigned int n_rows,
    const unsigned int n_peaks,
    const vecmem::data::jagged_vector_view<const device::global_index_t>
        peak_bins,
    const vecmem::data::vector_view<const scalar> edges_x,
    const vecmem::data::vector_view<const scalar> edges_y,
    const vecmem::data::vector_view<const scalar> radius,
    const vecmem::data::vector_view<const scalar> phi,
    const vecmem::data::vector_view<const scalar> bfield_z,
    const vecmem::data::vector_view<const device::global_index_t>
        wedge_hit_counts,
    const vecmem::data::vector_view<const device::global_index_t> wedge_hit_ids,
    vecmem::data::vector_view<device::global_index_t> cached_hits,
    const vecmem::data::vector_view<const unsigned int> nn_outcome,
    vecmem::data::vector_view<unsigned int> counts) {
  const hough_subgroup subgroup;
  const unsigned int peak = blockIdx.x * peaks_per_block + subgroup.id();
  device::count_contributing_hits(peak, subgroup, n_cols, n_rows, n_peaks,
                                  peak_bins, edges_x, edges_y, radius, phi,
                                  bfield_z, wedge_hit_counts, wedge_hit_ids,
                                  cached_hits, nn_outcome, counts);
}

__global__ void find_contributing_hits(
    const unsigned int n_cols, const unsigned int n_rows,
    const unsigned int n_peaks,
    const vecmem::data::jagged_vector_view<const device::global_index_t>
        peak_bins,
    const vecmem::data::vector_view<const scalar> edges_x,
    const vecmem::data::vector_view<const scalar> edges_y,
    const vecmem::data::vector_view<const scalar> radius,
    const vecmem::data::vector_view<const scalar> phi,
    const vecmem::data::vector_view<const scalar> bfield_z,
    const vecmem::data::vector_view<const device::global_index_t>
        wedge_hit_counts,
    const vecmem::data::vector_view<const device::global_index_t> wedge_hit_ids,
    const vecmem::data::vector_view<const device::global_index_t> cached_hits,
    vecmem::data::jagged_vector_view<device::global_index_t> hits_view) {
  const hough_subgroup subgroup;
  const unsigned int peak = blockIdx.x * peaks_per_block + subgroup.id();
  device::find_contributing_hits(peak, subgroup, n_cols, n_rows, n_peaks,
                                 peak_bins, edges_x, edges_y, radius, phi,
                                 bfield_z, wedge_hit_counts, wedge_hit_ids,
                                 cached_hits, hits_view);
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
    const unsigned int n_images, const unsigned int scratch_stride,
    const vecmem::data::vector_view<const unsigned int> nn_outcome,
    const vecmem::data::jagged_vector_view<const device::global_index_t> hits,
    const vecmem::data::jagged_vector_view<const scalar> cot_theta_matrix,
    vecmem::data::vector_view<scalar> mode_values,
    vecmem::data::vector_view<unsigned int> n_filtered_hits,
    vecmem::data::vector_view<device::global_index_t> hit_indexes) {
  extern __shared__ scalar select_hit_scratch[];
  const hough_subgroup subgroup;
  const unsigned int peak = blockIdx.x * peaks_per_block + subgroup.id();
  vecmem::data::vector_view<scalar> scratch(
      scratch_stride, select_hit_scratch + subgroup.id() * scratch_stride);
  device::select_hits(peak, n_images, subgroup, nn_outcome, hits,
                      cot_theta_matrix, scratch, mode_values, n_filtered_hits,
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
  const auto stream_handle = details::get_stream(stream());
  kernels::build_wedge_hit_lists<<<
      payload.config.n_wedges, kernels::wedge_list_threads, 0, stream_handle>>>(
      payload.spacepoint_wedge_association, payload.wedge_hit_counts,
      payload.wedge_hit_ids);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

  const unsigned int n_rows = payload.config.n_rows;
  const unsigned int n_tiles =
      (n_rows - 1u) / kernels::hough_phi_tile_rows + 1u;
  const unsigned int n_threads = 256;
  // Use the direct kernel for shapes outside the tiled launch's grid limits.
  if (n_tiles > std::numeric_limits<std::uint16_t>::max() ||
      payload.config.n_cols >
          static_cast<unsigned int>(std::numeric_limits<int>::max())) {
    const unsigned int n_blocks = (payload.n_spacepoints - 1u) / n_threads + 1u;
    kernels::fill_hough_plane<unsigned short>
        <<<n_blocks, n_threads, 0, stream_handle>>>(
            payload.config, payload.n_spacepoints,
            payload.spacepoint_wedge_association,
            payload.spacepoint_detector_id, payload.spacepoint_r,
            payload.spacepoint_phi, payload.spacepoint_bfield_z,
            payload.edges_x, payload.edges_y, payload.bins);
  } else {
    const dim3 grid(payload.config.n_cols, payload.config.n_wedges, n_tiles);
    const unsigned int tile_rows = n_rows < kernels::hough_phi_tile_rows
                                       ? n_rows
                                       : kernels::hough_phi_tile_rows;
    const std::size_t shared_bytes =
        static_cast<std::size_t>(tile_rows) * sizeof(unsigned long long);
    kernels::fill_hough_plane_tiled<<<grid, n_threads, shared_bytes,
                                      stream_handle>>>(
        payload.config.n_cols, n_rows, payload.n_spacepoints,
        payload.wedge_hit_counts, payload.wedge_hit_ids,
        payload.spacepoint_detector_id, payload.spacepoint_r,
        payload.spacepoint_phi, payload.spacepoint_bfield_z, payload.edges_x,
        payload.edges_y, payload.bins);
  }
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
    const unsigned int n_spacepoints, const unsigned int n_peaks) const {
  const unsigned int n_wedges = m_config.n_wedges;
  if (n_wedges == 0u || n_wedges > 64u || n_spacepoints == 0u ||
      n_peaks == 0u) {
    return 0u;
  }
  const std::uint64_t size =
      static_cast<std::uint64_t>(n_peaks) * device::hits_per_peak_cache;
  if (size > std::numeric_limits<unsigned int>::max()) {
    return 0u;
  }
  return static_cast<unsigned int>(size);
}

void hough_transform_seeding_algorithm::count_contributing_hits_kernel(
    const count_contributing_hits_payload& payload) const {
  const auto cuda_stream = details::get_stream(stream());
  const unsigned int n_blocks =
      (payload.n_images - 1u) / kernels::peaks_per_block + 1u;
  kernels::count_contributing_hits<<<n_blocks, kernels::hit_search_threads, 0,
                                     cuda_stream>>>(
      payload.config.n_cols, payload.config.n_rows, payload.n_images,
      payload.global_index, payload.edges_x, payload.edges_y,
      payload.spacepoint_r, payload.spacepoint_phi, payload.spacepoint_bfield_z,
      payload.wedge_hit_counts, payload.wedge_hit_ids, payload.cached_hits,
      payload.nn_outcome, payload.count_vector);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
}

void hough_transform_seeding_algorithm::find_contributing_hits_kernel(
    const find_contributing_hits_payload& payload) const {
  const unsigned int n_blocks =
      (payload.n_images - 1u) / kernels::peaks_per_block + 1u;
  kernels::find_contributing_hits<<<n_blocks, kernels::hit_search_threads, 0,
                                    details::get_stream(stream())>>>(
      payload.config.n_cols, payload.config.n_rows, payload.n_images,
      payload.global_index, payload.edges_x, payload.edges_y,
      payload.spacepoint_r, payload.spacepoint_phi, payload.spacepoint_bfield_z,
      payload.wedge_hit_counts, payload.wedge_hit_ids, payload.cached_hits,
      payload.hits);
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
  if (payload.max_n_hits < 3u) {
    return;
  }
  const unsigned int scratch_stride =
      device::cot_theta_sort_size(payload.max_n_hits * payload.max_n_hits);
  const std::size_t scratch_bytes = static_cast<std::size_t>(scratch_stride) *
                                    kernels::peaks_per_block * sizeof(scalar);
  const unsigned int n_blocks =
      (payload.n_images - 1u) / kernels::peaks_per_block + 1u;
  kernels::select_hits<<<n_blocks, kernels::hit_search_threads, scratch_bytes,
                         details::get_stream(stream())>>>(
      payload.n_images, scratch_stride, payload.nn_outcome, payload.hits,
      payload.cot_theta_matrix, payload.mode_values, payload.n_filtered_hits,
      payload.hit_indexes);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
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
