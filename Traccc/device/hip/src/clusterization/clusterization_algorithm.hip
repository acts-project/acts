// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "../sanity/contiguous_on.hpp"
#include "../sanity/ordered_on.hpp"
#include "../utils/hip_error_handling.hpp"
#include "../utils/thread_id.hpp"
#include "../utils/utils.hpp"
#include "./kernels/ccl_kernel.hpp"
#include "./kernels/reify_cluster_data.hpp"
#include "traccc/hip/clusterization/clusterization_algorithm.hpp"

// Project include(s).
#include "traccc/clusterization/device/cell_sorting.hpp"
#include "traccc/utils/projections.hpp"
#include "traccc/utils/relations.hpp"
#include "traccc/utils/stream_synchronizing_allocator.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_buffer.hpp>

// Thrust include(s).
#include <thrust/execution_policy.h>
#include <thrust/sort.h>

// HIP include(s).
#include <hip/hip_runtime.h>

namespace traccc::hip {
namespace kernels {

/// Kernel wrapping @c traccc::device::fill_cell_sort_keys
__global__ void fill_cell_sort_keys(
    const unsigned int num_cells,
    const edm::silicon_cell_collection::const_view cells_view,
    vecmem::data::vector_view<device::cell_sort_key_t> keys_view,
    vecmem::data::vector_view<unsigned int> indices_view) {
  device::fill_cell_sort_keys(details::thread_id1{}.getGlobalThreadId(),
                              num_cells, cells_view, keys_view, indices_view);
}

/// Kernel wrapping @c traccc::device::fill_sorted_cells
__global__ void fill_sorted_cells(
    const unsigned int num_cells,
    const edm::silicon_cell_collection::const_view cells_view,
    edm::silicon_cell_collection::view sorted_cells_view,
    const vecmem::data::vector_view<const unsigned int> sorted_indices_view) {
  device::fill_sorted_cells(details::thread_id1{}.getGlobalThreadId(),
                            num_cells, cells_view, sorted_cells_view,
                            sorted_indices_view);
}

}  // namespace kernels

clusterization_algorithm::clusterization_algorithm(
    const traccc::memory_resource& mr, const vecmem::copy& copy,
    const stream_wrapper& str, const config_type& config,
    std::unique_ptr<const Logger> logger, await_function_type await_func)
    : device::clusterization_algorithm(mr, copy, config, std::move(logger)),
      hip::algorithm_base(str, std::move(await_func)) {}

bool clusterization_algorithm::input_is_contiguous(
    const edm::silicon_cell_collection::const_view& cells) const {
  return is_contiguous_on<edm::silicon_cell_collection::const_device>(
      cell_module_projection(), mr().main, copy(), stream(), cells);
}

bool clusterization_algorithm::input_is_sorted(
    const edm::silicon_cell_collection::const_view& cells) const {
  return is_ordered_on<edm::silicon_cell_collection::const_device>(
      channel0_major_cell_order_relation(), mr().main, copy(), stream(), cells);
}

void clusterization_algorithm::sort_cells_kernel(
    const unsigned int num_cells,
    const edm::silicon_cell_collection::const_view& cells,
    edm::silicon_cell_collection::view& new_cells,
    vecmem::data::vector_view<unsigned int>& permutation_map_view,
    const bool) const {
  hipStream_t str = details::get_stream(stream());
  // Set up the Thrust execution policy. Unfortunately this has to be done in
  // a backend specify way. :-(
#if defined(__HIP_PLATFORM_AMD__)
  auto policy = thrust::hip::par_nosync(
                    stream_synchronizing_allocator(mr().main, stream()))
                    .on(str);
#elif defined(__HIP_PLATFORM_NVIDIA__)
  auto policy = thrust::cuda::par_nosync(
                    stream_synchronizing_allocator(mr().main, stream()))
                    .on(str);
#else
#error "Unrecognised HIP platform."
#endif

  const unsigned int num_threads = 256;
  const unsigned int num_blocks = (num_cells + num_threads - 1) / num_threads;

  // Sort the cell indices by the sorting keys, with a radix sort. The
  // permutation map receives the sorted indices, so it is always filled.
  vecmem::data::vector_buffer<device::cell_sort_key_t> keys(num_cells,
                                                            mr().main);
  copy().setup(vecmem::ignore_event, keys);
  hipLaunchKernelGGL(kernels::fill_cell_sort_keys, num_blocks, num_threads, 0,
                     str, num_cells, cells, vecmem::get_data(keys),
                     permutation_map_view);
  TRACCC_HIP_ERROR_CHECK(hipGetLastError());
  thrust::sort_by_key(policy, keys.ptr(), keys.ptr() + num_cells,
                      permutation_map_view.ptr());

  // Fill the output with the sorted cells.
  hipLaunchKernelGGL(kernels::fill_sorted_cells, num_blocks, num_threads, 0,
                     str, num_cells, cells, new_cells, permutation_map_view);
  TRACCC_HIP_ERROR_CHECK(hipGetLastError());

  // Complete the sorting before releasing the sorting keys.
  synchronize();
}

void clusterization_algorithm::ccl_kernel(
    const ccl_kernel_payload& payload) const {
  const unsigned int num_blocks =
      (payload.n_cells + (payload.config.target_partition_size()) - 1) /
      payload.config.target_partition_size();
  hipLaunchKernelGGL(kernels::ccl_kernel, dim3{num_blocks},
                     dim3{payload.config.threads_per_partition},
                     2 * payload.config.max_partition_size() *
                         sizeof(device::details::index_t),
                     details::get_stream(stream()), payload.config,
                     payload.cells, payload.det_descr, payload.det_cond,
                     payload.measurements, payload.f_backup, payload.gf_backup,
                     payload.adjc_backup, payload.adjv_backup,
                     payload.backup_mutex, payload.disjoint_set,
                     payload.cluster_sizes);
  TRACCC_HIP_ERROR_CHECK(hipGetLastError());
}

void clusterization_algorithm::cluster_maker_kernel(
    unsigned int num_cells,
    const vecmem::data::vector_view<unsigned int>& disjoint_set,
    edm::silicon_cluster_collection::view& cluster_data,
    const vecmem::data::vector_view<const unsigned int>& permutation_map_view)
    const {
  const unsigned int num_threads = 512u;
  const unsigned int num_blocks = (num_cells + num_threads - 1) / num_threads;
  hipLaunchKernelGGL(kernels::reify_cluster_data, num_blocks, num_threads, 0,
                     details::get_stream(stream()), disjoint_set,
                     permutation_map_view, cluster_data);
  TRACCC_HIP_ERROR_CHECK(hipGetLastError());
}

}  // namespace traccc::hip
