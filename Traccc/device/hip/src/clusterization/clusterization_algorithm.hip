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
#include "../utils/utils.hpp"
#include "./kernels/aggregate_cluster_kernel.hpp"
#include "./kernels/ccl_kernel.hpp"
#include "./kernels/reify_cluster_data.hpp"
#include "traccc/hip/clusterization/clusterization_algorithm.hpp"

// Project include(s).
#include "traccc/utils/projections.hpp"
#include "traccc/utils/relations.hpp"
#include "traccc/utils/stream_synchronizing_allocator.hpp"

// HIP include(s).
#include <hip/hip_runtime.h>

// Thrust include(s).
#include <thrust/execution_policy.h>
#include <thrust/sort.h>

// System include(s).
#include <stdexcept>

namespace traccc::hip {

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
    const unsigned int, const edm::silicon_cell_collection::const_view&,
    edm::silicon_cell_collection::view&,
    vecmem::data::vector_view<unsigned int>&, const bool) const {
  throw std::runtime_error(
      "Cell sorting is not yet implemented for the HIP backend.");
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
                     payload.cells, payload.det_cond, payload.f_backup,
                     payload.gf_backup, payload.adjc_backup,
                     payload.adjv_backup, payload.backup_mutex,
                     payload.cluster_linked_list, payload.cluster_keys);
  TRACCC_HIP_ERROR_CHECK(hipGetLastError());
}

void clusterization_algorithm::sort_clusters_kernel(
    const unsigned int num_clusters,
    vecmem::data::vector_view<std::uint64_t>& cluster_keys) const {
  // Get a convenience variable for the stream that we'll be using.
  hipStream_t str = details::get_stream(stream());
  // Set up the Thrust execution policy. Unfortunately this has to be done in
  // a backend specific way. :-(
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
  thrust::sort(policy, cluster_keys.ptr(), cluster_keys.ptr() + num_clusters);
}

void clusterization_algorithm::aggregate_cluster_kernel(
    const aggregate_cluster_kernel_payload& payload) const {
  const unsigned int num_threads = 256u;
  const unsigned int num_blocks =
      (payload.n_measurements + num_threads - 1) / num_threads;
  hipLaunchKernelGGL(kernels::aggregate_cluster_kernel, num_blocks, num_threads,
                     0, details::get_stream(stream()), payload.config,
                     payload.n_measurements, payload.cells, payload.det_descr,
                     payload.det_cond, payload.cluster_linked_list,
                     payload.cluster_keys, payload.measurements,
                     payload.disjoint_set, payload.cluster_sizes);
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
