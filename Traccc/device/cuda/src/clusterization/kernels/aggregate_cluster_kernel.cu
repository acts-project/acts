// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// CUDA Library include(s).
#include "../../utils/thread_id.hpp"

// Project include(s)
#include "traccc/clusterization/device/aggregate_cluster_kernel.hpp"

namespace traccc::cuda::kernels {

/// CUDA kernel for running @c traccc::device::aggregate_cluster_kernel
__global__ void aggregate_cluster_kernel(
    const clustering_config cfg, const unsigned int n_measurements,
    const edm::silicon_cell_collection::const_view cells_view,
    const detector_design_description::const_view det_desc_view,
    const detector_conditions_description::const_view det_cond_view,
    const vecmem::data::vector_view<const device::details::index_t>
        cluster_linked_list_view,
    const vecmem::data::vector_view<const std::uint64_t> cluster_keys_view,
    edm::measurement_collection::view measurements_view,
    vecmem::data::vector_view<unsigned int> disjoint_set_view,
    vecmem::data::vector_view<unsigned int> cluster_size_view) {
  const details::thread_id1 thread_id;

  device::aggregate_cluster_kernel(
      cfg, thread_id, n_measurements, cells_view, det_desc_view, det_cond_view,
      cluster_linked_list_view, cluster_keys_view, disjoint_set_view,
      cluster_size_view, measurements_view);
}
}  // namespace traccc::cuda::kernels
