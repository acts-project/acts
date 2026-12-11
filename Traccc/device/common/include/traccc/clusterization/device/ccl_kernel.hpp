// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/clusterization/clustering_config.hpp"
#include "traccc/clusterization/device/ccl_kernel_definitions.hpp"
#include "traccc/definitions/hints.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/device/concepts/barrier.hpp"
#include "traccc/device/concepts/thread_id.hpp"
#include "traccc/edm/silicon_cell_collection.hpp"
#include "traccc/geometry/detector_conditions_description.hpp"

// Vecmem include(s).
#include <vecmem/containers/data/vector_view.hpp>
#include <vecmem/memory/device_atomic_ref.hpp>

// System include(s).
#include <cstdint>

namespace traccc::device {

/// Function which reads raw detector cells and finds the clusters they form.
///
/// The clusters are not turned into measurements here; instead, this function
/// writes out a linked list connecting the cells of each cluster, and one key
/// per cluster from which @c aggregate_cluster_kernel builds the
/// measurements.
///
/// @param[in] cfg clustering configuration
/// @param[in] thread_id a thread identifier object
/// @param[in] cells_view    collection of cells
/// @param[in] det_cond_view The detector conditions description
/// @param partition_start    partition start point for this thread block
/// @param partition_end      partition end point for this thread block
/// @param f_view  array of "parent" indices for all cells in this partition
/// @param gf_view array of "grandparent" indices for all cells in this
///                partition
/// @param f_backup_view global memory alternative to `f_view` for cases in
///     which that array is not large enough
/// @param gf_backup_view global memory alternative to `gf_view` for cases in
///     which that array is not large enough
/// @param adjc_backup_view global memory alternative to the adjacent cell
///     count vector
/// @param adjv_backup_view global memory alternative to the cell adjacency
///     matrix fragment storage
/// @param backup_mutex mutex lock to mediate control over the backup global
///     memory data structures.
/// @param barrier  A generic object for block-wide synchronisation
/// @param[out] cluster_linked_list_view Array of length $|cells|$ to which,
///     for each cell, the distance (in cells) to the next cell of the same
///     cluster is written; the maximum value of the type marks the last cell
///     of a cluster.
/// @param[out] cluster_keys_view Resizable array of capacity $|cells|$ to
///     which one key is appended per cluster, holding the surface index in
///     the upper 32 bits and the index of the cluster's first cell in the
///     lower 32 bits. The keys are appended in no particular order.
template <device::concepts::barrier barrier_t,
          device::concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void ccl_kernel(
    const clustering_config cfg, const thread_id_t& thread_id,
    const edm::silicon_cell_collection::const_view& cells_view,
    const detector_conditions_description::const_view& det_cond_view,
    unsigned int& partition_start, unsigned int& partition_end,
    vecmem::data::vector_view<details::index_t> f_view,
    vecmem::data::vector_view<details::index_t> gf_view,
    vecmem::data::vector_view<details::fallback_index_t> f_backup_view,
    vecmem::data::vector_view<details::fallback_index_t> gf_backup_view,
    vecmem::data::vector_view<unsigned char> adjc_backup_view,
    vecmem::data::vector_view<details::fallback_index_t> adjv_backup_view,
    vecmem::device_atomic_ref<std::uint32_t> backup_mutex,
    const barrier_t& barrier,
    vecmem::data::vector_view<details::index_t> cluster_linked_list_view,
    vecmem::data::vector_view<std::uint64_t> cluster_keys_view);

}  // namespace traccc::device

// Include the implementation.
#include "traccc/clusterization/device/impl/ccl_kernel.ipp"
