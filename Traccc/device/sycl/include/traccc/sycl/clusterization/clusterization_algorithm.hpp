// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// SYCL library include(s).
#include "traccc/sycl/utils/algorithm_base.hpp"
#include "traccc/sycl/utils/await.hpp"

// Project include(s).
#include "traccc/clusterization/device/clusterization_algorithm.hpp"

namespace traccc::sycl {

/// Algorithm performing hit clusterization
///
/// This algorithm implements hit clusterization in a massively-parallel
/// approach. Each thread handles a pre-determined number of detector cells.
///
/// This algorithm returns a buffer which is not necessarily filled yet. A
/// synchronisation statement is required before destroying the buffer.
///
class clusterization_algorithm : public device::clusterization_algorithm,
                                 public algorithm_base {
 public:
  /// Constructor for clusterization algorithm
  ///
  /// @param mr is a struct of memory resources (shared or host & device)
  /// @param copy The copy object to use for copying data between device
  ///             and host memory blocks
  /// @param queue is a wrapper for the for the sycl queue for kernel
  ///              invocation
  /// @param config the clustering configuration
  /// @param logger The logger instance to use for messaging
  /// @param await_func The function used to synchronize events
  ///
  clusterization_algorithm(
      const traccc::memory_resource& mr, const vecmem::copy& copy,
      queue_wrapper& queue, const config_type& config,
      std::unique_ptr<const Logger> logger = getDummyLogger().clone(),
      await_function_type await_func = await_sync_event);

 private:
  /// @name Function(s) inherited from the base class
  /// @{

  /// Function meant to perform sanity checks on the input data
  ///
  /// @param cells     All cells in an event
  /// @return @c true if the input data is valid, @c false otherwise
  ///
  bool input_is_contiguous(
      const edm::silicon_cell_collection::const_view& cells) const override;

  /// Function that asserts the inputs are sorted.
  bool input_is_sorted(
      const edm::silicon_cell_collection::const_view& cells) const override;

  /// Cell sorting algorithm
  void sort_cells_kernel(
      const unsigned int num_cells,
      const edm::silicon_cell_collection::const_view& cells,
      edm::silicon_cell_collection::view& new_cells,
      vecmem::data::vector_view<unsigned int>& permutation_map_view,
      bool write_permutation) const override;

  /// CCL kernel launcher
  void ccl_kernel(const ccl_kernel_payload& payload) const override;

  /// Cluster key sorting kernel launcher
  void sort_clusters_kernel(
      const unsigned int num_clusters,
      vecmem::data::vector_view<std::uint64_t>& cluster_keys) const override;

  /// Aggregate cluster kernel launcher
  void aggregate_cluster_kernel(
      const aggregate_cluster_kernel_payload& payload) const override;

  /// Cluster data reification kernel launcher
  ///
  /// @param num_cells    Number of cells in the event
  /// @param disjoint_set Buffer for the disjoint set data structure
  /// @param cluster_data The cluster collection to fill
  ///
  void cluster_maker_kernel(
      unsigned int num_cells,
      const vecmem::data::vector_view<unsigned int>& disjoint_set,
      edm::silicon_cluster_collection::view& cluster_data,
      const vecmem::data::vector_view<const unsigned int>& permutation_map_view)
      const override;

  /// @}

};  // class clusterization_algorithm

}  // namespace traccc::sycl
