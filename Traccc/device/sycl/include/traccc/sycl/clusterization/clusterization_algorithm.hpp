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

/// @copydoc traccc::device::clusterization_algorithm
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

  /// @copydoc traccc::device::clusterization_algorithm::input_is_contiguous
  bool input_is_contiguous(
      const edm::silicon_cell_collection::const_view& cells) const override;

  /// @copydoc traccc::device::clusterization_algorithm::input_is_sorted
  bool input_is_sorted(
      const edm::silicon_cell_collection::const_view& cells) const override;

  /// @copydoc traccc::device::clusterization_algorithm::sort_cells_kernel
  void sort_cells_kernel(
      const unsigned int num_cells,
      const edm::silicon_cell_collection::const_view& cells,
      edm::silicon_cell_collection::view& new_cells,
      vecmem::data::vector_view<unsigned int>& permutation_map_view,
      bool write_permutation) const override;

  /// @copydoc traccc::device::clusterization_algorithm::ccl_kernel
  void ccl_kernel(const ccl_kernel_payload& payload) const override;

  /// @copydoc traccc::device::clusterization_algorithm::cluster_maker_kernel
  void cluster_maker_kernel(
      unsigned int num_cells,
      const vecmem::data::vector_view<unsigned int>& disjoint_set,
      edm::silicon_cluster_collection::view& cluster_data,
      const vecmem::data::vector_view<const unsigned int>& permutation_map_view)
      const override;

  /// @}

};  // class clusterization_algorithm

}  // namespace traccc::sycl
