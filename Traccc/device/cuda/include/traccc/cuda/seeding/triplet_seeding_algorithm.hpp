// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/cuda/utils/algorithm_base.hpp"
#include "traccc/cuda/utils/await.hpp"

// Project include(s).
#include "traccc/seeding/device/triplet_seeding_algorithm.hpp"

namespace traccc::cuda {

/// @copydoc traccc::device::triplet_seeding_algorithm
class triplet_seeding_algorithm : public device::triplet_seeding_algorithm,
                                  public cuda::algorithm_base {
 public:
  /// Constructor for the seed finding algorithm
  ///
  /// @param finder_config The seed finding configuration
  /// @param grid_config   The spacepoint grid forming configuration
  /// @param filter_config The seed filtering configuration
  /// @param mr The memory resource(s) to use in the algorithm
  /// @param copy The copy object to use for copying data between device
  ///             and host memory blocks
  /// @param str The CUDA stream to perform the operations in
  /// @param logger The logger instance to use for messaging
  /// @param await_func The function to use for synchronizing events
  ///
  triplet_seeding_algorithm(
      const seedfinder_config& finder_config,
      const spacepoint_grid_config& grid_config,
      const seedfilter_config& filter_config, const memory_resource& mr,
      const vecmem::copy& copy, const stream_wrapper& str,
      std::unique_ptr<const Logger> logger = getDummyLogger().clone(),
      await_function_type await_func = await_sync_event);

 private:
  /// @name Function(s) inherited from @c traccc::device::triplet_seeding_algorithm
  /// @{

  /// @copydoc traccc::device::triplet_seeding_algorithm::count_grid_capacities_kernel
  void count_grid_capacities_kernel(
      const count_grid_capacities_kernel_payload& payload) const override;

  /// @copydoc traccc::device::triplet_seeding_algorithm::populate_grid_kernel
  void populate_grid_kernel(
      const populate_grid_kernel_payload& payload) const override;

  /// @copydoc traccc::device::triplet_seeding_algorithm::count_doublets_kernel
  void count_doublets_kernel(
      const count_doublets_kernel_payload& payload) const override;

  /// @copydoc traccc::device::triplet_seeding_algorithm::find_doublets_kernel
  void find_doublets_kernel(
      const find_doublets_kernel_payload& payload) const override;

  /// @copydoc traccc::device::triplet_seeding_algorithm::count_triplets_kernel
  void count_triplets_kernel(
      const count_triplets_kernel_payload& payload) const override;

  /// @copydoc traccc::device::triplet_seeding_algorithm::triplet_counts_reduction_kernel
  void triplet_counts_reduction_kernel(
      const triplet_counts_reduction_kernel_payload& payload) const override;

  /// @copydoc traccc::device::triplet_seeding_algorithm::find_triplets_kernel
  void find_triplets_kernel(
      const find_triplets_kernel_payload& payload) const override;

  /// @copydoc traccc::device::triplet_seeding_algorithm::update_triplet_weights_kernel
  void update_triplet_weights_kernel(
      const update_triplet_weights_kernel_payload& payload) const override;

  /// @copydoc traccc::device::triplet_seeding_algorithm::select_seeds_kernel
  void select_seeds_kernel(
      const select_seeds_kernel_payload& payload) const override;
  /// @copydoc traccc::device::triplet_seeding_algorithm::mark_seed_weights_kernel
  void mark_seed_weights_kernel(
      const mark_seed_weights_kernel_payload& payload) const override;
  /// @copydoc traccc::device::triplet_seeding_algorithm::suppress_seeds_kernel
  void suppress_seeds_kernel(
      const suppress_seeds_kernel_payload& payload) const override;

  /// @}

};  // class triplet_seeding_algorithm

}  // namespace traccc::cuda
