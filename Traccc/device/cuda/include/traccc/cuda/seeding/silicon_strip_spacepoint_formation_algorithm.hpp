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
#include "traccc/seeding/device/silicon_strip_spacepoint_formation_algorithm.hpp"

namespace traccc::cuda {

/// @copydoc traccc::device::silicon_strip_spacepoint_formation_algorithm
class silicon_strip_spacepoint_formation_algorithm
    : public device::silicon_strip_spacepoint_formation_algorithm,
      public cuda::algorithm_base {
 public:
  /// Constructor for the spacepoint formation algorithm
  ///
  /// @param mr The memory resource(s) to use in the algorithm
  /// @param copy The copy object to use for copying data between device
  ///             and host memory blocks
  /// @param str The CUDA stream to use
  /// @param logger The logger instance to use
  /// @param await_func The function to use for synchronizing events
  ///
  silicon_strip_spacepoint_formation_algorithm(
      const traccc::memory_resource& mr, const vecmem::copy& copy,
      const stream_wrapper& str,
      std::unique_ptr<const Logger> logger = getDummyLogger().clone(),
      await_function_type await_func = await_sync_event);

 private:
  /// @name Function(s) inherited from
  /// @c traccc::device::silicon_strip_spacepoint_formation_algorithm
  /// @{

  /// @copydoc traccc::device::silicon_strip_spacepoint_formation_algorithm::count_strip_pairs_kernel
  void count_strip_pairs_kernel(
      const count_strip_pairs_kernel_payload& payload) const override;

  /// @copydoc traccc::device::silicon_strip_spacepoint_formation_algorithm::find_strip_pairs_kernel
  void find_strip_pairs_kernel(
      const find_strip_pairs_kernel_payload& payload) const override;

  /// @copydoc traccc::device::silicon_strip_spacepoint_formation_algorithm::form_spacepoints_kernel
  void form_spacepoints_kernel(
      const form_spacepoints_kernel_payload& payload) const override;

  void scan_offsets(
      vecmem::data::vector_view<unsigned int> offsets) const override;

  bool input_is_sorted(const edm::measurement_collection::const_view&
                           measurements) const override;

  void gather_spacepoints_kernel(
      const gather_spacepoints_kernel_payload& payload) const override;

  /// @}

};  // class silicon_strip_spacepoint_formation_algorithm

}  // namespace traccc::cuda
