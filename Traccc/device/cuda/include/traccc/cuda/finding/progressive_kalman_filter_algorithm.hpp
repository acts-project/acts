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
#include "traccc/cuda/fitting/kalman_fitting_algorithm.hpp"
#include "traccc/finding/device/progressive_kalman_filter_algorithm.hpp"

namespace traccc::cuda {

/// Track finding with the progressive Kalman filter using CUDA
class progressive_kalman_filter_algorithm
    : public device::progressive_kalman_filter_algorithm,
      public cuda::algorithm_base {
 public:
  /// Constructor with the algorithm's configuration
  ///
  /// @param config The (finding) algorithm configuration
  /// @param mr The memory resource(s) to use in the algorithm
  /// @param copy The copy object to use for copying data between device
  ///             and host memory blocks
  /// @param str The CUDA stream to perform the operations in
  /// @param logger The logger instance to use
  /// @param kf_fitter The Kalman fitter for the Kalman smoother (only needed
  ///                  with @c smoother_type::e_kalman)
  /// @param await_func The function to wait for asynchronous operations
  ///
  progressive_kalman_filter_algorithm(
      const finding_config& config, const traccc::memory_resource& mr,
      const vecmem::copy& copy, const stream_wrapper& str,
      std::unique_ptr<const Logger> logger = getDummyLogger().clone(),
      std::unique_ptr<traccc::cuda::kalman_fitting_algorithm> kf_fitter =
          nullptr,
      await_function_type await_func = await_sync_event);

 private:
  /// @name Function(s) inherited from
  ///       @c traccc::device::progressive_kalman_filter_algorithm
  /// @{

  /// @copydoc device::progressive_kalman_filter_algorithm::input_is_valid
  bool input_is_valid(const edm::measurement_collection::const_view&
                          measurements) const override;

  /// @copydoc
  /// device::progressive_kalman_filter_algorithm::build_measurement_ranges_buffer
  vecmem::data::vector_buffer<
      edm::measurement_collection::const_view::size_type>
  build_measurement_ranges_buffer(
      const detector_buffer& det,
      const edm::measurement_collection::const_view::size_type n_measurements,
      const edm::measurement_collection::const_view& measurements)
      const override;

  /// @copydoc
  /// device::progressive_kalman_filter_algorithm::progressive_kalman_filter_kernel
  ///
  /// If the seed deduplication is switched on, the seeds with similar track
  /// parameters at the z axis are removed before the track following.
  void progressive_kalman_filter_kernel(
      unsigned int n_seeds, const finding_config& config,
      const detector_buffer& det, const magnetic_field& bfield,
      const device::progressive_kalman_filter_payload& payload,
      edm::track_container<default_algebra>::buffer& tracks_buffer,
      const device::kalman_fitting_algorithm::fit_payload& smoothing_payload)
      const override;

  /// @}

};  // class progressive_kalman_filter_algorithm

}  // namespace traccc::cuda
