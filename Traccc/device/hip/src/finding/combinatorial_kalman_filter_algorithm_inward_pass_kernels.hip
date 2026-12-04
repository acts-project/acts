// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "../utils/global_index.hpp"
#include "../utils/hip_error_handling.hpp"
#include "../utils/utils.hpp"
#include "traccc/hip/finding/combinatorial_kalman_filter_algorithm.hpp"

// Project include(s).
#include "traccc/finding/device/inward_pass.hpp"

// HIP include(s).
#include <hip/hip_runtime.h>

namespace traccc::hip {
namespace kernels {

__global__ void prepare_inward_pass(
    const device::prepare_inward_pass_payload payload) {
  device::prepare_inward_pass(details::global_index1(), payload);
}

__global__ void join_inward_tracks(
    const measurement_selector::config calib_cfg,
    const device::join_inward_tracks_payload payload) {
  device::join_inward_tracks(details::global_index1(), calib_cfg, payload);
}

}  // namespace kernels

void combinatorial_kalman_filter_algorithm::prepare_inward_pass_kernel(
    unsigned int n_threads,
    const device::prepare_inward_pass_payload& payload) const {
  // Establish the kernel launch parameters.
  const unsigned int deviceThreads = 64;
  const unsigned int deviceBlocks =
      (n_threads + deviceThreads - 1) / deviceThreads;

  // Launch the kernel.
  hipLaunchKernelGGL(kernels::prepare_inward_pass, deviceBlocks, deviceThreads,
                     0, details::get_stream(stream()), payload);
  TRACCC_HIP_ERROR_CHECK(hipGetLastError());
}

void combinatorial_kalman_filter_algorithm::join_inward_tracks_kernel(
    unsigned int n_threads, const measurement_selector::config& calib_cfg,
    const device::join_inward_tracks_payload& payload) const {
  // Establish the kernel launch parameters.
  const unsigned int deviceThreads = 64;
  const unsigned int deviceBlocks =
      (n_threads + deviceThreads - 1) / deviceThreads;

  // Launch the kernel.
  hipLaunchKernelGGL(kernels::join_inward_tracks, deviceBlocks, deviceThreads,
                     0, details::get_stream(stream()), calib_cfg, payload);
  TRACCC_HIP_ERROR_CHECK(hipGetLastError());
}

}  // namespace traccc::hip
