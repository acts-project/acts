// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/cuda/finding/progressive_kalman_filter_algorithm.hpp"

namespace traccc::cuda {

progressive_kalman_filter_algorithm::progressive_kalman_filter_algorithm(
    const finding_config& config, const traccc::memory_resource& mr,
    const vecmem::copy& copy, const stream_wrapper& str,
    std::unique_ptr<const Logger> logger,
    std::unique_ptr<traccc::cuda::kalman_fitting_algorithm> kf_fitter,
    await_function_type await_func)
    : device::progressive_kalman_filter_algorithm(
          config, mr, copy, std::move(logger), std::move(kf_fitter)),
      cuda::algorithm_base(str, std::move(await_func)) {}

}  // namespace traccc::cuda
