// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/seeding/device/seed_parameter_estimation_algorithm.hpp"

namespace traccc::device {

struct seed_parameter_estimation_algorithm::data {
  /// Configuration for the track parameter estimation step
  track_params_estimation_config m_config;

};  // struct seed_parameter_estimation_algorithm::data

seed_parameter_estimation_algorithm::seed_parameter_estimation_algorithm(
    const track_params_estimation_config& config,
    const traccc::memory_resource& mr, const vecmem::copy& copy,
    std::unique_ptr<const Logger> logger)
    : messaging(std::move(logger)),
      algorithm_base{mr, copy},
      m_data{std::make_unique<data>(data{config})} {}

seed_parameter_estimation_algorithm::~seed_parameter_estimation_algorithm() =
    default;

auto seed_parameter_estimation_algorithm::operator()(
    const magnetic_field& bfield,
    const edm::measurement_collection::const_view& measurements,
    const edm::spacepoint_collection::const_view& spacepoints,
    const edm::seed_collection::const_view& seeds) const -> output_type {
  return execute(nullptr, bfield, measurements, spacepoints, seeds);
}

auto seed_parameter_estimation_algorithm::operator()(
    const detector_buffer& det, const magnetic_field& bfield,
    const edm::measurement_collection::const_view& measurements,
    const edm::spacepoint_collection::const_view& spacepoints,
    const edm::seed_collection::const_view& seeds) const -> output_type {
  return execute(&det, bfield, measurements, spacepoints, seeds);
}

auto seed_parameter_estimation_algorithm::execute(
    const detector_buffer* det, const magnetic_field& bfield,
    const edm::measurement_collection::const_view& measurements,
    const edm::spacepoint_collection::const_view& spacepoints,
    const edm::seed_collection::const_view& seeds) const -> output_type {
  // Get the number of seeds. In an asynchronous way if possible.
  edm::seed_collection::const_view::size_type n_seeds = 0u;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(seeds, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_seeds = size.unsafe_get();
  } else {
    n_seeds = copy().get_size(seeds);
  }

  // If there are no seeds, return right away.
  if (n_seeds == 0) {
    return {};
  }

  // Set up the output buffer.
  bound_track_parameters_collection_types::buffer result(n_seeds, mr().main);
  copy().setup(vecmem::ignore_event, result);

  // Launch the seed parameter estimation kernel.
  estimate_seed_params_kernel(
      estimate_seed_params_kernel_payload{.n_seeds = n_seeds,
                                          .detector = det,
                                          .config = m_data->m_config,
                                          .bfield = bfield,
                                          .measurements = measurements,
                                          .spacepoints = spacepoints,
                                          .seeds = seeds,
                                          .params = result});

  // Return the result.
  return result;
}

}  // namespace traccc::device
