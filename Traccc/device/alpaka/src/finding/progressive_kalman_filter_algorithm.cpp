// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic warning "-Wmaybe-uninitialized"
#endif

// Local include(s).
#include "traccc/alpaka/finding/progressive_kalman_filter_algorithm.hpp"

#include "../utils/get_queue.hpp"
#include "../utils/magnetic_field_types.hpp"
#include "../utils/parallel_algorithms.hpp"
#include "../utils/utils.hpp"

// Project include(s).
#include "traccc/bfield/magnetic_field_types.hpp"
#include "traccc/finding/details/combinatorial_kalman_filter_types.hpp"
#include "traccc/finding/device/build_pkf_tracks.hpp"
#include "traccc/finding/device/geo_id_surface_comparator.hpp"
#include "traccc/finding/device/progressive_kalman_filter.hpp"
#include "traccc/geometry/detector_buffer.hpp"
#include "traccc/utils/detector_buffer_bfield_visitor.hpp"

// Detray include(s).
#include <detray/core/concepts.hpp>

namespace traccc::alpaka {
namespace kernels {

/// Alpaka kernel functor for @c traccc::device::progressive_kalman_filter
template <typename propagator_t>
struct progressive_kalman_filter {
  template <typename TAcc>
  ALPAKA_FN_ACC void operator()(
      TAcc const& acc, const finding_config& cfg,
      const typename propagator_t::detector_type::const_view_type* det_data,
      const typename propagator_t::stepper_type::magnetic_field_type&
          field_data,
      vecmem::data::jagged_vector_view<
          typename propagator_t::detector_type::surface_type>
          sf_sequences,
      const device::progressive_kalman_filter_payload& payload) const {
    device::global_index_t globalThreadIdx =
        ::alpaka::getIdx<::alpaka::Grid, ::alpaka::Threads>(acc)[0];
    device::progressive_kalman_filter<propagator_t>(
        globalThreadIdx, cfg, *det_data, field_data, sf_sequences, payload);
    // Seeds are not sorted here: build the track in the same thread
    device::build_pkf_tracks(globalThreadIdx, cfg, payload);
  }
};

}  // namespace kernels

progressive_kalman_filter_algorithm::progressive_kalman_filter_algorithm(
    const config_type& config, const traccc::memory_resource& mr,
    const vecmem::copy& copy, alpaka::queue& q,
    std::unique_ptr<const Logger> logger,
    std::unique_ptr<traccc::alpaka::kalman_fitting_algorithm> kf_fitter,
    await_function_type await_func)
    : device::progressive_kalman_filter_algorithm(
          config, mr, copy, std::move(logger), std::move(kf_fitter)),
      alpaka::algorithm_base(q, std::move(await_func)) {}

bool progressive_kalman_filter_algorithm::input_is_valid(
    const edm::measurement_collection::const_view&) const {
  // TODO: Implement sanity check(s).
  return true;
}

vecmem::data::vector_buffer<edm::measurement_collection::const_view::size_type>
progressive_kalman_filter_algorithm::build_measurement_ranges_buffer(
    const detector_buffer& detector,
    const edm::measurement_collection::const_view::size_type n_measurements,
    const edm::measurement_collection::const_view& measurements) const {
  return detector_buffer_visitor<detector_type_list>(
      detector, [&]<detray::concepts::detector detector_t>(
                    const detray::detector_view_t<detector_t>& det) {
        // Construct an appropriate device detector object.
        detray::detector_device_t<detector_t> device_det{det};

        // Create the result buffer.
        vecmem::data::vector_buffer<
            edm::measurement_collection::const_view::size_type>
            result{device_det.surfaces().size(), mr().main};
        copy().setup(vecmem::ignore_event, result);

        // Create a measurement device object for convenience.
        const edm::measurement_collection::const_device measurements_device{
            measurements};

        // Fill it with Thrust's help.
        details::upper_bound(
            queue(), mr(), measurements_device.surface_link().begin(),
            // We have to use this ugly form here, because if the
            // measurement collection is resizable (which it often
            // is), the end() function cannot be used in host code.
            measurements_device.surface_link().begin() + n_measurements,
            device_det.surfaces().begin(), device_det.surfaces().end(),
            result.ptr(), device::geo_id_surface_comparator{});

        // Return the filled buffer.
        return result;
      });
}

void progressive_kalman_filter_algorithm::progressive_kalman_filter_kernel(
    unsigned int n_seeds, const finding_config& config,
    const detector_buffer& detector, const magnetic_field& field,
    const device::progressive_kalman_filter_payload& payload,
    const device::kalman_fitting_algorithm::fit_payload& smoothing_payload)
    const {
  // Establish the kernel launch parameters.
  const unsigned int deviceThreads = warp_size() * 4;
  const unsigned int deviceBlocks =
      (n_seeds + deviceThreads - 1) / deviceThreads;

  // Launch the kernel for the appropriate detector and magnetic field type.
  detector_buffer_magnetic_field_visitor<detector_type_list,
                                         alpaka::bfield_type_list<scalar>>(
      detector, field,
      [&]<detray::concepts::detector detector_t, typename bfield_view_t>(
          const detray::detector_view_t<detector_t>& det,
          const bfield_view_t& bfield) {
        using detector_device_t = detray::detector_device_t<detector_t>;
        using surface_t = typename detector_t::surface_type;

        // Copy the detector data to device memory.
        vecmem::data::vector_buffer<detray::detector_view_t<detector_t>>
            device_det(1u, mr().main);
        copy().setup(vecmem::ignore_event, device_det);
        copy()(vecmem::ignore_event, {1u, &det}, device_det);

        // If the Kalman smoother should be run, obtain the real allocation
        vecmem::data::jagged_vector_view<surface_t> sf_sequences;
        if (config.run_smoother == smoother_type::e_kalman) {
          sf_sequences =
              smoothing_payload.surfaces
                  .as<vecmem::data::jagged_vector_buffer<surface_t>>();
        }

        // Launch the kernel to propagate all active tracks to the next
        // surface.
        ::alpaka::exec<Acc>(
            details::get_queue(queue()),
            makeWorkDiv<Acc>(deviceBlocks, deviceThreads),
            kernels::progressive_kalman_filter<
                traccc::details::ckf_propagator_t<detector_device_t,
                                                  bfield_view_t>>{},
            config, device_det.ptr(), bfield, sf_sequences, payload);
      });
}

}  // namespace traccc::alpaka
