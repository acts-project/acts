// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "../sanity/contiguous_on.cuh"
#include "../sanity/ordered_on.cuh"
#include "../utils/magnetic_field_types.hpp"
#include "./kernels/build_pkf_tracks.cuh"
#include "./kernels/deduplicate_pkf_seeds.cuh"
#include "./kernels/fill_pkf_seed_sort_keys.cuh"
#include "./kernels/progressive_kalman_filter.hpp"
#include "traccc/cuda/finding/progressive_kalman_filter_algorithm.hpp"

// Project include(s).
#include "traccc/bfield/magnetic_field_types.hpp"
#include "traccc/edm/device/identity_projector.hpp"
#include "traccc/finding/details/combinatorial_kalman_filter_types.hpp"
#include "traccc/finding/device/geo_id_surface_comparator.hpp"
#include "traccc/geometry/detector_buffer.hpp"
#include "traccc/utils/detector_buffer_bfield_visitor.hpp"
#include "traccc/utils/stream_synchronizing_allocator.hpp"

// Thrust include(s).
#include <thrust/binary_search.h>
#include <thrust/execution_policy.h>
#include <thrust/sort.h>

namespace traccc::cuda {

bool progressive_kalman_filter_algorithm::input_is_valid(
    const edm::measurement_collection::const_view& measurements) const {
  static constexpr std::size_t GEOMID_INDEX = 6u;
  // The measurements must be grouped by surface, and also sorted by it for
  // the CKF to find the measurement ranges of each surface.
  return is_contiguous_on<
             vecmem::device_vector<const detray::geometry::identifier>>(
             device::identity_projector{}, mr().main, copy(), stream(),
             measurements.template get<GEOMID_INDEX>()) &&
         is_ordered_on<
             vecmem::device_vector<const detray::geometry::identifier>>(
             device::geo_id_order_relation{}, mr().main, copy(), stream(),
             measurements.template get<GEOMID_INDEX>());
}

vecmem::data::vector_buffer<edm::measurement_collection::const_view::size_type>
progressive_kalman_filter_algorithm::build_measurement_ranges_buffer(
    const detector_buffer& det,
    const edm::measurement_collection::const_view::size_type n_measurements,
    const edm::measurement_collection::const_view& measurements) const {
  return detector_buffer_visitor<detector_type_list>(
      det, [&]<detray::concepts::detector detector_t>(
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
        thrust::upper_bound(
            thrust::cuda::par_nosync(
                stream_synchronizing_allocator(mr().main, stream()))
                .on(details::get_stream(stream())),
            measurements_device.surface_link().begin(),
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
  if (n_seeds == 0u) {
    return;
  }

  const unsigned int sortThreads = 64;
  const unsigned int sortBlocks = (n_seeds + sortThreads - 1) / sortThreads;
  const auto thrust_policy =
      thrust::cuda::par_nosync(
          stream_synchronizing_allocator(mr().main, stream()))
          .on(details::get_stream(stream()));

  // Optional seed deduplication: flag the seeds that are not followed
  vecmem::data::vector_buffer<unsigned int> keep_buffer;
  unsigned int n_followed_seeds{n_seeds};
  if (config.pkf_seed_dedup_max_distance > 0.f) {
    vecmem::data::vector_buffer<device::pkf_seed_perigee> perigee_buffer{
        n_seeds, mr().main};
    vecmem::data::vector_buffer<unsigned int> cell_keys_buffer{n_seeds,
                                                               mr().main};
    vecmem::data::vector_buffer<unsigned int> cell_ids_buffer{n_seeds,
                                                              mr().main};
    detector_buffer_magnetic_field_visitor<detector_type_list,
                                           cuda::bfield_type_list<scalar>>(
        detector, field,
        [&]<detray::concepts::detector detector_t, typename bfield_view_t>(
            const detray::detector_view_t<detector_t>& det,
            const bfield_view_t& bfield) {
          kernels::fill_pkf_seed_perigee<detector_t>
              <<<sortBlocks, sortThreads, 0, details::get_stream(stream())>>>(
                  config, det, bfield,
                  {payload.seeds_view, perigee_buffer, cell_keys_buffer,
                   cell_ids_buffer});
        });
    TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

    thrust::sort_by_key(thrust_policy, cell_keys_buffer.ptr(),
                        cell_keys_buffer.ptr() + n_seeds,
                        cell_ids_buffer.ptr());

    keep_buffer = vecmem::data::vector_buffer<unsigned int>{n_seeds, mr().main};
    vecmem::data::vector_buffer<unsigned int> n_kept_buffer{1u, mr().main};
    copy().memset(n_kept_buffer, 0)->ignore();
    kernels::mark_pkf_seed_duplicates<<<sortBlocks, sortThreads, 0,
                                        details::get_stream(stream())>>>(
        config, {perigee_buffer, cell_keys_buffer, cell_ids_buffer,
                 keep_buffer, n_kept_buffer});
    TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

    TRACCC_CUDA_ERROR_CHECK(cudaMemcpyAsync(
        &n_followed_seeds, n_kept_buffer.ptr(), sizeof(unsigned int),
        cudaMemcpyDeviceToHost, details::get_stream(stream())));
    // Also keeps the deduplication buffers valid until the kernels finish
    synchronize();
  }

  // Sort the seeds once before the track following (same sort key as in the
  // CKF propagation), to reduce the thread divergence. The seeds that are not
  // followed are sorted to the end
  vecmem::data::vector_buffer<device::sort_key> keys_buffer{n_seeds, mr().main};
  vecmem::data::vector_buffer<unsigned int> seed_ids_buffer{n_seeds, mr().main};
  {
    kernels::fill_pkf_seed_sort_keys<<<sortBlocks, sortThreads, 0,
                                       details::get_stream(stream())>>>(
        {payload.seeds_view, keys_buffer, seed_ids_buffer, keep_buffer});
    TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

    thrust::sort_by_key(thrust_policy, keys_buffer.ptr(),
                        keys_buffer.ptr() + n_seeds, seed_ids_buffer.ptr());
  }

  device::progressive_kalman_filter_payload sorted_payload{payload};
  sorted_payload.seed_ids_view =
      vecmem::data::vector_view<const unsigned int>{n_followed_seeds,
                                                    seed_ids_buffer.ptr()};

  // Establish the kernel launch parameters.
  const unsigned int deviceThreads = 128;
  const unsigned int pkfBlocks =
      (n_followed_seeds + deviceThreads - 1) / deviceThreads;
  const unsigned int deviceBlocks =
      (n_seeds + deviceThreads - 1) / deviceThreads;

  detector_buffer_magnetic_field_visitor<detector_type_list,
                                         cuda::bfield_type_list<scalar>>(
      detector, field,
      [&]<detray::concepts::detector detector_t, typename bfield_view_t>(
          const detray::detector_view_t<detector_t>& det,
          const bfield_view_t& bfield) {
        using detector_device_t = detray::detector_device_t<detector_t>;
        using surface_t = typename detector_t::surface_type;

        // If the Kalman smoother should be run, obtain the real allocation
        vecmem::data::jagged_vector_view<surface_t> sf_sequences;
        if (config.run_smoother == smoother_type::e_kalman) {
          sf_sequences =
              smoothing_payload.surfaces
                  .as<vecmem::data::jagged_vector_buffer<surface_t>>();
        }

        // No launch if the deduplication removed all seeds
        if (pkfBlocks > 0u) {
          progressive_kalman_filter<traccc::details::pkf_propagator_t<
              detector_device_t, bfield_view_t>>(
              pkfBlocks, deviceThreads, 0u, details::get_stream(stream()),
              config, det, bfield, sf_sequences, sorted_payload);
        }
      });

  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

  // Build the tracks in a separate kernel, to reduce the register pressure
  // in the track following (in seed order: the seeds are not sorted here)
  kernels::build_pkf_tracks<<<deviceBlocks, deviceThreads, 0,
                              details::get_stream(stream())>>>(config, payload);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

  // The sort buffers must stay valid until the kernel is finished
  synchronize();
}

}  // namespace traccc::cuda
