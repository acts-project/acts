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
#include "./kernels/fill_pkf_resume_sort_keys.cuh"
#include "./kernels/fill_pkf_seed_sort_keys.cuh"
#include "./kernels/progressive_kalman_filter.hpp"
#include "./kernels/remove_pkf_duplicates.cuh"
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
#include <thrust/functional.h>
#include <thrust/sequence.h>
#include <thrust/sort.h>
#include <thrust/transform.h>

// System include(s).
#include <algorithm>
#include <vector>

namespace traccc::cuda {
namespace {

/// Owner of the track state candidate chunks of all PKF segments
class pkf_candidate_chunks {
 public:
  /// Constructor
  ///
  /// @param mode The smoother type (type of the track state candidates)
  /// @param mr   The memory resource for the candidates
  pkf_candidate_chunks(const smoother_type mode, vecmem::memory_resource& mr)
      : m_mode{mode}, m_mr{mr} {}

  /// Allocate the track state candidates of the next segment
  ///
  /// @param n_cands The number of track state candidates
  /// @param[out] payload The PKF payload: its candidate view for the mode is
  ///                     set to the new candidates
  void add(const unsigned int n_cands,
           device::progressive_kalman_filter_payload& payload) {
    switch (m_mode) {
      case smoother_type::e_none: {
        payload.track_cand_view = m_cands.emplace_back(n_cands, m_mr);
        break;
      }
      case smoother_type::e_kalman: {
        payload.filtered_track_cand_view =
            m_filtered_cands.emplace_back(n_cands, m_mr);
        break;
      }
      default: {
        assert(needs_transport(m_mode));
        payload.full_track_cand_view = m_full_cands.emplace_back(n_cands, m_mr);
      }
    }
  }

 private:
  /// The smoother type
  smoother_type m_mode;
  /// The memory resource for the candidates
  vecmem::memory_resource& m_mr;
  /// The candidates of the segments (only the vector for the mode is used)
  /// @{
  std::vector<vecmem::data::vector_buffer<track_state_candidate>> m_cands;
  std::vector<vecmem::data::vector_buffer<
      filtered_track_state_candidate<default_algebra>>>
      m_filtered_cands;
  std::vector<
      vecmem::data::vector_buffer<full_track_state_candidate<default_algebra>>>
      m_full_cands;
  /// @}
};

/// Get the number of track states of a seed from its track statistics
struct pkf_track_length {
  using track_stats_t =
      track_stats<device::progressive_kalman_filter_payload::scalar_t>;

  TRACCC_HOST_DEVICE unsigned int operator()(const track_stats_t& s) const {
    return s.n_track_states;
  }
};

}  // namespace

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
    edm::track_container<default_algebra>::buffer& tracks_buffer,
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
        config, {perigee_buffer, cell_keys_buffer, cell_ids_buffer, keep_buffer,
                 n_kept_buffer});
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
  sorted_payload.seed_ids_view = vecmem::data::vector_view<const unsigned int>{
      n_followed_seeds, seed_ids_buffer.ptr()};

  // Establish the kernel launch parameters.
  const unsigned int deviceThreads = 128;
  const unsigned int deviceBlocks =
      (n_seeds + deviceThreads - 1) / deviceThreads;

  // Pause the propagation after a number of track states, to sort the live
  // tracks again (not with the Kalman smoother: its surface sequences cannot
  // be resumed)
  const bool do_pause{config.pkf_pause_n_track_states[0] > 0u &&
                      config.run_smoother != smoother_type::e_kalman};

  // The track state candidates are allocated per segment, in chunks: the
  // chunk size divides all numbers of track states between two pauses
  sorted_payload.n_cands_per_chunk =
      do_pause ? std::min(config.pkf_pause_gcd(),
                          config.max_track_candidates_per_track)
               : config.max_track_candidates_per_track;
  vecmem::data::vector_buffer<void*> cand_chunks_buffer{
      n_seeds * sorted_payload.n_chunks_per_seed(config), mr().main};
  sorted_payload.cand_chunks_view = cand_chunks_buffer;
  pkf_candidate_chunks cand_chunks{config.run_smoother, mr().main};
  // Number of allocated track state candidates (upper limit of the number of
  // track states)
  unsigned int n_cands{0u};

  detector_buffer_magnetic_field_visitor<detector_type_list,
                                         cuda::bfield_type_list<scalar>>(
      detector, field,
      [&]<detray::concepts::detector detector_t, typename bfield_view_t>(
          const detray::detector_view_t<detector_t>& det,
          const bfield_view_t& bfield) {
        using detector_device_t = detray::detector_device_t<detector_t>;
        using surface_t = typename detector_t::surface_type;
        using propagator_t =
            traccc::details::pkf_propagator_t<detector_device_t, bfield_view_t>;
        using resume_state_t = device::pkf_resume_state_t<propagator_t>;

        // If the Kalman smoother should be run, obtain the real allocation
        vecmem::data::jagged_vector_view<surface_t> sf_sequences;
        if (config.run_smoother == smoother_type::e_kalman) {
          sf_sequences =
              smoothing_payload.surfaces
                  .as<vecmem::data::jagged_vector_buffer<surface_t>>();
        }

        vecmem::data::vector_buffer<resume_state_t> resume_states_buffer;
        vecmem::data::vector_buffer<unsigned int> live_buffer;
        vecmem::data::vector_buffer<unsigned int> n_live_buffer;
        device::progressive_kalman_filter_payload segment_payload{
            sorted_payload};
        if (do_pause) {
          resume_states_buffer =
              vecmem::data::vector_buffer<resume_state_t>{n_seeds, mr().main};
          live_buffer = vecmem::data::vector_buffer<unsigned int>{
              n_followed_seeds, mr().main};
          n_live_buffer =
              vecmem::data::vector_buffer<unsigned int>{1u, mr().main};
          segment_payload.live_view = live_buffer;
        }

        // Buffers for the duplicate removal at the pauses
        const bool do_remove_duplicates{do_pause &&
                                        config.pkf_remove_duplicates};
        vecmem::data::vector_buffer<unsigned int> last_meas_buffer;
        vecmem::data::vector_buffer<unsigned int> thread_ids_buffer;
        if (do_remove_duplicates) {
          last_meas_buffer = vecmem::data::vector_buffer<unsigned int>{
              n_followed_seeds, mr().main};
          thread_ids_buffer = vecmem::data::vector_buffer<unsigned int>{
              n_followed_seeds, mr().main};
        }

        // Follow the tracks until they are finished or paused. Then sort the
        // paused tracks (finished tracks to the end) and resume them, until
        // all tracks are finished. No launch if the deduplication removed all
        // seeds
        unsigned int n_live{n_followed_seeds};
        for (unsigned int segment = 0u; n_live > 0u; ++segment) {
          const vecmem::data::vector_view<const unsigned int> seed_ids_view{
              n_live, seed_ids_buffer.ptr()};
          segment_payload.seed_ids_view = seed_ids_view;

          // Track state candidates of this segment
          segment_payload.n_cands_per_segment =
              do_pause ? config.pkf_pause_interval(segment) : 0u;
          const unsigned int n_seg_cands{
              do_pause ? segment_payload.n_cands_per_segment
                       : segment_payload.n_cands_per_chunk};
          cand_chunks.add(n_live * n_seg_cands, segment_payload);
          n_cands += n_live * n_seg_cands;

          const unsigned int pkfBlocks =
              (n_live + deviceThreads - 1) / deviceThreads;
          progressive_kalman_filter<propagator_t>(
              pkfBlocks, deviceThreads, 0u, details::get_stream(stream()),
              config, det, bfield, sf_sequences, resume_states_buffer,
              segment_payload);
          TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

          if (!do_pause) {
            break;
          }

          // Sort keys of the paused tracks (finished tracks to the end). At
          // the same time, remove the duplicate paused tracks
          device::fill_pkf_resume_sort_keys_payload<resume_state_t>
              pause_payload{.resume_states_view = resume_states_buffer,
                            .seed_ids_view = seed_ids_view,
                            .live_view = {n_live, live_buffer.ptr()},
                            .keys_view = {n_live, keys_buffer.ptr()},
                            .n_live = n_live_buffer.ptr()};
          if (do_remove_duplicates) {
            pause_payload.cand_chunks_view = cand_chunks_buffer;
            pause_payload.n_cands_per_chunk = segment_payload.n_cands_per_chunk;
            pause_payload.n_chunks_per_seed =
                segment_payload.n_chunks_per_seed(config);
            pause_payload.run_smoother = config.run_smoother;
            pause_payload.last_meas_view = {n_live, last_meas_buffer.ptr()};
            pause_payload.thread_ids_view = {n_live, thread_ids_buffer.ptr()};
            pause_payload.track_stats_view = payload.track_stats_view;
          }
          const unsigned int pauseBlocks{(n_live + sortThreads - 1) /
                                         sortThreads};

          copy().memset(n_live_buffer, 0)->ignore();
          kernels::fill_pkf_resume_sort_keys<resume_state_t>
              <<<pauseBlocks, sortThreads, 0, details::get_stream(stream())>>>(
                  pause_payload);
          TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

          if (do_remove_duplicates) {
            thrust::sort_by_key(thrust_policy, last_meas_buffer.ptr(),
                                last_meas_buffer.ptr() + n_live,
                                thread_ids_buffer.ptr());
            kernels::remove_pkf_duplicates<resume_state_t>
                <<<pauseBlocks, sortThreads, 0,
                   details::get_stream(stream())>>>(pause_payload);
            TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());
          }

          // Stable sort: the order of the seed indices is deterministic
          thrust::stable_sort_by_key(thrust_policy, keys_buffer.ptr(),
                                     keys_buffer.ptr() + n_live,
                                     seed_ids_buffer.ptr());

          TRACCC_CUDA_ERROR_CHECK(cudaMemcpyAsync(
              &n_live, n_live_buffer.ptr(), sizeof(unsigned int),
              cudaMemcpyDeviceToHost, details::get_stream(stream())));
          synchronize();

          segment_payload.is_resumed = true;
        }
      });

  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

  // The output track states (not needed without smoother: the tracks link to
  // the measurements)
  tracks_buffer.states = edm::track_state_collection<default_algebra>::buffer{
      config.run_smoother == smoother_type::e_none ? 0u : n_cands, mr().main,
      vecmem::data::buffer_type::resizable};
  copy().setup(vecmem::ignore_event, tracks_buffer.states);

  // With the MBF or the information smoother, sort the output tracks by
  // length (longest first, stable for equal lengths) to reduce the thread
  // divergence in the smoother. Without these smoothers, the sort does not
  // pay off. The Kalman smoother needs the tracks in seed order: its surface
  // sequences are stored per seed.
  device::progressive_kalman_filter_payload build_payload{sorted_payload};
  build_payload.seed_ids_view = {};
  build_payload.tracks_view = {tracks_buffer};
  vecmem::data::vector_buffer<unsigned int> length_keys_buffer;
  vecmem::data::vector_buffer<unsigned int> track_seed_ids_buffer;
  if (needs_transport(config.run_smoother)) {
    length_keys_buffer =
        vecmem::data::vector_buffer<unsigned int>{n_seeds, mr().main};
    track_seed_ids_buffer =
        vecmem::data::vector_buffer<unsigned int>{n_seeds, mr().main};
    thrust::transform(thrust_policy, payload.track_stats_view.ptr(),
                      payload.track_stats_view.ptr() + n_seeds,
                      length_keys_buffer.ptr(), pkf_track_length{});
    thrust::sequence(thrust_policy, track_seed_ids_buffer.ptr(),
                     track_seed_ids_buffer.ptr() + n_seeds);
    thrust::sort_by_key(thrust_policy, length_keys_buffer.ptr(),
                        length_keys_buffer.ptr() + n_seeds,
                        track_seed_ids_buffer.ptr(),
                        thrust::greater<unsigned int>{});
    build_payload.seed_ids_view = vecmem::data::vector_view<const unsigned int>{
        n_seeds, track_seed_ids_buffer.ptr()};
  }

  // Build the tracks in a separate kernel, to reduce the register pressure
  // in the track following
  kernels::build_pkf_tracks<<<deviceBlocks, deviceThreads, 0,
                              details::get_stream(stream())>>>(config,
                                                               build_payload);
  TRACCC_CUDA_ERROR_CHECK(cudaGetLastError());

  // The sort buffers must stay valid until the kernel is finished
  synchronize();
}

}  // namespace traccc::cuda
