// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/finding/device/progressive_kalman_filter_algorithm.hpp"

// Project include(s).
#include "traccc/definitions/math.hpp"
#include "traccc/edm/device/sort_key.hpp"
#include "traccc/finding/actors/measurement_kalman_updater.hpp"
#include "traccc/finding/track_state_candidate.hpp"

// System include(s).
#include <algorithm>
#include <cassert>
#include <stdexcept>
#include <vector>

namespace traccc::device {

progressive_kalman_filter_algorithm::progressive_kalman_filter_algorithm(
    const finding_config& config, const traccc::memory_resource& mr,
    const vecmem::copy& copy, std::unique_ptr<const Logger> logger,
    std::unique_ptr<kalman_fitting_algorithm> kf_fitter)
    : messaging(std::move(logger)),
      algorithm_base{mr, copy},
      m_config{config},
      m_kf_fitter{std::move(kf_fitter)} {
  if (config.run_smoother == smoother_type::e_kalman &&
      m_kf_fitter == nullptr) {
    throw std::invalid_argument(
        "A Kalman fitting algorithm must be provided when the Kalman "
        "smoother is enabled");
  }

  if (config.min_step_length_for_next_surface <=
      math::fabs(
          config.propagation.navigation.intersection.overstep_tolerance)) {
    throw std::invalid_argument(
        "Min step length for the next surface should be higher than the "
        "overstep tolerance");
  }
}

progressive_kalman_filter_algorithm::~progressive_kalman_filter_algorithm() =
    default;

auto progressive_kalman_filter_algorithm::operator()(
    const detector_buffer& det, const magnetic_field& bfield,
    const edm::measurement_collection::const_view& measurements_view,
    const bound_track_parameters_collection_types::const_view& seeds) const
    -> output_type {
  using algebra_t = default_algebra;
  using scalar_t = detray::dscalar<algebra_t>;

  assert(input_is_valid(measurements_view));

  const finding_config& cfg = m_config;

  // Get the number of measurements. In an asynchronous way if possible.
  edm::measurement_collection::const_view::size_type n_measurements = 0u;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(measurements_view, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_measurements = size.unsafe_get();
  } else {
    n_measurements = copy().get_size(measurements_view);
  }

  // Get upper bounds of measurement ranges per surface
  vecmem::data::vector_buffer<unsigned int> meas_ranges_buffer =
      build_measurement_ranges_buffer(det, n_measurements, measurements_view);

  // Get the number of track seeds. In an asynchronous way if possible.
  bound_track_parameters_collection_types::const_view::size_type n_seeds = 0u;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(seeds, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_seeds = size.unsafe_get();
  } else {
    n_seeds = copy().get_size(seeds);
  }

  // Copy of the seeds (resizable input views are not supported)
  bound_track_parameters_collection_types::buffer in_params_buffer(n_seeds,
                                                                   mr().main);
  copy().setup(vecmem::ignore_event, in_params_buffer);
  copy()(vecmem::ignore_event, seeds, in_params_buffer,
         vecmem::copy::type::device_to_device);

  // Create the track candidate buffer: one track per seed
  vecmem::vector<unsigned int> n_constituent_links(mr().host);
  n_constituent_links.resize(n_seeds, cfg.max_track_candidates_per_track);

  typename edm::track_container<algebra_t>::buffer track_candidates_buffer{
      {n_constituent_links, mr().main, mr().host,
       vecmem::data::buffer_type::resizable},
      {cfg.run_smoother == smoother_type::e_none
           ? 0u
           : n_seeds * cfg.max_track_candidates_per_track,
       mr().main, vecmem::data::buffer_type::resizable},
      measurements_view};
  copy().setup(vecmem::ignore_event, track_candidates_buffer.tracks);
  copy().setup(vecmem::ignore_event, track_candidates_buffer.states);

  // Prepare the payload for the Kalman smoother (only for a valid fitter)
  kalman_fitting_algorithm::fit_payload smoothing_payload{det, bfield};

  if (cfg.run_smoother == smoother_type::e_kalman) {
    assert(m_kf_fitter != nullptr);

    // Setup the surface sequence buffer
    const unsigned int n_surfaces_per_track{
        std::max(cfg.max_track_candidates_per_track *
                     cfg.kalman_smoother.surface_sequence_size_factor,
                 cfg.kalman_smoother.min_surface_sequence_capacity)};
    std::vector<unsigned int> seqs_sizes(n_seeds, n_surfaces_per_track);

    // The parameter IDs and the liveness are not needed by the PKF
    vecmem::data::vector_view<unsigned int> param_ids_view{};
    vecmem::data::vector_view<unsigned int> param_liveness_view{};

    kalman_fitting_algorithm::fit_payload tmp =
        m_kf_fitter->prepare_fit_payload(
            det, bfield, seqs_sizes,
            {param_ids_view, param_liveness_view, track_candidates_buffer});

    // Save the (non-templated) host payload.
    smoothing_payload.payload = tmp.payload;

    // Save all the type erased payloads into it.
    smoothing_payload.surfaces = std::move(tmp.surfaces);
    smoothing_payload.host_tpayload = tmp.host_tpayload;
    smoothing_payload.device_tpayload = std::move(tmp.device_tpayload);
  }
  smoothing_payload.payload.tracks = track_candidates_buffer;

  // Get output track statistics
  vecmem::data::vector_buffer<track_stats<scalar_t>> track_stats_buffer{
      n_seeds, mr().main};
  copy().setup(vecmem::ignore_event, track_stats_buffer);
  // Seeds removed by the seed deduplication are not followed: they keep
  // empty statistics and fail
  if (cfg.pkf_seed_dedup_max_distance > 0.f) {
    copy().memset(track_stats_buffer, 0)->ignore();
  }

  // Get the output track state data, depending on which data is required
  vecmem::data::vector_buffer<track_state_candidate> track_cand_buffer{
      0, mr().main};
  vecmem::data::vector_buffer<filtered_track_state_candidate<algebra_t>>
      filtered_track_cand_buffer{0, mr().main};
  vecmem::data::vector_buffer<full_track_state_candidate<algebra_t>>
      full_track_cand_buffer{0, mr().main};
  vecmem::data::vector_buffer<info_track_state_candidate<algebra_t>>
      info_track_cand_buffer{0, mr().main};

  // Allocate memory for the required data collection mode
  const unsigned int max_cands{n_seeds * cfg.max_track_candidates_per_track};
  if (cfg.run_smoother == smoother_type::e_none) {
    track_cand_buffer = vecmem::data::vector_buffer<track_state_candidate>{
        max_cands, mr().main};
  } else if (cfg.run_smoother == smoother_type::e_kalman) {
    filtered_track_cand_buffer =
        vecmem::data::vector_buffer<filtered_track_state_candidate<algebra_t>>{
            max_cands, mr().main};
  } else if (cfg.run_smoother == smoother_type::e_mbf) {
    full_track_cand_buffer =
        vecmem::data::vector_buffer<full_track_state_candidate<algebra_t>>{
            max_cands, mr().main};
  } else if (cfg.run_smoother == smoother_type::e_kalman_info) {
    info_track_cand_buffer =
        vecmem::data::vector_buffer<info_track_state_candidate<algebra_t>>{
            max_cands, mr().main};
  }

  progressive_kalman_filter_kernel(
      n_seeds, cfg, det, bfield,
      {
          .seeds_view = in_params_buffer,
          .measurements_view = measurements_view,
          .measurement_ranges_view = meas_ranges_buffer,
          .track_stats_view = track_stats_buffer,
          .track_cand_view = track_cand_buffer,
          .filtered_track_cand_view = filtered_track_cand_buffer,
          .full_track_cand_view = full_track_cand_buffer,
          .info_track_cand_view = info_track_cand_buffer,
          .tracks_view = {track_candidates_buffer},
      },
      smoothing_payload);

  // Finish before releasing the progressive filter scratch buffers.
  synchronize();

  // Run a Kalman filter in back propagation mode to smooth the tracks
  if (cfg.run_smoother == smoother_type::e_kalman) {
    assert(m_kf_fitter != nullptr);

    // Smooth the tracks in the order of their length, to reduce the thread
    // divergence (tracks without states are not smoothed)
    const unsigned int n_tracks{
        copy().get_size(track_candidates_buffer.tracks)};
    vecmem::data::vector_buffer<device::sort_key> track_sort_keys{n_tracks,
                                                                  mr().main};
    vecmem::data::vector_buffer<unsigned int> track_indices{n_tracks,
                                                            mr().main};
    vecmem::data::vector_view<device::sort_key> track_sort_keys_view{
        track_sort_keys};
    vecmem::data::vector_view<unsigned int> track_indices_view{track_indices};
    m_kf_fitter->prepare_track_fit_order(track_candidates_buffer.tracks,
                                         track_sort_keys_view,
                                         track_indices_view);
    smoothing_payload.payload.track_indices = track_indices;

    m_kf_fitter->fit_backward_kernel(cfg.kalman_smoother, smoothing_payload);

    // The sort buffers must stay valid until the smoothing is finished
    synchronize();
  }

  return track_candidates_buffer;
}

}  // namespace traccc::device
