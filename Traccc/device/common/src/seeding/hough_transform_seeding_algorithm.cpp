// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/seeding/device/hough_transform_seeding_algorithm.hpp"

#include <bitset>
#include <cstddef>
#include <limits>

namespace traccc::device {

hough_transform_seeding_algorithm::hough_transform_seeding_algorithm(
    const traccc::memory_resource& mr, const vecmem::copy& copy,
    const traccc::hough_seeding_config& config, const int nn_device_id,
    void* nn_stream, std::unique_ptr<const Logger> logger)
    : messaging(std::move(logger)),
      algorithm_base{mr, copy},
      m_config{config},
      m_peak_filter{config.nn_model_path, nn_device_id, nn_stream} {}

auto hough_transform_seeding_algorithm::operator()(
    const magnetic_field& bfield,
    const edm::measurement_collection::const_view& measurements,
    const edm::spacepoint_collection::const_view& spacepoints) const
    -> output_type {
  // Get the number of space points. In an asynchronous way if possible.
  edm::spacepoint_collection::const_view::size_type n_spacepoints = 0u;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(spacepoints, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_spacepoints = size.unsafe_get();
  } else {
    n_spacepoints = copy().get_size(spacepoints);
  }

  // If there are no spacepoints, return right away.
  if (n_spacepoints == 0) {
    return {};
  }

  // Set up the output buffer.
  const unsigned int n_slices = m_config.n_wedges;
  const unsigned int n_cols = m_config.n_cols;
  const unsigned int n_rows = m_config.n_rows;

  vecmem::data::vector_buffer<scalar> wedges(n_slices, mr().main);
  copy()(vecmem::get_data(m_config.wedges), wedges,
         vecmem::copy::type::host_to_device)
      ->wait();

  vecmem::data::vector_buffer<unsigned short> thresholds(n_slices, mr().main);
  copy()(vecmem::get_data(m_config.min_contributions), thresholds,
         vecmem::copy::type::host_to_device)
      ->wait();

  vecmem::data::vector_buffer<unsigned int> shift_map(m_config.shift_map.size(),
                                                      mr().main);
  copy()(vecmem::get_data(m_config.shift_map), shift_map,
         vecmem::copy::type::host_to_device)
      ->wait();

  const auto wedge_ids_size = wedge_hit_id_capacity(n_slices, n_spacepoints);
  const auto wedge_scratch_size = n_slices + wedge_ids_size;
  if (n_slices == 0u || n_slices > 64u || n_cols == 0u || n_rows == 0u ||
      n_spacepoints == 0u ||
      wedge_scratch_size > std::numeric_limits<unsigned int>::max()) {
    return {};
  }
  vecmem::data::vector_buffer<global_index_t> wedge_scratch(
      static_cast<unsigned int>(wedge_scratch_size), mr().main);
  vecmem::data::vector_view<global_index_t>& wedge_scratch_view = wedge_scratch;
  auto wedge_hit_counts = hit_buffer_slice(wedge_scratch_view, 0u, n_slices);
  auto wedge_hit_ids =
      hit_buffer_slice(wedge_scratch_view, n_slices, wedge_ids_size);

  // ---------------------------------------------------
  // Fill plane edges
  vecmem::data::vector_buffer<scalar> edges_x(n_cols + 1, mr().main);
  vecmem::data::vector_buffer<scalar> edges_y(n_rows + 1, mr().main);

  copy().setup(vecmem::ignore_event, edges_x);
  copy().memset(vecmem::ignore_event, edges_x, 0);
  copy().setup(vecmem::ignore_event, edges_y);
  copy().memset(vecmem::ignore_event, edges_y, 0);

  define_plane_edges_kernel(define_plane_edges_kernel_payload{
      .config = m_config, .edges_x = edges_x, .edges_y = edges_y});

  // ---------------------------------------------------
  // Pre-compute some quantities
  // ---------------------------------------------------
  // These quantities can be computed once per spacepoint
  // they do not depend on the wedge definition
  vecmem::data::vector_buffer<unsigned long long> spacepoint_wedge_association(
      n_spacepoints, mr().main);
  vecmem::data::vector_buffer<unsigned long long> spacepoint_detector_id(
      n_spacepoints, mr().main);
  vecmem::data::vector_buffer<scalar> spacepoint_r(n_spacepoints, mr().main);
  vecmem::data::vector_buffer<scalar> spacepoint_phi(n_spacepoints, mr().main);
  vecmem::data::vector_buffer<scalar> spacepoint_bfield_z(n_spacepoints,
                                                          mr().main);
  //  no idea what these do ...
  copy().setup(vecmem::ignore_event, spacepoint_wedge_association);
  copy().memset(vecmem::ignore_event, spacepoint_wedge_association, 0);
  copy().setup(vecmem::ignore_event, spacepoint_detector_id);
  copy().memset(vecmem::ignore_event, spacepoint_detector_id, 0);
  copy().setup(vecmem::ignore_event, spacepoint_r);
  copy().memset(vecmem::ignore_event, spacepoint_r, 0);
  copy().setup(vecmem::ignore_event, spacepoint_phi);
  copy().memset(vecmem::ignore_event, spacepoint_phi, 0);
  copy().setup(vecmem::ignore_event, spacepoint_bfield_z);
  copy().memset(vecmem::ignore_event, spacepoint_bfield_z, 0);

  precompute_spacepoint_variables_kernel(
      precompute_spacepoint_variables_payload{
          .config = m_config,
          .bfield = bfield,
          .wedges = wedges,
          .invalid_shift = m_config.invalid,
          .shift_map = shift_map,
          .measurements = measurements,
          .n_spacepoints = n_spacepoints,
          .spacepoints = spacepoints,
          .spacepoint_wedge_association = spacepoint_wedge_association,
          .spacepoint_detector_id = spacepoint_detector_id,
          .spacepoint_r = spacepoint_r,
          .spacepoint_phi = spacepoint_phi,
          .spacepoint_bfield_z = spacepoint_bfield_z});

  // ---------------------------------------------------
  // Fill the planes with space points
  // ---------------------------------------------------
  vecmem::data::vector_buffer<unsigned long long> houghplane_bins(
      n_slices * n_cols * n_rows, mr().main);
  copy().setup(vecmem::ignore_event, houghplane_bins);
  copy().memset(vecmem::ignore_event, houghplane_bins, 0);

  fill_hough_plane_kernel(fill_hough_planes_kernel_payload{
      .config = m_config,
      .n_spacepoints = n_spacepoints,
      .spacepoint_wedge_association = spacepoint_wedge_association,
      .spacepoint_detector_id = spacepoint_detector_id,
      .spacepoint_r = spacepoint_r,
      .spacepoint_phi = spacepoint_phi,
      .spacepoint_bfield_z = spacepoint_bfield_z,
      .edges_x = edges_x,
      .edges_y = edges_y,
      .bins = houghplane_bins,
      .wedge_hit_counts = wedge_hit_counts,
      .wedge_hit_ids = wedge_hit_ids});

  // ---------------------------------------------------
  // COUNT BITS
  // ---------------------------------------------------

  vecmem::data::vector_buffer<unsigned short> houghplane_entries(
      n_slices * n_cols * n_rows, mr().main);
  copy().setup(vecmem::ignore_event, houghplane_entries);
  copy().memset(vecmem::ignore_event, houghplane_entries, 0);

  count_bits_kernel(
      count_bits_kernel_payload{.n_entries = n_slices * n_cols * n_rows,
                                .bits = houghplane_bins,
                                .values = houghplane_entries});

  // ---------------------------------------------------
  // Count and then find the maxima
  // ---------------------------------------------------
  vecmem::data::vector_buffer<unsigned int> maxima_sizes(n_slices, mr().main);
  copy().setup(vecmem::ignore_event, maxima_sizes);
  copy().memset(vecmem::ignore_event, maxima_sizes, 0);

  count_maxima_kernel(count_maxima_payload{.config = m_config,
                                           .houghplanes = houghplane_entries,
                                           .thresholds = thresholds,
                                           .count_vector = maxima_sizes});

  vecmem::vector<unsigned int> maxima_sizes_host =
      ((mr().host != nullptr) ? vecmem::vector<unsigned int>(mr().host)
                              : vecmem::vector<unsigned int>());
  copy()(maxima_sizes, maxima_sizes_host)->wait();

  unsigned int total_maxima = 0u;
  for (unsigned int i(0); i < maxima_sizes_host.size(); ++i)
    total_maxima += maxima_sizes_host[i];
  if (total_maxima == 0) {
    return {};
  }

  const unsigned int scratch_size =
      contributing_hits_scratch_size(n_spacepoints, total_maxima);
  if (scratch_size == 0u) {
    return {};
  }
  vecmem::data::vector_buffer<global_index_t> hit_scratch(scratch_size,
                                                          mr().main);
  vecmem::data::vector_view<global_index_t>& cached_hits = hit_scratch;

  vecmem::data::jagged_vector_buffer<global_index_t> maxima_global_index(
      maxima_sizes_host, mr().main, mr().host,
      vecmem::data::buffer_type::resizable);
  copy().setup(vecmem::ignore_event, maxima_global_index);

  find_maxima_kernel(find_maxima_payload{.config = m_config,
                                         .houghplanes = houghplane_entries,
                                         .thresholds = thresholds,
                                         .global_index = maxima_global_index});

  // ---------------------------------------------------
  // Take the pictures from the merged maxima
  // ---------------------------------------------------
  vecmem::data::jagged_vector_buffer<scalar> images(
      std::vector<unsigned int>(total_maxima, 32 * 32), mr().main, mr().host,
      vecmem::data::buffer_type::fixed_size);
  vecmem::data::vector_buffer<scalar> maxima_x_value(total_maxima, mr().main);

  copy().setup(vecmem::ignore_event, maxima_x_value);
  copy().memset(vecmem::ignore_event, maxima_x_value, 0);
  copy().setup(vecmem::ignore_event, images);

  take_picture_kernel(take_picture_payload{.config = m_config,
                                           .n_maxima = total_maxima,
                                           .houghplanes = houghplane_entries,
                                           .edges_x = edges_x,
                                           .global_index = maxima_global_index,
                                           .images = images,
                                           .maxima_x = maxima_x_value});

  // ---------------------------------------------------
  // Run NN
  // ---------------------------------------------------
  vecmem::data::vector_buffer<scalar> scores(2 * total_maxima, mr().main);
  copy().setup(vecmem::ignore_event, scores);
  const auto* image_views =
      (images.host_ptr() != nullptr) ? images.host_ptr() : images.ptr();
  m_peak_filter(image_views[0].ptr(), maxima_x_value.ptr(), total_maxima,
                scores.ptr());

  vecmem::data::vector_buffer<unsigned int> nn_outcome(total_maxima, mr().main);
  copy().setup(vecmem::ignore_event, nn_outcome);
  copy().memset(vecmem::ignore_event, nn_outcome, 0);

  evaluate_nn_kernel(evaluate_nn_payload{
      .n_images = total_maxima, .scores = scores, .nn_outcome = nn_outcome});

  // ---------------------------------------------------
  // Count and find the contributing hits
  // ---------------------------------------------------
  vecmem::data::vector_buffer<unsigned int> hits_sizes(total_maxima, mr().main);
  copy().setup(vecmem::ignore_event, hits_sizes);

  count_contributing_hits_kernel(count_contributing_hits_payload{
      .config = m_config,
      .n_images = total_maxima,
      .edges_x = edges_x,
      .edges_y = edges_y,
      .spacepoint_r = spacepoint_r,
      .spacepoint_phi = spacepoint_phi,
      .spacepoint_bfield_z = spacepoint_bfield_z,
      .spacepoint_wedge_association = spacepoint_wedge_association,
      .global_index = maxima_global_index,
      .nn_outcome = nn_outcome,
      .count_vector = hits_sizes,
      .wedge_hit_counts = wedge_hit_counts,
      .wedge_hit_ids = wedge_hit_ids,
      .cached_hits = cached_hits});

  vecmem::vector<unsigned int> hits_sizes_host =
      ((mr().host != nullptr) ? vecmem::vector<unsigned int>(mr().host)
                              : vecmem::vector<unsigned int>());
  copy()(hits_sizes, hits_sizes_host)->wait();

  unsigned int max_hits = 0u;
  for (const unsigned int value : hits_sizes_host) {
    max_hits = std::max(max_hits, value);
  }
  if (max_hits < 3u) {
    return {};
  }

  vecmem::data::jagged_vector_buffer<global_index_t> hits(
      hits_sizes_host, mr().main, mr().host,
      vecmem::data::buffer_type::fixed_size);
  copy().setup(vecmem::ignore_event, hits);

  find_contributing_hits_kernel(
      find_contributing_hits_payload{.config = m_config,
                                     .n_images = total_maxima,
                                     .edges_x = edges_x,
                                     .edges_y = edges_y,
                                     .spacepoint_r = spacepoint_r,
                                     .spacepoint_phi = spacepoint_phi,
                                     .spacepoint_bfield_z = spacepoint_bfield_z,
                                     .global_index = maxima_global_index,
                                     .hits = hits,
                                     .wedge_hit_counts = wedge_hit_counts,
                                     .wedge_hit_ids = wedge_hit_ids,
                                     .cached_hits = cached_hits});

  // Compute cot-theta
  std::vector<unsigned int> matrices_sizes(hits_sizes_host.size());
  std::transform(hits_sizes_host.begin(), hits_sizes_host.end(),
                 matrices_sizes.begin(), [](unsigned int x) { return x * x; });

  vecmem::data::jagged_vector_buffer<scalar> matrices(
      matrices_sizes, mr().main, mr().host,
      vecmem::data::buffer_type::fixed_size);
  copy().setup(vecmem::ignore_event, matrices);

  compute_cottheta_matrix_kernel(
      compute_cottheta_matrix_payload{.n_images = total_maxima,
                                      .max_n_hits = max_hits,
                                      .z_window = m_config.z_window,
                                      .spacepoints = spacepoints,
                                      .spacepoint_r = spacepoint_r,
                                      .nn_outcome = nn_outcome,
                                      .hits = hits,
                                      .cot_theta_matrix = matrices});

  // Filter hits
  vecmem::data::vector_buffer<unsigned int> n_filtered_hits(total_maxima,
                                                            mr().main);
  copy().setup(vecmem::ignore_event, n_filtered_hits);
  copy().memset(vecmem::ignore_event, n_filtered_hits, 0);

  vecmem::data::vector_buffer<unsigned int> best_hit_indexes(total_maxima,
                                                             mr().main);
  copy().setup(vecmem::ignore_event, best_hit_indexes);
  copy().memset(vecmem::ignore_event, best_hit_indexes, 0);

  vecmem::data::vector_buffer<scalar> mode_values(total_maxima, mr().main);
  copy().setup(vecmem::ignore_event, mode_values);
  copy().memset(vecmem::ignore_event, mode_values, 0);

  select_hits_kernel(select_hits_payload{.n_images = total_maxima,
                                         .max_n_hits = max_hits,
                                         .nn_outcome = nn_outcome,
                                         .hits = hits,
                                         .cot_theta_matrix = matrices,
                                         .mode_values = mode_values,
                                         .n_filtered_hits = n_filtered_hits,
                                         .hit_indexes = best_hit_indexes});

  vecmem::vector<unsigned int> n_filtered_hits_host =
      ((mr().host != nullptr) ? vecmem::vector<unsigned int>(mr().host)
                              : vecmem::vector<unsigned int>());
  copy()(n_filtered_hits, n_filtered_hits_host)->wait();

  vecmem::data::jagged_vector_buffer<global_index_t> selected_hits(
      n_filtered_hits_host, mr().main, mr().host,
      vecmem::data::buffer_type::resizable);
  copy().setup(vecmem::ignore_event, selected_hits);

  // count how many valid seeds we have
  // - nn outcome is 1
  // - n filtered hits is higher than 3
  vecmem::vector<unsigned int> nn_outcome_host =
      ((mr().host != nullptr) ? vecmem::vector<unsigned int>(mr().host)
                              : vecmem::vector<unsigned int>());
  copy()(nn_outcome, nn_outcome_host)->wait();

  unsigned int n_valid_seeds = 0u;
  for (unsigned int i = 0; i < n_filtered_hits_host.size(); ++i) {
    if (nn_outcome_host[i] == 0u) {
      continue;
    }
    if (n_filtered_hits_host[i] < 3u) {
      continue;
    }
    ++n_valid_seeds;
  }

  // Create the result object.
  edm::seed_collection::buffer seed_buffer(
      n_valid_seeds, mr().main, vecmem::data::buffer_type::resizable);
  copy().setup(vecmem::ignore_event, seed_buffer);

  make_seeds_kernel(make_seeds_payload{.n_images = total_maxima,
                                       .spacepoints_r = spacepoint_r,
                                       .nn_outcome = nn_outcome,
                                       .hits = hits,
                                       .cot_theta_matrix = matrices,
                                       .mode_values = mode_values,
                                       .best_matches = best_hit_indexes,
                                       .filtered_hits = selected_hits,
                                       .seeds = seed_buffer});

  // synchronization
  synchronize();

  // Return the result.
  return seed_buffer;
}

}  // namespace traccc::device
