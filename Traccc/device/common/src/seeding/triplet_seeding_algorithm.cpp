// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/seeding/device/triplet_seeding_algorithm.hpp"

#include "traccc/edm/device/doublet_counter.hpp"
#include "traccc/edm/device/seeding_global_counter.hpp"

// Project include(s).
#include "traccc/seeding/spacepoint_binning_helper.hpp"

// System include(s).
#include <cassert>
#include <stdexcept>

namespace traccc::device {

struct triplet_seeding_algorithm::data {
  /// @name Configuration objects
  /// @{

  /// Configuration for the spacepoint grid forming step
  spacepoint_grid_config m_grid_config;
  /// Configuration for the seed finding step
  seedfinder_config m_finder_config;
  /// Configuration for the seed filtering step
  seedfilter_config m_filter_config;

  /// @}

  /// Axes for the internal spacepoint grid
  std::pair<traccc::details::spacepoint_grid_types::host::axis_p0_type,
            traccc::details::spacepoint_grid_types::host::axis_p1_type>
      m_axes;

};  // struct triplet_seeding_algorithm::data

triplet_seeding_algorithm::triplet_seeding_algorithm(
    const seedfinder_config& finder_config,
    const spacepoint_grid_config& grid_config,
    const seedfilter_config& filter_config, const memory_resource& mr,
    const vecmem::copy& copy, std::unique_ptr<const Logger> logger)
    : messaging(std::move(logger)),
      algorithm_base{mr, copy},
      m_data{std::make_unique<data>(
          grid_config, finder_config, filter_config,
          get_axes(grid_config, (mr.host ? *(mr.host) : mr.main)))} {
  m_data->m_finder_config.resolve_fallbacks();
}

triplet_seeding_algorithm::~triplet_seeding_algorithm() = default;

auto triplet_seeding_algorithm::operator()(
    const edm::spacepoint_collection::const_view& spacepoints) const
    -> output_type {
  // A small sanity check.
  assert(m_data);

  if (m_data->m_finder_config.useStripInfo) {
    throw std::runtime_error(
        "Strip aware triplet finding needs the per spacepoint strip "
        "calibrations; use the operator taking them.");
  }

  return execute(spacepoints, {});
}

auto triplet_seeding_algorithm::operator()(
    const edm::spacepoint_collection::const_view& spacepoints,
    const strip_spacepoint_calibration_collection_types::const_view&
        strip_calibrations) const -> output_type {
  // A small sanity check.
  assert(m_data);

  return execute(spacepoints, strip_calibrations);
}

auto triplet_seeding_algorithm::execute(
    const edm::spacepoint_collection::const_view& spacepoints,
    const strip_spacepoint_calibration_collection_types::const_view&
        strip_calibrations) const -> output_type {
  // Get the number of spacepoints. In an asynchronous way if possible.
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

  // Set up the container that will be filled with the required capacities for
  // the spacepoint grid.
  const unsigned int grid_bins =
      m_data->m_axes.first.n_bins * m_data->m_axes.second.n_bins;
  vecmem::data::vector_buffer<unsigned int> grid_capacities_buffer(grid_bins,
                                                                   mr().main);
  copy().setup(vecmem::ignore_event, grid_capacities_buffer);
  copy().memset(vecmem::ignore_event, grid_capacities_buffer, 0);

  // Launch the grid capacity counting kernel.
  count_grid_capacities_kernel(count_grid_capacities_kernel_payload{
      .n_spacepoints = n_spacepoints,
      .config = m_data->m_finder_config,
      .phi_axis = m_data->m_axes.first,
      .z_axis = m_data->m_axes.second,
      .spacepoints = spacepoints,
      .grid_capacities = grid_capacities_buffer});

  // Copy grid capacities back to the host
  vecmem::vector<unsigned int> grid_capacities_host(mr().host ? mr().host
                                                              : &(mr().main));
  copy()(grid_capacities_buffer, grid_capacities_host)->wait();

  // Create the spacepoint grid buffer and a prefix sum buffer that describes
  // it. (The latter is needed for the next few steps.)
  traccc::details::spacepoint_grid_types::buffer grid_buffer(
      m_data->m_axes.first, m_data->m_axes.second,
      std::vector<unsigned int>(grid_capacities_host.begin(),
                                grid_capacities_host.end()),
      mr().main, mr().host, vecmem::data::buffer_type::resizable);
  copy().setup(vecmem::ignore_event, grid_buffer._buffer);
  vecmem::data::vector_buffer<prefix_sum_element_t> grid_prefix_sum_buffer(
      n_spacepoints, mr().main, vecmem::data::buffer_type::resizable);
  copy().setup(vecmem::ignore_event, grid_prefix_sum_buffer);

  // Launch the grid population kernel.
  populate_grid_kernel(
      populate_grid_kernel_payload{.n_spacepoints = n_spacepoints,
                                   .config = m_data->m_finder_config,
                                   .spacepoints = spacepoints,
                                   .grid = grid_buffer,
                                   .grid_prefix_sum = grid_prefix_sum_buffer});

  // The seeds refer to indices in the full spacepoint collection
  const edm::spacepoint_collection::const_view::size_type n_all_spacepoints =
      n_spacepoints;

  // Update the spacepoint counter. So that it would only count the "good"
  // spacepoints that ended up in the spacepoint grid.
  if (mr().host) {
    vecmem::async_size size =
        copy().get_size(grid_prefix_sum_buffer, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_spacepoints = size.unsafe_get();
  } else {
    n_spacepoints = copy().get_size(grid_prefix_sum_buffer);
  }

  // Set up the doublet counter buffer.
  device::doublet_counter_collection_types::buffer doublet_counter_buffer{
      n_spacepoints, mr().main, vecmem::data::buffer_type::resizable};
  copy().setup(vecmem::ignore_event, doublet_counter_buffer);

  // Set up a global counter used in the seeding kernels.
  vecmem::unique_alloc_ptr<device::seeding_global_counter>
      globalCounter_device =
          vecmem::make_unique_alloc<device::seeding_global_counter>(mr().main);
  copy().memset(vecmem::ignore_event,
                vecmem::data::vector_view<device::seeding_global_counter>(
                    1u, globalCounter_device.get()),
                0);

  // Launch the doublet counting kernel.
  count_doublets_kernel(count_doublets_kernel_payload{
      .n_spacepoints = n_spacepoints,
      .config = m_data->m_finder_config,
      .spacepoints = spacepoints,
      .strip_calibrations = strip_calibrations,
      .grid = grid_buffer,
      .grid_prefix_sum = grid_prefix_sum_buffer,
      .doublet_counter = doublet_counter_buffer,
      .nMidBot = globalCounter_device->m_nMidBot,
      .nMidTop = globalCounter_device->m_nMidTop});

  // Get the number of doublets found.
  device::doublet_counter_collection_types::buffer::size_type n_doublets = 0u;
  if (mr().host) {
    vecmem::async_size size =
        copy().get_size(doublet_counter_buffer, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_doublets = size.unsafe_get();
  } else {
    n_doublets = copy().get_size(doublet_counter_buffer);
  }
  vecmem::unique_alloc_ptr<device::seeding_global_counter> globalCounter_host =
      vecmem::make_unique_alloc<device::seeding_global_counter>(
          mr().host ? *(mr().host) : mr().main);
  copy()(vecmem::data::vector_view<device::seeding_global_counter>(
             1u, globalCounter_device.get()),
         vecmem::data::vector_view<device::seeding_global_counter>(
             1u, globalCounter_host.get()))
      ->wait();

  // Exit already here if we won't find any triplets anyway.
  if ((globalCounter_host->m_nMidBot == 0) ||
      (globalCounter_host->m_nMidTop == 0)) {
    return {};
  }

  // Set up the doublet buffers.
  device_doublet_collection_types::buffer doublet_buffer_mb{
      globalCounter_host->m_nMidBot, mr().main};
  copy().setup(vecmem::ignore_event, doublet_buffer_mb);
  device_doublet_collection_types::buffer doublet_buffer_mt{
      globalCounter_host->m_nMidTop, mr().main};
  copy().setup(vecmem::ignore_event, doublet_buffer_mt);

  // Launch the doublet finding kernel.
  find_doublets_kernel(
      find_doublets_kernel_payload{.n_doublets = n_doublets,
                                   .config = m_data->m_finder_config,
                                   .spacepoints = spacepoints,
                                   .strip_calibrations = strip_calibrations,
                                   .grid = grid_buffer,
                                   .doublet_counter = doublet_counter_buffer,
                                   .mb_doublets = doublet_buffer_mb,
                                   .mt_doublets = doublet_buffer_mt});

  // Set up the triplet counter buffers
  triplet_counter_spM_collection_types::buffer triplet_counter_spM_buffer{
      n_doublets, mr().main};
  copy().setup(vecmem::ignore_event, triplet_counter_spM_buffer);
  copy().memset(vecmem::ignore_event, triplet_counter_spM_buffer, 0);
  triplet_counter_collection_types::buffer triplet_counter_midBot_buffer{
      globalCounter_host->m_nMidBot, mr().main,
      vecmem::data::buffer_type::resizable};
  copy().setup(vecmem::ignore_event, triplet_counter_midBot_buffer);

  // Launch the triplet counting kernel.
  count_triplets_kernel(count_triplets_kernel_payload{
      .nMidBot = globalCounter_host->m_nMidBot,
      .config = m_data->m_finder_config,
      .spacepoints = spacepoints,
      .strip_calibrations = strip_calibrations,
      .grid = grid_buffer,
      .doublet_counter = doublet_counter_buffer,
      .mb_doublets = doublet_buffer_mb,
      .mt_doublets = doublet_buffer_mt,
      .spM_counter = triplet_counter_spM_buffer,
      .midBot_counter = triplet_counter_midBot_buffer});
  // Launch the triplet count reduction kernel.
  triplet_counts_reduction_kernel(triplet_counts_reduction_kernel_payload{
      .n_doublets = n_doublets,
      .doublet_counter = doublet_counter_buffer,
      .spM_counter = triplet_counter_spM_buffer,
      .nTriplets = globalCounter_device->m_nTriplets});

  // Get the number of triplets found.
  triplet_counter_collection_types::buffer::size_type n_midBotTriplets = 0u;
  if (mr().host) {
    vecmem::async_size size =
        copy().get_size(triplet_counter_midBot_buffer, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_midBotTriplets = size.unsafe_get();
  } else {
    n_midBotTriplets = copy().get_size(triplet_counter_midBot_buffer);
  }
  copy()(vecmem::data::vector_view<device::seeding_global_counter>(
             1u, globalCounter_device.get()),
         vecmem::data::vector_view<device::seeding_global_counter>(
             1u, globalCounter_host.get()))
      ->wait();

  // If no triplets could be found, exit already here.
  if (globalCounter_host->m_nTriplets == 0) {
    return {};
  }

  // Set up the triplet buffer.
  device_triplet_collection_types::buffer triplet_buffer{
      globalCounter_host->m_nTriplets, mr().main};
  copy().setup(vecmem::ignore_event, triplet_buffer);

  // Launch the triplet finding kernel.
  find_triplets_kernel(
      find_triplets_kernel_payload{.nMidBot = n_midBotTriplets,
                                   .finding_config = m_data->m_finder_config,
                                   .filter_config = m_data->m_filter_config,
                                   .spacepoints = spacepoints,
                                   .strip_calibrations = strip_calibrations,
                                   .grid = grid_buffer,
                                   .doublet_counter = doublet_counter_buffer,
                                   .mt_doublets = doublet_buffer_mt,
                                   .spM_tc = triplet_counter_spM_buffer,
                                   .midBot_tc = triplet_counter_midBot_buffer,
                                   .triplets = triplet_buffer});
  // Launch the triplet weight updating/filling kernel.
  update_triplet_weights_kernel(update_triplet_weights_kernel_payload{
      .n_triplets = globalCounter_host->m_nTriplets,
      .config = m_data->m_filter_config,
      .spacepoints = spacepoints,
      .spM_tc = triplet_counter_spM_buffer,
      .midBot_tc = triplet_counter_midBot_buffer,
      .triplets = triplet_buffer});

  // Create the result object.
  edm::seed_collection::buffer seed_buffer(
      globalCounter_host->m_nTriplets, mr().main,
      vecmem::data::buffer_type::resizable);
  copy().setup(vecmem::ignore_event, seed_buffer);

  // Launch the seed selecting/filling kernel.
  select_seeds_kernel(
      select_seeds_kernel_payload{.n_doublets = n_doublets,
                                  .finder_config = m_data->m_finder_config,
                                  .filter_config = m_data->m_filter_config,
                                  .spacepoints = spacepoints,
                                  .grid = grid_buffer,
                                  .spM_tc = triplet_counter_spM_buffer,
                                  .midBot_tc = triplet_counter_midBot_buffer,
                                  .triplets = triplet_buffer,
                                  .seeds = seed_buffer});

  // Complete seed selection before releasing its intermediate buffers.
  synchronize();

  if (!m_data->m_filter_config.seedConfirmation &&
      !m_data->m_filter_config.seedSuppression) {
    return seed_buffer;
  }

  // Drop the seeds whose spacepoints all belong to seeds of a higher weight.
  edm::seed_collection::buffer::size_type n_seeds = 0u;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(seed_buffer, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_seeds = size.unsafe_get();
  } else {
    n_seeds = copy().get_size(seed_buffer);
  }
  if (n_seeds == 0u) {
    return seed_buffer;
  }

  vecmem::data::vector_buffer<unsigned int> best_weight_buffer{
      n_all_spacepoints, mr().main};
  copy().setup(vecmem::ignore_event, best_weight_buffer);
  copy().memset(vecmem::ignore_event, best_weight_buffer, 0);
  mark_seed_weights_kernel(
      mark_seed_weights_kernel_payload{.n_seeds = n_seeds,
                                       .seeds = seed_buffer,
                                       .best_weights = best_weight_buffer});

  edm::seed_collection::buffer selected_seed_buffer(
      n_seeds, mr().main, vecmem::data::buffer_type::resizable);
  copy().setup(vecmem::ignore_event, selected_seed_buffer);
  suppress_seeds_kernel(suppress_seeds_kernel_payload{
      .n_seeds = n_seeds,
      .seeds = seed_buffer,
      .best_weights = best_weight_buffer,
      .weight_margin = m_data->m_filter_config.seedSuppressionWeightMargin,
      .out = selected_seed_buffer});

  // Complete the seed suppression before releasing its intermediate buffers.
  synchronize();

  return selected_seed_buffer;
}

}  // namespace traccc::device
