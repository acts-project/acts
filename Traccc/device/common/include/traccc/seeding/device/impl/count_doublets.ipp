// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/seeding/doublet_finding_helper.hpp"
#include "traccc/seeding/spacepoint_binning_helper.hpp"

// VecMem include(s).
#include <vecmem/memory/device_atomic_ref.hpp>

// System include(s).
#include <cassert>

namespace traccc::device {

template <bool use_dphi_cut>
TRACCC_HOST_DEVICE inline void count_doublets(
    const global_index_t globalIndex, const seedfinder_config& config,
    const edm::spacepoint_collection::const_view& spacepoints_view,
    const strip_spacepoint_calibration_collection_types::const_view&
        strip_calibrations_view,
    const traccc::details::spacepoint_grid_types::const_view& sp_view,
    const vecmem::data::vector_view<const prefix_sum_element_t>& sp_ps_view,
    doublet_counter_collection_types::view doublet_view, unsigned int& nMidBot,
    unsigned int& nMidTop) {
  // Check if anything needs to be done.
  vecmem::device_vector<const prefix_sum_element_t> sp_prefix_sum(sp_ps_view);
  if (globalIndex >= sp_prefix_sum.size()) {
    return;
  }

  // Get the middle spacepoint that we need to be looking at.
  const prefix_sum_element_t middle_sp_idx = sp_prefix_sum.at(globalIndex);

  // Set up the device containers.
  const edm::spacepoint_collection::const_device spacepoints{spacepoints_view};
  const traccc::details::spacepoint_grid_types::const_device sp_grid(sp_view);
  doublet_counter_collection_types::device doublet_counter(doublet_view);

  // Get the spacepoint that we're evaluating in this thread, and treat that
  // as the "middle" spacepoint.
  const strip_spacepoint_calibration_collection_types::const_device
      strip_calibrations(strip_calibrations_view);

  const unsigned int middle_global_idx =
      sp_grid.bin(middle_sp_idx.first).at(middle_sp_idx.second);
  const edm::spacepoint_collection::const_device::const_proxy_type middle_sp =
      spacepoints.at(middle_global_idx);

  // Only consider spacepoints in the configured middle spacepoint range.
  if (!is_valid_middle_sp(config, middle_sp)) {
    return;
  }

  // The the IDs of the neighbouring bins along the phi and Z axes of the
  // grid.
  const std::array<unsigned int, 2> phi_bins =
      sp_grid.axis_p0().range(middle_sp.phi(), config.neighbor_scope);
  const std::array<unsigned int, 2> z_bins =
      sp_grid.axis_p1().range(middle_sp.z(), config.neighbor_scope);
  assert(z_bins[0] <= z_bins[1]);

  // The number of middle-bottom candidates found for this thread's middle
  // spacepoint.
  unsigned int n_mb_cand = 0;
  // The number of middle-top candidates found for this thread's middle
  // spacepoint.
  unsigned int n_mt_cand = 0;

  // Iterate over all of the neighboring phi bins, including the same bin that
  // the middle spacepoint is in. The loop over the phi bins needs to take
  // into account that we may iterate over the "wrap around point" of the
  // axis.
  for (unsigned int phi_bin_iterator = phi_bins[0];
       phi_bin_iterator <=
       (phi_bins[1] +
        (phi_bins[0] > phi_bins[1] ? sp_grid.axis_p0().n_bins : 0));
       ++phi_bin_iterator) {
    // Set up the phi bin index that we are actually meant to use inside of
    // the loop. We could also use a modulo operation here, but that would
    // be slightly more expensive in this specific case.
    const unsigned int phi_bin =
        (phi_bin_iterator >= sp_grid.axis_p0().n_bins
             ? phi_bin_iterator - sp_grid.axis_p0().n_bins
             : phi_bin_iterator);

    // Iterate over all of the neighboring Z bins, including the same bin
    // that the middle spacepoint is in. This is a much easier iteration, as
    // the Z axis does not "wrap around".
    for (unsigned int z_bin = z_bins[0]; z_bin <= z_bins[1]; ++z_bin) {
      // Ask the grid for all of the spacepoints in this specific bin.
      typename traccc::details::spacepoint_grid_types::const_device::
          serialized_storage::const_reference spacepoint_indices =
              sp_grid.bin(phi_bin, z_bin);

      // Loop over all of those spacepoint indices.
      for (unsigned int other_sp_idx : spacepoint_indices) {
        // Get the other spacepoint.
        const edm::spacepoint_collection::const_device::const_proxy_type
            other_sp = spacepoints.at(other_sp_idx);

        // Reject the pair outright if its chord misses either strip pair.
        // The && short circuits, so no calibration is read when the cut is
        // off, and the branch is uniform across the grid.
        if (config.doubletStripCalibrationCut &&
            !doublet_finding_helper::isCompatibleStripDoublet(
                middle_sp, other_sp, strip_calibrations.at(middle_global_idx),
                strip_calibrations.at(other_sp_idx),
                config.doubletStripCalibrationTolerance)) {
          continue;
        }

        // Check if this spacepoint is a compatible "bottom" spacepoint
        // to the thread's "middle" spacepoint.
        if (doublet_finding_helper::isCompatible<
                traccc::details::spacepoint_type::bottom, use_dphi_cut>(
                middle_sp, other_sp, config)) {
          ++n_mb_cand;
        }
        // Check if this spacepoint is a compatible "top" spacepoint to
        // the thread's "middle" spacepoint.
        if (doublet_finding_helper::isCompatible<
                traccc::details::spacepoint_type::top, use_dphi_cut>(
                middle_sp, other_sp, config)) {
          ++n_mt_cand;
        }
      }
    }
  }

  // Add the counts if compatible bottom *AND* top candidates were found for
  // the middle spacepoint in question.
  if ((n_mb_cand > 0) && (n_mt_cand > 0)) {
    // Increment the summary values in the header object.
    vecmem::device_atomic_ref<unsigned int> numMidBot(nMidBot);
    const unsigned int posBot = numMidBot.fetch_add(n_mb_cand);
    vecmem::device_atomic_ref<unsigned int> numMidTop(nMidTop);
    const unsigned int posTop = numMidTop.fetch_add(n_mt_cand);

    // Add the number of candidates for the "current bin".
    doublet_counter.push_back(
        {{static_cast<unsigned int>(middle_sp_idx.first),
          static_cast<unsigned int>(middle_sp_idx.second)},
         n_mb_cand,
         n_mt_cand,
         posBot,
         posTop});
  }
}

}  // namespace traccc::device
