// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "../../utils/global_index.hpp"
#include "fill_vectors.cuh"

// Project include(s).
#include "traccc/ambiguity_resolution/ambiguity_resolution_config.hpp"

// VecMem include(s).
#include <vecmem/containers/device_vector.hpp>
#include <vecmem/containers/jagged_device_vector.hpp>

namespace traccc::cuda::kernels {

__global__ void fill_vectors(const ambiguity_resolution_config cfg,
                             device::fill_vectors_payload payload) {
  const edm::track_container<default_algebra>::const_device track_candidates(
      payload.tracks_view);

  const auto globalIndex = details::global_index1();
  if (globalIndex >= track_candidates.tracks.size()) {
    return;
  }

  const auto track = track_candidates.tracks.at(globalIndex);

  vecmem::jagged_device_vector<measurement_id_type> meas_ids(
      payload.meas_ids_view);
  vecmem::device_vector<measurement_id_type> flat_meas_ids(
      payload.flat_meas_ids_view);
  vecmem::device_vector<traccc::scalar> pvals(payload.pvals_view);
  vecmem::device_vector<unsigned int> n_meas(payload.n_meas_view);
  vecmem::device_vector<int> status(payload.status_view);

  pvals.at(globalIndex) = track.pval();

  if (track.constituent_links().size() < cfg.min_meas_per_track) {
    status.at(globalIndex) = 0;
  } else {
    for (const auto& [type, idx] :
         track_candidates.tracks.constituent_links().at(globalIndex)) {
      // With a smoother, the links point to track states instead of
      // measurements
      const measurement_id_type meas_idx =
          (type == edm::track_constituent_link::track_state)
              ? track_candidates.states.at(idx).measurement_index()
              : idx;
      meas_ids.at(globalIndex).push_back(meas_idx);
      flat_meas_ids.push_back(meas_idx);
    }
    n_meas.at(globalIndex) = track.constituent_links().size();
  }
}
}  // namespace traccc::cuda::kernels
