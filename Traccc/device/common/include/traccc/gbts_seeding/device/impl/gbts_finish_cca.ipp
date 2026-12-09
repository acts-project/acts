// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/device/concepts/thread_id.hpp"
#include "traccc/gbts_seeding/gbts_seeding_config.hpp"
#include "traccc/gbts_seeding/gbts_types.hpp"

// VecMem include(s).
#include <vecmem/containers/device_vector.hpp>

namespace traccc::device {

template <concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void gbts_finish_cca(
    const thread_id_t& thread_id, const gbts_finish_cca_payload& payload) {
  const vecmem::device_vector<const unsigned int> d_output_graph(
      payload.output_graph);
  const vecmem::device_vector<const unsigned char> d_output_num_neighbours(
      payload.output_num_neighbours);
  const vecmem::device_vector<const unsigned char> d_levels(payload.levels);
  const vecmem::device_vector<const unsigned int> d_edge_link(
      payload.edge_link);
  const vecmem::device_vector<const gbts_bin_link> d_bin_links(
      payload.bin_links);
  vecmem::device_vector<int2> d_outgoing_paths(payload.outgoing_paths);
  vecmem::device_vector<unsigned char> d_has_parent(payload.has_parent);

  // Column-major output graph: neighbour k of an edge is in column k.
  const unsigned int nei_stride = payload.nConnectedEdgesMax;

  const unsigned int globalIdx = thread_id.getGlobalThreadIdX();
  const unsigned int blockDimX = thread_id.getBlockDimX();
  const unsigned int gridDimX = thread_id.getGridDimX();

  for (unsigned int globalIndex = globalIdx;
       globalIndex < payload.nConnectedEdges;
       globalIndex += blockDimX * gridDimX) {
    const unsigned char level = d_levels[globalIndex];
    if (level > gbts_consts::max_seed_candidate_length) {
      // Longest path exceeds max_seed_candidate_length edges.
      d_outgoing_paths[globalIndex] = int2{0, -1};
      continue;
    }
    const unsigned int nNei = d_output_num_neighbours[globalIndex];
    for (unsigned int k = 0u; k < nNei; ++k) {
      const unsigned int child = d_output_graph[k * nei_stride + globalIndex];
      // a child further down belongs to a longer path and stays a root
      if (d_levels[child] + 1u == level) {
        d_has_parent[child] = 1u;
      }
    }
    d_outgoing_paths[globalIndex].y =
        static_cast<int>(level >=
                         d_bin_links[d_edge_link[globalIndex]].min_seed_level) -
        1;
  }
}

}  // namespace traccc::device
