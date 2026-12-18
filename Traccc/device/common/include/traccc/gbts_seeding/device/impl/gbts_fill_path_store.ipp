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
#include "traccc/gbts_seeding/device/details/gbts_fit_segments.hpp"
#include "traccc/gbts_seeding/gbts_seeding_config.hpp"
#include "traccc/gbts_seeding/gbts_types.hpp"

// VecMem include(s).
#include <vecmem/containers/device_vector.hpp>
#include <vecmem/memory/device_atomic_ref.hpp>

// Detray include(s).
#include <detray/utils/find_bound.hpp>

// System include(s).
#include <limits>

namespace traccc::device {

template <concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void gbts_fill_path_store(
    const thread_id_t& thread_id, const gbts_fill_path_store_payload& payload) {
  vecmem::device_vector<int2> d_path_store(payload.path_store);
  const vecmem::device_vector<const unsigned int> d_output_graph(
      payload.output_graph);
  const vecmem::device_vector<const uint2> d_output_edge_nodes(
      payload.output_edge_nodes);
  const vecmem::device_vector<const unsigned char> d_output_num_neighbours(
      payload.output_num_neighbours);
  const vecmem::device_vector<const unsigned char> d_levels(payload.levels);
  const vecmem::device_vector<const unsigned int> d_edge_link(
      payload.edge_link);
  const vecmem::device_vector<const gbts_bin_link> d_bin_links(
      payload.bin_links);
  const vecmem::device_vector<const int2> d_outgoing_paths(
      payload.outgoing_paths);
  const vecmem::device_vector<const unsigned int> d_path_counts(
      payload.path_counts);
  vecmem::device_vector<int2> d_seed_proposals(payload.seed_proposals);
  vecmem::device_vector<char> d_seed_ambiguity(payload.seed_ambiguity);
  vecmem::device_vector<unsigned long long int> d_edge_bids(payload.edge_bids);
  const vecmem::device_vector<const float4> d_sp_reduced(payload.reducedSP);
  vecmem::device_vector<gbts_path_fit> d_path_fits(payload.path_fits);
  const gbts_fit_segments_params& fit_params = payload.gbts_fit_segments_params;

  // Column-major output graph: neighbour k of an edge is in column k.
  const unsigned int nei_stride = payload.nConnectedEdgesMax;

  const unsigned int globalIdx = thread_id.getGlobalThreadIdX();
  const unsigned int blockDimX = thread_id.getBlockDimX();
  const unsigned int gridDimX = thread_id.getGridDimX();

  const unsigned int path_count =
      vecmem::device_vector<const unsigned int>(payload.path_count)[0];
  const unsigned int nPaths =
      (path_count < payload.nPathsMax) ? path_count : payload.nPathsMax;
  for (unsigned int path_idx = globalIdx; path_idx < nPaths;
       path_idx += blockDimX * gridDimX) {
    const unsigned int root = static_cast<unsigned int>(
        detray::detail::upper_bound(
            d_path_counts.begin(),
            d_path_counts.begin() + payload.nConnectedEdges, path_idx) -
        d_path_counts.begin());
    const unsigned int base =
        d_path_counts[root] -
        (1u + static_cast<unsigned int>(d_outgoing_paths[root].x));

    // Descend the preorder layout to the edge this path ends at.
    unsigned int cur_edge = root;
    unsigned int cur_path_idx = base;
    unsigned int offset = path_idx - base;
    int parent_path_idx = -1;
    // The edges of the path, root first.
    unsigned int chain[gbts_consts::max_seed_candidate_length + 1u];
    unsigned int depth = 1u;
    chain[0] = root;
    while (offset > 0u) {
      --offset;
      const unsigned int nNei = d_output_num_neighbours[cur_edge];
      const unsigned char level = d_levels[cur_edge];
      unsigned int acc = 0u;
      bool found = false;
      for (unsigned int k = 0u; k < nNei; ++k) {
        const unsigned int child = d_output_graph[k * nei_stride + cur_edge];
        if (level != d_levels[child] + 1u) {
          continue;
        }
        const unsigned int size =
            1u + static_cast<unsigned int>(d_outgoing_paths[child].x);
        if (offset < size) {
          parent_path_idx = static_cast<int>(cur_path_idx);
          cur_path_idx = cur_path_idx + 1u + acc;
          cur_edge = child;
          if (depth < gbts_consts::max_seed_candidate_length + 1u) {
            chain[depth++] = child;
          }
          found = true;
          break;
        }
        offset -= size;
        acc += size;
      }
      if (!found) {
        break;
      }
    }
    d_path_store[path_idx] = int2{static_cast<int>(cur_edge), parent_path_idx};
    d_seed_proposals[path_idx] = int2{-1, -1};

    // Segment fit of the path, leaf to root. A single edge is never a seed.
    if (parent_path_idx < 0) {
      continue;
    }
    // Start at the outer node of the head edge, update with its inner node
    // and then with the inner node of every edge further in.
    const unsigned int head = chain[depth - 1u];
    const uint2 head_nodes = d_output_edge_nodes[head];
    traccc::float4 outer = d_sp_reduced[head_nodes.x];
    traccc::float4 inner = d_sp_reduced[head_nodes.y];
    details::edgeState state;
    state.initialize(inner, outer, fit_params);
    if (!details::gbts_kalman_update(state, inner, outer,
                                     d_bin_links[d_edge_link[head]], fit_params,
                                     payload.min_z0, payload.max_z0)) {
      continue;
    }
    unsigned char length = 1;
    for (unsigned int i = depth - 1u; i > 0u; --i) {
      const unsigned int edge = chain[i - 1u];
      outer = inner;
      inner = d_sp_reduced[d_output_edge_nodes[edge].y];
      if (!details::gbts_kalman_update(
              state, inner, outer, d_bin_links[d_edge_link[edge]], fit_params,
              payload.min_z0, payload.max_z0)) {
        break;
      }
      length++;
    }
    if (length < d_bin_links[d_edge_link[root]].min_seed_level) {
      continue;
    }
    // can cut more strongly now the fit is done
    if (fit_params.post_fit_q_over_pt_factor > 0.f &&
        math::fabs(state.transverse[2]) * fit_params.post_fit_q_over_pt_factor >
            fit_params.max_q_over_pt) {
      continue;
    }
    if (!d_path_fits.empty()) {
      // the track finding cannot start from a fit without a finite, non-zero
      // q/pT, so such a path makes no seed
      const float absQOverPt = math::fabs(state.transverse[2]);
      if (!(absQOverPt > 0.f &&
            absQOverPt <= std::numeric_limits<float>::max())) {
        continue;
      }
      // (cos(phi), sin(phi)) against the head edge, turned to global and
      // outwards: against the direction of the state
      const float edgeCosPhi =
          math::sqrt(1.f - state.transverse[1] * state.transverse[1]);
      const float directionX =
          edgeCosPhi * state.cosAngle - state.transverse[1] * state.sinAngle;
      const float directionY =
          edgeCosPhi * state.sinAngle + state.transverse[1] * state.cosAngle;
      d_path_fits[path_idx] =
          gbts_path_fit{.phi = math::atan2(-directionY, -directionX),
                        .cot_theta = state.longitudinal[1],
                        .q_over_pt = state.transverse[2],
                        .length = length};
    }
    const int qual = static_cast<int>(fit_params.qual_scale * state.score);
    d_seed_proposals[path_idx] = int2{qual, static_cast<int>(path_idx)};

    // Bid for the path's last edge. The loser is marked ambiguous.
    const unsigned long long int seed_bid =
        (static_cast<unsigned long long int>(qual) << 32) |
        static_cast<unsigned long long int>(path_idx);
    const unsigned long long int competing_offer =
        vecmem::device_atomic_ref<unsigned long long int>(d_edge_bids[cur_edge])
            .fetch_max(seed_bid);
    if (competing_offer > seed_bid) {
      d_seed_ambiguity[path_idx] = -1;
    } else if (competing_offer != 0ull) {
      d_seed_ambiguity[static_cast<unsigned int>(competing_offer &
                                                 0xFFFFFFFFull)] = -1;
    }
  }
}

}  // namespace traccc::device
