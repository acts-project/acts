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
#include <vecmem/containers/data/vector_view.hpp>

namespace traccc::device {

/// Fit of a path at the innermost node the tracking filter reached
struct gbts_path_fit {
  /// Azimuthal angle of the direction, outwards
  float phi;
  /// cot(theta) of the direction
  float cot_theta;
  /// Charge over transverse momentum
  float q_over_pt;
  /// Edges the fit took; it ended at this node, counted from the outermost
  unsigned int length;
};

/// (Global Event Data) Payload for the @c traccc::device::gbts_fill_path_store
/// function
struct gbts_fill_path_store_payload {
  /// Capacity of the path store (maximum number of paths)
  unsigned int nPathsMax;
  /// Expected number of paths, only used to size the kernel launch
  unsigned int nPathsGrid;
  /// Device-side number of paths (clamped to nPathsMax by the kernel)
  vecmem::data::vector_view<const unsigned int> path_count;
  /// Number of edges in the compacted graph
  unsigned int nConnectedEdges;
  /// Capacity of the compacted graph, the column stride of output_graph
  unsigned int nConnectedEdgesMax;
  /// Output: per-path (edge index, parent path-store index or -1) entries
  vecmem::data::vector_view<int2> path_store;
  /// Compacted graph (read for per-edge neighbour lookup)
  vecmem::data::vector_view<const unsigned int> output_graph;
  /// (node1, node2) original spacepoint indices per compacted edge
  vecmem::data::vector_view<const uint2> output_edge_nodes;
  /// Number of neighbours per compacted edge
  vecmem::data::vector_view<const unsigned char> output_num_neighbours;
  /// Per-edge CCA level array
  vecmem::data::vector_view<const unsigned char> levels;
  /// Per-edge (subtree path count, terminus flag) from CCA
  vecmem::data::vector_view<const int2> outgoing_paths;
  /// Inclusive prefix sum of the per-edge path counts
  vecmem::data::vector_view<const unsigned int> path_counts;
  /// Output: seed proposals, initialised to (-1, -1) per path
  vecmem::data::vector_view<int2> seed_proposals;
  /// Output: seed ambiguity flags, initialised to 0 per path
  vecmem::data::vector_view<char> seed_ambiguity;
  /// @name Segment fit of the path
  /// @{
  /// Bin pair (link) index per compacted edge
  vecmem::data::vector_view<const unsigned int> edge_link;
  /// Per bin pair, its link: min_seed_level is the minimum number of fitted
  /// edges of a path whose root edge is on it
  vecmem::data::vector_view<const gbts_bin_link> bin_links;
  /// Reduced (x, y, z, w) per original spacepoint
  vecmem::data::vector_view<const float4> reducedSP;
  /// Tracking filter parameters
  traccc::gbts_fit_segments_params gbts_fit_segments_params;
  /// z0 range at the beamline, as for the graph making
  float min_z0;
  float max_z0;
  /// Output: the fit of every path that makes a seed proposal; empty when
  /// no parameters are asked for
  vecmem::data::vector_view<gbts_path_fit> path_fits;
  /// In/out: per-edge highest seed bid (zeroed on entry)
  vecmem::data::vector_view<unsigned long long int> edge_bids;
  /// @}
};

/// @brief Fill the path store and fit every path.
///
/// The paths of a terminus edge are stored in preorder. One thread per path
/// finds its terminus edge by binary search on the path offsets, descends to
/// the edge the path ends at, fits the path and bids for that edge.
///
/// @param[in] thread_id Thread identifier for the kernel launch
/// @param[in] payload   The global memory payload
///
template <concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void gbts_fill_path_store(
    const thread_id_t& thread_id, const gbts_fill_path_store_payload& payload);

}  // namespace traccc::device

#include "traccc/gbts_seeding/device/impl/gbts_fill_path_store.ipp"
