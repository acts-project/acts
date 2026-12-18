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

/// (Global Event Data) Payload for the @c traccc::device::gbts_finish_cca
/// function
struct gbts_finish_cca_payload {
  /// Number of edges in the compacted graph
  unsigned int nConnectedEdges;
  /// Capacity of the compacted graph, the column stride of output_graph
  unsigned int nConnectedEdgesMax;
  /// Bin pair (link) index per compacted edge
  vecmem::data::vector_view<const unsigned int> edge_link;
  /// Per bin pair, its link: min_seed_level is the minimum level (path
  /// length in edges) of a seed root on it
  vecmem::data::vector_view<const gbts_bin_link> bin_links;
  /// Compacted graph from gbts_compress_graph
  vecmem::data::vector_view<const unsigned int> output_graph;
  /// Number of neighbours per compacted edge
  vecmem::data::vector_view<const unsigned char> output_num_neighbours;
  /// Per-edge level from gbts_run_cca_iteration
  vecmem::data::vector_view<const unsigned char> levels;
  /// In/out: per-edge (subtree path count, terminus flag: 0 = seed root
  /// candidate, -1 = too short or not settled)
  vecmem::data::vector_view<int2> outgoing_paths;
  /// Output: per-edge "has a parent" mark, zero-initialised
  vecmem::data::vector_view<unsigned char> has_parent;
};

/// @brief Write the parent marks and terminus flags of the settled edges.
///
/// Run once after the sweeps of gbts_run_cca_iteration. Every settled edge
/// marks its neighbours one level below it as having a parent, so a neighbour
/// further below stays a root, and gets its terminus flag from its level. An
/// edge whose longest path exceeds max_seed_candidate_length edges is not a
/// root and marks nobody, which truncates the path.
///
/// @param[in] thread_id Thread identifier for the kernel launch
/// @param[in] payload   The global memory payload
///
template <concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void gbts_finish_cca(
    const thread_id_t& thread_id, const gbts_finish_cca_payload& payload);

}  // namespace traccc::device

#include "traccc/gbts_seeding/device/impl/gbts_finish_cca.ipp"
