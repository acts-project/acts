// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "traccc/definitions/qualifiers.hpp"
#include "traccc/device/concepts/barrier.hpp"
#include "traccc/device/global_index.hpp"

#include <cassert>
#include <cstddef>

namespace traccc::device {

struct subgroup_hit_count {
  unsigned int rank;
  unsigned int count;
};

/// Compact one wedge per block in increasing hit-ID order.
///
/// The backend supplies full subgroups, indexed in the block by id() and
/// within the subgroup by lane_id(). Every lane calls rank_and_count(), which
/// returns the number of matching earlier lanes and the total matches.
/// subgroup_counts has one shared slot per subgroup.
template <unsigned int block_size, typename subgroup_t,
          concepts::barrier barrier_t>
TRACCC_HOST_DEVICE inline void build_wedge_hit_lists(
    unsigned int wedge, const subgroup_t& subgroup, const barrier_t& barrier,
    unsigned int* subgroup_counts, const unsigned long long* wedge_masks,
    unsigned int n_spacepoints, global_index_t* wedge_hit_counts,
    global_index_t* wedge_hit_ids) {
  const unsigned int subgroup_size = subgroup.size();
  assert(subgroup_size != 0u && block_size % subgroup_size == 0u);
  const unsigned int subgroups = block_size / subgroup_size;
  const unsigned int group_id = subgroup.id();
  const unsigned int lane = subgroup.lane_id();
  const unsigned int local_index = group_id * subgroup_size + lane;
  const unsigned long long wedge_bit = 1ULL << wedge;
  auto* const output =
      wedge_hit_ids + static_cast<std::size_t>(wedge) * n_spacepoints;

  unsigned int written = 0u;
  for (std::size_t base = 0u; base < n_spacepoints; base += block_size) {
    const auto hit = base + local_index;
    const bool keep =
        hit < n_spacepoints && (wedge_masks[hit] & wedge_bit) != 0ULL;
    const auto [rank, count] = subgroup.rank_and_count(keep);
    if (lane == 0u) {
      subgroup_counts[group_id] = count;
    }
    barrier.blockBarrier();

    unsigned int subgroup_offset = 0u;
    unsigned int tile_count = 0u;
    for (unsigned int i = 0u; i < subgroups; ++i) {
      if (i == group_id) {
        subgroup_offset = tile_count;
      }
      tile_count += subgroup_counts[i];
    }

    if (keep) {
      output[written + subgroup_offset + rank] = static_cast<global_index_t>(hit);
    }
    written += tile_count;
    // Finish reading the counts before the next tile overwrites them.
    barrier.blockBarrier();
  }
  if (local_index == 0u) {
    wedge_hit_counts[wedge] = written;
  }
}

}  // namespace traccc::device
