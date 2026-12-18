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
#include "traccc/device/global_index.hpp"
#include "traccc/edm/silicon_cell_collection.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>
#include <vecmem/containers/device_vector.hpp>

// System include(s).
#include <cassert>
#include <cstdint>

namespace traccc::device {

/// Key type used for sorting the cells.
///
/// A single 64 bit key, holding the module index of the cell in the upper 32
/// bits, followed by its channel1 and channel0 values in 16 bits each. Sorting
/// by this key orders the cells by module, then by channel1, then by channel0,
/// which is the order expected by the CCL kernel.
///
/// Unlike the dedicated CUDA cell sorting kernel, sorting all cells by this
/// key does not require the cells of each module to be contiguous in the
/// input, and it also orders the modules themselves.
///
using cell_sort_key_t = std::uint64_t;

/// Fill the sorting keys and the index sequence of the cells.
///
/// @param[in]  globalIndex  The index of the current thread
/// @param[in]  num_cells    The number of cells to sort
/// @param[in]  cells_view   The unsorted cells
/// @param[out] keys_view    The sorting keys of the cells
/// @param[out] indices_view The cell indices to be sorted
///
TRACCC_HOST_DEVICE inline void fill_cell_sort_keys(
    const global_index_t globalIndex, const unsigned int num_cells,
    const edm::silicon_cell_collection::const_view& cells_view,
    vecmem::data::vector_view<cell_sort_key_t> keys_view,
    vecmem::data::vector_view<unsigned int> indices_view) {
  if (globalIndex >= num_cells) {
    return;
  }
  const edm::silicon_cell_collection::const_device cells{cells_view};
  vecmem::device_vector<cell_sort_key_t> keys{keys_view};
  vecmem::device_vector<unsigned int> indices{indices_view};

  const auto cell = cells.at(globalIndex);
  assert(cell.channel0() <= 0xFFFFu);
  assert(cell.channel1() <= 0xFFFFu);
  keys.at(globalIndex) =
      (static_cast<cell_sort_key_t>(cell.module_index()) << 32u) |
      (static_cast<cell_sort_key_t>(cell.channel1() & 0xFFFFu) << 16u) |
      static_cast<cell_sort_key_t>(cell.channel0() & 0xFFFFu);
  indices.at(globalIndex) = globalIndex;
}

/// Fill the output collection with the sorted cells.
///
/// @param[in]  globalIndex         The index of the current thread
/// @param[in]  num_cells           The number of cells to sort
/// @param[in]  cells_view          The unsorted cells
/// @param[out] sorted_cells_view   The sorted cells
/// @param[in]  sorted_indices_view The sorted cell indices
///
TRACCC_HOST_DEVICE inline void fill_sorted_cells(
    const global_index_t globalIndex, const unsigned int num_cells,
    const edm::silicon_cell_collection::const_view& cells_view,
    edm::silicon_cell_collection::view sorted_cells_view,
    const vecmem::data::vector_view<const unsigned int>& sorted_indices_view) {
  if (globalIndex >= num_cells) {
    return;
  }
  const edm::silicon_cell_collection::const_device cells{cells_view};
  edm::silicon_cell_collection::device sorted_cells{sorted_cells_view};
  const vecmem::device_vector<const unsigned int> sorted_indices{
      sorted_indices_view};
  sorted_cells.at(globalIndex) = cells.at(sorted_indices.at(globalIndex));
}

}  // namespace traccc::device
