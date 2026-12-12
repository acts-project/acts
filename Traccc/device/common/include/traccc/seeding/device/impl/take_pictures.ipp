// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "traccc/device/global_index.hpp"
#include "traccc/seeding/device/impl/hough_seeding_utilities.ipp"
#include "vecmem/containers/device_vector.hpp"
#include "vecmem/containers/jagged_device_vector.hpp"

namespace traccc::device {

inline constexpr unsigned int hough_picture_side = 32u;

template <unsigned int column_stride = hough_picture_side>
TRACCC_HOST_DEVICE inline void take_pictures(
    const global_index_t globalIndex, const global_index_t colIndex,
    const global_index_t rowIndex, const global_index_t n_cols,
    const global_index_t n_rows, const unsigned int n_maxima,
    const vecmem::data::vector_view<const unsigned short>& houghplanes_view,
    const vecmem::data::vector_view<const scalar>& edges_x_view,
    const vecmem::data::jagged_vector_view<const global_index_t>&
        maxima_index_view,
    vecmem::data::jagged_vector_view<scalar>& images_view,
    vecmem::data::vector_view<scalar>& maxima_x_view) {
  static_assert(column_stride > 0u && hough_picture_side % column_stride == 0u);

  if (globalIndex >= n_maxima) {
    return;
  }

  const vecmem::device_vector<const scalar> edges_x(edges_x_view);
  const vecmem::device_vector<const unsigned short> houghplanes(
      houghplanes_view);
  const vecmem::jagged_device_vector<const global_index_t> maxima_index(
      maxima_index_view);
  vecmem::jagged_device_vector<scalar> images(images_view);

  // deduce the correct index
  const auto [wedge_idx, element_idx] =
      get_wedge_element<global_index_t>(globalIndex, maxima_index);

  const global_index_t maxima_idx = maxima_index[wedge_idx][element_idx];
  const auto [col, row] = get_col_row(maxima_idx, n_cols, n_rows);
  const int wedge_height = static_cast<int>(n_rows);
  constexpr int half_picture = static_cast<int>(hough_picture_side / 2u);
  int y = (static_cast<int>(row) + static_cast<int>(rowIndex) - half_picture) %
          wedge_height;
  if (y < 0) {
    y += wedge_height;
  }

  const int wedge_width = static_cast<int>(n_cols);
  const global_index_t wedge_offset = wedge_idx * n_cols * n_rows;
  auto image = images[globalIndex];
  constexpr scalar normalization = 1.f / 256.f;
  // Columns handled by the same thread share the wrapped row.
  for (unsigned int offset = 0u; offset < hough_picture_side;
       offset += column_stride) {
    const unsigned int image_col = colIndex + offset;
    const global_index_t output_index =
        image_col * hough_picture_side + rowIndex;
    const int x =
        static_cast<int>(col) + static_cast<int>(image_col) - half_picture;
    if (x < 0 || x >= wedge_width) {
      image[output_index] = scalar{0};
      continue;
    }

    const global_index_t input_index = wedge_offset +
                                       static_cast<global_index_t>(x) * n_rows +
                                       static_cast<global_index_t>(y);
    image[output_index] =
        static_cast<scalar>(houghplanes[input_index]) * normalization;
  }

  if (colIndex == 0 && rowIndex == 0) {
    vecmem::device_vector<scalar> maxima_x(maxima_x_view);
    maxima_x[globalIndex] = 0.50f * (edges_x[col] + edges_x[col + 1]);
  }
}

}  // namespace traccc::device
