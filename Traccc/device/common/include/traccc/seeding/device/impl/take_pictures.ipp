// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <mutex>

#include "traccc/device/global_index.hpp"
#include "traccc/device/mutex.hpp"
#include "traccc/device/unique_lock.hpp"
#include "vecmem/memory/device_atomic_ref.hpp"

namespace traccc::device {

TRACCC_HOST_DEVICE
inline void take_the_picture(
    const global_index_t index, const global_index_t n_cols,
    const global_index_t n_rows, const int width, const int height,
    const int ix, const int iy, const unsigned short* wedge,
    vecmem::jagged_device_vector<scalar>::reference image) {
  // Same scaling as the training data.
  static constexpr scalar normalization = 1.f / 12.f;
  const int wedge_width = static_cast<int>(n_cols);
  const int wedge_height = static_cast<int>(n_rows);

  const auto [col, row] = get_col_row(index, n_cols, n_rows);
  const int center_x = static_cast<int>(col);
  const int center_y = static_cast<int>(row);

  const global_index_t output_index =
      static_cast<global_index_t>(iy) * width + ix;
  const int x = center_x + ix - width / 2;
  if (x < 0 || x >= wedge_width) {
    image[output_index] = scalar{0};
    return;
  }

  int y = (center_y + iy - height / 2) % wedge_height;
  if (y < 0) {
    y += wedge_height;
  }

  const global_index_t input_index =
      static_cast<global_index_t>(x) * wedge_height + y;
  image[output_index] = static_cast<scalar>(wedge[input_index]) * normalization;
}

TRACCC_HOST_DEVICE
inline void take_pictures(
    const global_index_t globalIndex, const global_index_t colIndex,
    const global_index_t rowIndex, const global_index_t n_cols,
    const global_index_t n_rows, const unsigned int n_maxima,
    const vecmem::data::vector_view<const unsigned short>& houghplanes_view,
    const vecmem::data::vector_view<const scalar>& edges_x_view,
    const vecmem::data::jagged_vector_view<const global_index_t>&
        maxima_index_view,
    vecmem::data::jagged_vector_view<scalar>& images_view,
    vecmem::data::vector_view<scalar>& maxima_x_view) {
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

  // get variables
  const global_index_t maxima_idx = maxima_index[wedge_idx][element_idx];
  take_the_picture(maxima_idx, n_cols, n_rows, 32, 32, colIndex, rowIndex,
                   &houghplanes[wedge_idx * n_cols * n_rows],
                   images[globalIndex]);

  if (colIndex == 0 && rowIndex == 0) {
    vecmem::device_vector<scalar> maxima_x(maxima_x_view);
    const auto [col, _] = get_col_row(maxima_idx, n_cols, n_rows);
    maxima_x[globalIndex] =
        static_cast<scalar>(col) / static_cast<scalar>(n_cols);
  }
}

}  // namespace traccc::device
