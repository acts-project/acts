// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/clusterization/clustering_config.hpp"
#include "traccc/clusterization/device/ccl_kernel_definitions.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/device/concepts/thread_id.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/silicon_cell_collection.hpp"
#include "traccc/geometry/detector_conditions_description.hpp"
#include "traccc/geometry/detector_design_description.hpp"
#include "traccc/utils/detray_conversion.hpp"

// Vecmem include(s).
#include <vecmem/containers/data/vector_view.hpp>
#include <vecmem/containers/device_vector.hpp>

// System include(s).
#include <algorithm>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>

namespace traccc::device {

/// Get the local position of a cell on a module
///
/// @param cell      The cell to get the position of
/// @param det_descr The (silicon) detector description
/// @return The local position of the centre of the cell
///
template <typename TCell, typename TDesign>
TRACCC_HOST_DEVICE inline vector2 position_from_cell(
    const edm::silicon_cell<TCell>& cell,
    const traccc::detector_design_description_interface<TDesign>& module_dd) {
  // Calculate / construct the local cell position.
  vector2 cell_lower_position = {(module_dd.bin_edges_x()).at(cell.channel0()),
                                 (module_dd.bin_edges_y()).at(cell.channel1())};

  vector2 cell_upper_position = {
      (module_dd.bin_edges_x()).at(cell.channel0() + 1),
      (module_dd.bin_edges_y()).at(cell.channel1() + 1)};

  vector2 cell_middle_position = {
      scalar{0.5f} * (cell_upper_position[0] + cell_lower_position[0]),
      scalar{0.5f} * (cell_upper_position[1] + cell_lower_position[1])};

  return cell_middle_position;
}

/// Function which follows the linked list of a cluster and aggregates its
/// cells into a measurement.
///
/// @param[in] cfg       clustering configuration
/// @param[in] cells     collection of cells
/// @param[in] det_desc  The detector description
/// @param[in] det_cond  The detector conditions description
/// @param[in] fll       linked list of all cells, holding the distance to the
///                      next cell of the same cluster
/// @param[in] cluster_idx index of the first cell of the cluster
/// @param[in] cluster_mod index of the module the cluster is on
/// @param[in] out_idx   index of the measurement that is created
/// @param[out] out      measurement to fill
/// @param[out] disjoint_set Array of unsigned integers of
///                      length $|cells|$ to which an integer is written
///                      identifying the measurement index to which each cell
///                      belongs.
/// @param[out] cluster_size Optional integer which is filled with the size of
///                      the measurement that is created.
///
template <typename index_t>
TRACCC_HOST_DEVICE inline void aggregate_cluster(
    const clustering_config& cfg,
    const edm::silicon_cell_collection::const_device& cells,
    const detector_design_description::const_device& det_desc,
    const detector_conditions_description::const_device& det_cond,
    const vecmem::device_vector<index_t>& fll, const unsigned int cluster_idx,
    const unsigned int cluster_mod, const unsigned int out_idx,
    edm::measurement_collection::device::proxy_type out,
    vecmem::device_vector<unsigned int>& disjoint_set,
    std::optional<std::reference_wrapper<unsigned int>> cluster_size) {
  /*
   * Now, we walk the linked list of the cluster, starting from its first
   * cell. Because the list only ever points forward, every cell of the
   * cluster is visited exactly once.
   *
   * Implemented here is a weighted version of Welford's algorithm. To read
   * more about this algorithm, see the following sources:
   *
   * [1] https://doi.org/10.1080/00401706.1962.10490022
   * [2] The Art of Computer Programming, Donald E. Knuth, second edition,
   * chapter 4.2.2.
   *
   * The core idea of Welford's algorithm is to use the recurrence relation
   *
   * $$\sigma^2_n = (1 - \frac{w_n}{W_n}) \sigma^2_{n-1} + \frac{w_n}{W_n}
   * (x_n - \mu_n) (x_n - \mu_{n-1})$$
   *
   * Which makes the algorithm less prone to catastrophic cancellation and
   * other unwanted effects. In addition, we offset the entire computation
   * by the first cell in the cluster, which brings the entire computation
   * closer to zero where floating point precision is higher. This relies on
   * the following:
   *
   * $$\mu(x_1, \ldots, x_n) = \mu(x_1 - C, \ldots, x_n - C) + C$$
   *
   * and
   *
   * $$\sigma^2(x_1, \ldots, x_n) = \sigma^2(x_1 - C, \ldots, x_n - C)$$
   */
  scalar totalWeight = 0.f;
  point2 mean{0.f, 0.f}, var{0.f, 0.f}, offset{0.f, 0.f}, width{0.f, 0.f},
      pitch{0.f, 0.f};

  unsigned int min_channel0 = std::numeric_limits<unsigned int>::max();
  unsigned int max_channel0 = std::numeric_limits<unsigned int>::lowest();
  unsigned int min_channel1 = std::numeric_limits<unsigned int>::max();
  unsigned int max_channel1 = std::numeric_limits<unsigned int>::lowest();

  const auto module_cd = det_cond.at(cluster_mod);
  const unsigned int design_idx = module_cd.module_to_design_id();
  const auto module_dd = det_desc.at(design_idx);

  unsigned int tmp_cluster_size = 0;

  unsigned int j = cluster_idx;

  while (true) {
    const edm::silicon_cell cell = cells.at(j);
    const channel_id c0 = cell.channel0();
    const channel_id c1 = cell.channel1();
    const scalar activation = cell.activation();

    totalWeight += activation;
    scalar weight_factor = activation / totalWeight;

    point2 cell_position = position_from_cell(cell, module_dd);

    min_channel0 = std::min(min_channel0, c0);
    min_channel1 = std::min(min_channel1, c1);
    max_channel0 = std::max(max_channel0, c0);
    max_channel1 = std::max(max_channel1, c1);

    if (j == cluster_idx) {
      offset = cell_position;
    }

    cell_position = cell_position - offset;

    const point2 diff_old = cell_position - mean;
    mean = mean + diff_old * weight_factor;
    const point2 diff_new = cell_position - mean;

    var[0] = (1.f - weight_factor) * var[0] +
             weight_factor * (diff_old[0] * diff_new[0]);
    var[1] = (1.f - weight_factor) * var[1] +
             weight_factor * (diff_old[1] * diff_new[1]);

    tmp_cluster_size++;

    if (disjoint_set.capacity()) {
      disjoint_set.at(j) = out_idx;
    }

    const index_t delta_j = fll.at(j);

    if (delta_j == std::numeric_limits<index_t>::max()) {
      break;
    } else {
      j += delta_j;
    }
  }

  if (cluster_size.has_value()) {
    (*cluster_size).get() = tmp_cluster_size;
  }

  unsigned int delta0 = (max_channel0 - min_channel0) + 1;
  unsigned int delta1 = (max_channel1 - min_channel1) + 1;

  vector2 cluster_lower_position = {(module_dd.bin_edges_x()).at(min_channel0),
                                    (module_dd.bin_edges_y()).at(min_channel1)};

  vector2 cluster_upper_position = {
      (module_dd.bin_edges_x()).at(max_channel0 + 1),
      (module_dd.bin_edges_y()).at(max_channel1 + 1)};

  width[0] = cluster_upper_position[0] - cluster_lower_position[0];
  width[1] = cluster_upper_position[1] - cluster_lower_position[1];

  pitch[0] = width[0] / static_cast<float>(delta0);
  pitch[1] = width[1] / static_cast<float>(delta1);

  const point2 position_var{pitch[0] * pitch[0] / static_cast<scalar>(12.),
                            pitch[1] * pitch[1] / static_cast<scalar>(12.)};

  /*
   * Fill output vector with calculated cluster properties
   */
  const auto position = mean + offset + module_cd.measurement_translation();
  out.local_position() = utils::to_float_array<default_algebra>(position);
  out.local_variance() = utils::to_float_array<default_algebra>(position_var);
  out.charge_variance() = utils::to_float_array<default_algebra>(var);
  out.surface_link() = module_cd.geometry_id();
  // Set a unique identifier for the measurement as the index
  // of the first cell of the cluster.
  out.identifier() = out_idx;
  // Set the dimensionality of the measurement.
  out.dimensions() = module_dd.dimensions();
  // Set the measurement's subspace.
  out.set_subspace(module_dd.subspace());
  // Set the index of the cluster that would be created for this measurement
  out.cluster_index() = out_idx;

  if (cfg.diameter_strategy == clustering_diameter_strategy::CHANNEL0) {
    out.diameter() = static_cast<float>(width[0]);
  } else if (cfg.diameter_strategy == clustering_diameter_strategy::CHANNEL1) {
    out.diameter() = static_cast<float>(width[1]);
  } else if (cfg.diameter_strategy == clustering_diameter_strategy::MAXIMUM) {
    out.diameter() = static_cast<float>(std::max(width[0], width[1]));
  } else if (cfg.diameter_strategy == clustering_diameter_strategy::DIAGONAL) {
    out.diameter() = static_cast<float>(
        math::sqrt(width[0] * width[0] + width[1] * width[1]));
  }
}

/// Function which turns the clusters found by @c ccl_kernel into
/// measurements, one cluster per thread.
///
/// Measurement $i$ is created from the cluster described by the $i$-th
/// element of @c cluster_keys_view, so the output follows the order of the
/// (sorted) keys.
///
/// @param[in] cfg clustering configuration
/// @param[in] thread_id a thread identifier object
/// @param[in] n_measurements number of clusters, and therefore measurements
/// @param[in] cells_view    collection of cells
/// @param[in] det_descr_view The detector segmentation description
/// @param[in] det_cond_view The detector conditions description
/// @param[in] cluster_linked_list_view linked list of all cells, as written
///     by @c ccl_kernel
/// @param[in] cluster_keys_view cluster keys, as written by @c ccl_kernel;
///     only the first @c n_measurements elements are read
/// @param[out] disjoint_set_view Array of unsigned integers of
///     length $|cells|$ to which an integer is written identifying the
///     measurement index to which each cell belongs.
/// @param[out] cluster_size_view Array of unsigned integers of
///     size $|cells|$; the first $N$ elements - where $N$ is the number of
///     output measurements - will have their value set to the size of the
///     corresponding measurement.
/// @param[out] measurements_view collection of measurements
template <device::concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void aggregate_cluster_kernel(
    const clustering_config cfg, const thread_id_t& thread_id,
    const unsigned int n_measurements,
    const edm::silicon_cell_collection::const_view& cells_view,
    const detector_design_description::const_view& det_descr_view,
    const detector_conditions_description::const_view& det_cond_view,
    const vecmem::data::vector_view<const details::index_t>
        cluster_linked_list_view,
    const vecmem::data::vector_view<const std::uint64_t> cluster_keys_view,
    vecmem::data::vector_view<unsigned int> disjoint_set_view,
    vecmem::data::vector_view<unsigned int> cluster_size_view,
    edm::measurement_collection::view measurements_view) {
  const auto idx = thread_id.getGlobalThreadIdX();

  if (idx >= n_measurements) {
    return;
  }

  const edm::silicon_cell_collection::const_device cells_device(cells_view);
  const detector_design_description::const_device det_desc(det_descr_view);
  const detector_conditions_description::const_device det_cond(det_cond_view);
  const vecmem::device_vector<const details::index_t> cluster_linked_list(
      cluster_linked_list_view);
  edm::measurement_collection::device measurements_device(measurements_view);
  vecmem::device_vector<unsigned int> disjoint_set(disjoint_set_view);
  vecmem::device_vector<unsigned int> cluster_size(cluster_size_view);

  const auto cluster_key = cluster_keys_view.ptr()[idx];
  const unsigned int cluster_idx =
      static_cast<unsigned int>(cluster_key & 0xFFFFFFFF);
  const unsigned int cluster_mod = cells_device.module_index().at(cluster_idx);

  aggregate_cluster(
      cfg, cells_device, det_desc, det_cond, cluster_linked_list, cluster_idx,
      cluster_mod, idx, measurements_device.at(idx), disjoint_set,
      (cluster_size.capacity()
           ? std::optional<std::reference_wrapper<unsigned int>>{cluster_size
                                                                     .at(idx)}
           : std::nullopt));
}

}  // namespace traccc::device
