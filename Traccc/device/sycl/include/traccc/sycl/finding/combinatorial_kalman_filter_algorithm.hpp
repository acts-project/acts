// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/sycl/utils/algorithm_base.hpp"
#include "traccc/sycl/utils/await.hpp"

// Project include(s).
#include "traccc/finding/device/combinatorial_kalman_filter_algorithm.hpp"
#include "traccc/sycl/fitting/kalman_fitting_algorithm.hpp"

// System include(s).
#include <memory>

namespace traccc::sycl {

/// @copydoc traccc::device::combinatorial_kalman_filter_algorithm
class combinatorial_kalman_filter_algorithm
    : public device::combinatorial_kalman_filter_algorithm,
      public sycl::algorithm_base {
 public:
  /// Constructor with the algorithm's configuration
  combinatorial_kalman_filter_algorithm(
      const finding_config& config, const traccc::memory_resource& mr,
      const vecmem::copy& copy, queue_wrapper& queue,
      std::unique_ptr<const Logger> logger = getDummyLogger().clone(),
      std::unique_ptr<traccc::sycl::kalman_fitting_algorithm> kf_fitter =
          nullptr,
      await_function_type await_func = await_sync_event);

 private:
  /// @name Function(s) inherited from
  ///       @c traccc::device::combinatorial_kalman_filter_algorithm
  /// @{

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::input_is_valid
  bool input_is_valid(const edm::measurement_collection::const_view&
                          measurements) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::build_measurement_ranges_buffer
  vecmem::data::vector_buffer<
      edm::measurement_collection::const_view::size_type>
  build_measurement_ranges_buffer(
      const detector_buffer& det,
      const edm::measurement_collection::const_view::size_type n_measurements,
      const edm::measurement_collection::const_view& measurements)
      const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::progressive_kalman_filter_kernel
  void progressive_kalman_filter_kernel(
      unsigned int n_threads, const finding_config& config,
      const detector_buffer& det, const magnetic_field& bfield,
      const device::progressive_kalman_filter_payload& payload,
      const device::kalman_fitting_algorithm::fit_payload& smoothing_payload)
      const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::find_tracks_kernel
  void find_tracks_kernel(
      unsigned int n_threads, const finding_config& config,
      const detector_buffer& det,
      const device::find_tracks_payload& payload) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::condense_tracks_kernel
  void condense_tracks_kernel(
      unsigned int n_threads,
      const vecmem::data::vector_view<const unsigned int>&
          out_params_per_in_param,
      vecmem::data::vector_view<unsigned int>& params_index,
      const device::condense_tracks_payload& payload) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::fill_finding_duplicate_removal_sort_keys_kernel
  void fill_finding_duplicate_removal_sort_keys_kernel(
      unsigned int n_threads,
      const device::fill_finding_duplicate_removal_sort_keys_payload& payload)
      const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::sort_param_ids_by_last_measurement
  void sort_param_ids_by_last_measurement(
      vecmem::data::vector_view<unsigned int>& link_last_measurement,
      vecmem::data::vector_view<unsigned int>& param_ids) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::remove_duplicates_kernel
  void remove_duplicates_kernel(
      unsigned int n_threads, const finding_config& config,
      const device::remove_duplicates_payload& payload) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::fill_finding_propagation_sort_keys_kernel
  void fill_finding_propagation_sort_keys_kernel(
      unsigned int n_threads,
      const device::fill_finding_propagation_sort_keys_payload& payload)
      const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::sort_param_ids_by_keys
  void sort_param_ids_by_keys(
      vecmem::data::vector_view<device::sort_key>& keys,
      vecmem::data::vector_view<unsigned int>& param_ids) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::propagate_to_next_surface_kernel
  void propagate_to_next_surface_kernel(
      unsigned int n_threads, const finding_config& config,
      const detector_buffer& det, const move_only_any& device_detector,
      const magnetic_field& bfield,
      const device::propagate_to_next_surface_payload& payload) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::gather_best_tips_per_measurement_kernel
  void gather_best_tips_per_measurement_kernel(
      unsigned int n_threads,
      const device::gather_best_tips_per_measurement_payload<default_algebra>&
          payload) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::gather_measurement_votes_kernel
  void gather_measurement_votes_kernel(
      unsigned int n_threads,
      const device::gather_measurement_votes_payload& payload) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::update_tip_length_buffer_kernel
  void update_tip_length_buffer_kernel(
      unsigned int n_threads,
      const device::update_tip_length_buffer_payload& payload) const override;

  /// @copydoc traccc::device::combinatorial_kalman_filter_algorithm::build_tracks_kernel
  void build_tracks_kernel(
      unsigned int n_threads, bool run_mbf_smoother,
      const measurement_selector::config& calib_cfg,
      const device::build_tracks_payload& payload) const override;

  move_only_any create_device_detector(
      const detector_buffer& det) const override;

  /// @}

};  // class combinatorial_kalman_filter_algorithm

}  // namespace traccc::sycl
