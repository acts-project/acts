// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Library include(s).
#include "traccc/device/abstract_awaitable.hpp"
#include "traccc/device/algorithm_base.hpp"
#include "traccc/edm/device/sort_key.hpp"
#include "traccc/finding/device/build_tracks.hpp"
#include "traccc/finding/device/condense_tracks.hpp"
#include "traccc/finding/device/fill_finding_duplicate_removal_sort_keys.hpp"
#include "traccc/finding/device/fill_finding_propagation_sort_keys.hpp"
#include "traccc/finding/device/find_tracks_payload.hpp"
#include "traccc/finding/device/gather_best_tips_per_measurement.hpp"
#include "traccc/finding/device/gather_measurement_votes.hpp"
#include "traccc/finding/device/inward_pass.hpp"
#include "traccc/finding/device/progressive_kalman_filter.hpp"
#include "traccc/finding/device/propagate_to_next_surface.hpp"
#include "traccc/finding/device/remove_duplicates.hpp"
#include "traccc/finding/device/update_tip_length_buffer.hpp"

// Project include(s).
#include "traccc/bfield/magnetic_field.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/track_container.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/finding/candidate_link.hpp"
#include "traccc/finding/finding_config.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/fitting/device/fit_payload.hpp"
#include "traccc/fitting/device/kalman_fitting_algorithm.hpp"
#include "traccc/geometry/detector_buffer.hpp"
#include "traccc/utils/algorithm.hpp"
#include "traccc/utils/memory_resource.hpp"
#include "traccc/utils/messaging.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/vector.hpp>

// System include(s).
#include <memory>

namespace traccc::device {

/// CKF track finding algorithm
class combinatorial_kalman_filter_algorithm
    : public algorithm<edm::track_container<default_algebra>::buffer(
          const detector_buffer&, const magnetic_field&,
          const edm::measurement_collection::const_view&,
          const bound_track_parameters_collection_types::const_view&)>,
      public messaging,
      public algorithm_base,
      public virtual abstract_awaitable {
 public:
  /// Configuration type
  using config_type = finding_config;

  /// Constructor with the algorithm's configuration
  ///
  /// @param config The (finding) algorithm configuration
  /// @param mr The memory resource(s) to use in the algorithm
  /// @param copy The copy object to use for copying data between device
  ///             and host memory blocks
  /// @param logger The logger instance to use
  ///
  combinatorial_kalman_filter_algorithm(
      const finding_config& config, const traccc::memory_resource& mr,
      const vecmem::copy& copy,
      std::unique_ptr<const Logger> logger = getDummyLogger().clone(),
      std::unique_ptr<kalman_fitting_algorithm> kf_fitter = nullptr);
  /// Destructor
  virtual ~combinatorial_kalman_filter_algorithm();

  /// Operator executing the algorithm.
  ///
  /// @param det          The detector object
  /// @param bfield       The magnetic field object
  /// @param measurements All measurements in an event
  /// @param seeds        All seeds in an event to start the track finding
  ///                     with
  /// @return A container of the found tracks
  ///
  output_type operator()(
      const detector_buffer& det, const magnetic_field& bfield,
      const edm::measurement_collection::const_view& measurements,
      const bound_track_parameters_collection_types::const_view& seeds)
      const override;

 protected:
  /// @name Function(s) to be implemented by derived classes
  /// @{

  /// Function meant to perform sanity checks on the input data
  ///
  /// @param measurements All measurements in an event
  /// @return @c true if the input data is valid, @c false otherwise
  ///
  virtual bool input_is_valid(
      const edm::measurement_collection::const_view& measurements) const = 0;

  /// Function building the measurement ranges buffer
  ///
  /// @param det The detector object
  /// @param n_measurements The number of measurements in the event
  /// @param measurements All measurements in an event
  /// @return The measurement ranges buffer
  ///
  virtual vecmem::data::vector_buffer<
      edm::measurement_collection::const_view::size_type>
  build_measurement_ranges_buffer(
      const detector_buffer& det,
      const edm::measurement_collection::const_view::size_type n_measurements,
      const edm::measurement_collection::const_view& measurements) const = 0;

  /// Launch the @c progressive_kalman_filter kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param config The track finding configuration
  /// @param det The detector object
  /// @param bfield The magnetic field object
  /// @param payload The payload for the kernel
  ///
  virtual void progressive_kalman_filter_kernel(
      unsigned int n_seeds, const finding_config& config,
      const detector_buffer& det, const magnetic_field& bfield,
      const device::progressive_kalman_filter_payload& payload,
      const kalman_fitting_algorithm::fit_payload& smoothing_payload) const = 0;

  /// Track finding kernel launcher
  ///
  /// @param n_seeds The number of input seeds (same as the number of threads)
  /// @param config The track finding configuration
  /// @param det The detector object
  /// @param payload The payload for the kernel
  ///
  virtual void find_tracks_kernel(
      unsigned int n_threads, const finding_config& config,
      const detector_buffer& det,
      const device::find_tracks_payload& payload) const = 0;

  /// @brief Track condensing kernel launcher
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param out_params_per_in_param Vector of output parameters per input
  ///                                parameter, coming from @c find_tracks
  /// @param params_index Vector to hold the starting index of the output
  ///                     parameters per input parameter. To be used by
  ///                     @c condense_tracks.
  /// @param payload  The payload for the kernel
  ///
  virtual void condense_tracks_kernel(
      unsigned int n_threads,
      const vecmem::data::vector_view<const unsigned int>&
          out_params_per_in_param,
      vecmem::data::vector_view<unsigned int>& params_index,
      const device::condense_tracks_payload& payload) const = 0;

  /// Launch the kernel sorting the parameters before duplicate removal
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param payload The payload for the kernel
  ///
  virtual void fill_finding_duplicate_removal_sort_keys_kernel(
      unsigned int n_threads,
      const device::fill_finding_duplicate_removal_sort_keys_payload& payload)
      const = 0;

  /// Sort the parameter IDs according to the last measurement index
  ///
  /// @param link_last_measurement The last measurement index per link
  /// @param param_ids The parameter IDs to sort
  ///
  virtual void sort_param_ids_by_last_measurement(
      vecmem::data::vector_view<unsigned int>& link_last_measurement,
      vecmem::data::vector_view<unsigned int>& param_ids) const = 0;

  /// Duplicate removal kernel launcher
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param config The track finding configuration
  /// @param payload The payload for the kernel
  ///
  virtual void remove_duplicates_kernel(
      unsigned int n_threads, const finding_config& config,
      const device::remove_duplicates_payload& payload) const = 0;

  /// Launch the @c fill_finding_propagation_sort_keys kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param payload The payload for the kernel
  ///
  virtual void fill_finding_propagation_sort_keys_kernel(
      unsigned int n_threads,
      const device::fill_finding_propagation_sort_keys_payload& payload)
      const = 0;

  /// Sort the parameter IDs according to a custom set of keys
  ///
  /// @param keys The sort keys
  /// @param param_ids The parameter IDs to sort
  ///
  virtual void sort_param_ids_by_keys(
      vecmem::data::vector_view<device::sort_key>& keys,
      vecmem::data::vector_view<unsigned int>& param_ids) const = 0;

  /// Launch the @c propagate_to_next_surface kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param config The track finding configuration
  /// @param det The detector object
  /// @param bfield The magnetic field object
  /// @param payload The payload for the kernel
  ///
  virtual void propagate_to_next_surface_kernel(
      unsigned int n_threads, const finding_config& config,
      const detector_buffer& det, const move_only_any& device_detector,
      const magnetic_field& bfield,
      const device::propagate_to_next_surface_payload& payload) const = 0;

  /// Launch the @c gather_best_tips_per_measurement kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param payload The payload for the kernel
  ///
  virtual void gather_best_tips_per_measurement_kernel(
      unsigned int n_threads,
      const device::gather_best_tips_per_measurement_payload<default_algebra>&
          payload) const = 0;

  /// Launch the @c gather_measurement_votes kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param payload The payload for the kernel
  ///
  virtual void gather_measurement_votes_kernel(
      unsigned int n_threads,
      const device::gather_measurement_votes_payload& payload) const = 0;

  /// Launch the @c update_tip_length_buffer kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param payload The payload for the kernel
  ///
  virtual void update_tip_length_buffer_kernel(
      unsigned int n_threads,
      const device::update_tip_length_buffer_payload& payload) const = 0;

  /// Launch the @c build_tracks kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param run_mbf_smoother Whether the MBF smoother was run
  /// @param calib_cfg The measurement selector calibration configuration
  /// @param payload The payload for the kernel
  ///
  virtual void build_tracks_kernel(
      unsigned int n_threads, bool run_mbf_smoother,
      const measurement_selector::config& calib_cfg,
      const device::build_tracks_payload& payload) const = 0;

  /// Launch the @c prepare_inward_pass kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param payload The payload for the kernel
  ///
  virtual void prepare_inward_pass_kernel(
      unsigned int n_threads,
      const device::prepare_inward_pass_payload& payload) const = 0;

  /// Launch the @c join_inward_tracks kernel
  ///
  /// @param n_threads The number of threads to launch the kernel with
  /// @param calib_cfg The measurement selector calibration configuration
  /// @param payload The payload for the kernel
  ///
  virtual void join_inward_tracks_kernel(
      unsigned int n_threads, const measurement_selector::config& calib_cfg,
      const device::join_inward_tracks_payload& payload) const = 0;

  virtual move_only_any create_device_detector(
      const detector_buffer& det) const = 0;

  /// @}

 private:
  /// The buffers left by one pass of the CKF step loop, which the track
  /// building reads
  struct ckf_pass_result {
    /// The candidate links of all steps
    vecmem::data::vector_buffer<candidate_link> links;
    /// The tip links
    vecmem::data::vector_buffer<unsigned int> tips;
    /// The number of candidates per tip
    vecmem::data::vector_buffer<unsigned int> tip_lengths;
    /// The Jacobian per link (MBF smoother only)
    vecmem::data::vector_buffer<bound_matrix<default_algebra>> jacobians;
    /// The predicted parameters per link (MBF smoother only)
    bound_track_parameters_collection_types::buffer link_predicted;
    /// The filtered parameters per link (MBF smoother only)
    bound_track_parameters_collection_types::buffer link_filtered;
  };

  /// The tracks built from a CKF pass, with the optional outputs of the
  /// track building
  struct built_tracks {
    /// The tracks
    edm::track_container<default_algebra>::buffer tracks;
    /// The number of states per track
    vecmem::vector<unsigned int> sizes;
    /// The link index of every track state (if requested)
    vecmem::data::vector_buffer<unsigned int> state_links;
    /// The track index per seed (passes from start links only)
    vecmem::data::vector_buffer<unsigned int> seed_to_track;
    /// The MBF adjoint vector per track at its start link (passes from start
    /// links only)
    vecmem::data::vector_buffer<bound_vector<default_algebra>>
        start_small_lambda;
    /// The MBF adjoint matrix per track at its start link (passes from start
    /// links only)
    vecmem::data::vector_buffer<bound_matrix<default_algebra>> start_big_lambda;
  };

  /// Run the CKF step loop (find, condense, remove duplicates, propagate)
  /// from a set of input parameters
  ///
  /// @param cfg The track finding configuration
  /// @param det The detector object
  /// @param device_detector The device detector object
  /// @param bfield The magnetic field object
  /// @param measurements_view All measurements in an event
  /// @param n_measurements The number of measurements
  /// @param meas_ranges_buffer The measurement ranges per surface
  /// @param in_params The input parameters, one per seed
  /// @param n_seeds The number of input parameters
  /// @param start_tracks If set, start from a link without measurement on the
  ///        first state of each of these tracks and navigate backward (inward
  ///        pass of the two-way track finding); @c in_params is filled with
  ///        the smoothed parameters of those states
  /// @return The links, tips and smoother buffers of the pass
  ///
  ckf_pass_result run_ckf_pass(
      const finding_config& cfg, const detector_buffer& det,
      const move_only_any& device_detector, const magnetic_field& bfield,
      const edm::measurement_collection::const_view& measurements_view,
      unsigned int n_measurements,
      const vecmem::data::vector_buffer<unsigned int>& meas_ranges_buffer,
      bound_track_parameters_collection_types::buffer&& in_params,
      unsigned int n_seeds,
      const edm::track_container<default_algebra>::const_view* start_tracks =
          nullptr) const;

  /// Build the tracks from the tips of a CKF pass, after the optional
  /// pruning of tracks sharing measurements
  ///
  /// @param cfg The track finding configuration
  /// @param measurements_view All measurements in an event
  /// @param n_measurements The number of measurements
  /// @param seeds The seeds the pass started from
  /// @param n_seeds The number of seeds
  /// @param links The candidate links of the pass
  /// @param tips The tip links of the pass
  /// @param tip_lengths The number of candidates per tip
  /// @param jacobians The Jacobian per link
  /// @param link_predicted The predicted parameters per link
  /// @param link_filtered The filtered parameters per link
  /// @param record_state_links Record the link index of every track state
  /// @param from_start_links The pass started from links without measurement
  /// @return The found tracks and the optional outputs
  ///
  built_tracks build_tracks_from_pass(
      const finding_config& cfg,
      const edm::measurement_collection::const_view& measurements_view,
      unsigned int n_measurements,
      const bound_track_parameters_collection_types::const_view& seeds,
      unsigned int n_seeds,
      const vecmem::data::vector_buffer<candidate_link>& links,
      vecmem::data::vector_buffer<unsigned int>&& tips,
      vecmem::data::vector_buffer<unsigned int>&& tip_lengths,
      vecmem::data::vector_buffer<bound_matrix<default_algebra>>& jacobians,
      bound_track_parameters_collection_types::buffer& link_predicted,
      bound_track_parameters_collection_types::buffer&& link_filtered,
      bool record_state_links, bool from_start_links) const;

  /// Run the inward pass of the two-way track finding from the tracks of the
  /// outward pass, and join the two segments of every track
  ///
  /// @param cfg The track finding configuration
  /// @param det The detector object
  /// @param device_detector The device detector object
  /// @param bfield The magnetic field object
  /// @param measurements_view All measurements in an event
  /// @param n_measurements The number of measurements
  /// @param meas_ranges_buffer The measurement ranges per surface
  /// @param seeds The seeds of the outward pass
  /// @param outward_pass The links and smoother buffers of the outward pass
  /// @param outward The tracks of the outward pass, with their state links
  /// @return The joined tracks
  ///
  edm::track_container<default_algebra>::buffer run_inward_pass(
      const finding_config& cfg, const detector_buffer& det,
      const move_only_any& device_detector, const magnetic_field& bfield,
      const edm::measurement_collection::const_view& measurements_view,
      unsigned int n_measurements,
      const vecmem::data::vector_buffer<unsigned int>& meas_ranges_buffer,
      const bound_track_parameters_collection_types::const_view& seeds,
      const ckf_pass_result& outward_pass, built_tracks& outward) const;

  /// Internal data type
  struct data;
  /// Pointer to internal data
  std::unique_ptr<data> m_data;
  /// Kalman Fitting algorithm implementation
  std::unique_ptr<kalman_fitting_algorithm> m_kf_fitter;

};  // class combinatorial_kalman_filter_algorithm

}  // namespace traccc::device
