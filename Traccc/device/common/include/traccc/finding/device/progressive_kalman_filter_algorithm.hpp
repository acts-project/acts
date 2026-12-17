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
#include "traccc/finding/device/progressive_kalman_filter.hpp"
#include "traccc/finding/device/track_finding_algorithm.hpp"

// Project include(s).
#include "traccc/finding/finding_config.hpp"
#include "traccc/fitting/device/kalman_fitting_algorithm.hpp"
#include "traccc/utils/memory_resource.hpp"
#include "traccc/utils/messaging.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_buffer.hpp>

// System include(s).
#include <memory>

namespace traccc::device {

/// Track finding with the progressive Kalman filter (PKF)
///
/// Every seed is followed by exactly one track, without branching: on each
/// surface, the measurement with the best chi2 is used. The result contains
/// one track per seed, also for the seeds that fail.
///
/// The branching parameters of the @c finding_config are not used.
class progressive_kalman_filter_algorithm : public track_finding_algorithm,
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
  /// @param kf_fitter The Kalman fitter for the Kalman smoother (only needed
  ///                  with @c smoother_type::e_kalman)
  ///
  progressive_kalman_filter_algorithm(
      const finding_config& config, const traccc::memory_resource& mr,
      const vecmem::copy& copy,
      std::unique_ptr<const Logger> logger = getDummyLogger().clone(),
      std::unique_ptr<kalman_fitting_algorithm> kf_fitter = nullptr);
  /// Destructor
  virtual ~progressive_kalman_filter_algorithm();

  /// Operator executing the algorithm.
  ///
  /// @param det          The detector object
  /// @param bfield       The magnetic field object
  /// @param measurements All measurements in an event
  /// @param seeds        All seeds in an event to start the track finding
  ///                     with
  /// @return A container with one track per seed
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

  /// Launch the @c progressive_kalman_filter kernel and build the tracks
  ///
  /// Allocates the track state candidates and the track state collection of
  /// @p tracks_buffer
  ///
  /// @param n_seeds The number of seeds
  /// @param config The track finding configuration
  /// @param det The detector object
  /// @param bfield The magnetic field object
  /// @param payload The payload for the kernel (without the track state
  ///                candidates and the output tracks)
  /// @param[in,out] tracks_buffer The output tracks (one track per seed)
  /// @param smoothing_payload The payload for the Kalman smoother
  ///
  virtual void progressive_kalman_filter_kernel(
      unsigned int n_seeds, const finding_config& config,
      const detector_buffer& det, const magnetic_field& bfield,
      const device::progressive_kalman_filter_payload& payload,
      edm::track_container<default_algebra>::buffer& tracks_buffer,
      const kalman_fitting_algorithm::fit_payload& smoothing_payload) const = 0;

  /// @}

 private:
  /// The (finding) algorithm configuration
  finding_config m_config;
  /// Kalman Fitting algorithm implementation (for the Kalman smoother)
  std::unique_ptr<kalman_fitting_algorithm> m_kf_fitter;

};  // class progressive_kalman_filter_algorithm

}  // namespace traccc::device
