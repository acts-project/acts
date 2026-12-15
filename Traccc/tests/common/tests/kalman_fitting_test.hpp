// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/bfield/magnetic_field_types.hpp"
#include "traccc/definitions/common.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/track_collection.hpp"
#include "traccc/edm/track_state_collection.hpp"
#include "traccc/fitting/kalman_filter/kalman_fitter.hpp"
#include "traccc/geometry/detector.hpp"
#include "traccc/simulation/event_generators.hpp"
#include "traccc/utils/propagation.hpp"

// Covfie include(s).
#include <covfie/core/field.hpp>

// GTest include(s).
#include <gtest/gtest.h>

// System include(s).
#include <string>
#include <string_view>
#include <vector>

namespace traccc {

class KalmanFittingTests {
 public:
  /// Type declarations (the derived test fixtures define the detector type)
  using scalar_type = traccc::scalar;
  using b_field_t = covfie::field<traccc::const_bfield_backend_t<scalar_type>>;

  // Use deterministic random number generator for testing
  using uniform_gen_t =
      detray::detail::random_numbers<scalar,
                                     std::uniform_real_distribution<scalar>>;

  /// Verify that pull distributions follow the normal distribution
  ///
  /// @param file_name The name of the file holding the distributions
  /// @param hist_names The names of the histograms to process
  ///
  void pull_value_tests(std::string_view file_name,
                        const std::vector<std::string>& hist_names) const;

  /// Verify that P value distributions follow the uniform
  ///
  /// @param file_name The name of the file holding the distributions
  ///
  void p_value_tests(std::string_view file_name) const;

  /// Validadte the NDF for track fitting output
  ///
  /// @param track Fitting statistics result of a track
  /// @param track_states All track states in the event
  /// @param measurements All measurements in the event
  ///
  void ndf_tests(
      const edm::track_collection<default_algebra>::host::const_proxy_type&
          track,
      const edm::track_state_collection<default_algebra>::host& track_states,
      const edm::measurement_collection::host& measurements);

  /// Count the number of tracks that were successfully fitted
  ///
  /// @param tracks The track fit collection to count on
  /// @return The number of tracks that were successfully fitted
  ///
  std::size_t count_successfully_fitted_tracks(
      const edm::track_collection<default_algebra>::host& tracks) const;

  // The number of tracks successful with KF
  std::size_t n_success{0u};
};

}  // namespace traccc
