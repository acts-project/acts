// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// traccc include(s).
#include "traccc/definitions/common.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/fitting/fitting_config.hpp"
#include "traccc/utils/particle.hpp"

// detray include(s).
#include <detray/propagator/propagation_config.hpp>

// System include(s)
#include <array>
#include <iostream>
#include <numeric>

namespace traccc {

/// Indicate the type of track state candidate collection
enum class smoother_type : std::uint_least8_t {
  e_none,
  e_mbf,
  e_kalman,
  /// Kalman smoother in information form, without re-propagation
  e_info_filter,
  e_unknown,
};

/// @param st the smoother type
/// @returns true if the smoother needs the transport data of the forward
/// pass (full Jacobians and predicted parameters on the measurement surfaces)
TRACCC_HOST_DEVICE constexpr bool needs_transport(const smoother_type st) {
  return st == smoother_type::e_mbf || st == smoother_type::e_info_filter;
}

TRACCC_HOST inline std::ostream &operator<<(std::ostream &os,
                                            smoother_type st) {
  using enum smoother_type;
  switch (st) {
    case e_none:
      os << "none";
      break;
    case e_mbf:
      os << "MBF";
      break;
    case e_kalman:
      os << "Kalman";
      break;
    case e_info_filter:
      os << "InfoFilter";
      break;
    default:
      os << "unknown";
  }
  return os;
}

TRACCC_HOST inline std::istream &operator>>(std::istream &is,
                                            smoother_type &st) {
  using enum smoother_type;
  std::string tmp_str;
  is >> tmp_str;
  if (tmp_str == "none") {
    st = e_none;
  } else if (tmp_str == "MBF") {
    st = e_mbf;
  } else if (tmp_str == "Kalman") {
    st = e_kalman;
  } else if (tmp_str == "InfoFilter") {
    st = e_info_filter;
  } else {
    st = e_unknown;
  }
  return is;
}

/// Configuration struct for track finding
struct finding_config {
  /// Maximum number of branches per seed
  unsigned int max_num_branches_per_seed = 10;

  /// Maximum number of branches per surface
  unsigned int max_num_branches_per_surface = 1;

  /// Min/Max number of track candidates per track
  unsigned int min_track_candidates_per_track = 3;
  unsigned int max_track_candidates_per_track = 100;

  /// Maximum allowed number of skipped steps per candidate
  unsigned int max_num_skipping_per_cand = 3;

  /// Maximum number of consecutive holes
  unsigned int max_num_consecutive_skipped = 1;

  /// Maximum number of tracks per measurement; if zero, don't prune
  unsigned int max_num_tracks_per_measurement = 0;

  /// If `max_num_tracks_per_measurement` is enabled, i.e. if it is non-zero
  /// then this value determines the minimum fraction of measurements in
  /// each track that vote for it
  float min_measurement_voting_fraction = 0.5f;

  /// The type of smoother to be run in track finding
  smoother_type run_smoother = smoother_type::e_info_filter;

  /// @name Seed deduplication in the progressive Kalman filter algorithm
  /// A seed is not followed if a seed with a lower index has similar track
  /// parameters at the point of closest approach to the z axis. The distance
  /// of two seeds is sqrt(sum_k (delta_k / sigma_k)^2 / (2 * 4)) over phi0,
  /// theta, q/p and z0.
  /// @{
  /// Maximum distance of two duplicate seeds. Zero switches the seed
  /// deduplication off
  float pkf_seed_dedup_max_distance = 0.f;
  /// Resolution of the seed parameters at the z axis (scale of the distance)
  float pkf_seed_dedup_sigma_phi0 = 6.5e-3f;
  float pkf_seed_dedup_sigma_theta = 1.2e-3f;
  float pkf_seed_dedup_sigma_qop = 0.025f / traccc::unit<float>::GeV;
  float pkf_seed_dedup_sigma_z0 = 1.35f * traccc::unit<float>::mm;
  /// @}

  /// Progressive Kalman filter: pause the propagation of a track after this
  /// number of new track states, to re-sort the tracks. One value per
  /// segment between two pauses: the list ends at the first zero, and the
  /// last value is used for all following segments. A zero as first value
  /// switches the pausing off. Not used with the Kalman smoother
  std::array<unsigned int, 8> pkf_pause_n_track_states{3u};

  /// @returns the number of new track states after which the PKF propagation
  /// pauses in segment @p segment (see @c pkf_pause_n_track_states)
  TRACCC_HOST_DEVICE
  constexpr unsigned int pkf_pause_interval(const unsigned int segment) const {
    unsigned int interval{pkf_pause_n_track_states[0]};
    for (unsigned int i = 1u;
         i <= segment && i < pkf_pause_n_track_states.size() &&
         pkf_pause_n_track_states[i] > 0u;
         ++i) {
      interval = pkf_pause_n_track_states[i];
    }
    return interval;
  }

  /// @returns the greatest common divisor of the PKF pause intervals (zero
  /// if the pausing is off)
  TRACCC_HOST
  unsigned int pkf_pause_gcd() const {
    unsigned int g{0u};
    for (unsigned int n : pkf_pause_n_track_states) {
      if (n == 0u) {
        break;
      }
      g = std::gcd(g, n);
    }
    return g;
  }

  /// Progressive Kalman filter: remove duplicate tracks when the propagation
  /// pauses, as in the CKF duplicate removal. Of the paused tracks with the
  /// same measurements, only the track with the best chi2 probability is
  /// followed. Runs at every pause (see @c pkf_pause_n_track_states), which
  /// should then be at least 3 track states
  bool pkf_remove_duplicates = false;

  /// Minimum step length that track should make to reach the next surface. It
  /// should be set higher than the overstep tolerance not to make it stay on
  /// the same surface
  float min_step_length_for_next_surface = 1.2f * traccc::unit<float>::mm;
  /// Maximum step counts that track can make to reach the next surface
  unsigned int max_step_counts_for_next_surface = 100;

  /// Maximum Chi-square that is allowed for branching
  float chi2_max = 30.f;

  /// Propagation configuration
  detray::propagation::config propagation{};
  /// Measurement calibration configuration
  measurement_selector::config meas_calibration{};
  // Fitting config for the Kalman smoother
  traccc::fitting_config kalman_smoother;

  /// Minimum momentum for reconstructed tracks
  float min_p = 100.f * traccc::unit<float>::MeV;
  float min_pT = 600.f * traccc::unit<float>::MeV;

  /// Particle hypothesis
  traccc::pdg_particle<traccc::scalar> ptc_hypothesis =
      traccc::pion_plus<traccc::scalar>();

  /// Minimum track length in order for a track to be a candidate for
  /// duplicate removal.
  ///
  /// @warning This parameter should be greater than or equal to 3 under all
  /// circumstances!
  unsigned int duplicate_removal_minimum_length = 5u;

  /// @name Performance parameters
  /// These parameters impact only compute performance; any case in which a
  /// change in these parameters effects a change in _physics_ performance
  /// should be considered a bug.
  /// @{
  /// @brief The number of links to reserve space for, per seed.
  ///
  /// This parameter describes the number of links which we reserve per seed.
  /// If this number turns out to be too low, the track finding algorithm
  /// will automatically resize it, but this comes at the cost of
  /// performance.
  ///
  /// @note This parameter affects GPU-based track finding only.
  unsigned int initial_links_per_seed = 100;
  /// @}
};

}  // namespace traccc
