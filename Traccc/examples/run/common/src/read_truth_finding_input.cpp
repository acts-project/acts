// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/examples/read_truth_finding_input.hpp"

// Project include(s).
#include "traccc/definitions/common.hpp"
#include "traccc/edm/track_container.hpp"
#include "traccc/io/read_measurements.hpp"
#include "traccc/utils/event_data.hpp"
#include "traccc/utils/seed_generator.hpp"

// System include(s).
#include <array>

namespace traccc::details {

void read_truth_finding_input(
    edm::measurement_collection::host& measurements,
    bound_track_parameters_collection_types::host& seeds, std::size_t event,
    const opts::input_data& input_opts,
    const opts::truth_finding& truth_finding_opts,
    const host_detector& detector, vecmem::memory_resource& mr) {
  // Read the (sorted) measurements of the event.
  static constexpr bool SORT_MEASUREMENTS = true;
  io::read_measurements(measurements, event, input_opts.directory,
                        (input_opts.use_acts_geom_source ? &detector : nullptr),
                        nullptr, nullptr, SORT_MEASUREMENTS, input_opts.format);

  // Standard deviations for the truth seed track parameters
  static constexpr std::array<double, e_bound_size> stddevs = {
      1e-4 * unit<double>::mm,  1e-4 * unit<double>::mm, 1e-3, 1e-3,
      1e-4 / unit<double>::GeV, 1e-4 * unit<double>::ns};

  // Make the truth track candidates.
  event_data evt_data(input_opts.directory, event, mr,
                      input_opts.use_acts_geom_source, &detector,
                      input_opts.format, false);
  edm::measurement_collection::host truth_measurements{mr};
  edm::track_container<default_algebra>::host truth_track_candidates{mr};

  host_detector_visitor<detector_type_list>(
      detector,
      [&]<detray::concepts::detector detector_t>(const detector_t& det) {
        typename seed_generator<detector_t>::config seed_cfg{};
        seed_cfg.initial_sigmas = stddevs;
        seed_generator<detector_t> sg(det, seed_cfg);
        evt_data.generate_truth_candidates(truth_track_candidates,
                                           truth_measurements, sg, mr,
                                           truth_finding_opts.m_pT_min);
      });

  // Use the track parameters of the truth candidates as seeds.
  const std::size_t n_tracks = truth_track_candidates.tracks.size();
  seeds.reserve(n_tracks);
  for (std::size_t i_trk = 0; i_trk < n_tracks; ++i_trk) {
    seeds.push_back(truth_track_candidates.tracks.at(i_trk).params());
  }
}

}  // namespace traccc::details
