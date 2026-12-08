// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/examples/make_magnetic_field.hpp"
#include "traccc/examples/read_truth_finding_input.hpp"

// Project include(s)
#include "traccc/geometry/detector.hpp"
#include "traccc/geometry/host_detector.hpp"
#include "traccc/seeding/detail/track_params_estimation_config.hpp"

// Command line option include(s).
#include "traccc/options/clusterization.hpp"
#include "traccc/options/detector.hpp"
#include "traccc/options/input_data.hpp"
#include "traccc/options/logging.hpp"
#include "traccc/options/magnetic_field.hpp"
#include "traccc/options/program_options.hpp"
#include "traccc/options/throughput.hpp"
#include "traccc/options/track_finding.hpp"
#include "traccc/options/track_fitting.hpp"
#include "traccc/options/track_gbts_seeding.hpp"
#include "traccc/options/track_hough_seeding.hpp"
#include "traccc/options/track_propagation.hpp"
#include "traccc/options/track_seeding.hpp"
#include "traccc/options/truth_finding.hpp"

// I/O include(s).
#include "traccc/io/read_cells.hpp"
#include "traccc/io/read_detector.hpp"
#include "traccc/io/read_detector_description.hpp"
#include "traccc/io/utils.hpp"

// Performance measurement include(s).
#include "traccc/performance/throughput.hpp"
#include "traccc/performance/timer.hpp"
#include "traccc/performance/timing_info.hpp"

// VecMem include(s).
#include <vecmem/memory/host_memory_resource.hpp>

// Indicators include(s).
#include "traccc/examples/indicators.hpp"

// System include(s).
#include <algorithm>
#include <cstdlib>
#include <ctime>
#include <functional>
#include <iostream>
#include <memory>
#include <vector>

namespace traccc {

template <typename FULL_CHAIN_ALG>
int throughput_st(std::string_view description, int argc, char* argv[],
                  vecmem::memory_resource* host_mr) {
  std::unique_ptr<const traccc::Logger> prelogger = traccc::getDefaultLogger(
      "ThroughputExample", traccc::Logging::Level::INFO);

  // Program options.
  opts::detector detector_opts;
  opts::magnetic_field bfield_opts;
  opts::input_data input_opts;
  opts::clusterization clusterization_opts;
  opts::track_seeding seeding_opts;
  opts::track_gbts_seeding seeding_gbts_opts;
  opts::track_hough_seeding seeding_hough_opts;
  opts::track_finding finding_opts;
  opts::track_propagation propagation_opts;
  opts::track_fitting fitting_opts;
  opts::truth_finding truth_finding_opts;
  opts::throughput throughput_opts;
  opts::logging logging_opts;
  opts::program_options program_opts{
      description,
      {detector_opts, bfield_opts, input_opts, clusterization_opts,
       seeding_opts, seeding_gbts_opts, seeding_hough_opts, finding_opts,
       propagation_opts, fitting_opts, truth_finding_opts, throughput_opts,
       logging_opts},
      argc,
      argv,
      prelogger->cloneWithSuffix("Options")};

  TRACCC_LOCAL_LOGGER(
      prelogger->clone(std::nullopt, traccc::Logging::Level(logging_opts)));

  // Set up the timing info holder.
  performance::timing_info times;

  // Memory resource to use in the test.
  vecmem::host_memory_resource unpinned_host_mr;
  vecmem::memory_resource& input_host_mr =
      *(host_mr == nullptr ? &unpinned_host_mr : host_mr);

  // Construct the detector description object.
  traccc::detector_design_description::host det_descr{unpinned_host_mr};
  traccc::detector_conditions_description::host det_cond{unpinned_host_mr};
  traccc::io::read_detector_description(
      det_descr, det_cond, detector_opts.detector_file,
      detector_opts.digitization_file, detector_opts.conditions_file,
      traccc::data_format::json);

  // Construct a Detray detector object, if supported by the configuration.
  traccc::host_detector detector;
  traccc::io::read_detector(
      detector, unpinned_host_mr, detector_opts.detector_file,
      detector_opts.material_file, detector_opts.grid_file);

  // Construct the magnetic field object.
  const auto field = details::make_magnetic_field(bfield_opts);

  // Read in all input events into memory.
  const bool truth_finding =
      (throughput_opts.reco_stage == opts::throughput::stage::truth_finding);
  vecmem::vector<edm::silicon_cell_collection::host> input{&unpinned_host_mr};
  vecmem::vector<edm::measurement_collection::host> truth_measurements{
      &unpinned_host_mr};
  std::vector<bound_track_parameters_collection_types::host> truth_seeds;
  {
    performance::timer t{"File reading", times};
    // Read the input data into memory event-by-event.
    input.reserve(input_opts.events);
    truth_measurements.reserve(input_opts.events);
    truth_seeds.reserve(input_opts.events);
    for (std::size_t i = input_opts.skip;
         i < input_opts.skip + input_opts.events; ++i) {
      if (truth_finding) {
        truth_measurements.emplace_back(input_host_mr);
        truth_seeds.emplace_back(&input_host_mr);
        details::read_truth_finding_input(
            truth_measurements.back(), truth_seeds.back(), i, input_opts,
            truth_finding_opts, detector, unpinned_host_mr);
      } else {
        input.emplace_back(input_host_mr);
        static constexpr bool DEDUPLICATE = true;
        io::read_cells(input.back(), i, input_opts.directory, logger().clone(),
                       &det_cond, input_opts.format, DEDUPLICATE,
                       input_opts.use_acts_geom_source);
      }
    }
  }

  // Algorithm configuration(s).
  detray::propagation::config propagation_config(propagation_opts);

  typename FULL_CHAIN_ALG::clustering_algorithm::config_type clustering_cfg(
      clusterization_opts);

  const traccc::seedfinder_config seedfinder_config(seeding_opts);
  const traccc::seedfilter_config seedfilter_config(seeding_opts);
  const traccc::spacepoint_grid_config spacepoint_grid_config(seeding_opts);
  const traccc::gbts_seedfinder_config gbts_config(seeding_gbts_opts);
  const traccc::hough_seeding_config hough_config(seeding_hough_opts);
  const traccc::track_params_estimation_config track_params_estimation_config;

  typename FULL_CHAIN_ALG::finding_algorithm::config_type finding_cfg(
      finding_opts);
  finding_cfg.propagation = propagation_config;

  typename FULL_CHAIN_ALG::fitting_algorithm::config_type fitting_cfg(
      fitting_opts);
  fitting_cfg.propagation = propagation_config;
  // The Kalman smoother of the track finding uses the same configuration
  finding_cfg.kalman_smoother = fitting_cfg;

  // Set up the data used by the full-chain algorithm.
  const typename FULL_CHAIN_ALG::shared_data shared_data{
      unpinned_host_mr, det_descr, det_cond, field, &detector};

  // Set up the full-chain algorithm.
  std::unique_ptr<FULL_CHAIN_ALG> alg = std::make_unique<FULL_CHAIN_ALG>(
      unpinned_host_mr, clustering_cfg, seedfinder_config,
      spacepoint_grid_config, seedfilter_config, gbts_config, hough_config,
      track_params_estimation_config, finding_cfg, fitting_cfg, shared_data,
      logger().clone("FullChainAlg"), seeding_gbts_opts.useGBTS,
      seeding_hough_opts.useHough, finding_opts.run_pkf);

  // Seed the random number generator.
  if (throughput_opts.random_seed == 0) {
    std::srand(static_cast<unsigned int>(std::time(nullptr)));
  } else {
    std::srand(throughput_opts.random_seed);
  }

  // Set up a lambda that calls the correct function on the algorithm.
  std::function<std::size_t(std::size_t)> process_event;
  if (throughput_opts.reco_stage == opts::throughput::stage::seeding) {
    process_event = [&](std::size_t event) -> std::size_t {
      return alg->seeding(input[event]).size();
    };
  } else if (throughput_opts.reco_stage == opts::throughput::stage::full) {
    process_event = [&](std::size_t event) -> std::size_t {
      return (*alg)(input[event]).size();
    };
  } else if (truth_finding) {
    process_event = [&](std::size_t event) -> std::size_t {
      const auto tracks =
          alg->finding(truth_measurements[event], truth_seeds[event]);
      // Count only the tracks with the minimum number of track candidates
      // (the PKF returns a track for every seed, also for failed ones)
      return static_cast<std::size_t>(std::ranges::count_if(
          tracks.constituent_links(), [&](const auto& links) {
            return links.size() >= finding_cfg.min_track_candidates_per_track;
          }));
    };
  } else {
    throw std::invalid_argument("Unknown reconstruction stage");
  }

  // Dummy count uses output of tp algorithm to ensure the compiler
  // optimisations don't skip any step
  std::size_t rec_track_params = 0;

  // Cold Run events. To discard any "initialisation issues" in the
  // measurements.
  {
    // Set up a progress bar for the warm-up processing.
    indicators::ProgressBar progress_bar{
        indicators::option::BarWidth{50},
        indicators::option::PrefixText{"Warm-up processing "},
        indicators::option::ShowPercentage{true},
        indicators::option::ShowRemainingTime{true},
        indicators::option::MaxProgress{throughput_opts.cold_run_events}};

    // Measure the time of execution.
    performance::timer t{"Warm-up processing", times};

    // Process the requested number of events.
    for (std::size_t i = 0; i < throughput_opts.cold_run_events; ++i) {
      // Choose which event to process.
      const std::size_t event = (throughput_opts.deterministic_event_order
                                     ? i
                                     : static_cast<std::size_t>(std::rand())) %
                                input_opts.events;

      // Process one event.
      rec_track_params += process_event(event);
      progress_bar.tick();
    }
  }

  // Reset the dummy counter.
  rec_track_params = 0;

  {
    // Set up a progress bar for the event processing.
    indicators::ProgressBar progress_bar{
        indicators::option::BarWidth{50},
        indicators::option::PrefixText{"Event processing   "},
        indicators::option::ShowPercentage{true},
        indicators::option::ShowRemainingTime{true},
        indicators::option::MaxProgress{throughput_opts.processed_events}};

    // Measure the total time of execution.
    performance::timer t{"Event processing", times};

    // Process the requested number of events.
    for (std::size_t i = 0; i < throughput_opts.processed_events; ++i) {
      // Choose which event to process.
      const std::size_t event = (throughput_opts.deterministic_event_order
                                     ? i
                                     : static_cast<std::size_t>(std::rand())) %
                                input_opts.events;

      // Process one event.
      rec_track_params += process_event(event);
      progress_bar.tick();
    }
  }

  // Explicitly delete the objects in the correct order.
  alg.reset();

  // Print some results.
  std::cout << "Reconstructed track parameters: " << rec_track_params
            << std::endl;
  std::cout << "Time totals:" << std::endl;
  std::cout << times << std::endl;
  std::cout << "Throughput:" << std::endl;
  std::cout << performance::throughput{throughput_opts.cold_run_events, times,
                                       "Warm-up processing"}
            << "\n"
            << performance::throughput{throughput_opts.processed_events, times,
                                       "Event processing"}
            << std::endl;

  // Return gracefully.
  return 0;
}

}  // namespace traccc
