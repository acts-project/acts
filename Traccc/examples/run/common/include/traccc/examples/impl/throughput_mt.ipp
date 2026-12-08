// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/examples/await_strategy.hpp"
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
#include "traccc/options/threading.hpp"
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
#include "traccc/seeding/detail/track_params_estimation_config.hpp"

// VecMem include(s).
#include <vecmem/memory/host_memory_resource.hpp>

// TBB include(s).
#include <tbb/concurrent_queue.h>
#include <tbb/global_control.h>
#include <tbb/parallel_for.h>
#include <tbb/task_arena.h>
#include <tbb/task_group.h>

// Indicators include(s).
#include "traccc/examples/indicators.hpp"

// System include(s).
#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <vector>

namespace traccc {

template <typename FULL_CHAIN_ALG>
int throughput_mt(std::string_view description, int argc, char* argv[],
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
  opts::threading threading_opts;
  opts::logging logging_opts;
  opts::program_options program_opts{
      description,
      {detector_opts, bfield_opts, input_opts, clusterization_opts,
       seeding_opts, seeding_gbts_opts, seeding_hough_opts, finding_opts,
       propagation_opts, fitting_opts, truth_finding_opts, throughput_opts,
       threading_opts, logging_opts},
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
      detector, input_host_mr, detector_opts.detector_file,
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
    // Set up the containers for the input events.
    const std::size_t first_event = input_opts.skip;
    const std::size_t last_event = input_opts.skip + input_opts.events;
    if (truth_finding) {
      truth_measurements.reserve(input_opts.events);
      truth_seeds.reserve(input_opts.events);
      for (std::size_t i = first_event; i < last_event; ++i) {
        truth_measurements.emplace_back(input_host_mr);
        truth_seeds.emplace_back(&input_host_mr);
      }
    } else {
      input.reserve(input_opts.events);
      for (std::size_t i = first_event; i < last_event; ++i) {
        input.emplace_back(input_host_mr);
      }
    }
    // Read the input data into memory in parallel.
    tbb::parallel_for(
        tbb::blocked_range<std::size_t>{first_event, last_event},
        [&](const tbb::blocked_range<std::size_t>& event_range) {
          for (std::size_t event = event_range.begin();
               event != event_range.end(); ++event) {
            const std::size_t index = event - input_opts.skip;
            if (truth_finding) {
              details::read_truth_finding_input(
                  truth_measurements.at(index), truth_seeds.at(index), event,
                  input_opts, truth_finding_opts, detector, unpinned_host_mr);
            } else {
              static constexpr bool DEDUPLICATE = true;
              io::read_cells(input.at(index), event, input_opts.directory,
                             logger().clone(), &det_cond, input_opts.format,
                             DEDUPLICATE, input_opts.use_acts_geom_source);
            }
          }
        });
  }

  // Algorithm configuration(s).
  typename FULL_CHAIN_ALG::clustering_algorithm::config_type clustering_cfg(
      clusterization_opts);

  const traccc::seedfinder_config seedfinder_config(seeding_opts);
  const traccc::seedfilter_config seedfilter_config(seeding_opts);
  const traccc::spacepoint_grid_config spacepoint_grid_config(seeding_opts);

  const traccc::gbts_seedfinder_config gbts_config(seeding_gbts_opts);
  const traccc::hough_seeding_config hough_config(seeding_hough_opts);

  const traccc::track_params_estimation_config track_params_estimation_config;

  detray::propagation::config propagation_config(propagation_opts);
  typename FULL_CHAIN_ALG::finding_algorithm::config_type finding_cfg(
      finding_opts);
  finding_cfg.propagation = propagation_config;

  typename FULL_CHAIN_ALG::fitting_algorithm::config_type fitting_cfg(
      fitting_opts);
  fitting_cfg.propagation = propagation_config;
  // The Kalman smoother of the track finding uses the same configuration
  finding_cfg.kalman_smoother = fitting_cfg;

  // Determine the await strategy to use.
  await_strategy await_mode = await_strategy::sync_event;
  if (threading_opts.await_mode == opts::threading::await_strategy::callback) {
    await_mode = await_strategy::callback;
  }

  // Set up the data shared by all full-chain algorithms.
  const typename FULL_CHAIN_ALG::shared_data shared_data{
      unpinned_host_mr, det_descr, det_cond, field, &detector};

  // Set up the full-chain algorithm(s). One for each concurrent event slot.
  std::vector<std::unique_ptr<FULL_CHAIN_ALG>> algs;
  algs.reserve(threading_opts.concurrent_slots);
  for (std::size_t i = 0; i < threading_opts.concurrent_slots; ++i) {
    algs.emplace_back(std::make_unique<FULL_CHAIN_ALG>(
        unpinned_host_mr, clustering_cfg, seedfinder_config,
        spacepoint_grid_config, seedfilter_config, gbts_config, hough_config,
        track_params_estimation_config, finding_cfg, fitting_cfg, shared_data,
        logger().clone(), seeding_gbts_opts.useGBTS,
        seeding_hough_opts.useHough, finding_opts.run_pkf, await_mode));
  }

  // Set up and populate a queue with concurrent slot indices.
  tbb::concurrent_bounded_queue<std::size_t> concurrent_slots;
  concurrent_slots.set_capacity(
      static_cast<typename decltype(concurrent_slots)::size_type>(
          threading_opts.concurrent_slots));
  for (std::size_t i = 0; i < threading_opts.concurrent_slots; ++i) {
    concurrent_slots.push(i);
  }

  // Set up a lambda that calls the correct function on the algorithms.
  std::function<std::size_t(std::size_t, std::size_t)> process_event;
  if (throughput_opts.reco_stage == opts::throughput::stage::seeding) {
    process_event = [&](std::size_t slot, std::size_t event) -> std::size_t {
      return algs.at(slot)->seeding(input[event]).size();
    };
  } else if (throughput_opts.reco_stage == opts::throughput::stage::full) {
    process_event = [&](std::size_t slot, std::size_t event) -> std::size_t {
      return (*algs.at(slot))(input[event]).size();
    };
  } else if (truth_finding) {
    process_event = [&](std::size_t slot, std::size_t event) -> std::size_t {
      const auto tracks =
          algs.at(slot)->finding(truth_measurements[event], truth_seeds[event]);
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

  // Set up the TBB arena and thread group. From here on out TBB is only
  // allowed to use the specified number of threads.
  tbb::global_control global_thread_limit(
      tbb::global_control::max_allowed_parallelism, threading_opts.threads + 1);
  tbb::task_arena arena{static_cast<int>(threading_opts.threads), 0};
  tbb::task_group group;

  // Seed the random number generator.
  if (throughput_opts.random_seed == 0u) {
    std::srand(static_cast<unsigned int>(std::time(nullptr)));
  } else {
    std::srand(throughput_opts.random_seed);
  }

  // Dummy count uses output of tp algorithm to ensure the compiler
  // optimisations don't skip any step
  std::atomic_size_t rec_track_params = 0;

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

      // Get a free concurrent slot.
      std::size_t slot = std::numeric_limits<std::size_t>::max();
      concurrent_slots.pop(slot);
      // Launch the processing of the event.
      arena.execute([&, event, slot]() {
        group.run([&, event, slot]() {
          rec_track_params.fetch_add(process_event(slot, event));
          progress_bar.tick();
          concurrent_slots.push(slot);
        });
      });
    }

    // Wait for all tasks to finish.
    group.wait();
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

      // Get a free concurrent slot.
      std::size_t slot = std::numeric_limits<std::size_t>::max();
      concurrent_slots.pop(slot);
      // Launch the processing of the event.
      arena.execute([&, event, slot]() {
        group.run([&, event, slot]() {
          rec_track_params.fetch_add(process_event(slot, event));
          progress_bar.tick();
          concurrent_slots.push(slot);
        });
      });
    }

    // Wait for all tasks to finish.
    group.wait();
  }

  // Delete the algorithms explicitly before their parent object would go out
  // of scope.
  algs.clear();

  // Print some results.
  TRACCC_INFO("Reconstructed track parameters: " << rec_track_params.load());
  TRACCC_INFO("Time totals: " << times);

  performance::throughput throughput_wu{throughput_opts.cold_run_events, times,
                                        "Warm-up processing"};
  performance::throughput throughput_pr{throughput_opts.processed_events, times,
                                        "Event processing"};

  TRACCC_INFO("Throughput:" << throughput_wu << "\n" << throughput_pr);

  // Print results to log file
  if (throughput_opts.log_file != "\0") {
    std::ofstream logFile;
    logFile.open(throughput_opts.log_file, std::fstream::app);
    logFile << "\"" << input_opts.directory << "\""
            << "," << threading_opts.threads << "," << input_opts.events << ","
            << throughput_opts.cold_run_events << ","
            << throughput_opts.processed_events << ","
            << times.get_time("Warm-up processing").count() << ","
            << times.get_time("Event processing").count() << std::endl;
    logFile.close();
  }

  // Return gracefully.
  return 0;
}

}  // namespace traccc
