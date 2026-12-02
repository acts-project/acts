// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Project include(s).
#include "traccc/bfield/construct_const_bfield.hpp"
#include "traccc/bfield/magnetic_field_types.hpp"
#include "traccc/cuda/finding/combinatorial_kalman_filter_algorithm.hpp"
#include "traccc/io/read_detector.hpp"
#include "traccc/io/read_measurements.hpp"
#include "traccc/io/utils.hpp"
#include "traccc/simulation/event_generators.hpp"
#include "traccc/simulation/simulator.hpp"
#include "traccc/utils/event_data.hpp"
#include "traccc/utils/particle.hpp"
#include "traccc/utils/ranges.hpp"
#include "traccc/utils/seed_generator.hpp"

// Test include(s).
#include "tests/ckf_toy_detector_test.hpp"

// VecMem include(s).
#include <vecmem/memory/cuda/device_memory_resource.hpp>
#include <vecmem/memory/cuda/managed_memory_resource.hpp>
#include <vecmem/memory/host_memory_resource.hpp>
#include <vecmem/utils/cuda/async_copy.hpp>
#include <vecmem/utils/cuda/stream_wrapper.hpp>

// GTest include(s).
#include <gtest/gtest.h>

// System include(s).
#include <cmath>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

using namespace traccc;

TEST_P(CkfToyDetectorTests, Run) {
  // Get the parameters
  const std::string name = std::get<0>(GetParam());
  const traccc::pdg_particle<scalar> ptc = std::get<6>(GetParam());
  const unsigned int n_truth_tracks = std::get<7>(GetParam());
  const unsigned int n_events = std::get<8>(GetParam());
  const bool random_charge = std::get<9>(GetParam());

  constexpr bool use_material_maps = false;
  WriteDetector(use_material_maps, name);

  /*****************************
   * Build a toy detector
   *****************************/

  // Memory resources used by the application.
  vecmem::host_memory_resource host_mr;
  vecmem::cuda::device_memory_resource device_mr;
  traccc::memory_resource mr{device_mr, &host_mr};
  vecmem::cuda::managed_memory_resource mng_mr;
  vecmem::copy host_copy;

  // Read back detector file
  const std::string path = name + "/";
  detray::io::detector_reader_config reader_cfg{};
  reader_cfg.add_files(path + "toy_detector_geometry.json",
                       path + "toy_detector_surface_grids.json",
                       path + "toy_detector_homogeneous_material.json");

  auto [io_det, names] =
      detray::io::read_detector_json<traccc::default_detector_traits::host>(
          host_mr, reader_cfg);
  traccc::host_detector detector{};
  detector.template set<traccc::default_detector>(std::move(io_det));

  traccc::detector_buffer detector_buffer =
      traccc::buffer_from_host_detector(detector, mng_mr, host_copy);

  const auto field = traccc::construct_const_bfield(B);

  /***************************
   * Generate simulation data
   ***************************/

  // Track generator
  using generator_type =
      detray::random_track_generator<traccc::free_track_parameters<>,
                                     uniform_gen_t>;
  generator_type::configuration gen_cfg{};
  gen_cfg.n_tracks(n_truth_tracks);
  gen_cfg.origin(std::get<1>(GetParam()));
  gen_cfg.origin_stddev(std::get<2>(GetParam()));
  gen_cfg.phi_range(std::get<5>(GetParam()));
  gen_cfg.eta_range(std::get<4>(GetParam()));
  gen_cfg.mom_range(std::get<3>(GetParam()));
  gen_cfg.randomize_charge(random_charge);
  gen_cfg.seed(42);
  generator_type generator(gen_cfg);

  // Smearing value for measurements
  traccc::measurement_smearer<traccc::default_algebra> meas_smearer(
      smearing[0], smearing[1]);

  using writer_type = traccc::smearing_writer<
      traccc::measurement_smearer<traccc::default_algebra>>;

  typename writer_type::config smearer_writer_cfg{meas_smearer};
  traccc::seed_generator<host_detector_type>::config seed_cfg{};
  seed_cfg.initial_sigmas = stddevs;

  // Run simulator
  const std::string full_path = io::data_directory() + path;
  std::filesystem::create_directories(full_path);
  auto sim = traccc::simulator<host_detector_type, b_field_t, generator_type,
                               writer_type>(
      ptc, n_events, detector.as<host_detector_type>(),
      field.as_field<traccc::const_bfield_backend_t<traccc::scalar>>(),
      std::move(generator), std::move(smearer_writer_cfg), full_path);
  sim.get_config().propagation.navigation.search_window = search_window;
  sim.run();

  /*****************************
   * Do the reconstruction
   *****************************/

  // Stream object
  vecmem::cuda::stream_wrapper vecmem_stream;
  traccc::cuda::stream_wrapper stream{vecmem_stream.stream()};

  // Copy objects
  vecmem::cuda::async_copy copy{stream.cudaStream()};

  // Seed generator
  seed_generator<host_detector_type> sg(detector.as<host_detector_type>(),
                                        seed_cfg);

  // Finding algorithm configuration
  typename traccc::cuda::combinatorial_kalman_filter_algorithm::config_type cfg;
  cfg.ptc_hypothesis = ptc;
  cfg.max_num_branches_per_seed = 500;
  cfg.max_num_branches_per_surface = 2;
  cfg.chi2_max = 10.f;
  cfg.propagation.navigation.search_window = search_window;
  cfg.run_smoother = smoother_type::e_none;

  // Finding algorithm object
  traccc::cuda::combinatorial_kalman_filter_algorithm device_finding(
      cfg, mr, copy, stream);

  // Iterate over events
  for (std::size_t i_evt = 0; i_evt < n_events; i_evt++) {
    // Truth Track Candidates
    traccc::event_data evt_data(path, i_evt, host_mr);

    traccc::edm::measurement_collection::host truth_measurements{host_mr};
    traccc::edm::track_container<traccc::default_algebra>::host
        truth_track_candidates{host_mr};
    evt_data.generate_truth_candidates(truth_track_candidates,
                                       truth_measurements, sg, host_mr);
    truth_track_candidates.measurements = vecmem::get_data(truth_measurements);

    ASSERT_EQ(truth_track_candidates.tracks.size(), n_truth_tracks);

    // Prepare truth seeds
    traccc::bound_track_parameters_collection_types::host seeds(&host_mr);
    for (unsigned int i_trk = 0; i_trk < n_truth_tracks; i_trk++) {
      seeds.push_back(truth_track_candidates.tracks.at(i_trk).params());
    }
    ASSERT_EQ(seeds.size(), n_truth_tracks);

    traccc::bound_track_parameters_collection_types::buffer seeds_buffer{
        static_cast<unsigned int>(seeds.size()), mr.main};
    copy.setup(seeds_buffer)->wait();
    copy(vecmem::get_data(seeds), seeds_buffer,
         vecmem::copy::type::host_to_device)
        ->wait();

    // Prepare the measurements
    traccc::edm::measurement_collection::host measurements_per_event{host_mr};
    traccc::io::read_measurements(measurements_per_event, i_evt, path);

    traccc::edm::measurement_collection::buffer measurements_buffer(
        static_cast<unsigned int>(measurements_per_event.size()), mr.main);
    copy.setup(measurements_buffer)->wait();
    copy(vecmem::get_data(measurements_per_event), measurements_buffer)->wait();

    // Run device finding
    traccc::edm::track_container<traccc::default_algebra>::buffer
        track_candidates_cuda_buffer = device_finding(
            detector_buffer, field, measurements_buffer, seeds_buffer);

    traccc::edm::track_collection<traccc::default_algebra>::host
        track_candidates_cuda{host_mr};
    copy(track_candidates_cuda_buffer.tracks, track_candidates_cuda)->wait();

    // Simple check
    ASSERT_GE(track_candidates_cuda.size(), n_truth_tracks)
        << "No. tracks (device): " << track_candidates_cuda.size() << "/"
        << n_truth_tracks;
  }
}

/// Seeds start on the third measurement of every particle. The inward pass of
/// the two-way track finding must find the two inner measurements.
TEST_P(CkfToyDetectorTests, TwoWay) {
  // Get the parameters
  const std::string name = std::get<0>(GetParam()) + std::string{"_two_way"};
  const traccc::pdg_particle<scalar> ptc = std::get<6>(GetParam());
  const unsigned int n_truth_tracks = std::get<7>(GetParam());
  const unsigned int n_events = std::get<8>(GetParam());
  const bool random_charge = std::get<9>(GetParam());

  constexpr bool use_material_maps = false;
  WriteDetector(use_material_maps, name);

  // Memory resources used by the application.
  vecmem::host_memory_resource host_mr;
  vecmem::cuda::device_memory_resource device_mr;
  traccc::memory_resource mr{device_mr, &host_mr};
  vecmem::cuda::managed_memory_resource mng_mr;
  vecmem::copy host_copy;

  // Read back detector file
  const std::string path = name + "/";
  detray::io::detector_reader_config reader_cfg{};
  reader_cfg.add_files(path + "toy_detector_geometry.json",
                       path + "toy_detector_surface_grids.json",
                       path + "toy_detector_homogeneous_material.json");

  auto [io_det, names] =
      detray::io::read_detector_json<traccc::default_detector_traits::host>(
          host_mr, reader_cfg);
  traccc::host_detector detector{};
  detector.template set<traccc::default_detector>(std::move(io_det));

  traccc::detector_buffer detector_buffer =
      traccc::buffer_from_host_detector(detector, mng_mr, host_copy);

  const auto field = traccc::construct_const_bfield(B);

  // Track generator
  using generator_type =
      detray::random_track_generator<traccc::free_track_parameters<>,
                                     uniform_gen_t>;
  generator_type::configuration gen_cfg{};
  gen_cfg.n_tracks(n_truth_tracks);
  gen_cfg.origin(std::get<1>(GetParam()));
  gen_cfg.origin_stddev(std::get<2>(GetParam()));
  gen_cfg.phi_range(std::get<5>(GetParam()));
  gen_cfg.eta_range(std::get<4>(GetParam()));
  gen_cfg.mom_range(std::get<3>(GetParam()));
  gen_cfg.randomize_charge(random_charge);
  gen_cfg.seed(42);
  generator_type generator(gen_cfg);

  // Smearing value for measurements
  traccc::measurement_smearer<traccc::default_algebra> meas_smearer(
      smearing[0], smearing[1]);

  using writer_type = traccc::smearing_writer<
      traccc::measurement_smearer<traccc::default_algebra>>;

  typename writer_type::config smearer_writer_cfg{meas_smearer};
  traccc::seed_generator<host_detector_type>::config seed_cfg{};
  seed_cfg.initial_sigmas = stddevs;

  // Run simulator
  const std::string full_path = io::data_directory() + path;
  std::filesystem::create_directories(full_path);
  auto sim = traccc::simulator<host_detector_type, b_field_t, generator_type,
                               writer_type>(
      ptc, n_events, detector.as<host_detector_type>(),
      field.as_field<traccc::const_bfield_backend_t<traccc::scalar>>(),
      std::move(generator), std::move(smearer_writer_cfg), full_path);
  sim.get_config().propagation.navigation.search_window = search_window;
  sim.run();

  // Stream object
  vecmem::cuda::stream_wrapper vecmem_stream;
  traccc::cuda::stream_wrapper stream{vecmem_stream.stream()};

  // Copy objects
  vecmem::cuda::async_copy copy{stream.cudaStream()};

  // Seed generator
  seed_generator<host_detector_type> sg(detector.as<host_detector_type>(),
                                        seed_cfg);

  // Finding algorithm configuration: One track per seed
  typename traccc::cuda::combinatorial_kalman_filter_algorithm::config_type cfg;
  cfg.ptc_hypothesis = ptc;
  cfg.max_num_branches_per_seed = 1;
  cfg.max_num_branches_per_surface = 1;
  cfg.chi2_max = 10.f;
  cfg.propagation.navigation.search_window = search_window;
  cfg.run_smoother = smoother_type::e_mbf;

  traccc::cuda::combinatorial_kalman_filter_algorithm one_way_finding(
      cfg, mr, copy, stream);
  cfg.two_way = true;
  traccc::cuda::combinatorial_kalman_filter_algorithm two_way_finding(
      cfg, mr, copy, stream);

  // Number of measurements before the seed
  constexpr unsigned int n_skipped_meas = 2u;

  for (std::size_t i_evt = 0; i_evt < n_events; i_evt++) {
    traccc::event_data evt_data(path, i_evt, host_mr);

    // Seeds on the third measurement of every particle
    traccc::bound_track_parameters_collection_types::host seeds(&host_mr);
    for (const auto& [particle, meas] : evt_data.m_ptc_to_meas_map) {
      if (meas.size() < n_skipped_meas + cfg.min_track_candidates_per_track) {
        continue;
      }
      const auto& param = evt_data.m_meas_to_param_map.at(meas[n_skipped_meas]);
      const free_track_parameters<> free_param(param.first, 0.f, param.second,
                                               particle.charge);
      seeds.push_back(
          sg(meas[n_skipped_meas].surface_link(), free_param,
             detail::particle_from_pdg_number<scalar>(particle.particle_type)));
    }
    const auto n_seeds = static_cast<unsigned int>(seeds.size());
    ASSERT_GT(n_seeds, 0u);

    traccc::bound_track_parameters_collection_types::buffer seeds_buffer{
        n_seeds, mr.main};
    copy.setup(seeds_buffer)->wait();
    copy(vecmem::get_data(seeds), seeds_buffer,
         vecmem::copy::type::host_to_device)
        ->wait();

    // Prepare the measurements
    traccc::edm::measurement_collection::host measurements_per_event{host_mr};
    traccc::io::read_measurements(measurements_per_event, i_evt, path);

    traccc::edm::measurement_collection::buffer measurements_buffer(
        static_cast<unsigned int>(measurements_per_event.size()), mr.main);
    copy.setup(measurements_buffer)->wait();
    copy(vecmem::get_data(measurements_per_event), measurements_buffer)->wait();

    // Run both finding algorithms
    auto run =
        [&](const auto& finding,
            traccc::edm::track_collection<traccc::default_algebra>::host&
                tracks,
            traccc::edm::track_state_collection<traccc::default_algebra>::host&
                states) {
          const traccc::edm::track_container<traccc::default_algebra>::buffer
              buffer = finding(detector_buffer, field, measurements_buffer,
                               seeds_buffer);
          copy(buffer.tracks, tracks)->wait();
          copy(buffer.states, states)->wait();
        };

    traccc::edm::track_collection<traccc::default_algebra>::host one_way_tracks{
        host_mr};
    traccc::edm::track_state_collection<traccc::default_algebra>::host
        one_way_states{host_mr};
    run(one_way_finding, one_way_tracks, one_way_states);

    traccc::edm::track_collection<traccc::default_algebra>::host two_way_tracks{
        host_mr};
    traccc::edm::track_state_collection<traccc::default_algebra>::host
        two_way_states{host_mr};
    run(two_way_finding, two_way_tracks, two_way_states);

    // The inward pass adds measurements to the tracks, but no tracks
    ASSERT_EQ(two_way_tracks.size(), one_way_tracks.size());
    ASSERT_GT(two_way_tracks.size(), 0u);

    // The order of the tracks is not defined. A joined track ends with the
    // states of its outward segment, so it is matched to the one-way track
    // with the same measurements as its tail.
    const auto measurements_of = [](const auto& track, const auto& states) {
      std::vector<unsigned int> result;
      for (const auto& link : track.constituent_links()) {
        result.push_back(states.at(link.index).measurement_index());
      }
      return result;
    };
    std::map<std::vector<unsigned int>, unsigned int> one_way_index;
    for (unsigned int i = 0u; i < one_way_tracks.size(); ++i) {
      one_way_index.emplace(
          measurements_of(one_way_tracks.at(i), one_way_states), i);
    }

    std::size_t n_one_way_meas = 0u;
    std::size_t n_two_way_meas = 0u;
    for (unsigned int i = 0u; i < two_way_tracks.size(); ++i) {
      const auto two_way = two_way_tracks.at(i);
      const std::vector<unsigned int> two_way_meas =
          measurements_of(two_way, two_way_states);
      auto match = one_way_index.end();
      for (std::size_t first = 0u; first < two_way_meas.size(); ++first) {
        match = one_way_index.find(std::vector<unsigned int>(
            two_way_meas.begin() + static_cast<std::ptrdiff_t>(first),
            two_way_meas.end()));
        if (match != one_way_index.end()) {
          break;
        }
      }
      ASSERT_NE(match, one_way_index.end())
          << "No one-way track for two-way track " << i;
      const auto one_way = one_way_tracks.at(match->second);
      ASSERT_GE(two_way.constituent_links().size(),
                one_way.constituent_links().size());
      ASSERT_GE(two_way.ndf(), one_way.ndf());
      ASSERT_GE(two_way.chi2(), one_way.chi2());
      ASSERT_TRUE(std::isfinite(two_way.pval()));

      n_one_way_meas += one_way.constituent_links().size();
      n_two_way_meas += two_way.constituent_links().size();

      for (const auto& link : two_way.constituent_links()) {
        ASSERT_EQ(link.type, edm::track_constituent_link::track_state);
        const auto smoothed = two_way_states.at(link.index).smoothed_params();
        ASSERT_FALSE(smoothed.is_invalid());
        for (unsigned int j = 0u; j < e_bound_size; ++j) {
          ASSERT_TRUE(std::isfinite(getter::element(smoothed.vector(), j, 0u)));
          ASSERT_GT(getter::element(smoothed.covariance(), j, j), 0.f);
        }
      }
    }

    // Most of the measurements before the seed are found, and not many more:
    // The perigee stopper ends the inward pass
    const auto n_new_meas =
        static_cast<double>(n_two_way_meas - n_one_way_meas);
    const auto n_expected = static_cast<double>(n_skipped_meas * n_seeds);
    EXPECT_GT(n_new_meas, 0.9 * n_expected);
    EXPECT_LT(n_new_meas, 1.05 * n_expected);
  }
}

INSTANTIATE_TEST_SUITE_P(
    CUDACkfToyDetectorValidation, CkfToyDetectorTests,
    ::testing::Values(
        std::make_tuple("toy_n_particles_1",
                        std::array<scalar, 3u>{0.f, 0.f, 0.f},
                        std::array<scalar, 3u>{0.f, 0.f, 0.f},
                        std::array<scalar, 2u>{1.f, 100.f},
                        std::array<scalar, 2u>{-4.f, 4.f},
                        std::array<scalar, 2u>{-traccc::constant<scalar>::pi,
                                               traccc::constant<scalar>::pi},
                        traccc::muon<scalar>(), 1, 1, false),
        std::make_tuple("toy_n_particles_10000",
                        std::array<scalar, 3u>{0.f, 0.f, 0.f},
                        std::array<scalar, 3u>{0.f, 0.f, 0.f},
                        std::array<scalar, 2u>{1.f, 100.f},
                        std::array<scalar, 2u>{-4.f, 4.f},
                        std::array<scalar, 2u>{-traccc::constant<scalar>::pi,
                                               traccc::constant<scalar>::pi},
                        traccc::muon<scalar>(), 10000, 1, false),
        std::make_tuple("toy_n_particles_10000_random_charge",
                        std::array<scalar, 3u>{0.f, 0.f, 0.f},
                        std::array<scalar, 3u>{0.f, 0.f, 0.f},
                        std::array<scalar, 2u>{1.f, 100.f},
                        std::array<scalar, 2u>{-4.f, 4.f},
                        std::array<scalar, 2u>{-traccc::constant<scalar>::pi,
                                               traccc::constant<scalar>::pi},
                        traccc::muon<scalar>(), 10000, 1, true)));
