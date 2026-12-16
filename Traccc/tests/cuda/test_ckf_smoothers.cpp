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
#include "traccc/cuda/finding/progressive_kalman_filter_algorithm.hpp"
#include "traccc/io/read_detector.hpp"
#include "traccc/io/read_measurements.hpp"
#include "traccc/io/utils.hpp"
#include "traccc/simulation/event_generators.hpp"
#include "traccc/simulation/simulator.hpp"
#include "traccc/utils/event_data.hpp"
#include "traccc/utils/seed_generator.hpp"

// Test include(s).
#include "tests/kalman_fitting_toy_detector_test.hpp"

// VecMem include(s).
#include <vecmem/memory/cuda/device_memory_resource.hpp>
#include <vecmem/memory/cuda/managed_memory_resource.hpp>
#include <vecmem/memory/host_memory_resource.hpp>
#include <vecmem/utils/cuda/async_copy.hpp>
#include <vecmem/utils/cuda/stream_wrapper.hpp>

// GTest include(s).
#include <gtest/gtest.h>

// System include(s).
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace traccc;

namespace {

/// Accumulate the pulls of the smoothed track parameters
struct pull_stats {
  /// Pulls outside of this range are counted as outliers
  static constexpr double max_pull{5.};

  std::array<double, 5u> sum{};
  std::array<double, 5u> sum2{};
  std::array<std::size_t, 5u> n{};
  std::array<std::size_t, 5u> n_outliers{};

  void fill(const bound_track_parameters<>& truth,
            const bound_track_parameters<>& smoothed) {
    // loc0, loc1, phi, theta, qop
    for (unsigned int i = 0u; i < 5u; ++i) {
      double res{static_cast<double>(getter::element(smoothed.vector(), i, 0)) -
                 static_cast<double>(getter::element(truth.vector(), i, 0))};
      if (i == e_bound_phi) {
        res = std::remainder(res, 2. * constant<double>::pi);
      }
      const double var{
          static_cast<double>(getter::element(smoothed.covariance(), i, i))};
      const double pull{res / std::sqrt(var)};
      if (!std::isfinite(pull) || std::abs(pull) > max_pull) {
        ++n_outliers[i];
        continue;
      }
      sum[i] += pull;
      sum2[i] += pull * pull;
      ++n[i];
    }
  }

  double mean(unsigned int i) const {
    return sum[i] / static_cast<double>(n[i]);
  }
  double sigma(unsigned int i) const {
    return std::sqrt(sum2[i] / static_cast<double>(n[i]) - mean(i) * mean(i));
  }
  double outlier_fraction(unsigned int i) const {
    return static_cast<double>(n_outliers[i]) /
           static_cast<double>(n[i] + n_outliers[i]);
  }
};

/// Seed setup of the test
struct seed_setup {
  /// Name of the setup
  const char* name;
  /// Variance inflation factor of the seed covariance
  double cov_inflation;
  /// Relative transverse momentum resolution of the seeds
  double sigma_pT_rel;
  /// Set the seed position to the position of the first measurement
  bool seed_on_measurement;
};

/// Consistent seeds: precise seeds (smeared truth) with a consistent
/// covariance, so that the smoothed covariance on all track states is correct
constexpr seed_setup consistent_seeds{"consistent", 1., 0.0025, false};

/// Inflated seed covariance, as in production: the seed position is the
/// position of the first measurement, since the track finding does not
/// update the seed vector on the seed surface. The smoothed covariance on the
/// first surfaces is larger than the true error, because the seed prior is
/// wider than the seed error
constexpr seed_setup inflated_seeds{"inflated", 100., 0.05, true};

/// @returns the truth track parameters on the surface of a measurement (after
/// the material interaction, the same as the track states)
///
/// @tparam detector_t    the detector type
/// @tparam measurement_t the measurement type
///
/// @param det      the detector
/// @param evt_data the truth data of the event
/// @param meas     the measurement
template <typename detector_t, typename measurement_t>
bound_track_parameters<> truth_parameters(const detector_t& det,
                                          const traccc::event_data& evt_data,
                                          const measurement_t& meas) {
  const point3 global_pos = evt_data.m_meas_to_param_map.at(meas).first;
  const vector3 global_mom = evt_data.m_meas_to_mom_after_map.at(meas);
  const particle truth_ptc = evt_data.m_meas_to_ptc_map.at(meas).begin()->first;

  const detray::tracking_surface sf{det, meas.surface_link()};
  bound_track_parameters<> truth{};
  truth.set_bound_local(
      sf.global_to_bound({}, global_pos, vector::normalize(global_mom)));
  truth.set_phi(vector::phi(global_mom));
  truth.set_theta(vector::theta(global_mom));
  truth.set_qop(truth_ptc.charge / vector::norm(global_mom));

  return truth;
}

/// Correct the smoothed variances on the seed surface for an inflated seed
/// prior: the true error covariance is E = C - (1 - 1/f) C P0^-1 C, with the
/// smoothed covariance C, the (diagonal) seed prior P0 and the inflation
/// factor f. The seed position is the measurement, so the position prior is
/// consistent and not corrected
///
/// @param smoothed the smoothed parameters on the seed surface
/// @param seed     the seed parameters
/// @param f        the inflation factor of the seed covariance
///
/// @returns the smoothed parameters with the corrected variances
bound_track_parameters<> correct_for_seed_prior(
    const bound_track_parameters<>& smoothed,
    const bound_track_parameters<>& seed, const double f) {
  const auto& C = smoothed.covariance();
  const auto& P0 = seed.covariance();

  bound_track_parameters<> corrected{smoothed};
  for (unsigned int i = 0u; i < e_bound_size; ++i) {
    double e_ii{static_cast<double>(getter::element(C, i, i))};
    for (unsigned int k = e_bound_phi; k < e_bound_size; ++k) {
      const double c_ik{static_cast<double>(getter::element(C, i, k))};
      e_ii -= (1. - 1. / f) * c_ik * c_ik /
              static_cast<double>(getter::element(P0, k, k));
    }
    getter::element(corrected.covariance(), i, i) = static_cast<scalar>(e_ii);
  }

  return corrected;
}

}  // namespace

/// Check the smoothed track parameters of the CKF and the PKF with the MBF
/// smoother and the Kalman smoother in information form
class CkfSmootherToyDetectorTests : public KalmanFittingToyDetectorTests {};

TEST_P(CkfSmootherToyDetectorTests, Run) {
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
  const std::string path =
      (std::filesystem::current_path() / name).native() + "/";
  detray::io::detector_reader_config reader_cfg{};
  reader_cfg.add_files(path + "toy_detector_geometry.json",
                       path + "toy_detector_surface_grids.json",
                       path + "toy_detector_homogeneous_material.json");

  auto [io_det, names] =
      detray::io::read_detector_json<traccc::default_detector_traits::host>(
          host_mr, reader_cfg);
  traccc::host_detector detector{};
  detector.template set<traccc::default_detector>(std::move(io_det));
  const auto& host_det = detector.as<host_detector_type>();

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

  // Run simulator
  std::filesystem::create_directories(path);
  auto sim = traccc::simulator<host_detector_type, b_field_t, generator_type,
                               writer_type>(
      ptc, n_events, host_det,
      field.as_field<traccc::const_bfield_backend_t<traccc::scalar>>(),
      std::move(generator), std::move(smearer_writer_cfg), path);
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

  // Finding algorithm configuration
  finding_config cfg;
  cfg.ptc_hypothesis = ptc;
  cfg.max_num_branches_per_seed = 500;
  cfg.max_num_branches_per_surface = 1;
  cfg.chi2_max = 10.f;
  cfg.propagation.navigation.search_window = search_window;

  constexpr std::array<const char*, 5u> par_names{"loc0", "loc1", "phi",
                                                  "theta", "qop"};

  for (const seed_setup& setup : {consistent_seeds, inflated_seeds}) {
    // Seed generator: precise seeds, to keep the linearization error of the
    // extended Kalman filter small
    seed_generator<host_detector_type>::config seed_cfg{};
    seed_cfg.cov_inflation.fill(setup.cov_inflation);
    seed_cfg.sigma_phi = 0.05 * traccc::unit<double>::degree;
    seed_cfg.sigma_theta = 0.05 * traccc::unit<double>::degree;
    seed_cfg.sigma_pT_rel = setup.sigma_pT_rel;

    const bool is_inflated{setup.cov_inflation > 1.};

    for (const bool run_pkf : {false, true}) {
      for (const smoother_type smoother :
           {smoother_type::e_mbf, smoother_type::e_info_filter}) {
        cfg.run_smoother = smoother;

        // New seed generator for each configuration: all configurations get
        // the same (smeared) seeds
        seed_generator<host_detector_type> sg(host_det, seed_cfg);

        std::unique_ptr<device::track_finding_algorithm> device_finding;
        if (run_pkf) {
          device_finding =
              std::make_unique<cuda::progressive_kalman_filter_algorithm>(
                  cfg, mr, copy, stream);
        } else {
          device_finding =
              std::make_unique<cuda::combinatorial_kalman_filter_algorithm>(
                  cfg, mr, copy, stream);
        }

        // Pulls on all track states and on the seed surface (corrected for
        // the seed prior)
        pull_stats pulls{};
        pull_stats first_pulls{};
        std::size_t n_tracks{0u};
        std::size_t n_failed{0u};

        // Iterate over events
        for (std::size_t i_evt = 0; i_evt < n_events; i_evt++) {
          // Truth Track Candidates
          traccc::event_data evt_data(path, i_evt, host_mr);

          traccc::edm::measurement_collection::host truth_measurements{host_mr};
          traccc::edm::track_container<traccc::default_algebra>::host
              truth_track_candidates{host_mr};
          evt_data.generate_truth_candidates(truth_track_candidates,
                                             truth_measurements, sg, host_mr);

          // Prepare truth seeds
          traccc::bound_track_parameters_collection_types::host seeds(&host_mr);
          std::map<std::uint64_t, bound_track_parameters<>> seed_of_particle;
          for (unsigned int i_trk = 0;
               i_trk < truth_track_candidates.tracks.size(); i_trk++) {
            const auto trk = truth_track_candidates.tracks.at(i_trk);
            bound_track_parameters<> seed{trk.params()};
            if (!trk.constituent_links().empty()) {
              const auto m0 =
                  truth_measurements.at(trk.constituent_links().at(0u).index);
              if (setup.seed_on_measurement) {
                seed.set_bound_local(
                    {m0.local_position()[0], m0.local_position()[1]});
              }
              seed_of_particle[evt_data.m_meas_to_ptc_map.at(m0)
                                   .begin()
                                   ->first.particle_id] = seed;
            }
            seeds.push_back(seed);
          }

          traccc::bound_track_parameters_collection_types::buffer seeds_buffer{
              static_cast<unsigned int>(seeds.size()), mr.main};
          copy.setup(seeds_buffer)->wait();
          copy(vecmem::get_data(seeds), seeds_buffer,
               vecmem::copy::type::host_to_device)
              ->wait();

          // Prepare the measurements
          traccc::edm::measurement_collection::host measurements{host_mr};
          traccc::io::read_measurements(measurements, i_evt, path);

          traccc::edm::measurement_collection::buffer measurements_buffer(
              static_cast<unsigned int>(measurements.size()), mr.main);
          copy.setup(measurements_buffer)->wait();
          copy(vecmem::get_data(measurements), measurements_buffer)->wait();

          // Run device finding
          traccc::edm::track_container<traccc::default_algebra>::buffer
              tracks_buffer = (*device_finding)(
                  detector_buffer, field, measurements_buffer, seeds_buffer);

          traccc::edm::track_collection<traccc::default_algebra>::host tracks{
              host_mr};
          traccc::edm::track_state_collection<traccc::default_algebra>::host
              track_states{host_mr};
          copy(tracks_buffer.tracks, tracks)->wait();
          copy(tracks_buffer.states, track_states)->wait();

          // Compare the smoothed parameters with the truth
          for (unsigned int i_trk = 0u; i_trk < tracks.size(); ++i_trk) {
            const auto track = tracks.at(i_trk);
            if (track.constituent_links().empty()) {
              continue;
            }
            ++n_tracks;
            if (track.fit_outcome() != track_fit_outcome::SUCCESS) {
              ++n_failed;
              continue;
            }

            for (const edm::track_constituent_link& link :
                 track.constituent_links()) {
              ASSERT_EQ(link.type, edm::track_constituent_link::track_state);
              const auto state = track_states.at(link.index);
              ASSERT_TRUE(state.is_smoothed());

              const edm::measurement meas =
                  measurements.at(state.measurement_index());
              pulls.fill(truth_parameters(host_det, evt_data, meas),
                         state.smoothed_params());
            }

            // Seed surface: pulls with the true error covariance
            const auto first_state =
                track_states.at(track.constituent_links().at(0u).index);
            const edm::measurement first_meas =
                measurements.at(first_state.measurement_index());
            const auto seed_it =
                seed_of_particle.find(evt_data.m_meas_to_ptc_map.at(first_meas)
                                          .begin()
                                          ->first.particle_id);
            if (seed_it != seed_of_particle.end() &&
                seed_it->second.surface_link() == first_meas.surface_link()) {
              first_pulls.fill(
                  truth_parameters(host_det, evt_data, first_meas),
                  correct_for_seed_prior(first_state.smoothed_params(),
                                         seed_it->second, setup.cov_inflation));
            }
          }
        }

        const std::string tag{
            std::string(setup.name) + " seeds, " + (run_pkf ? "PKF" : "CKF") +
            " " + (smoother == smoother_type::e_mbf ? "MBF" : "InfoFilter")};

        ASSERT_GT(n_tracks, 0u) << tag;
        std::cout << tag << ": " << n_failed << "/" << n_tracks
                  << " tracks failed the smoothing" << std::endl;
        if (is_inflated) {
          EXPECT_EQ(n_failed, 0u) << tag;
        } else {
          EXPECT_LT(
              static_cast<double>(n_failed) / static_cast<double>(n_tracks),
              0.01)
              << tag;
        }

        for (unsigned int i = 0u; i < 5u; ++i) {
          std::cout << tag << " pull " << par_names[i]
                    << ": mean = " << pulls.mean(i)
                    << ", sigma = " << pulls.sigma(i)
                    << ", outliers = " << pulls.outlier_fraction(i)
                    << " | seed surface (prior corrected): mean = "
                    << first_pulls.mean(i)
                    << ", sigma = " << first_pulls.sigma(i)
                    << ", outliers = " << first_pulls.outlier_fraction(i)
                    << std::endl;
          EXPECT_LT(pulls.outlier_fraction(i), 0.02)
              << tag << " " << par_names[i];
          if (is_inflated) {
            // The inflated prior only widens the smoothed covariance
            EXPECT_LT(pulls.sigma(i), 1.15) << tag << " " << par_names[i];

            EXPECT_NEAR(first_pulls.mean(i), 0., 0.1)
                << tag << " " << par_names[i];
            EXPECT_NEAR(first_pulls.sigma(i), 1., 0.15)
                << tag << " " << par_names[i];
            EXPECT_LT(first_pulls.outlier_fraction(i), 0.02)
                << tag << " " << par_names[i];
          } else {
            EXPECT_NEAR(pulls.mean(i), 0., 0.1) << tag << " " << par_names[i];
            EXPECT_NEAR(pulls.sigma(i), 1., 0.15) << tag << " " << par_names[i];
          }
        }
      }
    }
  }
}

INSTANTIATE_TEST_SUITE_P(
    CUDACkfSmootherToyDetectorValidation, CkfSmootherToyDetectorTests,
    ::testing::Values(std::make_tuple(
        "toy_smoothers_n_particles_1000", std::array<scalar, 3u>{0.f, 0.f, 0.f},
        std::array<scalar, 3u>{0.f, 0.f, 0.f},
        std::array<scalar, 2u>{1.f, 100.f}, std::array<scalar, 2u>{-3.f, 3.f},
        std::array<scalar, 2u>{-traccc::constant<scalar>::pi,
                               traccc::constant<scalar>::pi},
        traccc::muon<scalar>(), 1000, 1, true)));
