// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Project include(s).
#include "traccc/options/track_finding.hpp"

#include "traccc/examples/utils/printable.hpp"
#include "traccc/utils/particle.hpp"

// System include(s).
#include <algorithm>
#include <format>
#include <sstream>
#include <stdexcept>

namespace traccc::opts {

/// Convenience namespace shorthand
namespace po = boost::program_options;

track_finding::track_finding() : interface("Track Finding Options") {
  m_desc.add_options()("max-num-branches-per-seed",
                       po::value(&m_config.max_num_branches_per_seed)
                           ->default_value(m_config.max_num_branches_per_seed),
                       "Max number of branches per seed");
  m_desc.add_options()(
      "max-num-branches-per-surface",
      po::value(&m_config.max_num_branches_per_surface)
          ->default_value(m_config.max_num_branches_per_surface),
      "Max number of branches per surface");
  m_desc.add_options()(
      "max-num-tracks-per-measurement",
      po::value(&m_config.max_num_tracks_per_measurement)
          ->default_value(m_config.max_num_tracks_per_measurement),
      "Max number of tracks per input measurement; zero disables pruning");
  m_desc.add_options()(
      "min-measurement-voting-fraction",
      po::value(&m_config.min_measurement_voting_fraction)
          ->default_value(m_config.min_measurement_voting_fraction),
      "Min fraction of voting measurements; only used if "
      "`max-num-tracks-per-measurement` is non-zero");
  m_desc.add_options()("track-candidates-range",
                       po::value(&m_track_candidates_range)
                           ->value_name("MIN:MAX")
                           ->default_value(m_track_candidates_range),
                       "Range of track candidates number");
  m_desc.add_options()(
      "min-step-length-for-next-surface",
      po::value(&m_config.min_step_length_for_next_surface)
          ->default_value(m_config.min_step_length_for_next_surface),
      "Minimum step length that track should make to reach the next surface. "
      "This should be set higher than the overstep tolerance not to make it "
      "stay on the same surface");
  m_desc.add_options()(
      "max-step-counts-for-next-surface",
      po::value<unsigned int>(&m_config.max_step_counts_for_next_surface)
          ->default_value(m_config.max_step_counts_for_next_surface),
      "Maximum step counts that track can make to reach the next surface");
  m_desc.add_options()(
      "chi2-max",
      po::value(&m_config.chi2_max)->default_value(m_config.chi2_max),
      "Maximum Chi suqare that measurements can be included in the track");
  m_desc.add_options()("max-num-skipping-per-cand",
                       po::value(&m_config.max_num_skipping_per_cand)
                           ->default_value(m_config.max_num_skipping_per_cand),
                       "Maximum allowed number of skipped steps per candidate");
  m_desc.add_options()(
      "max-num-consecutive-skipped",
      po::value(&m_config.max_num_consecutive_skipped)
          ->default_value(m_config.max_num_consecutive_skipped),
      "Maximum allowed number of consecutive skipped steps");
  m_desc.add_options()("particle-hypothesis",
                       po::value(&m_pdg_number)->default_value(m_pdg_number),
                       "PDG number for the particle hypothesis");
  m_desc.add_options()(
      "finding-min-total-momentum",
      po::value(&m_config.min_p)->default_value(m_config.min_p),
      "Minimum total track momentum [GeV]");
  m_desc.add_options()(
      "finding-min-transverse-momentum",
      po::value(&m_config.min_pT)->default_value(m_config.min_pT),
      "Minimum transverse track momentum [GeV]");
  m_desc.add_options()(
      "duplicate-removal-minimum-length",
      po::value(&m_config.duplicate_removal_minimum_length)
          ->default_value(m_config.duplicate_removal_minimum_length),
      "Minimum track length for deduplication (0 to disable) [cardinal]");
  m_desc.add_options()(
      "finding-run-pkf", po::value(&run_pkf)->default_value(run_pkf),
      "Whether to run the progressive Kalman filter algorithm instead of the "
      "combinatorial Kalman filter algorithm");
  m_desc.add_options()(
      "finding-run-smoother",
      po::value(&m_config.run_smoother)->default_value(m_config.run_smoother),
      "Configure the smoother [none, MBF, Kalman, InfoFilter]");
  m_desc.add_options()(
      "finding-pkf-seed-dedup",
      po::value(&m_config.pkf_seed_dedup_max_distance)
          ->default_value(m_config.pkf_seed_dedup_max_distance),
      "Maximum distance of duplicate seeds at the z axis in units of the seed "
      "resolution, for the PKF (0: off)");
  m_desc.add_options()(
      "finding-pkf-pause-n-track-states",
      po::value(&m_pkf_pause_n_track_states)
          ->multitoken()
          ->default_value(m_pkf_pause_n_track_states,
                          std::to_string(m_pkf_pause_n_track_states[0])),
      "Pause the PKF propagation after these numbers of new track states to "
      "re-sort the tracks, one value per segment (the last value repeats, "
      "0: off)");
  m_desc.add_options()(
      "finding-pkf-remove-duplicates",
      po::bool_switch(&m_config.pkf_remove_duplicates),
      "Remove duplicate tracks when the PKF propagation pauses");
  m_desc.add_options()("initial-links-per-seed",
                       po::value(&m_config.initial_links_per_seed)
                           ->default_value(m_config.initial_links_per_seed),
                       "Initial number of links to allocate memory for "
                       "[cardinal] [compute performance only]");
}

void track_finding::read(const po::variables_map &) {
  m_config.min_p *= traccc::unit<float>::GeV;
  m_config.min_pT *= traccc::unit<float>::GeV;

  if (m_pkf_pause_n_track_states.empty() ||
      m_pkf_pause_n_track_states.size() >
          m_config.pkf_pause_n_track_states.size()) {
    throw std::invalid_argument(
        std::format("Give 1 to {} PKF pause intervals",
                    m_config.pkf_pause_n_track_states.size()));
  }
  m_config.pkf_pause_n_track_states.fill(0u);
  std::ranges::copy(m_pkf_pause_n_track_states,
                    m_config.pkf_pause_n_track_states.begin());
}

track_finding::operator finding_config() const {
  finding_config out = m_config;

  out.min_track_candidates_per_track = m_track_candidates_range[0];
  out.max_track_candidates_per_track = m_track_candidates_range[1];
  out.ptc_hypothesis =
      detail::particle_from_pdg_number<traccc::scalar>(m_pdg_number);

  return out;
}

std::unique_ptr<configuration_printable> track_finding::as_printable() const {
  auto cat = std::make_unique<configuration_category>(m_description);

  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Max branches per seed",
      std::to_string(m_config.max_num_branches_per_seed)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Max branches at surface",
      std::to_string(m_config.max_num_branches_per_surface)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Max tracks per measurement",
      std::to_string(m_config.max_num_tracks_per_measurement)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Min measurement voting fraction",
      std::to_string(m_config.min_measurement_voting_fraction)));
  std::ostringstream candidate_ss;
  candidate_ss << m_track_candidates_range;
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Track candidate range", candidate_ss.str()));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Min step length to next surface",
      std::to_string(m_config.min_step_length_for_next_surface) + " mm"));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Max step count to next surface",
      std::to_string(m_config.max_step_counts_for_next_surface)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Max Chi2", std::to_string(m_config.chi2_max)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Max holes per candidate",
      std::to_string(m_config.max_num_skipping_per_cand)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Min track length for deduplication",
      std::to_string(m_config.duplicate_removal_minimum_length)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "PDG number", std::to_string(m_pdg_number)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Minimum pT",
      std::format("{} GeV", m_config.min_pT / traccc::unit<float>::GeV)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Minimum p",
      std::format("{} GeV", m_config.min_p / traccc::unit<float>::GeV)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Run PKF", run_pkf ? "true" : "false"));
  std::stringstream os{};
  os << m_config.run_smoother;
  cat->add_child(
      std::make_unique<configuration_kv_pair>("Run smoother", os.str()));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "PKF seed deduplication distance",
      std::to_string(m_config.pkf_seed_dedup_max_distance)));
  std::string pause_str;
  for (unsigned int n : m_pkf_pause_n_track_states) {
    pause_str += (pause_str.empty() ? "" : " ") + std::to_string(n);
  }
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "PKF pause after n track states", pause_str));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "PKF duplicate removal", m_config.pkf_remove_duplicates ? "yes" : "no"));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "Initial links per seed",
      std::to_string(m_config.initial_links_per_seed)));

  return cat;
}
}  // namespace traccc::opts
