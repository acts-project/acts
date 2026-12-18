// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/options/track_gbts_seeding.hpp"

#include "traccc/examples/utils/printable.hpp"
#include "traccc/io/read_gbts_config.hpp"

// System include(s).
#include <format>
#include <stdexcept>

namespace traccc::opts {

/// Convenience namespace int16_thand
namespace po = boost::program_options;

track_gbts_seeding::track_gbts_seeding() : interface("GBTS Options") {
  // get linking scheme
  m_desc.add_options()("gbts_layer_map_file",
                       boost::program_options::value(&layer_map_file)
                           ->default_value(layer_map_file),
                       "ACTS GBTS layer map file");
  m_desc.add_options()("gbts_connection_table_file",
                       boost::program_options::value(&connection_table_file)
                           ->default_value(connection_table_file),
                       "ACTS GBTS connection table file");
  m_desc.add_options()("useGBTS", boost::program_options::bool_switch(&useGBTS),
                       "use gbts algorithm");
  // set CLI tunings for graph building
  m_desc.add_options()(
      "min_pt", po::value(&min_pt)->default_value(min_pt),
      "min_pt to scale other cuts by with reference to 900 MeV [MeV]");
  m_desc.add_options()(
      "min_delta_phi",
      po::value(&gbts_config.gbts_dphi_window_params.min_delta_phi)
          ->default_value(gbts_config.gbts_dphi_window_params.min_delta_phi),
      "min_delta_phi for the sliding window [rads]");
  m_desc.add_options()(
      "dphi_coeff for the sliding window",
      po::value(&gbts_config.gbts_dphi_window_params.dphi_coeff)
          ->default_value(gbts_config.gbts_dphi_window_params.dphi_coeff),
      "dphi_coeff for the sliding window");
  m_desc.add_options()(
      "min_delta_phi_low_dr",
      po::value(&gbts_config.gbts_dphi_window_params.min_delta_phi_low_dr)
          ->default_value(
              gbts_config.gbts_dphi_window_params.min_delta_phi_low_dr),
      "min_delta_phi_low_dr for the sliding window [rads]");
  m_desc.add_options()(
      "dphi_coeff_low_dr",
      po::value(&gbts_config.gbts_dphi_window_params.dphi_coeff_low_dr)
          ->default_value(
              gbts_config.gbts_dphi_window_params.dphi_coeff_low_dr),
      "dphi_coeff_low_dr for the sliding window");
  m_desc.add_options()(
      "max_Kappa_high_tau",
      po::value(&gbts_config.gbts_make_graph_edges_params.max_Kappa_high_tau)
          ->default_value(
              gbts_config.gbts_make_graph_edges_params.max_Kappa_high_tau),
      "max curvature for an edge + origin triplet [1/mm] at high tau");
  m_desc.add_options()(
      "max_Kappa_low_tau",
      po::value(&gbts_config.gbts_make_graph_edges_params.max_Kappa_low_tau)
          ->default_value(
              gbts_config.gbts_make_graph_edges_params.max_Kappa_low_tau),
      "max curvature for an edge + origin triplet [1/mm] at low tau");

  m_desc.add_options()(
      "min_z0",
      po::value(&gbts_config.gbts_make_graph_edges_params.min_z0)
          ->default_value(gbts_config.gbts_make_graph_edges_params.min_z0),
      "min projected z0 for an edge [mm]");
  m_desc.add_options()(
      "max_z0",
      po::value(&gbts_config.gbts_make_graph_edges_params.max_z0)
          ->default_value(gbts_config.gbts_make_graph_edges_params.max_z0),
      "max projected z0 for an edge [mm]");
  m_desc.add_options()(
      "maxOuterRadius projected for an edge",
      po::value(&gbts_config.gbts_make_graph_edges_params.maxOuterRadius)
          ->default_value(
              gbts_config.gbts_make_graph_edges_params.maxOuterRadius),
      "maxOuterRadius [mm]");

  m_desc.add_options()(
      "cut_dphi_max",
      po::value(&gbts_config.gbts_match_graph_edges_params.cut_dphi_max)
          ->default_value(
              gbts_config.gbts_match_graph_edges_params.cut_dphi_max),
      "cut_dphi_max for edge matching [rads]");
  m_desc.add_options()(
      "cut_dcurv_max",
      po::value(&gbts_config.gbts_match_graph_edges_params.cut_dcurv_max)
          ->default_value(
              gbts_config.gbts_match_graph_edges_params.cut_dcurv_max),
      "cut_dcurv_max for edge matching [1/mm]");
  m_desc.add_options()(
      "cut_deta_max",
      po::value(&gbts_config.gbts_match_graph_edges_params.cut_deta_max)
          ->default_value(
              gbts_config.gbts_match_graph_edges_params.cut_deta_max),
      "cut_deta_max for edge matching");
  m_desc.add_options()("max_num_neighbours",
                       po::value(&gbts_config.max_num_neighbours)
                           ->default_value(gbts_config.max_num_neighbours),
                       "max connected neighbours for each edge");
  m_desc.add_options()(
      "max_edges_per_spacepoint",
      po::value(&gbts_config.max_edges_per_spacepoint)
          ->default_value(gbts_config.max_edges_per_spacepoint),
      "edge buffer capacity per spacepoint (edges beyond it are dropped)");
  m_desc.add_options()(
      "max_connected_edges_per_spacepoint",
      po::value(&gbts_config.max_connected_edges_per_spacepoint)
          ->default_value(gbts_config.max_connected_edges_per_spacepoint),
      "compacted graph capacity per spacepoint (connected edges beyond it "
      "are dropped)");
  m_desc.add_options()(
      "max_paths_per_spacepoint",
      po::value(&gbts_config.max_paths_per_spacepoint)
          ->default_value(gbts_config.max_paths_per_spacepoint),
      "path store capacity per spacepoint (paths beyond it are dropped)");
  m_desc.add_options()(
      "use_dropout",
      po::value(&gbts_config.gbts_convert_seeds_params.use_dropout)
          ->default_value(gbts_config.gbts_convert_seeds_params.use_dropout),
      "split a path into up to three seeds (0 = one seed per path)");
  m_desc.add_options()(
      "gbts_fit_parameters",
      po::bool_switch(&fit_parameters)->default_value(fit_parameters),
      "start the track finding from the fit of the GBTS seeds instead of the "
      "triplet estimate (turns use_dropout off)");
  // set CLI tuning for seed extraction kalman filter
  m_desc.add_options()(
      "sigma_transverse",
      po::value(&gbts_config.gbts_fit_segments_params.sigma_transverse)
          ->default_value(
              gbts_config.gbts_fit_segments_params.sigma_transverse),
      "measurement uncertainty of a node across the head edge in the seed fit "
      "[mm]");
  m_desc.add_options()(
      "sigma_longitudinal",
      po::value(&gbts_config.gbts_fit_segments_params.sigma_longitudinal)
          ->default_value(
              gbts_config.gbts_fit_segments_params.sigma_longitudinal),
      "measurement uncertainty of a node in z (barrel) or r (endcap) in the "
      "seed fit [mm]");
  m_desc.add_options()(
      "max_dchi2_transverse",
      po::value(&gbts_config.gbts_fit_segments_params.max_dchi2_transverse)
          ->default_value(
              gbts_config.gbts_fit_segments_params.max_dchi2_transverse),
      "maximum delta chi2 across the head edge in the seed fit");
  m_desc.add_options()(
      "max_dchi2_longitudinal",
      po::value(&gbts_config.gbts_fit_segments_params.max_dchi2_longitudinal)
          ->default_value(
              gbts_config.gbts_fit_segments_params.max_dchi2_longitudinal),
      "maximum delta chi2 in z in the seed fit");
  m_desc.add_options()(
      "add_hit",
      po::value(&gbts_config.gbts_fit_segments_params.add_hit)
          ->default_value(gbts_config.gbts_fit_segments_params.add_hit),
      "base quality to add for each hit on seed");
  m_desc.add_options()(
      "min_pt_fraction",
      po::value(&gbts_config.gbts_fit_segments_params.min_pt_fraction)
          ->default_value(gbts_config.gbts_fit_segments_params.min_pt_fraction),
      "softest track the seed fit keeps, as a fraction of min_pt");
  m_desc.add_options()(
      "post_fit_q_over_pt_factor",
      po::value(&gbts_config.gbts_fit_segments_params.post_fit_q_over_pt_factor)
          ->default_value(
              gbts_config.gbts_fit_segments_params.post_fit_q_over_pt_factor),
      "reject a fitted seed if |q/pT| times this exceeds the largest q/pT kept "
      "(0 = off)");
}

void track_gbts_seeding::read(const boost::program_options::variables_map&) {
  if (useGBTS && (layer_map_file.empty() || connection_table_file.empty())) {
    throw std::invalid_argument(
        "GBTS needs --gbts_layer_map_file and --gbts_connection_table_file");
  }
}

gbts_seedfinder_config track_gbts_seeding::config(
    const host_detector& detector) const {
  gbts_seedfinder_config result = gbts_config;
  if (useGBTS) {
    io::read_gbts_config(result, detector, layer_map_file,
                         connection_table_file, min_pt,
                         getDefaultLogger("GBTSconfig"));
  }
  return result;
}

std::unique_ptr<configuration_printable> track_gbts_seeding::as_printable()
    const {
  auto cat = std::make_unique<configuration_category>(m_description);

  cat->add_child(std::make_unique<configuration_kv_pair>(
      "using gbts algorithm ", std::to_string(useGBTS)));
  cat->add_child(std::make_unique<configuration_kv_pair>("gbts layer map file ",
                                                         layer_map_file));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "gbts connection table file ", connection_table_file));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "gbts fit parameters ", std::to_string(fit_parameters)));
  // Graph building flags
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "min_delta_phi ",
      std::format("{:.5f} ",
                  gbts_config.gbts_dphi_window_params.min_delta_phi)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "dphi_coeff ",
      std::format("{:.5f} ", gbts_config.gbts_dphi_window_params.dphi_coeff)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "min_delta_phi_low_dr ",
      std::format("{:.5f} ",
                  gbts_config.gbts_dphi_window_params.min_delta_phi_low_dr)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "dphi_coeff_low_dr ",
      std::format("{:.5f} ",
                  gbts_config.gbts_dphi_window_params.dphi_coeff_low_dr)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "max_Kappa_high_tau ",
      std::format(
          "{:.5f} ",
          gbts_config.gbts_make_graph_edges_params.max_Kappa_high_tau)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "max_Kappa_low_tau ",
      std::format("{:.5f} ",
                  gbts_config.gbts_make_graph_edges_params.max_Kappa_low_tau)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "min_z0 ",
      std::format("{:.5f} ", gbts_config.gbts_make_graph_edges_params.min_z0)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "max_z0 ",
      std::format("{:.5f} ", gbts_config.gbts_make_graph_edges_params.max_z0)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "maxOuterRadius ",
      std::format("{:.5f} ",
                  gbts_config.gbts_make_graph_edges_params.maxOuterRadius)));

  cat->add_child(std::make_unique<configuration_kv_pair>(
      "edge matching delta phi max ",
      std::format("{:.5f} ",
                  gbts_config.gbts_match_graph_edges_params.cut_dphi_max)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "edge matching delta curv max ",
      std::format("{:.5f} ",
                  gbts_config.gbts_match_graph_edges_params.cut_dcurv_max)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "edge matching delta eta max ",
      std::format("{:.5f} ",
                  gbts_config.gbts_match_graph_edges_params.cut_deta_max)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "max neighbours ", std::format("{} ", gbts_config.max_num_neighbours)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "max edges per spacepoint ",
      std::format("{} ", gbts_config.max_edges_per_spacepoint)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "max connected edges per spacepoint ",
      std::format("{} ", gbts_config.max_connected_edges_per_spacepoint)));
  // Seed extraction flags
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "sigma_transverse ",
      std::format("{:.5f} ",
                  gbts_config.gbts_fit_segments_params.sigma_transverse)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "sigma_longitudinal ",
      std::format("{:.5f} ",
                  gbts_config.gbts_fit_segments_params.sigma_longitudinal)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "max_dchi2_transverse ",
      std::format("{:.5f} ",
                  gbts_config.gbts_fit_segments_params.max_dchi2_transverse)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "max_dchi2_longitudinal ",
      std::format(
          "{:.5f} ",
          gbts_config.gbts_fit_segments_params.max_dchi2_longitudinal)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "quality per hit ",
      std::format("{:.5f} ", gbts_config.gbts_fit_segments_params.add_hit)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "min_pt_fraction ",
      std::format("{:.5f} ",
                  gbts_config.gbts_fit_segments_params.min_pt_fraction)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "post_fit_q_over_pt_factor ",
      std::format(
          "{:.5f} ",
          gbts_config.gbts_fit_segments_params.post_fit_q_over_pt_factor)));

  return cat;
}

}  // namespace traccc::opts
