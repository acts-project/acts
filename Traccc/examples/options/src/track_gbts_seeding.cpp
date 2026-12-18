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
  // set CLI tuning for seed extraction kalman filter
  m_desc.add_options()(
      "sigmaMS",
      po::value(&gbts_config.gbts_fit_segments_params.sigmaMS)
          ->default_value(gbts_config.gbts_fit_segments_params.sigmaMS),
      "sigmaMS for a 900MeV track at eta=0, used in seed fitting");
  m_desc.add_options()(
      "radLen",
      po::value(&gbts_config.gbts_fit_segments_params.radLen)
          ->default_value(gbts_config.gbts_fit_segments_params.radLen),
      "% radLen per layer for seed fitting");
  m_desc.add_options()(
      "sigma_x",
      po::value(&gbts_config.gbts_fit_segments_params.sigma_x)
          ->default_value(gbts_config.gbts_fit_segments_params.sigma_x),
      "sigma_x for a seed's fit");
  m_desc.add_options()(
      "sigma_y",
      po::value(&gbts_config.gbts_fit_segments_params.sigma_y)
          ->default_value(gbts_config.gbts_fit_segments_params.sigma_y),
      "sigma_y for a seed's fit");
  m_desc.add_options()(
      "maxDChi2_x",
      po::value(&gbts_config.gbts_fit_segments_params.maxDChi2_x)
          ->default_value(gbts_config.gbts_fit_segments_params.maxDChi2_x),
      "maxDChi2_x for a seed's fit");
  m_desc.add_options()(
      "maxDChi2_y ",
      po::value(&gbts_config.gbts_fit_segments_params.maxDChi2_y)
          ->default_value(gbts_config.gbts_fit_segments_params.maxDChi2_y),
      "maxDChi2_y for a seed's fit");
  m_desc.add_options()(
      "add_hit",
      po::value(&gbts_config.gbts_fit_segments_params.add_hit)
          ->default_value(gbts_config.gbts_fit_segments_params.add_hit),
      "base quality to add for each hit on seed");
  m_desc.add_options()(
      "inv_max_curvature",
      po::value(&gbts_config.gbts_fit_segments_params.inv_max_curvature)
          ->default_value(
              gbts_config.gbts_fit_segments_params.inv_max_curvature),
      "inv_max_curvature to stop following a seed [1/mm]");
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
      "sigmaMS ",
      std::format("{:.5f} ", gbts_config.gbts_fit_segments_params.sigmaMS)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "% radLen per layer ",
      std::format("{:.5f} ", gbts_config.gbts_fit_segments_params.radLen)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "sigma_x ",
      std::format("{:.5f} ", gbts_config.gbts_fit_segments_params.sigma_x)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "sigma_y ",
      std::format("{:.5f} ", gbts_config.gbts_fit_segments_params.sigma_y)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "maxDChi2_x ",
      std::format("{:.5f} ", gbts_config.gbts_fit_segments_params.maxDChi2_x)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "maxDChi2_y ",
      std::format("{:.5f} ", gbts_config.gbts_fit_segments_params.maxDChi2_y)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "quality per hit ",
      std::format("{:.5f} ", gbts_config.gbts_fit_segments_params.add_hit)));
  cat->add_child(std::make_unique<configuration_kv_pair>(
      "inv_max_curvature ",
      std::format("{:.5f} ",
                  gbts_config.gbts_fit_segments_params.inv_max_curvature)));

  return cat;
}

}  // namespace traccc::opts
