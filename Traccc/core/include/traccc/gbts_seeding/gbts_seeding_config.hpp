// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// System include(s)
#include <climits>
#include <cstdint>
#include <memory>
#include <span>
#include <utility>
#include <vector>

// Project include(s).
#include "traccc/definitions/common.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/utils/messaging.hpp"

// Acts include(s).
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"

// Detray include(s).
#include <detray/geometry/identifier.hpp>

namespace traccc::device {

struct gbts_layerInfo {
  std::vector<char> type;
  // etaBin0 and numBins
  std::vector<std::pair<unsigned int, unsigned int>> info;
  // minEta and deltaEta
  std::vector<std::pair<float, float>> geo;

  void reserve(unsigned int n) {
    type.reserve(n);
    info.reserve(n);
    geo.reserve(n);
  }

  void addLayer(char layerType, unsigned int firstBin, unsigned int nBins,
                float minEta, float etaBinWidth) {
    type.push_back(layerType);
    info.push_back(std::make_pair(firstBin, nBins));
    geo.push_back(std::make_pair(minEta, etaBinWidth));
  }
};

// Named indices into the host counter vector, mirroring the layout in
// traccc/gbts_changes.
enum gbts_counter : unsigned int {
  nEdgesTotal,      // edges found by gbts_count_graph_edges (uncapped)
  nConnectedEdges,  // edges kept after the edge matching re-index
  nPaths,           // paths in the path store (uncapped)
  nCounters         // total number of counters
};

struct gbts_consts {
  // Longest seed candidate, in edges, that can be produced. Longer chains
  // are truncated at their inner end. It also bounds the CCA sweeps.
  static constexpr unsigned short max_seed_candidate_length = 15;
  static constexpr unsigned short node_buffer_length = 128;
  // Inner-bin nodes per graph-making work item. The count and fill kernels
  // run one thread per inner node, so this is also their block size.
  static constexpr unsigned int edge_chunk_size = 128;
};

}  // namespace traccc::device

namespace traccc {

// Tau-prediction cuts for device::gbts_sort_nodes.
struct gbts_sort_nodes_params {
  // Slope of the lower-bound tau line: min_tau = tMin_slope * (w - offset).
  float tMin_slope = 6.7f;
  // Minimum cluster width: offset = w_min.
  float offset = 0.2f;
  // Asymptotic lower bound on the upper-tau line (w -> large).
  float tMax_min = 1.6f;
  // Inverse-width correction term on the upper-tau line:
  // tMax_correction/(w+offset).
  float tMax_correction = 0.15f;
  // Slope of the upper-tau line:
  //   max_tau = tMax_min + tMax_correction / (w + offset) + tMax_slope * (w -
  //   offset).
  float tMax_slope = 6.1f;
  // |tau| acceptance for nodes without a usable cluster width.
  //   sinh(|eta_max|) = maxTau   ->   sinh(4.3) ~ 36
  float maxTau = 36.0f;
  // Opt-in: use a tau lookup table instead of the GPU-friendly linear
  // formula. The LUT is laid out as [w_bin_edge, min_tau_0, max_tau_0,
  // min_tau_1, max_tau_1].
  // TODO: Test this with the LUT on CPU
  bool useTauLUT = false;
  // Inverse cluster-width bin size used to index the LUT.
  float tau_lut_inv_bin = 0.0f;
  // Number of float entries in the LUT (bounds the index).
  unsigned int tauLutSize = 0;
};

// Geometric / kinematic edge cuts of the graph making.
struct gbts_make_graph_edges_params {
  // Two nodes must be radially separated to form an edge:
  // dr >= minDeltaRadius (mm)
  float minDeltaRadius = 2.0f;
  // z estimate at the beamline: z0 = z1 - r1*tau.
  // required min_z0 <= z0 <= max_z0.
  // +/-160 mm = chosen luminous-region.
  float min_z0 = -160.0f;
  float max_z0 = 160.0f;
  // Outer radius (mm) to which the edge is extrapolated for the ROI z cut.
  // Geometry input (~ outer pixel radius).
  float maxOuterRadius = 350.0f;
  // ROI band for zouter = z0 + maxOuterRadius*tau, required in [cut_zMinU,
  // cut_zMaxU]:  cut_zMin/MaxU = -/+ (|z0|_max + maxOuterRadius * tau_roi).
  float tau_roi = 45.0f;
  float cut_zMinU = min_z0 - maxOuterRadius * tau_roi;
  float cut_zMaxU = max_z0 + maxOuterRadius * tau_roi;
  // Maximum edge curvature = minimum pT:
  //   max_Kappa = curv_max = kappa/2 = c*q*B/(2*pT)
  //   = 0.299792458*2/(2*0.9) m^-1 = 0.333 m^-1 = 3.33e-4 mm^-1 (2 T, 0.9
  //   GeV).
  float max_Kappa_low_tau = 3.75e-4f;
  float max_Kappa_high_tau = 4.35e-4f;
  float max_Kappa_change_tau = 4.0f;
  // conditions to inflate edge-matching cuts
  float long_edge_dr = 50.0f;
  float long_edge_dz = 200.0f;
};

// Pair-matching cuts for device::gbts_match_graph_edges.
struct gbts_match_graph_edges_params {
  // |dphi_1 - dphi_2| <= cut_dphi_max rad.
  float cut_dphi_max = 0.012f;
  // |curv_1 - curv_2| <= cut_dcurv_max  (curv = dphi/dr).
  float cut_dcurv_max = 0.001f;
  // |eta_1-eta_2| <= cut_deta_max.
  float cut_deta_max = 0.007f;
  float deta_inflation = 0.003f;
  // tuning to tighten eta cut for high pT edges
  float less_scattering_curv = 1e-4f;
  float much_less_scattering_curv = 3e-5f;
  // deta_max *= 1.0f-high_pT_correction*((curv < less_scattering_curv) + (curv
  // < much_less_scattering_curv))
  float high_pT_correction = 0.2f;
  // tighten cuts a low eta and loosen at high eta to account for material
  float eta_correction = 0.2f;
  float eta_low_threshold = 1.6f;
  float eta_high_threshold = 2.7f;
  // cut on dphi/dphi_max + dcurv/dcurv_max + deta/deta_max
  float cut_ratio_sum_max = 1.3f;
};

// Delta-phi window of a bin pair, computed on the device from the radial
// separation of the bins.
struct gbts_dphi_window_params {
  // deltaPhi = min_delta_phi + dphi_coeff * maxDeltaR, where maxDeltaR is the
  // maximum radial separation of the pair of nodes.
  float min_delta_phi = 0.015f;
  float dphi_coeff = 2.2e-4f;
  // deltaPhi window used if deltaR < low_dr_threshold (mm)
  float min_delta_phi_low_dr = 0.002f;
  float dphi_coeff_low_dr = 4.33e-4f;
  // delta-R (mm) below which the "low dr" window is used.
  float low_dr_threshold = 60.0f;
};

// Tracking filter of the path fit in device::gbts_fill_path_store, as the
// CPU Acts::Experimental::GbtsTrackingFilter::Config.
struct gbts_fit_segments_params {
  // Measurement uncertainty of a node across the head edge (edgeFrameY).
  float sigma_transverse = 0.08f * unit<float>::mm;
  // Measurement uncertainty of a node in z (barrel) or r (endcap).
  float sigma_longitudinal = 0.25f * unit<float>::mm;

  // Weight of the edgeFrameY chi2 in the score.
  float weight_transverse = 0.5f;
  // Weight of the z chi2 in the score.
  float weight_longitudinal = 0.5f;

  // Maximum delta chi2 in edgeFrameY.
  float max_dchi2_transverse = 5.0f;
  // Maximum delta chi2 in z.
  float max_dchi2_longitudinal = 6.0f;

  // controls if seeds of shorter lengths
  // can win bidding against longer seeds.
  float add_hit = 14.0f;

  // seed quality is an int scaled up from a float
  // Exact int-scaling so the longest seed maps to ~1% of INT_MAX:
  float qual_scale =
      0.01f * static_cast<float>(INT_MAX) /
      (add_hit * static_cast<float>(
                     traccc::device::gbts_consts::max_seed_candidate_length));

  // Softest track kept, as a fraction of the minimum pT of the seeding.
  float min_pt_fraction = 0.5f;
  // A fitted path is rejected if |q/pT| * post_fit_q_over_pt_factor exceeds
  // max_q_over_pt; 0 switches the cut off.
  float post_fit_q_over_pt_factor = 1.5f;

  // Initial variance of (y' (edgeFrameY), sin(phi), q/pT):
  // - y' (edgeFrameY): 0.25 mm^2
  // - sin(phi): 0.001
  // - q/pT: 55.6 (e/GeV)^2
  float initial_variance_transverse[3] = {
      0.25f, 0.001f, 55.6f / (unit<float>::GeV * unit<float>::GeV)};
  // Initial variance of (z, cot(theta)):
  // - z: 1.5 mm^2
  // - cot(theta): 0.001
  float initial_variance_longitudinal[2] = {1.5f, 0.001f};

  // Largest |q/pT| kept, set by setLinkingScheme from the minimum pT and
  // min_pt_fraction.
  float max_q_over_pt = 1.f / (0.5f * 0.9f * unit<float>::GeV);

  // max_z0 is used from the graph_making to insure concistency
};

// Seed ambiguity / dropout parameters for device::gbts_convert_seeds
struct gbts_convert_seeds_params {
  /// if to do seed sorting (use if track following makes order dependent cuts)
  bool do_seed_sorting = true;
  // sample multiple triplets when forming seeds to hedge against outliers;
  // off, every path makes one seed (always so with parameters from the fit)
  bool use_dropout = true;
  // Curvature thresholds (1/m) for the dropout logic.
  // curv of 0.03 = pT of ~10 GeV in a 2T field, curv = c*q*B/(2*pT)
  float force_dropout_max_curv_m = 0.03f;
  // dcurv = dkappa between two triplets, outlier if > dropout_dcurv_m
  float dropout_dcurv_m = 0.007f;
  // Fraction of shared hits above which a seed loses a bid (~1/2). Tuning.
  float best_hit_frac = 0.49f;
  // Region switch for "tight" bidding:
  // cot(theta) = sinh(eta) = tight_bid_cot_threshold
  //   -> sinh(0.88) ~ 1.0, so tracks with |eta| < 0.88 get tighter
  //   hit-sharing cuts.
  float tight_bid_cot_threshold = 1.0f;
};

// SP counting cuts for device::gbts_count_spacepoints_by_layer
struct gbts_count_spacepoints_by_layer_params {
  // Maximum cluster width allowed on "type 1" layers.
  float type1_max_width = 0.2f;
  // If true, apply the cluster-width / tau cut at SP-counting time.
  bool doTauCut = true;
};

// An outer layer-eta bin linked to an inner one, with the values of the
// ACTS GbtsBinLink it came from.
struct gbts_bin_link {
  unsigned int bin = 0;
  // Chain length, in edges, a seed whose innermost edge is on this link must
  // reach: a triplet plus one confirmation by default.
  unsigned char min_seed_level = 3;
  // (Bz, Br) along the link, for the tracking filter.
  float magnetic_field[2] = {2.f * unit<float>::T, 0.f};
  // Radiation lengths crossed from the inner to the outer bin, the outer
  // layer included, for the tracking filter.
  float rad_len = 0.025f;
};

// Main configuration struct for the GBTS seeding algorithm.
struct gbts_seedfinder_config {
  bool setLinkingScheme(
      const std::vector<std::pair<unsigned int, std::vector<unsigned int>>>&
          binTables,
      const device::gbts_layerInfo layerInfo,
      std::vector<std::pair<std::uint64_t, std::int16_t>>& detrayGeoIDBinning,
      const float minPt, std::unique_ptr<const traccc::Logger> logger);

  /// Set the linking scheme from ACTS GBTS layers and bin connections
  ///
  /// The layers are binned in eta and the bins linked as an ACTS GBTS
  /// geometry does, against the z0 range of the graph making.
  ///
  /// @param layers The GBTS layers
  /// @param connections The eta bin connections between the layers
  /// @param etaBinWidth The eta bin width of the connections
  /// @param detrayGeoIDLayers The detray identifier of every surface on a
  ///                          GBTS layer and the id of its layer
  /// @param minPt The minimum pT the cuts are scaled to [MeV]
  /// @param logger Logger to use for output messages
  /// @return Whether the linking scheme could be set
  bool setGbtsGeometry(
      std::span<const Acts::Experimental::GbtsLayerDescription> layers,
      std::span<const Acts::Experimental::GbtsBinConnection> connections,
      const float etaBinWidth,
      std::span<const std::pair<std::uint64_t,
                                Acts::Experimental::GbtsExperimentLayerId>>
          detrayGeoIDLayers,
      const float minPt, std::unique_ptr<const traccc::Logger> logger);

  // layer linking and geometry: (inner bin, link to the outer bin)
  std::vector<std::pair<unsigned int, gbts_bin_link>> binTables{};
  traccc::device::gbts_layerInfo layerInfo{};
  unsigned int nLayers = 0;

  std::vector<std::int16_t> volumeToLayerMap{};
  std::vector<std::pair<unsigned int, unsigned int>> surfaceToLayerMap{};

  // Per kernel structs
  traccc::gbts_sort_nodes_params gbts_sort_nodes_params{};
  traccc::gbts_make_graph_edges_params gbts_make_graph_edges_params{};
  traccc::gbts_match_graph_edges_params gbts_match_graph_edges_params{};
  traccc::gbts_dphi_window_params gbts_dphi_window_params{};
  traccc::gbts_count_spacepoints_by_layer_params
      gbts_count_spacepoints_by_layer_params{};
  traccc::gbts_fit_segments_params gbts_fit_segments_params{};
  traccc::gbts_convert_seeds_params gbts_convert_seeds_params{};

  // Optional tau lookup table consumed by device::gbts_sort_nodes when
  // gbts_sort_nodes_params.useTauLUT is set.
  // Layout: [w_bin_edge, min_tau_0, max_tau_0, min_tau_1, max_tau_1]
  std::vector<float> tau_lut{};

  // node making bin counts
  // calculated from input layerInfo (geometry)
  unsigned int n_eta_bins = 0;

  // graph making maximums: max neighbours kept per edge.
  unsigned int max_num_neighbours = 10;

  // Edge buffer capacity per spacepoint.
  // edges beyond the capacity are dropped.
  unsigned int max_edges_per_spacepoint = 32;
  // Capacity of the compacted graph per spacepoint
  // connected edges beyond it are dropped.
  unsigned int max_connected_edges_per_spacepoint = 2;
  // Path store capacity per spacepoint
  // paths beyond the capacity are dropped.
  unsigned int max_paths_per_spacepoint = 2;
};

}  // namespace traccc
