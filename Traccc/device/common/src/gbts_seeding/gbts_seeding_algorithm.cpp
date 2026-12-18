// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/gbts_seeding/device/gbts_seeding_algorithm.hpp"

#include "traccc/gbts_seeding/gbts_seeding_config.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_buffer.hpp>
#include <vecmem/containers/vector.hpp>

// System include(s).
#include <algorithm>
#include <cmath>
#include <tuple>
#include <utility>
#include <vector>

namespace traccc::device {

// Stage 1:
// Bin the spacepoints by layer in eta and phi,
// compute the node parameters (x, y, z, w)
// and the bin-wise min/max radius for the graph-building cuts.
auto gbts_seeding_algorithm::make_nodes(
    const edm::spacepoint_collection::const_view& spacepoints,
    const edm::measurement_collection::const_view& measurements,
    const unsigned int nSp) const -> node_making_output {
  const gbts_seedfinder_config& cfg = m_config;

  // 1. Fused binning: assign each spacepoint a layer (or reject it), write
  //    its reduced parameters and its node sort key, all in a single pass.
  //    The node buffers are sized by nSp, so the node count stays on the
  //    device.

  vecmem::data::vector_buffer<float4> reducedSP_buf(nSp, mr().main);
  copy().setup(vecmem::ignore_event, reducedSP_buf);

  vecmem::data::vector_buffer<unsigned long long int> sort_keys_buf(nSp,
                                                                    mr().main);
  copy().setup(vecmem::ignore_event, sort_keys_buf);
  vecmem::data::vector_buffer<unsigned int> sort_values_buf(nSp, mr().main);
  copy().setup(vecmem::ignore_event, sort_values_buf);

  gbts_bin_spacepoints_kernel(gbts_bin_spacepoints_payload{
      .nSp = nSp,
      .spacepoints = spacepoints,
      .measurements = measurements,
      .volumeToLayerMap = m_volume_to_layer_map_buffer,
      .surfaceToLayerMap = m_surface_to_layer_map_buffer,
      .layerType = m_layer_type_buffer,
      .layer_info = m_layer_info_buffer,
      .layer_geo = m_layer_geo_buffer,
      .reducedSP = reducedSP_buf,
      .sort_keys = sort_keys_buf,
      .sort_values = sort_values_buf,
      .volumeMapSize = cfg.volumeToLayerMap.size(),
      .surfaceMapSize = cfg.surfaceToLayerMap.size(),
      .gbts_count_spacepoints_by_layer_params =
          cfg.gbts_count_spacepoints_by_layer_params,
  });

  vecmem::data::vector_buffer<float4> node_params_buf(nSp, mr().main);
  copy().setup(vecmem::ignore_event, node_params_buf);
  vecmem::data::vector_buffer<float> node_phi_buf(nSp, mr().main);
  copy().setup(vecmem::ignore_event, node_phi_buf);
  vecmem::data::vector_buffer<unsigned int> node_index_buf(nSp, mr().main);
  copy().setup(vecmem::ignore_event, node_index_buf);
  // Per eta bin node offsets, written by gbts_sort_nodes.
  vecmem::data::vector_buffer<unsigned int> eta_bin_offsets_buf(
      cfg.n_eta_bins + 1, mr().main);
  copy().setup(vecmem::ignore_event, eta_bin_offsets_buf);

  gbts_sort_nodes_kernel(gbts_sort_nodes_payload{
      .nSp = nSp,
      .nEtaBins = cfg.n_eta_bins,
      .reducedSP = reducedSP_buf,
      .sort_keys = sort_keys_buf,
      .sort_values = sort_values_buf,
      .node_params = node_params_buf,
      .node_phi = node_phi_buf,
      .node_index = node_index_buf,
      .eta_bin_offsets = eta_bin_offsets_buf,
      .tau_lut = m_tau_lut_buffer,
      .gbts_sort_nodes_params = cfg.gbts_sort_nodes_params,
  });

  vecmem::data::vector_buffer<float> bin_rads_buf(2 * cfg.n_eta_bins,
                                                  mr().main);
  copy().setup(vecmem::ignore_event, bin_rads_buf);

  gbts_find_minmax_radius_kernel(gbts_find_minmax_radius_payload{
      .nEtaBins = cfg.n_eta_bins,
      .eta_bin_offsets = eta_bin_offsets_buf,
      .node_params = node_params_buf,
      .bin_rads = bin_rads_buf,
  });

  // Sorting and node creation still access the local sort keys and values.
  synchronize();

  return node_making_output{
      std::move(reducedSP_buf), std::move(node_params_buf),
      std::move(node_phi_buf),  std::move(node_index_buf),
      std::move(bin_rads_buf),  std::move(eta_bin_offsets_buf)};
}

// Stage 2:
// Find edges between compatible nodes. The output is the compacted graph
// (an edge list with the accepted neighbour edges of every edge).
auto gbts_seeding_algorithm::create_edges(
    vecmem::data::vector_buffer<float4> node_params,
    vecmem::data::vector_buffer<float> node_phi,
    vecmem::data::vector_buffer<unsigned int> node_index,
    vecmem::data::vector_buffer<float> bin_rads,
    vecmem::data::vector_buffer<unsigned int> eta_bin_offsets,
    const unsigned int nSp, vecmem::vector<unsigned int>& h_counters) const
    -> graph_making_output {
  const gbts_seedfinder_config& cfg = m_config;

  // 1. Work list: one item per (bin pair, chunk of the inner bin).
  constexpr unsigned int chunk_size = gbts_consts::edge_chunk_size;
  const unsigned int nWorkMax =
      m_nBinPairs + m_maxPairsPerBin1 * (nSp / chunk_size + 1u);
  vecmem::data::vector_buffer<unsigned int> pair_work_begin_buf(m_nBinPairs + 1,
                                                                mr().main);
  copy().setup(vecmem::ignore_event, pair_work_begin_buf);
  vecmem::data::vector_buffer<gbts_graph_edges_work_item> work_items_buf(
      nWorkMax, mr().main);
  copy().setup(vecmem::ignore_event, work_items_buf);
  gbts_build_edge_work_list_kernel(gbts_build_edge_work_list_payload{
      .nBinPairs = m_nBinPairs,
      .bin_pairs = m_bin_pairs_buffer,
      .eta_bin_offsets = eta_bin_offsets,
      .bin_rads = bin_rads,
      .gbts_dphi_window_params = cfg.gbts_dphi_window_params,
      .pair_work_begin = pair_work_begin_buf,
      .work_items = work_items_buf,
  });

  // 2. Count the edges per inner node.
  const float max_Kappa =
      std::max(cfg.gbts_make_graph_edges_params.max_Kappa_low_tau,
               cfg.gbts_make_graph_edges_params.max_Kappa_high_tau);
  const edge_params_converter edge_params_maker(
      max_Kappa, cfg.gbts_sort_nodes_params.maxTau);
  vecmem::data::vector_buffer<unsigned int> edge_counts_buf(
      nWorkMax * chunk_size, mr().main);
  copy().setup(vecmem::ignore_event, edge_counts_buf);
  // Per node edge counts at [node + 1]; the scan turns them into the edge
  // buckets and leaves the edge count at [nSp].
  vecmem::data::vector_buffer<unsigned int> num_outgoing_edges_buf(nSp + 1,
                                                                   mr().main);
  copy().setup(vecmem::ignore_event, num_outgoing_edges_buf);
  copy().memset(vecmem::ignore_event, num_outgoing_edges_buf, 0);
  gbts_count_graph_edges_kernel(gbts_count_graph_edges_payload{
      .nWorkMax = nWorkMax,
      .pair_work_begin = pair_work_begin_buf,
      .work_items = work_items_buf,
      .node_params = node_params,
      .node_phi = node_phi,
      .gbts_make_graph_edges_params = cfg.gbts_make_graph_edges_params,
      .edge_counts = edge_counts_buf,
      .num_outgoing_edges = num_outgoing_edges_buf,
  });

  // 3. Write the edges into their slots. The buffers are sized by the edge
  //    count, up to max_edges_per_spacepoint per spacepoint.
  copy()(
      vecmem::data::vector_view<unsigned int>{
          1u, num_outgoing_edges_buf.ptr() + nSp},
      vecmem::data::vector_view<unsigned int>{
          1u, h_counters.data() + gbts_counter::nEdgesTotal})
      ->wait();
  const unsigned int nEdgesTotal = h_counters[gbts_counter::nEdgesTotal];
  if (nEdgesTotal == 0u) {
    TRACCC_WARNING("No graph edges were found");
    return graph_making_output{};
  }
  const unsigned int nEdgesCapacity = cfg.max_edges_per_spacepoint * nSp;
  if (nEdgesTotal > nEdgesCapacity) {
    TRACCC_WARNING("Edge buffer capacity ("
                   << nEdgesCapacity << ") exceeded, "
                   << nEdgesTotal - nEdgesCapacity
                   << " edges and the paths through them will be lost. "
                      "Increase max_edges_per_spacepoint");
  }
  const unsigned int nEdgesMax = std::min(nEdgesTotal, nEdgesCapacity);
  vecmem::data::vector_buffer<uint2> edge_nodes_buf(nEdgesMax, mr().main);
  copy().setup(vecmem::ignore_event, edge_nodes_buf);
  vecmem::data::vector_buffer<short4> edge_params_buf(nEdgesMax, mr().main);
  copy().setup(vecmem::ignore_event, edge_params_buf);
  vecmem::data::vector_buffer<unsigned int> edge_link_buf(nEdgesMax, mr().main);
  copy().setup(vecmem::ignore_event, edge_link_buf);

  gbts_fill_graph_edges_kernel(gbts_fill_graph_edges_payload{
      .nWorkMax = nWorkMax,
      .pair_work_begin = pair_work_begin_buf,
      .work_items = work_items_buf,
      .node_params = node_params,
      .node_phi = node_phi,
      .gbts_make_graph_edges_params = cfg.gbts_make_graph_edges_params,
      .pair_group_begin = m_pair_group_begin_buffer,
      .edge_counts = edge_counts_buf,
      .num_outgoing_edges = num_outgoing_edges_buf,
      .edge_params_maker = edge_params_maker,
      .nEdgesMax = nEdgesMax,
      .edge_nodes = edge_nodes_buf,
      .edge_params = edge_params_buf,
      .edge_link = edge_link_buf,
  });

  // 4. Match every edge with the edges entering its outer node, then
  //    compact the kept edges.
  vecmem::data::vector_buffer<unsigned char> num_neighbours_buf(nEdgesMax,
                                                                mr().main);
  copy().setup(vecmem::ignore_event, num_neighbours_buf);
  vecmem::data::vector_buffer<unsigned int> neighbours_buf(
      cfg.max_num_neighbours * nEdgesMax, mr().main);
  copy().setup(vecmem::ignore_event, neighbours_buf);
  vecmem::data::vector_buffer<unsigned int> edge_kept_buf(nEdgesMax, mr().main);
  copy().setup(vecmem::ignore_event, edge_kept_buf);
  copy().memset(vecmem::ignore_event, edge_kept_buf, 0);
  vecmem::data::vector_buffer<unsigned int> reIndexer_buf(nEdgesMax, mr().main);
  copy().setup(vecmem::ignore_event, reIndexer_buf);

  gbts_match_graph_edges_kernel(gbts_match_graph_edges_payload{
      .nEdgesMax = nEdgesMax,
      .nMaxNei = cfg.max_num_neighbours,
      .gbts_match_graph_edges_params = cfg.gbts_match_graph_edges_params,
      .edge_params = edge_params_buf,
      .edge_nodes = edge_nodes_buf,
      .num_outgoing_edges = num_outgoing_edges_buf,
      .num_neighbours = num_neighbours_buf,
      .neighbours = neighbours_buf,
      .kept = edge_kept_buf,
      .reIndexer = reIndexer_buf,
      .edge_params_decoder = edge_params_maker,
  });

  // 5. Compress the kept edges into the output graph.
  const unsigned int nConnectedEdgesMax =
      cfg.max_connected_edges_per_spacepoint * nSp;
  vecmem::data::vector_buffer<unsigned int> output_graph_buf(
      nConnectedEdgesMax * cfg.max_num_neighbours, mr().main);
  copy().setup(vecmem::ignore_event, output_graph_buf);
  vecmem::data::vector_buffer<uint2> output_edge_nodes_buf(nConnectedEdgesMax,
                                                           mr().main);
  copy().setup(vecmem::ignore_event, output_edge_nodes_buf);
  vecmem::data::vector_buffer<unsigned char> output_num_neighbours_buf(
      nConnectedEdgesMax, mr().main);
  copy().setup(vecmem::ignore_event, output_num_neighbours_buf);
  vecmem::data::vector_buffer<unsigned int> output_edge_link_buf(
      nConnectedEdgesMax, mr().main);
  copy().setup(vecmem::ignore_event, output_edge_link_buf);

  gbts_compress_graph_kernel(gbts_compress_graph_payload{
      .nEdgesMax = nEdgesMax,
      .num_outgoing_edges = num_outgoing_edges_buf,
      .nConnectedEdgesMax = nConnectedEdgesMax,
      .nMaxNei = cfg.max_num_neighbours,
      .orig_node_index = node_index,
      .edge_nodes = edge_nodes_buf,
      .edge_link = edge_link_buf,
      .num_neighbours = num_neighbours_buf,
      .neighbours = neighbours_buf,
      .reIndexer = reIndexer_buf,
      .output_graph = output_graph_buf,
      .output_edge_nodes = output_edge_nodes_buf,
      .output_num_neighbours = output_num_neighbours_buf,
      .output_edge_link = output_edge_link_buf,
  });

  // The seed extraction needs the kept-edge count on the host.
  copy()(vecmem::data::vector_view<unsigned int>{1u, reIndexer_buf.ptr() +
                                                         (nEdgesMax - 1u)},
         vecmem::data::vector_view<unsigned int>{
             1u, h_counters.data() + gbts_counter::nConnectedEdges})
      ->wait();
  unsigned int nConnectedEdges = h_counters[gbts_counter::nConnectedEdges];
  if (nConnectedEdges > nConnectedEdgesMax) {
    TRACCC_WARNING("Compacted graph capacity ("
                   << nConnectedEdgesMax << ") exceeded, "
                   << nConnectedEdges - nConnectedEdgesMax
                   << " connected edges were dropped. "
                      "Increase max_connected_edges_per_spacepoint");
    nConnectedEdges = nConnectedEdgesMax;
  }
  TRACCC_DEBUG("found " << nConnectedEdges
                        << " connected edges for seed extraction");
  if (nConnectedEdges == 0) {
    TRACCC_WARNING("No connected edges were found");
    return graph_making_output{};
  }
  return graph_making_output{std::move(output_graph_buf),
                             std::move(output_edge_nodes_buf),
                             std::move(output_num_neighbours_buf),
                             std::move(output_edge_link_buf), nConnectedEdges};
}

// Stage 3:
// Find seed candidates as long chains of connected edges using a CCA
// Then fit the potential seeds (eta, phi, curvature).
// Finally, disambiguate them by seed-vs-edge and seed-vs-hit bidding.
auto gbts_seeding_algorithm::extract_seeds(
    vecmem::data::vector_buffer<unsigned int>& output_graph,
    vecmem::data::vector_buffer<uint2>& output_edge_nodes,
    vecmem::data::vector_buffer<unsigned char>& output_num_neighbours,
    vecmem::data::vector_buffer<unsigned int>& output_edge_link,
    vecmem::data::vector_buffer<float4>& reducedSP,
    const unsigned int nConnectedEdges, const unsigned int nSp,
    vecmem::vector<unsigned int>& h_counters,
    const edm::spacepoint_collection::const_view& spacepoints,
    const edm::measurement_collection::const_view& measurements,
    const track_params_estimation_config* params_config) const
    -> output_with_parameters_type {
  const gbts_seedfinder_config& cfg = m_config;
  // The column stride of the output graph is its capacity.
  const unsigned int nConnectedEdgesMax = output_num_neighbours.capacity();

  // 6. Find longest segments with CCA.
  vecmem::data::vector_buffer<unsigned char> levels_buf(nConnectedEdges,
                                                        mr().main);
  copy().setup(vecmem::ignore_event, levels_buf);
  // Initialise to 1 so a level counts the maximum number of edge segments
  // for a seed originating at the edge.
  copy().memset(vecmem::ignore_event, levels_buf, 1);
  vecmem::data::vector_buffer<unsigned char> has_parent_buf(nConnectedEdges,
                                                            mr().main);
  copy().setup(vecmem::ignore_event, has_parent_buf);
  copy().memset(vecmem::ignore_event, has_parent_buf, 0);
  vecmem::data::vector_buffer<int2> outgoing_paths_buf(nConnectedEdges,
                                                       mr().main);
  copy().setup(vecmem::ignore_event, outgoing_paths_buf);
  vecmem::data::vector_buffer<unsigned int> cca_changed_buf(
      gbts_run_cca_max_sweeps, mr().main);
  copy().setup(vecmem::ignore_event, cca_changed_buf);
  copy().memset(vecmem::ignore_event, cca_changed_buf, 0);

  gbts_run_cca_iteration_payload cca{
      .nConnectedEdges = nConnectedEdges,
      .nConnectedEdgesMax = nConnectedEdgesMax,
      .output_graph = output_graph,
      .output_num_neighbours = output_num_neighbours,
      .levels = levels_buf,
      .outgoing_paths = outgoing_paths_buf,
      .iter = 0u,
      .changed = cca_changed_buf,
  };
  for (unsigned char iter = 0; iter < gbts_run_cca_max_sweeps; ++iter) {
    cca.iter = iter;
    gbts_run_cca_iteration_kernel(cca);
  }
  gbts_finish_cca_kernel(gbts_finish_cca_payload{
      .nConnectedEdges = nConnectedEdges,
      .nConnectedEdgesMax = nConnectedEdgesMax,
      .edge_link = output_edge_link,
      .bin_links = m_bin_links_buffer,
      .output_graph = output_graph,
      .output_num_neighbours = output_num_neighbours,
      .levels = levels_buf,
      .outgoing_paths = outgoing_paths_buf,
      .has_parent = has_parent_buf,
  });

  // 7. Lay out the path store, the paths of a terminus edge contiguous.
  const unsigned int nPathsMax = cfg.max_paths_per_spacepoint * nSp;
  const unsigned int nPathsGrid = nSp / 2u;
  vecmem::data::vector_buffer<unsigned int> path_counts_buf(nConnectedEdges,
                                                            mr().main);
  copy().setup(vecmem::ignore_event, path_counts_buf);
  // The last path offset is the total number of paths.
  vecmem::data::vector_view<unsigned int> path_count{
      1u, path_counts_buf.ptr() + (nConnectedEdges - 1u)};
  vecmem::data::vector_buffer<unsigned long long int> edge_bids_buf(
      nConnectedEdges, mr().main);
  copy().setup(vecmem::ignore_event, edge_bids_buf);
  copy().memset(vecmem::ignore_event, edge_bids_buf, 0);
  vecmem::data::vector_buffer<unsigned long long int> hit_bids_buf(nSp,
                                                                   mr().main);
  copy().setup(vecmem::ignore_event, hit_bids_buf);
  copy().memset(vecmem::ignore_event, hit_bids_buf, 0);
  vecmem::data::vector_buffer<char> seed_ambiguity_buf(nPathsMax, mr().main);
  copy().setup(vecmem::ignore_event, seed_ambiguity_buf);
  copy().memset(vecmem::ignore_event, seed_ambiguity_buf, 0);

  gbts_count_paths_kernel(gbts_count_paths_payload{
      .nConnectedEdges = nConnectedEdges,
      .outgoing_paths = outgoing_paths_buf,
      .has_parent = has_parent_buf,
      .path_counts = path_counts_buf,
  });

  // 8. Fill the path store, fit every path and bid for its edge.
  vecmem::data::vector_buffer<int2> path_store_buf(nPathsMax, mr().main);
  copy().setup(vecmem::ignore_event, path_store_buf);
  vecmem::data::vector_buffer<int2> seed_proposals_buf(nPathsMax, mr().main);
  copy().setup(vecmem::ignore_event, seed_proposals_buf);
  vecmem::data::vector_buffer<gbts_path_fit> path_fits_buf(
      params_config != nullptr ? nPathsMax : 0u, mr().main);
  copy().setup(vecmem::ignore_event, path_fits_buf);

  gbts_fill_path_store_kernel(gbts_fill_path_store_payload{
      .nPathsMax = nPathsMax,
      .nPathsGrid = nPathsGrid,
      .path_count = path_count,
      .nConnectedEdges = nConnectedEdges,
      .nConnectedEdgesMax = nConnectedEdgesMax,
      .path_store = path_store_buf,
      .output_graph = output_graph,
      .output_edge_nodes = output_edge_nodes,
      .output_num_neighbours = output_num_neighbours,
      .levels = levels_buf,
      .outgoing_paths = outgoing_paths_buf,
      .path_counts = path_counts_buf,
      .seed_proposals = seed_proposals_buf,
      .seed_ambiguity = seed_ambiguity_buf,
      .edge_link = output_edge_link,
      .bin_links = m_bin_links_buffer,
      .reducedSP = reducedSP,
      .gbts_fit_segments_params = cfg.gbts_fit_segments_params,
      .min_z0 = cfg.gbts_make_graph_edges_params.min_z0,
      .max_z0 = cfg.gbts_make_graph_edges_params.max_z0,
      .path_fits = path_fits_buf,
      .edge_bids = edge_bids_buf,
  });

  // 9. Bid for the hits and convert the winners to 3sp seeds.
  gbts_bid_seeds_for_hits_kernel(gbts_bid_seeds_for_hits_payload{
      .nPathsMax = nPathsMax,
      .nPathsGrid = nPathsGrid,
      .path_count = path_count,
      .output_edge_nodes = output_edge_nodes,
      .seed_proposals = seed_proposals_buf,
      .path_store = path_store_buf,
      .seed_ambiguity = seed_ambiguity_buf,
      .hit_bids = hit_bids_buf,
  });

  gbts_convert_seeds_params convert_params = cfg.gbts_convert_seeds_params;
  if (params_config != nullptr) {
    // A fit belongs to one node, so its path makes one seed. The parameters
    // are written with the sorted seeds.
    convert_params.use_dropout = false;
    convert_params.do_seed_sorting = true;
  }
  edm::seed_collection::buffer output_seeds;
  bound_track_parameters_collection_types::buffer seed_params;
  vecmem::data::vector_buffer<unsigned long long int> seed_bids_buf;
  if (convert_params.do_seed_sorting) {
    seed_bids_buf = vecmem::data::vector_buffer<unsigned long long int>(
        2 * nPathsMax, mr().main, vecmem::data::buffer_type::resizable);
    copy().setup(vecmem::ignore_event, seed_bids_buf);
    // this counts the number of (split) seeds, filling seed bids instead of the
    // output seed container
    gbts_convert_seeds_kernel(gbts_convert_seeds_payload{
        .nPathsMax = nPathsMax,
        .nPathsGrid = nPathsGrid,
        .path_count = path_count,
        .seed_bids = seed_bids_buf,
        .seed_proposals = seed_proposals_buf,
        .seed_ambiguity = seed_ambiguity_buf,
        .path_store = path_store_buf,
        .output_edge_nodes = output_edge_nodes,
        .reducedSP = reducedSP,
        .output_seeds = {},
        .hit_bids = hit_bids_buf,
        .gbts_convert_seeds_params = convert_params,
    });
    unsigned int nSeeds = 0;
    if (mr().host) {
      vecmem::async_size size = copy().get_size(seed_bids_buf, *(mr().host));
      // Block or suspend execution until the size is available.
      await(size);
      nSeeds = size.unsafe_get();
    } else {
      nSeeds = copy().get_size(seed_bids_buf);
    }
    output_seeds = edm::seed_collection::buffer(nSeeds, mr().main);
    copy().setup(vecmem::ignore_event, output_seeds);
    if (params_config != nullptr) {
      seed_params =
          bound_track_parameters_collection_types::buffer(nSeeds, mr().main);
      copy().setup(vecmem::ignore_event, seed_params);
    }
    gbts_sort_seeds_kernel(
        {.nSeeds = nSeeds,
         .seed_bids = seed_bids_buf,
         .path_store = path_store_buf,
         .output_edge_nodes = output_edge_nodes,
         .output_seeds = output_seeds,
         .path_fits = path_fits_buf,
         .spacepoints = spacepoints,
         .measurements = measurements,
         .params_config = params_config != nullptr
                              ? *params_config
                              : track_params_estimation_config{},
         .seed_params = seed_params});
  } else {
    output_seeds = edm::seed_collection::buffer(
        2 * nPathsMax, mr().main, vecmem::data::buffer_type::resizable);
    copy().setup(vecmem::ignore_event, output_seeds);

    gbts_convert_seeds_kernel(gbts_convert_seeds_payload{
        .nPathsMax = nPathsMax,
        .nPathsGrid = nPathsGrid,
        .path_count = path_count,
        .seed_bids = {},
        .seed_proposals = seed_proposals_buf,
        .seed_ambiguity = seed_ambiguity_buf,
        .path_store = path_store_buf,
        .output_edge_nodes = output_edge_nodes,
        .reducedSP = reducedSP,
        .output_seeds = output_seeds,
        .hit_bids = hit_bids_buf,
        .gbts_convert_seeds_params = convert_params,
    });
  }

  // The caller synchronises for the seed count right after this.
  copy()(path_count,
         vecmem::data::vector_view<unsigned int>{
             1u, h_counters.data() + gbts_counter::nPaths})
      ->wait();
  if (h_counters[gbts_counter::nPaths] > nPathsMax) {
    TRACCC_WARNING("Path store capacity ("
                   << nPathsMax << ") exceeded, "
                   << h_counters[gbts_counter::nPaths] - nPathsMax
                   << " paths were dropped. "
                      "Increase max_paths_per_spacepoint");
  }
  return {std::move(output_seeds), std::move(seed_params)};
}

gbts_seeding_algorithm::gbts_seeding_algorithm(
    const gbts_seedfinder_config& cfg, const memory_resource& mr,
    const vecmem::copy& copy, std::unique_ptr<const Logger> logger)
    : messaging(std::move(logger)),
      algorithm_base{mr, copy},
      m_config{cfg},
      m_volume_to_layer_map_buffer{
          static_cast<unsigned int>(cfg.volumeToLayerMap.size()), mr.main},
      m_layer_type_buffer{cfg.nLayers, mr.main},
      m_layer_info_buffer{cfg.nLayers, mr.main},
      m_layer_geo_buffer{cfg.nLayers, mr.main},
      m_tau_lut_buffer{std::max<unsigned int>(
                           1u, static_cast<unsigned int>(cfg.tau_lut.size())),
                       mr.main} {
  // The copies below may be asynchronous, so they read from m_config (which
  // lives as long as the buffers) rather than from the cfg argument.
  copy.setup(vecmem::ignore_event, m_volume_to_layer_map_buffer);
  copy(vecmem::ignore_event, vecmem::get_data(m_config.volumeToLayerMap),
       m_volume_to_layer_map_buffer);
  if (!m_config.surfaceToLayerMap.empty()) {
    m_surface_to_layer_map_buffer =
        vecmem::data::vector_buffer<std::pair<unsigned int, unsigned int>>(
            static_cast<unsigned int>(m_config.surfaceToLayerMap.size()),
            mr.main);
    copy.setup(vecmem::ignore_event, m_surface_to_layer_map_buffer);
    copy(vecmem::ignore_event, vecmem::get_data(m_config.surfaceToLayerMap),
         m_surface_to_layer_map_buffer);
  }
  copy.setup(vecmem::ignore_event, m_layer_type_buffer);
  copy(vecmem::ignore_event, vecmem::get_data(m_config.layerInfo.type),
       m_layer_type_buffer);
  copy.setup(vecmem::ignore_event, m_layer_info_buffer);
  copy(vecmem::ignore_event, vecmem::get_data(m_config.layerInfo.info),
       m_layer_info_buffer);
  copy.setup(vecmem::ignore_event, m_layer_geo_buffer);
  copy(vecmem::ignore_event, vecmem::get_data(m_config.layerInfo.geo),
       m_layer_geo_buffer);
  // Optional tau LUT consumed by device::gbts_sort_nodes when
  // cfg.gbts_sort_nodes_params.useTauLUT is set. A size-1 dummy is allocated
  // when the LUT is unused so the kernel always receives a valid (never-read)
  // view.
  copy.setup(vecmem::ignore_event, m_tau_lut_buffer);
  if (!m_config.tau_lut.empty()) {
    copy(vecmem::ignore_event, vecmem::get_data(m_config.tau_lut),
         m_tau_lut_buffer);
  }

  prepare_bin_pairs();
}

void gbts_seeding_algorithm::prepare_bin_pairs() {
  // The fill kernel relies on the bin pairs being sorted by (bin1, bin2)
  // without duplicates.
  std::vector<std::pair<unsigned int, gbts_bin_link>>& binTables =
      m_config.binTables;
  const std::size_t nInput = binTables.size();
  std::erase_if(binTables,
                [this](const std::pair<unsigned int, gbts_bin_link>& p) {
                  return (p.first >= m_config.n_eta_bins) ||
                         (p.second.bin >= m_config.n_eta_bins);
                });
  if (binTables.size() != nInput) {
    TRACCC_ERROR("Dropped " << nInput - binTables.size()
                            << " bin pairs referring to eta bins >= "
                            << m_config.n_eta_bins);
  }
  // A duplicated pair keeps the link that sorts first, the lowest level.
  const auto pair_key = [](const std::pair<unsigned int, gbts_bin_link>& p) {
    return std::tuple(p.first, p.second.bin, p.second.min_seed_level);
  };
  std::ranges::sort(binTables, {}, pair_key);
  const auto duplicates = std::ranges::unique(
      binTables, {}, [](const std::pair<unsigned int, gbts_bin_link>& p) {
        return std::pair(p.first, p.second.bin);
      });
  if (!duplicates.empty()) {
    TRACCC_WARNING("Removed " << duplicates.size()
                              << " duplicate bin pairs from binTables");
    binTables.erase(duplicates.begin(), duplicates.end());
  }
  m_nBinPairs = static_cast<unsigned int>(binTables.size());
  m_maxPairsPerBin1 = 0;
  std::vector<uint2> bin_pairs(m_nBinPairs);
  std::vector<unsigned int> pair_group_begin(m_nBinPairs);
  std::vector<gbts_bin_link> bin_links(m_nBinPairs);
  unsigned int run = 0;
  for (unsigned int i = 0; i < m_nBinPairs; i++) {
    const bool same_bin1 =
        (i > 0) && (binTables[i - 1].first == binTables[i].first);
    run = same_bin1 ? run + 1 : 1;
    m_maxPairsPerBin1 = std::max(m_maxPairsPerBin1, run);
    bin_pairs[i] = uint2{binTables[i].first, binTables[i].second.bin};
    bin_links[i] = binTables[i].second;
    pair_group_begin[i] = same_bin1 ? pair_group_begin[i - 1] : i;
  }
  m_bin_pairs_buffer =
      vecmem::data::vector_buffer<uint2>(m_nBinPairs, mr().main);
  m_pair_group_begin_buffer =
      vecmem::data::vector_buffer<unsigned int>(m_nBinPairs, mr().main);
  copy().setup(vecmem::ignore_event, m_bin_pairs_buffer);
  m_bin_links_buffer =
      vecmem::data::vector_buffer<gbts_bin_link>(m_nBinPairs, mr().main);
  copy().setup(vecmem::ignore_event, m_pair_group_begin_buffer);
  copy().setup(vecmem::ignore_event, m_bin_links_buffer);
  copy()(vecmem::ignore_event, vecmem::get_data(bin_pairs), m_bin_pairs_buffer);
  copy()(vecmem::ignore_event, vecmem::get_data(bin_links), m_bin_links_buffer);
  copy()(vecmem::get_data(pair_group_begin), m_pair_group_begin_buffer)->wait();
}

auto gbts_seeding_algorithm::operator()(
    const edm::spacepoint_collection::const_view& spacepoints,
    const edm::measurement_collection::const_view& measurements) const
    -> output_type {
  return run(spacepoints, measurements, nullptr).seeds;
}

auto gbts_seeding_algorithm::seeds_with_parameters(
    const edm::spacepoint_collection::const_view& spacepoints,
    const edm::measurement_collection::const_view& measurements,
    const track_params_estimation_config& config) const
    -> output_with_parameters_type {
  return run(spacepoints, measurements, &config);
}

auto gbts_seeding_algorithm::run(
    const edm::spacepoint_collection::const_view& spacepoints,
    const edm::measurement_collection::const_view& measurements,
    const track_params_estimation_config* params_config) const
    -> output_with_parameters_type {
  unsigned int nSp;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(spacepoints, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    nSp = size.unsafe_get();
  } else {
    nSp = copy().get_size(spacepoints);
  }
  TRACCC_DEBUG("nSp " << nSp);
  if (nSp == 0) {
    TRACCC_WARNING("No spacepoints were found in the event");
    return {{0, mr().main}, {0, mr().main}};
  }

  // Stage 1: bin spacepoints and create nodes with the parameters (eta, phi,
  // r, z).
  node_making_output nodes = make_nodes(spacepoints, measurements, nSp);

  // Named counters shared by the graph-making and seed-extraction stages.
  vecmem::vector<unsigned int> h_counters(gbts_counter::nCounters,
                                          mr().host ? mr().host : &(mr().main));

  // Stage 2: graph. The per-node buffers are moved in so they are released
  // when create_edges returns, along with the edge transients.
  graph_making_output graph =
      create_edges(std::move(nodes.node_params), std::move(nodes.node_phi),
                   std::move(nodes.node_index), std::move(nodes.bin_rads),
                   std::move(nodes.eta_bin_offsets), nSp, h_counters);
  if (graph.nConnectedEdges == 0) {
    // No connected edges survived graph making -> no seeds.
    return {{0, mr().main}, {0, mr().main}};
  }

  // Stage 3: Create seeds from the graph edges.
  return extract_seeds(graph.output_graph, graph.output_edge_nodes,
                       graph.output_num_neighbours, graph.output_edge_link,
                       nodes.reducedSP, graph.nConnectedEdges, nSp, h_counters,
                       spacepoints, measurements, params_config);
}

}  // namespace traccc::device
