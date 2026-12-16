# This file is part of the ACTS project.
#
# Copyright (C) 2016 CERN for the benefit of the ACTS project
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

# Project include(s).
include(traccc-compiler-options-cpp)

# Declare the traccc::device_common library.
traccc_add_library( traccc_device_common device_common
   TYPE SHARED
   # General code.
   "include/traccc/device/algorithm_base.hpp"
   "src/device/algorithm_base.cpp"
   "include/traccc/device/abstract_awaitable.hpp"
   "include/traccc/device/prefix_sum_element.hpp"
   "include/traccc/device/container_h2d_copy_alg.hpp"
   "include/traccc/device/impl/container_h2d_copy_alg.ipp"
   "include/traccc/device/container_d2h_copy_alg.hpp"
   "include/traccc/device/impl/container_d2h_copy_alg.ipp"
   # EDM class(es).
   "include/traccc/edm/device/seeding_global_counter.hpp"
   "include/traccc/edm/device/doublet_counter.hpp"
   "include/traccc/edm/device/triplet_counter.hpp"
   "include/traccc/edm/device/device_doublet.hpp"
   "include/traccc/edm/device/device_triplet.hpp"
   "include/traccc/edm/device/sort_key.hpp"
   "include/traccc/edm/device/identity_projector.hpp"
   # Clusterization code.
   "include/traccc/clusterization/device/reduce_problem_cell.hpp"
   "include/traccc/clusterization/device/impl/reduce_problem_cell.ipp"
   "include/traccc/clusterization/device/aggregate_cluster.hpp"
   "include/traccc/clusterization/device/impl/aggregate_cluster.ipp"
   "include/traccc/clusterization/device/measurement_sorting.hpp"
   "include/traccc/clusterization/device/measurement_sorting_algorithm.hpp"
   "include/traccc/clusterization/device/ccl_kernel_definitions.hpp"
   "include/traccc/clusterization/device/ccl_kernel.hpp"
   "include/traccc/clusterization/device/clusterization_algorithm.hpp"
   "src/clusterization/clusterization_algorithm.cpp"
   "src/clusterization/measurement_sorting_algorithm.cpp"
   # Spacepoint binning function(s).
   "include/traccc/seeding/device/count_grid_capacities.hpp"
   "include/traccc/seeding/device/impl/count_grid_capacities.ipp"
   "include/traccc/seeding/device/populate_grid.hpp"
   "include/traccc/seeding/device/impl/populate_grid.ipp"
   # Seed finding code.
   "include/traccc/seeding/device/count_spacepoints.hpp"
   "include/traccc/seeding/device/impl/count_spacepoints.ipp"
   "include/traccc/seeding/device/form_spacepoints.hpp"
   "include/traccc/seeding/device/impl/form_spacepoints.ipp"
   "include/traccc/seeding/device/form_strip_spacepoints_from_pairs.hpp"
   "include/traccc/seeding/device/impl/form_strip_spacepoints_from_pairs.ipp"
   "include/traccc/seeding/device/count_strip_pairs.hpp"
   "include/traccc/seeding/device/impl/count_strip_pairs.ipp"
   "include/traccc/seeding/device/find_strip_pairs.hpp"
   "include/traccc/seeding/device/impl/find_strip_pairs.ipp"
   "include/traccc/seeding/device/count_doublets.hpp"
   "include/traccc/seeding/device/impl/count_doublets.ipp"
   "include/traccc/seeding/device/find_doublets.hpp"
   "include/traccc/seeding/device/impl/find_doublets.ipp"
   "include/traccc/seeding/device/count_triplets.hpp"
   "include/traccc/seeding/device/impl/count_triplets.ipp"
   "include/traccc/seeding/device/reduce_triplet_counts.hpp"
   "include/traccc/seeding/device/impl/reduce_triplet_counts.ipp"
   "include/traccc/seeding/device/find_triplets.hpp"
   "include/traccc/seeding/device/impl/find_triplets.ipp"
   "include/traccc/seeding/device/update_triplet_weights.hpp"
   "include/traccc/seeding/device/impl/update_triplet_weights.ipp"
   "include/traccc/seeding/device/select_seeds.hpp"
   "include/traccc/seeding/device/impl/select_seeds.ipp"
   "include/traccc/seeding/device/suppress_seeds.hpp"
   "include/traccc/seeding/device/impl/suppress_seeds.ipp"
   "include/traccc/seeding/device/triplet_seeding_algorithm.hpp"
   "src/seeding/triplet_seeding_algorithm.cpp"
   "include/traccc/seeding/device/silicon_pixel_spacepoint_formation_algorithm.hpp"
   "src/seeding/silicon_pixel_spacepoint_formation_algorithm.cpp"
   "include/traccc/seeding/device/silicon_strip_spacepoint_formation_algorithm.hpp"
   "src/seeding/silicon_strip_spacepoint_formation_algorithm.cpp"
   "include/traccc/seeding/device/seed_parameter_estimation_algorithm.hpp"
   "src/seeding/seed_parameter_estimation_algorithm.cpp"
   "include/traccc/seeding/device/hough_transform_seeding_algorithm.hpp"
   "src/seeding/hough_transform_seeding_algorithm.cpp"
   "include/traccc/seeding/device/peak_filter.hpp"
   "src/seeding/peak_filter.cpp"
   "include/traccc/seeding/device/impl/define_plane_edges.ipp"
   "include/traccc/seeding/device/impl/fill_hough_plane.ipp"
   # GBTS seed finding code.
   "include/traccc/gbts_seeding/device/gbts_bin_spacepoints.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_bin_spacepoints.ipp"
   "include/traccc/gbts_seeding/device/gbts_sort_nodes.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_sort_nodes.ipp"
   "include/traccc/gbts_seeding/device/gbts_find_minmax_radius.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_find_minmax_radius.ipp"
   "include/traccc/gbts_seeding/device/gbts_build_edge_work_list.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_build_edge_work_list.ipp"
   "include/traccc/gbts_seeding/device/details/gbts_graph_edges_helpers.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_graph_edges_helpers.ipp"
   "include/traccc/gbts_seeding/device/gbts_count_graph_edges.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_count_graph_edges.ipp"
   "include/traccc/gbts_seeding/device/gbts_fill_graph_edges.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_fill_graph_edges.ipp"
   "include/traccc/gbts_seeding/device/gbts_match_graph_edges.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_match_graph_edges.ipp"
   "include/traccc/gbts_seeding/device/gbts_compress_graph.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_compress_graph.ipp"
   "include/traccc/gbts_seeding/device/gbts_run_cca_iteration.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_run_cca_iteration.ipp"
   "include/traccc/gbts_seeding/device/gbts_finish_cca.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_finish_cca.ipp"
   "include/traccc/gbts_seeding/device/gbts_count_paths.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_count_paths.ipp"
   "include/traccc/gbts_seeding/device/gbts_fill_path_store.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_fill_path_store.ipp"
   "include/traccc/gbts_seeding/device/details/gbts_fit_segments.hpp"
   "include/traccc/gbts_seeding/device/gbts_bid_seeds_for_hits.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_bid_seeds_for_hits.ipp"
   "include/traccc/gbts_seeding/device/gbts_convert_seeds.hpp"
   "include/traccc/gbts_seeding/device/impl/gbts_convert_seeds.ipp"
   "include/traccc/gbts_seeding/device/gbts_seeding_algorithm.hpp"
   "src/gbts_seeding/gbts_seeding_algorithm.cpp"
   # Track parameters estimation function(s).
   "include/traccc/seeding/device/estimate_track_params.hpp"
   "include/traccc/seeding/device/impl/estimate_track_params.ipp"
   # Track finding functions(s).
   "include/traccc/finding/device/geo_id_surface_comparator.hpp"
   "include/traccc/finding/device/build_tracks.hpp"
   "include/traccc/finding/device/find_tracks_payload.hpp"
   "include/traccc/finding/device/find_tracks.hpp"
   "include/traccc/finding/device/gather_best_tips_per_measurement.hpp"
   "include/traccc/finding/device/gather_measurement_votes.hpp"
   "include/traccc/finding/device/fill_finding_propagation_sort_keys.hpp"
   "include/traccc/finding/device/progressive_kalman_filter.hpp"
   "include/traccc/finding/device/propagate_to_next_surface.hpp"
   "include/traccc/finding/device/update_tip_length_buffer.hpp"
   "include/traccc/finding/device/impl/build_tracks.ipp"
   "include/traccc/finding/device/impl/find_tracks.ipp"
   "include/traccc/finding/device/impl/gather_best_tips_per_measurement.ipp"
   "include/traccc/finding/device/impl/gather_measurement_votes.ipp"
   "include/traccc/finding/device/impl/fill_finding_propagation_sort_keys.ipp"
   "include/traccc/finding/device/impl/progressive_kalman_filter.ipp"
   "include/traccc/finding/device/impl/propagate_to_next_surface.ipp"
   "include/traccc/finding/device/impl/update_tip_length_buffer.ipp"
   "include/traccc/finding/device/combinatorial_kalman_filter_algorithm.hpp"
   "src/finding/combinatorial_kalman_filter_algorithm.cpp"
   # Track fitting code.
   "include/traccc/fitting/device/fit_payload.hpp"
   "include/traccc/fitting/device/fit_prelude.hpp"
   "include/traccc/fitting/device/fit_forward.hpp"
   "include/traccc/fitting/device/fit_backward.hpp"
   "include/traccc/fitting/device/fill_fitting_sort_keys.hpp"
   "include/traccc/fitting/device/impl/fill_fitting_sort_keys.ipp"
   "include/traccc/fitting/device/kalman_fitting_algorithm.hpp"
   "src/fitting/kalman_fitting_algorithm.cpp"
)
target_link_libraries(traccc_device_common PUBLIC traccc::core vecmem::core)

if(TRACCC_USE_ONNXRUNTIME)
    target_link_libraries(traccc_device_common PRIVATE onnxruntime::onnxruntime)
    target_compile_definitions(
        traccc_device_common
        PRIVATE TRACCC_USE_ONNXRUNTIME
    )
endif()
