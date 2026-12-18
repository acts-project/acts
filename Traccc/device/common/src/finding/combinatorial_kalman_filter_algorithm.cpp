// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Local include(s).
#include "traccc/finding/device/combinatorial_kalman_filter_algorithm.hpp"

// Project include(s).
#include "traccc/finding/candidate_link.hpp"

// System include(s).
#include <stdexcept>

namespace {
template <typename T>
auto get_sized_view(unsigned int size, vecmem::data::vector_buffer<T>& buff) {
  if (size > buff.capacity()) {
    throw std::logic_error(
        "Attempted to create a sized view of size greater than buffer "
        "capacity!");
  }
  return vecmem::data::vector_view<T>(size, buff.ptr());
}
}  // namespace

namespace traccc::device {

struct combinatorial_kalman_filter_algorithm::data {
  /// The (finding) algorithm configuration
  finding_config m_config;
};

combinatorial_kalman_filter_algorithm::combinatorial_kalman_filter_algorithm(
    const finding_config& config, const traccc::memory_resource& mr,
    const vecmem::copy& copy, std::unique_ptr<const Logger> logger,
    std::unique_ptr<kalman_fitting_algorithm> kf_fitter)
    : messaging(std::move(logger)),
      algorithm_base{mr, copy},
      m_data{std::make_unique<data>(config)},
      m_kf_fitter{std::move(kf_fitter)} {
  if (config.run_smoother == smoother_type::e_kalman &&
      m_kf_fitter == nullptr) {
    throw std::invalid_argument(
        "A Kalman fitting algorithm must be provided when the Kalman "
        "smoother is enabled");
  }

  if (config.min_step_length_for_next_surface <=
      math::fabs(
          config.propagation.navigation.intersection.overstep_tolerance)) {
    throw std::invalid_argument(
        "Min step length for the next surface should be higher than the "
        "overstep tolerance");
  }
}

combinatorial_kalman_filter_algorithm::
    ~combinatorial_kalman_filter_algorithm() = default;

auto combinatorial_kalman_filter_algorithm::run_ckf_pass(
    const finding_config& cfg, const detector_buffer& det,
    const move_only_any& device_detector, const magnetic_field& bfield,
    const edm::measurement_collection::const_view& measurements_view,
    const unsigned int n_measurements,
    const vecmem::data::vector_buffer<unsigned int>& meas_ranges_buffer,
    bound_track_parameters_collection_types::buffer&& in_params,
    const unsigned int n_seeds) const -> ckf_pass_result {
  using algebra_t = default_algebra;

  unsigned int in_params_buffer_size = n_seeds;
  bound_track_parameters_collection_types::buffer in_params_buffer =
      std::move(in_params);

  vecmem::data::vector_buffer<unsigned int> in_params_liveness_buffer =
      vecmem::data::vector_buffer<unsigned int>(in_params_buffer_size,
                                                mr().main);
  copy().setup(vecmem::ignore_event, in_params_liveness_buffer);
  copy().memset(vecmem::ignore_event, in_params_liveness_buffer, 1);

  // These buffers are (re)allocated inside the step loop as needed and
  // released explicitly once the loop has finished.
  unsigned int updated_params_buffer_size = 0;
  bound_track_parameters_collection_types::buffer updated_params_buffer;
  vecmem::data::vector_buffer<unsigned int> updated_params_liveness_buffer;
  unsigned int find_tracks_out_params_buffer_size = 0;
  vecmem::data::vector_buffer<unsigned int> out_params_per_in_param_buffer;
  vecmem::data::vector_buffer<unsigned int> out_params_index_buffer;
  vecmem::data::vector_buffer<unsigned int> tmp_condensed_param_map_buffer;
  vecmem::data::vector_buffer<candidate_link> tmp_links_buffer;
  unsigned int param_ids_buffer_size = 0;
  vecmem::data::vector_buffer<unsigned int> param_ids_buffer;
  unsigned int link_last_measurement_buffer_size = 0;
  vecmem::data::vector_buffer<unsigned int> link_last_measurement_buffer;
  unsigned int keys_buffer_size = 0;
  vecmem::data::vector_buffer<device::sort_key> keys_buffer;

  // Number of tracks per seed
  vecmem::data::vector_buffer<unsigned int> n_tracks_per_seed_buffer(n_seeds,
                                                                     mr().main);
  copy().setup(vecmem::ignore_event, n_tracks_per_seed_buffer);

  // Compute the effective number of initial links per seed. If the
  // branching factor (`max_num_branches_per_surface`) is arbitrary there
  // is no useful upper bound on the number of links, but if the branching
  // factor is exactly one, we can never have more links per seed than the
  // number of CKF steps, which is a useful upper bound.
  const unsigned int effective_initial_links_per_seed =
      cfg.max_num_branches_per_surface == 1
          ? std::min(cfg.initial_links_per_seed,
                     cfg.max_track_candidates_per_track)
          : cfg.initial_links_per_seed;

  // Create a buffer of candidate links
  unsigned int link_buffer_capacity =
      effective_initial_links_per_seed * n_seeds;
  vecmem::data::vector_buffer<candidate_link> links_buffer(
      link_buffer_capacity, mr().main, vecmem::data::buffer_type::resizable);
  copy().setup(vecmem::ignore_event, links_buffer);

  // Buffers needed for MBF smoother (if enabled). Note that at index i, the
  // Jacobian buffer contains J(i -> C(i)), i.e. it contains, for link i, the
  // Jacobian from that link to the next surface.
  vecmem::data::vector_buffer<bound_matrix<algebra_t>> jacobian_buffer;
  // These two buffers have slightly different semantics. At index i, the
  // predicted parameters contain the parameters on the next surface departing
  // from link i, while the filtered parameters hold the parameters at link i
  // itself.
  bound_track_parameters_collection_types::buffer
      link_predicted_parameter_buffer,
      link_filtered_parameter_buffer;

  /*
   * If we are aiming to run the MBF smoother at the end of the track
   * finding, we need some space to store the intermediate Jacobians
   * and parameters. Allocate that space here.
   */
  if (cfg.run_smoother == smoother_type::e_mbf) {
    jacobian_buffer = {link_buffer_capacity, mr().main};
    link_predicted_parameter_buffer = {link_buffer_capacity, mr().main};
    link_filtered_parameter_buffer = {link_buffer_capacity, mr().main};
  }

  // Create a buffer of tip links
  const unsigned int tips_buffer_capacity =
      cfg.max_num_branches_per_seed * n_seeds;
  vecmem::data::vector_buffer<unsigned int> tips_buffer{
      tips_buffer_capacity, mr().main, vecmem::data::buffer_type::resizable};
  copy().setup(vecmem::ignore_event, tips_buffer);
  vecmem::data::vector_buffer<unsigned int> tip_length_buffer{
      tips_buffer_capacity, mr().main};
  copy().setup(vecmem::ignore_event, tip_length_buffer);

  std::map<unsigned int, unsigned int> step_to_link_idx_map;
  step_to_link_idx_map[0u] = 0u;

  unsigned int n_in_params = n_seeds;
  for (unsigned int step = 0;
       step < cfg.max_track_candidates_per_track && n_in_params > 0; ++step) {
    /*****************************************************************
     * Find valid tracks
     *****************************************************************/

    unsigned int n_candidates = 0;

    // Buffer for kalman-updated parameters spawned by the
    // measurement candidates
    const unsigned int n_max_candidates =
        n_in_params * cfg.max_num_branches_per_surface;

    // Allocate new memory for the updated buffers only if the existing
    // buffers are not large enough.
    if (n_max_candidates > updated_params_buffer_size) {
      if (updated_params_buffer_size != 0u) {
        synchronize();
      }
      updated_params_buffer_size = n_max_candidates;
      updated_params_buffer = bound_track_parameters_collection_types::buffer{
          updated_params_buffer_size, mr().main};
      copy().setup(vecmem::ignore_event, updated_params_buffer);
      updated_params_liveness_buffer =
          vecmem::data::vector_buffer<unsigned int>{updated_params_buffer_size,
                                                    mr().main};
      copy().setup(vecmem::ignore_event, updated_params_liveness_buffer);
      tmp_links_buffer = vecmem::data::vector_buffer<candidate_link>{
          updated_params_buffer_size, mr().main};
      copy().setup(vecmem::ignore_event, tmp_links_buffer);
      tmp_condensed_param_map_buffer =
          vecmem::data::vector_buffer<unsigned int>{updated_params_buffer_size,
                                                    mr().main};
      copy().setup(vecmem::ignore_event, tmp_condensed_param_map_buffer);
    }

    // Reset the number of tracks per seed
    copy().memset(vecmem::ignore_event, n_tracks_per_seed_buffer, 0);

    const unsigned int links_size = step_to_link_idx_map[step];

    // Ensure that the links buffer is large enough to hold all new
    // links.
    if (links_size + n_max_candidates > link_buffer_capacity) {
      const unsigned int new_link_buffer_capacity =
          std::max(2 * link_buffer_capacity, links_size + n_max_candidates);
      TRACCC_INFO("Link buffer (capacity "
                  << link_buffer_capacity << ") is too small to hold "
                  << links_size << " current and " << n_max_candidates
                  << " new links; increasing capacity to "
                  << new_link_buffer_capacity);

      link_buffer_capacity = new_link_buffer_capacity;

      vecmem::data::vector_buffer<candidate_link> new_links_buffer(
          link_buffer_capacity, mr().main,
          vecmem::data::buffer_type::resizable);
      copy().setup(vecmem::ignore_event, new_links_buffer);
      copy()(links_buffer, new_links_buffer)->wait();

      links_buffer = std::move(new_links_buffer);

      if (cfg.run_smoother == smoother_type::e_mbf) {
        // Create new, larger buffers for the MBF smoother data.
        vecmem::data::vector_buffer<bound_matrix<algebra_t>>
            new_jacobian_buffer{link_buffer_capacity, mr().main};
        bound_track_parameters_collection_types::buffer
            new_link_predicted_parameter_buffer{link_buffer_capacity,
                                                mr().main},
            new_link_filtered_parameter_buffer{link_buffer_capacity, mr().main};

        // Copy old data to new buffers.
        copy()(vecmem::ignore_event, jacobian_buffer, new_jacobian_buffer);
        copy()(vecmem::ignore_event, link_predicted_parameter_buffer,
               new_link_predicted_parameter_buffer);
        copy()(link_filtered_parameter_buffer,
               new_link_filtered_parameter_buffer)
            ->wait();

        // Replace old buffers with the new ones.
        jacobian_buffer = std::move(new_jacobian_buffer);
        link_predicted_parameter_buffer =
            std::move(new_link_predicted_parameter_buffer);
        link_filtered_parameter_buffer =
            std::move(new_link_filtered_parameter_buffer);
      }
    }

    {
      // Reallocate these vectors only if the existing buffers are not
      // large enough to be reused.
      if (n_in_params > find_tracks_out_params_buffer_size) {
        find_tracks_out_params_buffer_size = n_in_params;
        out_params_per_in_param_buffer =
            vecmem::data::vector_buffer<unsigned int>{
                find_tracks_out_params_buffer_size, mr().main};
        copy().setup(vecmem::ignore_event, out_params_per_in_param_buffer);
        out_params_index_buffer = vecmem::data::vector_buffer<unsigned int>{
            find_tracks_out_params_buffer_size, mr().main};
        copy().setup(vecmem::ignore_event, out_params_index_buffer);
      }

      auto updated_params_view =
          get_sized_view(n_max_candidates, updated_params_buffer);
      auto out_params_per_in_param_view =
          get_sized_view(n_in_params, out_params_per_in_param_buffer);
      auto out_params_index_view =
          get_sized_view(n_in_params, out_params_index_buffer);
      auto tmp_links_view = get_sized_view(n_max_candidates, tmp_links_buffer);

      // Launch the track finding kernel.
      find_tracks_kernel(
          n_in_params, cfg, det,
          device::find_tracks_payload{
              .measurements_view = measurements_view,
              .in_params_view = get_sized_view(n_in_params, in_params_buffer),
              .in_params_liveness_view =
                  get_sized_view(n_in_params, in_params_liveness_buffer),
              .n_in_params = n_in_params,
              .measurement_ranges_view = meas_ranges_buffer,
              .links_view = links_buffer,
              .prev_links_idx =
                  (step == 0 ? 0 : step_to_link_idx_map[step - 1]),
              .step = step,
              .out_params_per_in_param_view = out_params_per_in_param_view,
              .tips_view = tips_buffer,
              .tip_lengths_view = tip_length_buffer,
              .n_tracks_per_seed_view = n_tracks_per_seed_buffer,
              .tmp_params_view = updated_params_view,
              .tmp_links_view = tmp_links_view});

      if (n_max_candidates > in_params_buffer_size) {
        synchronize();
        in_params_buffer_size = n_max_candidates;
        in_params_buffer = bound_track_parameters_collection_types::buffer{
            in_params_buffer_size, mr().main};
        copy().setup(vecmem::ignore_event, in_params_buffer);
        in_params_liveness_buffer = vecmem::data::vector_buffer<unsigned int>{
            in_params_buffer_size, mr().main};
        copy().setup(vecmem::ignore_event, in_params_liveness_buffer);
      }

      // Launch the track condensing kernel.
      condense_tracks_kernel(
          n_in_params, out_params_per_in_param_view, out_params_index_view,
          device::condense_tracks_payload{
              .n_in_params = n_in_params,
              .step = step,
              .curr_links_idx = step_to_link_idx_map[step],
              .min_track_candidates_per_track =
                  cfg.min_track_candidates_per_track,
              .max_track_candidates_per_track =
                  cfg.max_track_candidates_per_track,
              .links_view = links_buffer,
              .in_tmp_params_view = updated_params_view,
              .in_tmp_links_view = tmp_links_view,
              .in_params_index_view = out_params_index_view,
              .out_params_liveness_view = get_sized_view(
                  n_max_candidates, updated_params_liveness_buffer),
              .out_condensed_param_map_view = get_sized_view(
                  n_max_candidates, tmp_condensed_param_map_buffer),
              .tips_view = tips_buffer,
              .tip_lengths_view = tip_length_buffer,
              .link_filtered_parameter_view = link_filtered_parameter_buffer});

      if (mr().host) {
        vecmem::async_size size = copy().get_size(links_buffer, *(mr().host));
        // Block or suspend execution until the size is available.
        await(size);
        step_to_link_idx_map[step + 1] = size.unsafe_get();
      } else {
        step_to_link_idx_map[step + 1] = copy().get_size(links_buffer);
      }
      n_candidates =
          step_to_link_idx_map[step + 1] - step_to_link_idx_map[step];
    }

    // The final step materializes links in condense_tracks and skips
    // propagation.
    if (step == cfg.max_track_candidates_per_track - 1) {
      break;
    }

    if (n_candidates > 0) {
      std::swap(in_params_buffer, updated_params_buffer);
      std::swap(in_params_liveness_buffer, updated_params_liveness_buffer);
      std::swap(in_params_buffer_size, updated_params_buffer_size);
    }

    // Set up the buffer used in the next few steps
    if (n_candidates > param_ids_buffer_size) {
      param_ids_buffer_size = n_candidates;
      param_ids_buffer = vecmem::data::vector_buffer<unsigned int>{
          param_ids_buffer_size, mr().main};
      copy().setup(vecmem::ignore_event, param_ids_buffer);
    }

    auto param_ids_view = get_sized_view(n_candidates, param_ids_buffer);

    /*
     * On later steps, we can duplicate removal which will attempt to
     * find tracks that are propagated multiple times and deduplicate
     * them.
     */
    if ((n_candidates > 0) && (step >= cfg.duplicate_removal_minimum_length)) {
      if (n_candidates > link_last_measurement_buffer_size) {
        link_last_measurement_buffer_size = n_candidates;
        link_last_measurement_buffer =
            vecmem::data::vector_buffer<unsigned int>{
                link_last_measurement_buffer_size, mr().main};
        copy().setup(vecmem::ignore_event, link_last_measurement_buffer);
      }

      auto link_last_measurement_view =
          get_sized_view(n_candidates, link_last_measurement_buffer);

      /*
       * First, we sort the tracks by the index of their final
       * measurement which is critical to ensure good performance.
       */
      fill_finding_duplicate_removal_sort_keys_kernel(
          n_candidates,
          device::fill_finding_duplicate_removal_sort_keys_payload{
              .prev_links_view = links_buffer,
              .curr_links_view =
                  get_sized_view(n_max_candidates, tmp_links_buffer),
              .param_liveness_view =
                  get_sized_view(n_candidates, in_params_liveness_buffer),
              .link_last_measurement_view = link_last_measurement_view,
              .param_ids_view = param_ids_view,
              .condensed_param_map_view =
                  get_sized_view(n_candidates, tmp_condensed_param_map_buffer),
              .n_links = n_candidates,
              .n_measurements = n_measurements});

      sort_param_ids_by_last_measurement(link_last_measurement_view,
                                         param_ids_view);

      /*
       * Then, we run the actual duplicate removal kernel.
       */
      remove_duplicates_kernel(
          n_candidates, cfg,
          device::remove_duplicates_payload{
              .prev_links_view = links_buffer,
              .curr_links_view =
                  get_sized_view(n_max_candidates, tmp_links_buffer),
              .link_last_measurement_view = link_last_measurement_view,
              .param_ids_view = param_ids_view,
              .param_liveness_view =
                  get_sized_view(n_candidates, in_params_liveness_buffer),
              .condensed_param_map_view =
                  get_sized_view(n_candidates, tmp_condensed_param_map_buffer),
              .n_links = n_candidates,
              .n_measurements = n_measurements,
              .step = step});
    }

    if (n_candidates > 0) {
      /*****************************************************************
       * Get key and value for parameter sorting
       *****************************************************************/
      {
        if (n_candidates > keys_buffer_size) {
          keys_buffer_size = n_candidates;
          keys_buffer = vecmem::data::vector_buffer<device::sort_key>{
              keys_buffer_size, mr().main};
          copy().setup(vecmem::ignore_event, keys_buffer);
        }

        auto keys_view = get_sized_view(n_candidates, keys_buffer);

        fill_finding_propagation_sort_keys_kernel(
            n_candidates,
            device::fill_finding_propagation_sort_keys_payload{
                .params_view =
                    get_sized_view(n_max_candidates, in_params_buffer),
                .param_liveness_view =
                    get_sized_view(n_candidates, in_params_liveness_buffer),
                .condensed_param_map_view =
                    get_sized_view(n_candidates, tmp_condensed_param_map_buffer),
                .keys_view = keys_view,
                .ids_view = param_ids_view});

        // Sort the key and values
        sort_param_ids_by_keys(keys_view, param_ids_view);
      }

      /*****************************************************************
       * Propagate to the next surface
       *****************************************************************/
      propagate_to_next_surface_kernel(
          n_candidates, cfg, det, device_detector, bfield,
          device::propagate_to_next_surface_payload{
              .in_params_view =
                  get_sized_view(n_max_candidates, in_params_buffer),
              .in_params_liveness_view =
                  get_sized_view(n_candidates, in_params_liveness_buffer),
              .param_ids_view = param_ids_view,
              .condensed_param_map_view =
                  get_sized_view(n_candidates, tmp_condensed_param_map_buffer),
              .in_links_view =
                  get_sized_view(n_max_candidates, tmp_links_buffer),
              .links_view = links_buffer,
              .link_filtered_parameter_view = link_filtered_parameter_buffer,
              .link_predicted_parameter_view = link_predicted_parameter_buffer,
              .curr_links_idx = step_to_link_idx_map[step],
              .step = step,
              .n_in_params = n_candidates,
              .out_params_view =
                  get_sized_view(n_candidates, updated_params_buffer),
              .out_params_liveness_view =
                  get_sized_view(n_candidates, updated_params_liveness_buffer),
              .tips_view = tips_buffer,
              .tip_lengths_view = tip_length_buffer,
              .jacobian_view = jacobian_buffer});

      std::swap(in_params_buffer, updated_params_buffer);
      std::swap(in_params_liveness_buffer, updated_params_liveness_buffer);
      std::swap(in_params_buffer_size, updated_params_buffer_size);
    }

    n_in_params = n_candidates;
  }

  // Everything enqueued by the step loop must finish before its scratch
  // memory is released.
  synchronize();

  // Release the temporary allocation cache and all of the per-step scratch
  // buffers. Only the links, the tips, the tip lengths and the MBF smoother
  // buffers are still needed by the track building.
  in_params_buffer = {};
  in_params_liveness_buffer = {};
  updated_params_buffer = {};
  updated_params_liveness_buffer = {};
  out_params_per_in_param_buffer = {};
  out_params_index_buffer = {};
  tmp_links_buffer = {};
  tmp_condensed_param_map_buffer = {};
  param_ids_buffer = {};
  link_last_measurement_buffer = {};
  keys_buffer = {};
  n_tracks_per_seed_buffer = {};

  TRACCC_DEBUG("Final link buffer usage was "
               << copy().get_size(links_buffer) << " out of "
               << link_buffer_capacity << " ("
               << ((100.f * static_cast<float>(copy().get_size(links_buffer))) /
                   static_cast<float>(link_buffer_capacity))
               << "%)");

  return {.links = std::move(links_buffer),
          .tips = std::move(tips_buffer),
          .tip_lengths = std::move(tip_length_buffer),
          .jacobians = std::move(jacobian_buffer),
          .link_predicted = std::move(link_predicted_parameter_buffer),
          .link_filtered = std::move(link_filtered_parameter_buffer)};
}

auto combinatorial_kalman_filter_algorithm::build_tracks_from_pass(
    const finding_config& cfg,
    const edm::measurement_collection::const_view& measurements_view,
    const unsigned int n_measurements,
    const bound_track_parameters_collection_types::const_view& seeds,
    const vecmem::data::vector_buffer<candidate_link>& links_buffer,
    vecmem::data::vector_buffer<unsigned int>&& tips,
    vecmem::data::vector_buffer<unsigned int>&& tip_lengths,
    vecmem::data::vector_buffer<bound_matrix<default_algebra>>& jacobians,
    bound_track_parameters_collection_types::buffer& link_predicted,
    bound_track_parameters_collection_types::buffer&& link_filtered) const
    -> edm::track_container<default_algebra>::buffer {
  // Take over the buffers that are only needed here
  vecmem::data::vector_buffer<unsigned int> tips_buffer = std::move(tips);
  vecmem::data::vector_buffer<unsigned int> tip_length_buffer =
      std::move(tip_lengths);
  bound_track_parameters_collection_types::buffer link_filtered_buffer =
      std::move(link_filtered);

  // Get the number of tips
  unsigned int n_tips_total = 0u;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(tips_buffer, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_tips_total = size.unsafe_get();
  } else {
    n_tips_total = copy().get_size(tips_buffer);
  }

  vecmem::data::vector_buffer<unsigned int> tip_to_output_map;

  if (n_tips_total > 0 && cfg.max_num_tracks_per_measurement > 0) {
    // TODO: DOCS

    vecmem::data::vector_buffer<unsigned int>
        best_tips_per_measurement_index_buffer(
            cfg.max_num_tracks_per_measurement * n_measurements, mr().main);
    copy().setup(vecmem::ignore_event, best_tips_per_measurement_index_buffer);

    vecmem::data::vector_buffer<unsigned long long int>
        best_tips_per_measurement_insertion_mutex_buffer(n_measurements,
                                                         mr().main);
    copy().setup(vecmem::ignore_event,
                 best_tips_per_measurement_insertion_mutex_buffer);
    copy().memset(vecmem::ignore_event,
                  best_tips_per_measurement_insertion_mutex_buffer, 0);

    {
      vecmem::data::vector_buffer<scalar> best_tips_per_measurement_pval_buffer(
          cfg.max_num_tracks_per_measurement * n_measurements, mr().main);
      copy().setup(vecmem::ignore_event, best_tips_per_measurement_pval_buffer);

      gather_best_tips_per_measurement_kernel(
          n_tips_total,
          device::gather_best_tips_per_measurement_payload<default_algebra>{
              .tips = tips_buffer,
              .links = links_buffer,
              .measurements = measurements_view,
              .insertion_mutex =
                  best_tips_per_measurement_insertion_mutex_buffer,
              .tip_index = best_tips_per_measurement_index_buffer,
              .tip_pval = best_tips_per_measurement_pval_buffer,
              .max_num_tracks_per_measurement =
                  cfg.max_num_tracks_per_measurement});

      // The gather kernel still accesses the local p-value buffer.
      synchronize();
    }

    vecmem::data::vector_buffer<unsigned int> votes_per_tip_buffer(n_tips_total,
                                                                   mr().main);
    copy().setup(vecmem::ignore_event, votes_per_tip_buffer);
    copy().memset(vecmem::ignore_event, votes_per_tip_buffer, 0);

    gather_measurement_votes_kernel(
        cfg.max_num_tracks_per_measurement * n_measurements,
        device::gather_measurement_votes_payload{
            .insertion_mutex = best_tips_per_measurement_insertion_mutex_buffer,
            .tip_index = best_tips_per_measurement_index_buffer,
            .votes_per_tip = votes_per_tip_buffer,
            .max_num_tracks_per_measurement =
                cfg.max_num_tracks_per_measurement});

    tip_to_output_map =
        vecmem::data::vector_buffer<unsigned int>(n_tips_total, mr().main);
    copy().setup(vecmem::ignore_event, tip_to_output_map);

    vecmem::data::vector_buffer<unsigned int> new_tip_length_buffer{
        n_tips_total, mr().main, vecmem::data::buffer_type::resizable};
    copy().setup(vecmem::ignore_event, new_tip_length_buffer);

    update_tip_length_buffer_kernel(
        n_tips_total, device::update_tip_length_buffer_payload{
                          .old_tip_length = tip_length_buffer,
                          .new_tip_length = new_tip_length_buffer,
                          .measurement_votes = votes_per_tip_buffer,
                          .tip_to_output_map = tip_to_output_map,
                          .min_measurement_voting_fraction =
                              cfg.min_measurement_voting_fraction});

    // Finish reading the old lengths and the voting scratch buffers before
    // replacing the lengths and leaving this scope.
    synchronize();
    tip_length_buffer = std::move(new_tip_length_buffer);
  }

  // In the following, we will copy the tip lengths back to the host. There
  // are some considerations here, and they differ for workflows with
  // ambiguity resolution turned on or off. What's more, both paths have an
  // issue that arises when we copy directly into a vecmem vector.
  //
  // If the ambiguity resolution is turned on, then the tip lengths reside
  // in a resizable vector; the size of the vector is exactly correct.
  // However, copying a resizable buffer into a vector causes an unwanted
  // copy into pageable memory, which we want to avoid.
  //
  // If it is turned off, then the tip lengths are in a non-resizable
  // vector, which is (potentially significantly) oversized. In this case,
  // a naive copy would copy much more data than necessary.
  //
  // In order to handle both cases, we first fetch the size...
  unsigned int n_tip_lengths = n_tips_total;
  if (cfg.max_num_tracks_per_measurement > 0 && n_tips_total > 0) {
    if (mr().host) {
      vecmem::async_size size =
          copy().get_size(tip_length_buffer, *(mr().host));
      await(size);
      n_tip_lengths = size.unsafe_get();
    } else {
      n_tip_lengths = copy().get_size(tip_length_buffer);
    }
  }

  // ...and then we use that size to pretend the buffer is a fixed-size
  // buffer with the size we've now fetched. That gives us fully
  // asynchronous and efficient copies.
  vecmem::vector<unsigned int> tips_length_host(n_tip_lengths, mr().host);
  if (n_tip_lengths > 0) {
    vecmem::copy::event_type ev =
        copy()(get_sized_view(n_tip_lengths, tip_length_buffer),
               vecmem::get_data(tips_length_host));
    await(*ev);
  }

  unsigned int n_states = 0u;
  if (cfg.run_smoother == smoother_type::e_mbf) {
    n_states =
        std::accumulate(tips_length_host.begin(), tips_length_host.end(), 0u);
  }

  // Create track buffer
  typename edm::track_container<default_algebra>::buffer
      track_candidates_buffer(
          {tips_length_host, mr().main, mr().host},
          {n_states, mr().main, vecmem::data::buffer_type::resizable},
          measurements_view);
  copy().setup(vecmem::ignore_event, track_candidates_buffer.tracks);
  copy().setup(vecmem::ignore_event, track_candidates_buffer.states);

  // @Note: nBlocks can be zero in case there is no tip. This happens when
  // chi2_max cfg is set tightly and no tips are found
  if (n_tips_total > 0) {
    build_tracks_kernel(
        n_tips_total, cfg.run_smoother == smoother_type::e_mbf,
        cfg.meas_calibration,
        device::build_tracks_payload{
            .seeds_view = seeds,
            .links_view = links_buffer,
            .tips_view = tips_buffer,
            .tracks_view = {track_candidates_buffer},
            .tip_to_output_map = tip_to_output_map,
            .jacobian_ptr = jacobians.ptr(),
            .link_predicted_parameter_view = link_predicted,
            .link_filtered_parameter_view = link_filtered_buffer});

    // Track building reads the link, tip, and optional smoother buffers
    // of the pass.
    synchronize();
  }

  return track_candidates_buffer;
}

auto combinatorial_kalman_filter_algorithm::operator()(
    const detector_buffer& det, const magnetic_field& bfield,
    const edm::measurement_collection::const_view& measurements_view,
    const bound_track_parameters_collection_types::const_view& seeds) const
    -> output_type {
  using algebra_t = default_algebra;
  using scalar_t = detray::dscalar<algebra_t>;

  assert(m_data);
  assert(input_is_valid(measurements_view));

  const finding_config& cfg = m_data->m_config;

  const move_only_any device_detector = create_device_detector(det);

  /*****************************************************************
   * Measurement Operations
   *****************************************************************/

  // Get the number of measurements. In an asynchronous way if possible.
  edm::measurement_collection::const_view::size_type n_measurements = 0u;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(measurements_view, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_measurements = size.unsafe_get();
  } else {
    n_measurements = copy().get_size(measurements_view);
  }

  // Get upper bounds of measurement ranges per surface
  vecmem::data::vector_buffer<unsigned int> meas_ranges_buffer =
      build_measurement_ranges_buffer(det, n_measurements, measurements_view);

  // Get the number of track seeds. In an asynchronous way if possible.
  bound_track_parameters_collection_types::const_view::size_type n_seeds = 0u;
  if (mr().host) {
    vecmem::async_size size = copy().get_size(seeds, *(mr().host));
    // Block or suspend execution until the size is available.
    await(size);
    n_seeds = size.unsafe_get();
  } else {
    n_seeds = copy().get_size(seeds);
  }

  // Prepare input parameters with seeds
  unsigned int in_params_buffer_size = n_seeds;
  bound_track_parameters_collection_types::buffer in_params_buffer(
      in_params_buffer_size, mr().main);
  copy().setup(vecmem::ignore_event, in_params_buffer);
  copy()(vecmem::ignore_event, seeds, in_params_buffer,
         vecmem::copy::type::device_to_device);

  // Create track buffer
  vecmem::vector<unsigned int> empty_vec{};
  typename edm::track_container<default_algebra>::buffer
      track_candidates_buffer{
          {empty_vec, mr().main, mr().host},
          {0u, mr().main, vecmem::data::buffer_type::resizable},
          measurements_view};

  // Prepare the payload for the fitting kernel (only for valid fitting alg.)
  kalman_fitting_algorithm::fit_payload smoothing_payload{det, bfield};

  if (cfg.run_smoother == smoother_type::e_kalman) {
    assert(m_kf_fitter != nullptr);

    // Setup the surface sequence buffer
    const unsigned int n_surfaces_per_track{
        std::max(cfg.max_track_candidates_per_track *
                     cfg.kalman_smoother.surface_sequence_size_factor,
                 cfg.kalman_smoother.min_surface_sequence_capacity)};
    std::vector<unsigned int> seqs_sizes(n_seeds, n_surfaces_per_track);

    // Not needed for PKF
    vecmem::data::vector_view<unsigned int> param_ids_view{};
    vecmem::data::vector_view<unsigned int> param_liveness_view{};

    kalman_fitting_algorithm::fit_payload tmp =
        m_kf_fitter->prepare_fit_payload(
            det, bfield, seqs_sizes,
            device::fit_payload{.track_indices = param_ids_view,
                                .track_liveness = param_liveness_view,
                                .tracks = track_candidates_buffer});

    // Save the (non-templated) host payload.
    smoothing_payload.payload = tmp.payload;

    // Save all the type erased payloads into it.
    smoothing_payload.surfaces = std::move(tmp.surfaces);
    smoothing_payload.host_tpayload = tmp.host_tpayload;
    smoothing_payload.device_tpayload = std::move(tmp.device_tpayload);
  }

  /*****************************************************************
   * Progressive Kalman Filter
   *****************************************************************/

  if (cfg.run_pkf && (cfg.max_num_branches_per_seed == 1 ||
                      cfg.max_num_branches_per_surface == 1)) {
    // Create track candidate buffer
    vecmem::vector<unsigned int> n_constituent_links(mr().host);
    n_constituent_links.resize(n_seeds, cfg.max_track_candidates_per_track);

    track_candidates_buffer = typename edm::track_container<algebra_t>::buffer(
        {n_constituent_links, mr().main, mr().host,
         vecmem::data::buffer_type::resizable},
        {cfg.run_smoother == smoother_type::e_none
             ? 0u
             : n_seeds * cfg.max_track_candidates_per_track,
         mr().main, vecmem::data::buffer_type::resizable},
        measurements_view);
    copy().setup(vecmem::ignore_event, track_candidates_buffer.tracks);
    copy().setup(vecmem::ignore_event, track_candidates_buffer.states);

    smoothing_payload.payload.tracks = track_candidates_buffer;

    // Get output track statistics
    vecmem::data::vector_buffer<track_stats<scalar_t>> track_stats_buffer{
        n_seeds, mr().main};
    copy().setup(vecmem::ignore_event, track_stats_buffer);

    // Get the output track state data, depending on which data is
    // required
    vecmem::data::vector_buffer<track_state_candidate> track_cand_buffer{
        0, mr().main};
    vecmem::data::vector_buffer<filtered_track_state_candidate<algebra_t>>
        filtered_track_cand_buffer{0, mr().main};
    vecmem::data::vector_buffer<full_track_state_candidate<algebra_t>>
        full_track_cand_buffer{0, mr().main};

    // Allocate memory for the required data collection mode
    const unsigned int max_cands{seeds.size() *
                                 cfg.max_track_candidates_per_track};
    if (cfg.run_smoother == smoother_type::e_none) {
      track_cand_buffer = vecmem::data::vector_buffer<track_state_candidate>{
          max_cands, mr().main};
    } else if (cfg.run_smoother == smoother_type::e_kalman) {
      filtered_track_cand_buffer = vecmem::data::vector_buffer<
          filtered_track_state_candidate<algebra_t>>{max_cands, mr().main};
    } else if (cfg.run_smoother == smoother_type::e_mbf) {
      full_track_cand_buffer =
          vecmem::data::vector_buffer<full_track_state_candidate<algebra_t>>{
              max_cands, mr().main};
    }

    progressive_kalman_filter_kernel(
        n_seeds, cfg, det, bfield,
        device::progressive_kalman_filter_payload{
            .seeds_view =
                get_sized_view(in_params_buffer_size, in_params_buffer),
            .measurements_view = measurements_view,
            .measurement_ranges_view = meas_ranges_buffer,
            .track_stats_view = track_stats_buffer,
            .track_cand_view = track_cand_buffer,
            .filtered_track_cand_view = filtered_track_cand_buffer,
            .full_track_cand_view = full_track_cand_buffer,
            .tracks_view = {track_candidates_buffer},
        },
        smoothing_payload);

    // Finish before releasing the progressive filter scratch buffers.
    synchronize();

    // Neither the seed copy nor the measurement ranges are needed by the
    // fitting below.
    in_params_buffer = {};
    meas_ranges_buffer = {};
  }

  /*****************************************************************
   * Combinatorial Kalman Filter
   *****************************************************************/

  else {
    ckf_pass_result pass = run_ckf_pass(
        cfg, det, device_detector, bfield, measurements_view, n_measurements,
        meas_ranges_buffer, std::move(in_params_buffer), n_seeds);

    // The measurement ranges are not needed by the track building.
    meas_ranges_buffer = {};

    track_candidates_buffer = build_tracks_from_pass(
        cfg, measurements_view, n_measurements, seeds, pass.links,
        std::move(pass.tips), std::move(pass.tip_lengths), pass.jacobians,
        pass.link_predicted, std::move(pass.link_filtered));
    smoothing_payload.payload.tracks = track_candidates_buffer;
  }

  /*****************************************************************
   * Run Fitting
   *****************************************************************/

  /// Run a Kalman filter in back propagation mode to smoothe the tracks
  if (cfg.run_smoother == smoother_type::e_kalman) {
    assert(m_kf_fitter != nullptr);

    m_kf_fitter->fit_backward_kernel(cfg.kalman_smoother, smoothing_payload);

  } else if (cfg.run_pkf && cfg.run_smoother == smoother_type::e_mbf) {
    std::cout << "FATAL: MBF smoother not implemented for "
                 "progressive filter!"
              << std::endl;
  }

  synchronize();

  return track_candidates_buffer;
}

}  // namespace traccc::device
