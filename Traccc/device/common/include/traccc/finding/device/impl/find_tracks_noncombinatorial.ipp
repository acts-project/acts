// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// HACK: Fix for intel/llvm#15544
// As of Intel LLVM 2025.0, enabling an AMD SYCL target inadvertently sets the
// `__CUDA_ARCH__` preprocessor definition which breaks all sorts of internal
// logic in Thrust. Thus, we very selectively undefine the `__CUDA_ARCH__`
// definition when we are are compiling SYCL code using the Intel LLVM
// compiler. This can be removed when intel/llvm#15443 makes it into a OneAPI
// release.
#include <limits>

#include <vecmem/memory/device_atomic_ref.hpp>
#if defined(__INTEL_LLVM_COMPILER) && defined(SYCL_LANGUAGE_VERSION)
#undef __CUDA_ARCH__
#endif

// Project include(s).
#include "traccc/device/array_insertion_mutex.hpp"
#include "traccc/edm/track_state_helpers.hpp"
#include "traccc/finding/measurement_selector.hpp"
#include "traccc/fitting/kalman_filter/gain_matrix_updater.hpp"
#include "traccc/fitting/kalman_filter/is_line_visitor.hpp"
#include "traccc/fitting/status_codes.hpp"
#include "traccc/utils/logging.hpp"

// Detray include(s)
#include <detray/geometry/tracking_surface.hpp>

// Thrust include(s).
#include <thrust/binary_search.h>
#include <thrust/execution_policy.h>

namespace traccc::device {

template <detray::concepts::detector detector_t,
          concepts::thread_id1 thread_id_t>
TRACCC_HOST_DEVICE inline void find_tracks_noncombinatorial(
    const thread_id_t& thread_id, const finding_config& cfg,
    typename detector_t::const_view_type det_data,
    const find_tracks_payload& payload) {
  using algebra_t = typename detector_t::algebra_type;

  const unsigned int in_param_id = thread_id.getGlobalThreadIdX();
  const bool last_step = payload.step == cfg.max_track_candidates_per_track - 1;

  /*
   * Initialize all of the device vectors from their vecmem views.
   */
  detector_t det(det_data);
  edm::measurement_collection::const_device measurements(
      payload.measurements_view);
  bound_track_parameters_collection_types::const_device in_params(
      payload.in_params_view);
  vecmem::device_vector<const unsigned int> in_params_liveness(
      payload.in_params_liveness_view);
  vecmem::device_vector<candidate_link> links(payload.links_view);
  vecmem::device_vector<candidate_link> tmp_links(payload.tmp_links_view);
  bound_track_parameters_collection_types::device tmp_params(
      payload.tmp_params_view);
  vecmem::device_vector<unsigned int> out_params_per_in_param(
      payload.out_params_per_in_param_view);
  vecmem::device_vector<const unsigned int> meas_ranges(
      payload.measurement_ranges_view);
  vecmem::device_vector<unsigned int> tips(payload.tips_view);
  vecmem::device_vector<unsigned int> tip_lengths(payload.tip_lengths_view);

  if (in_param_id >= payload.n_in_params) {
    return;
  }

  if (in_params_liveness.at(in_param_id) == 0u) {
    out_params_per_in_param.at(in_param_id) = 0;
    return;
  }

  // Measurements are grouped by surface. Each thread scans its own range.
  unsigned int init_meas = 0;
  unsigned int num_meas = 0;

  const bound_track_parameters<> in_par = in_params.at(in_param_id);
  const unsigned int sf_idx{in_par.surface_link().index()};
  const detray::tracking_surface sf{det, in_par.surface_link()};
  const bool is_line = traccc::detail::is_line(sf);
  const unsigned int prev_link_idx = payload.prev_links_idx + in_param_id;
  const unsigned int seed_idx =
      payload.step > 0 ? links.at(prev_link_idx).seed_idx : in_param_id;
  init_meas = sf_idx == 0u ? 0u : meas_ranges[sf_idx - 1];
  num_meas = meas_ranges[sf_idx] - init_meas;
  TRACCC_VERBOSE_DEVICE("No. measurements: %d", num_meas);
  TRACCC_VERBOSE_DEVICE("Testing measurement: %d", init_meas);

  // Keep the first minimum in index order to break ties deterministically.
  unsigned int best_meas = std::numeric_limits<unsigned int>::max();
  scalar best_chi2 = std::numeric_limits<scalar>::max();

  for (unsigned int curr_meas = 0; curr_meas < num_meas; ++curr_meas) {
    const unsigned int meas_idx = init_meas + curr_meas;

    const edm::measurement meas = measurements.at(meas_idx);

    const traccc::scalar chi2 = measurement_selector::predicted_chi2(
        meas, in_par, cfg.meas_calibration, is_line);

    if (chi2 <= cfg.chi2_max && chi2 >= 0.f &&
        (best_meas == std::numeric_limits<unsigned int>::max() ||
         chi2 < best_chi2)) {
      best_chi2 = chi2;
      best_meas = meas_idx;
    }
  }

  const unsigned int n_skipped =
      payload.step == 0 ? 0 : links.at(prev_link_idx).n_skipped;
  const unsigned int n_consecutive_skipped =
      payload.step == 0 ? 0 : links.at(prev_link_idx).n_consecutive_skipped;
  const bool in_param_can_create_hole =
      (n_skipped < cfg.max_num_skipping_per_cand) &&
      (n_consecutive_skipped < cfg.max_num_consecutive_skipped) && (!last_step);
  const unsigned int prev_ndf_sum =
      payload.step == 0 ? 0 : links.at(prev_link_idx).ndf_sum;
  const scalar prev_chi2_sum =
      payload.step == 0 ? 0.f : links.at(prev_link_idx).chi2_sum;

  assert(prev_link_idx != std::numeric_limits<unsigned int>::max());
  assert(n_skipped != std::numeric_limits<unsigned int>::max());

  // Try only the best measurement. A failed update follows the same
  // hole or tip handling as an empty selection.
  unsigned int created_parameters = 0;

  if (best_meas != std::numeric_limits<unsigned int>::max()) {
    const edm::measurement meas = measurements.at(best_meas);

    bound_track_parameters<algebra_t> filtered_params;

    // Kalman filter status code
    kalman_fitter_status res{kalman_fitter_status::ERROR_OTHER};

    if (payload.step == 0 && !sf.has_material()) {
      // On a material-free seed surface, keep the seed parameters and
      // update only the covariance of the measured coordinates.
      res = kalman_fitter_status::SUCCESS;

      filtered_params = in_par;

      measurement_selector::set_seed_measurement_covariance<algebra_t>(
          filtered_params.covariance(), meas, cfg.meas_calibration);
    } else {
      filtered_params.set_surface_link(meas.surface_link());

      res = gain_matrix_updater<algebra_t>{}(filtered_params, meas, in_par,
                                             cfg.meas_calibration, is_line);
    }

    TRACCC_DEBUG_DEVICE("KF status: %d", res);

    if (res == kalman_fitter_status::SUCCESS) {
      const unsigned int dst = in_param_id;

      tmp_links.at(dst) = {.step = payload.step,
                           .previous_candidate_idx = prev_link_idx,
                           .meas_idx = best_meas,
                           .seed_idx = seed_idx,
                           .n_skipped = n_skipped,
                           .n_consecutive_skipped = 0,
                           .chi2 = best_chi2,
                           .chi2_sum = prev_chi2_sum + best_chi2,
                           .ndf_sum = prev_ndf_sum + meas.dimensions()};

      tmp_params.at(dst) = filtered_params;
      created_parameters = 1u;
    } else {
      TRACCC_WARNING_DEVICE("Drop link: Kalman update failed");
    }
  }

  if (created_parameters == 0u) {
    if (in_param_can_create_hole) {
      const unsigned int dst = in_param_id;

      tmp_links.at(dst) = {.step = payload.step,
                           .previous_candidate_idx = prev_link_idx,
                           .meas_idx = std::numeric_limits<unsigned int>::max(),
                           .seed_idx = seed_idx,
                           .n_skipped = n_skipped + 1,
                           .n_consecutive_skipped = n_consecutive_skipped + 1,
                           .chi2 = std::numeric_limits<traccc::scalar>::max(),
                           .chi2_sum = prev_chi2_sum,
                           .ndf_sum = prev_ndf_sum};

      tmp_params.at(dst) = in_par;
      created_parameters = 1u;
    } else {
      assert(!in_param_can_create_hole);
      const unsigned int n_cands = payload.step - n_skipped;

      if (n_cands >= cfg.min_track_candidates_per_track) {
        TRACCC_WARNING_DEVICE("Create tip: Max no. holes");
        auto tip_pos = tips.push_back(prev_link_idx);
        tip_lengths.at(tip_pos) = n_cands;
      }
    }
  }

  out_params_per_in_param.at(in_param_id) = created_parameters;
  if (created_parameters != 0) {
    links.bulk_append_implicit(created_parameters);
  }
}

}  // namespace traccc::device
