// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s)
#include "detray/core/concepts.hpp"
#include "detray/tracks/tracks.hpp"
#include "detray/utils/logging.hpp"
#include "detray/utils/ranges.hpp"

// Detray test include(s)
#include "detray/test/utils/data_record.hpp"

// Vecmem include(s)
#include <vecmem/memory/memory_resource.hpp>

// System include(s)
#include <cstddef>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

namespace detray::validation {

/// @brief Compare the result of two material tracers
///
/// @param reference the reference trace to compare against (may be empty)
/// @param ref_record the reference total material to compare against (s/X0)
/// @param mat_trace the recoded material trace
/// @param mat_record the recoded total material along the track (s/X0)
/// @param trk_i the track index/identifier
/// @param rel_tol the maximum allowed relative error for any parameters
/// @param verbose verbose debug output
///
/// @returns whether the traces contain matching material steps and whether
/// matching traces contain the same total material
inline auto compare_material_traces(
    const dvector<material_record> &reference, const track_material &ref_record,
    const dvector<material_record> &mat_trace, const track_material &mat_record,
    std::size_t trk_i = detail::invalid_value<std::size_t>(),
    const double rel_tol = 0.01, const bool verbose = true) {
  // Material traces contain records of different surfaces/material
  bool is_bad_steps{!reference.empty() && reference.size() != mat_trace.size()};
  // Overall recorded material is different (in case small errors accumulate)
  bool is_diff_mat{false};

  std::stringstream debug_msg{};
  debug_msg << "Track No. " << trk_i << ":\n----------------" << std::endl;

  if (is_bad_steps) {
    debug_msg << "-> Different no. of surfaces: " << mat_trace.size()
              << " (ref.: " << reference.size() << ")\n"
              << std::endl;
  } else if (!reference.empty()) {
    // Check the a concrete material parameter per material surface (mat. step)
    auto has_different_mat_param =
        [rel_tol, &debug_msg](
            const geometry::identifier geo_id, const double truth,
            const double rec, const std::string_view what,
            const double unit = 1., const std::string_view what_unit = "") {
          // TODO: Use approx_equal from algebra-plugins
          if (math::fabs(truth - rec) / truth > rel_tol) {
            debug_msg << "-> On surface: " << geo_id << ":" << std::endl;
            debug_msg << "-> " << what << ": " << rec / unit << what_unit
                      << ", " << what << " ref.: " << truth / unit << what_unit
                      << std::endl;

            return true;
          }
          return false;
        };

    for (std::size_t j = 0u; j < math::min(reference.size(), mat_trace.size());
         ++j) {
      const material_record &truth = reference[j];
      const material_record &rec = mat_trace[j];

      if (truth.geo_id != rec.geo_id) {
        is_bad_steps = true;
        debug_msg << "-> Surfaces don't match:\n"
                  << rec.geo_id << "\n(ref.: " << truth.geo_id << ")"
                  << std::endl;
        continue;
      }

      assert(truth.geo_id == rec.geo_id);

      // Compare thickness of the surface material
      is_bad_steps =
          is_bad_steps || has_different_mat_param(truth.geo_id, truth.thickness,
                                                  rec.thickness, "thickness");

      // Compare radiation length of the surface material
      is_bad_steps =
          is_bad_steps ||
          has_different_mat_param(truth.geo_id, truth.mat_X0, rec.mat_X0, "X0");

      // Compare interaction length of the surface material
      is_bad_steps =
          is_bad_steps ||
          has_different_mat_param(truth.geo_id, truth.mat_L0, rec.mat_L0, "L0");

      // Compare path of the track through the surface material
      is_bad_steps = is_bad_steps || has_different_mat_param(
                                         truth.geo_id, truth.path, rec.path,
                                         "mat. path", unit<double>::mm, " mm");
    }
  }

  // Check the accumulated material data
  auto has_mat_discrepancy = [rel_tol, trk_i, &debug_msg](
                                 const double truth, const double rec,
                                 const std::string_view what) {
    constexpr auto e{std::numeric_limits<double>::epsilon()};
    auto rel_error{detail::invalid_value<double>()};

    if (truth <= e && rec <= e) {
      // No material for this ray => valid
      rel_error = 0.;
    } else if (truth <= e) {
      // Material found where none should be
      DETRAY_ERROR_HOST(
          "Found material on recorded material step, but none in truth trace");
    } else {
      rel_error = math::fabs(truth - rec) / truth;
    }
    if (!(rel_error < rel_tol)) {
      debug_msg << "Track " << trk_i << " (" << what << "): Truth " << truth
                << ", Nav. " << rec;
      debug_msg << "\n -> Total discrepancy of " << 100. * rel_error << "%\n"
                << std::endl;
      return true;
    }
    return false;
  };

  // Already know that material cannot add up: Only flag the additional cases
  if (is_bad_steps) {
    is_diff_mat = true;
  } else {
    is_diff_mat =
        is_diff_mat ||
        has_mat_discrepancy(ref_record.sX0, mat_record.sX0, "X0 / path");
    is_diff_mat =
        is_diff_mat ||
        has_mat_discrepancy(ref_record.tX0, mat_record.tX0, "X0 / thickness");
    is_diff_mat =
        is_diff_mat ||
        has_mat_discrepancy(ref_record.sL0, mat_record.sL0, "L0 / path");
    is_diff_mat =
        is_diff_mat ||
        has_mat_discrepancy(ref_record.tL0, mat_record.tL0, "L0 / thickness");
  }

  if (verbose && (is_diff_mat || is_bad_steps)) {
    DETRAY_INFO_HOST(debug_msg.str());
  }

  return std::make_tuple(is_diff_mat, is_bad_steps);
}

}  // namespace detray::validation
