// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/common.hpp"
#include "traccc/definitions/math.hpp"
#include "traccc/utils/trigonometric_helpers.hpp"

// Detray include(s).
#include <detray/geometry/tracking_surface.hpp>

// VecMem include(s).
#include <vecmem/containers/device_vector.hpp>
#include <vecmem/memory/device_atomic_ref.hpp>

namespace traccc::device {

namespace details {

/// Grid in (phi0, theta) for the seed deduplication. The cells are wide
/// enough that two seeds closer than the maximum distance are in the same
/// or in neighbouring cells
struct pkf_seed_grid {
  unsigned int n_phi;
  unsigned int n_theta;
  scalar w_phi;
  scalar w_theta;

  TRACCC_HOST_DEVICE explicit pkf_seed_grid(const finding_config& cfg) {
    // A distance below the cut limits every single term:
    // |delta_k| / sigma_k < sqrt(2 * 4) * cut
    const scalar scale{math::sqrt(8.f) * cfg.pkf_seed_dedup_max_distance};
    const scalar two_pi{2.f * constant<scalar>::pi};
    n_phi = math::max(
        1u, static_cast<unsigned int>(
                two_pi / (scale * cfg.pkf_seed_dedup_sigma_phi0)));
    w_phi = two_pi / static_cast<scalar>(n_phi);
    w_theta = scale * cfg.pkf_seed_dedup_sigma_theta;
    n_theta = static_cast<unsigned int>(constant<scalar>::pi / w_theta) + 1u;
  }

  TRACCC_HOST_DEVICE unsigned int phi_bin(const scalar phi0) const {
    return math::min(n_phi - 1u, static_cast<unsigned int>(math::max(
                                     0.f, (phi0 + constant<scalar>::pi) /
                                              w_phi)));
  }

  TRACCC_HOST_DEVICE unsigned int theta_bin(const scalar theta) const {
    return math::min(n_theta - 1u, static_cast<unsigned int>(
                                       math::max(0.f, theta / w_theta)));
  }
};

}  // namespace details

template <typename detector_t, typename bfield_t>
TRACCC_HOST_DEVICE inline void fill_pkf_seed_perigee(
    const global_index_t globalIndex, const finding_config& cfg,
    const detector_t& det, const bfield_t& field,
    const fill_pkf_seed_perigee_payload& payload) {
  const bound_track_parameters_collection_types::const_device seeds(
      payload.seeds_view);
  if (globalIndex >= seeds.size()) {
    return;
  }

  vecmem::device_vector<pkf_seed_perigee> perigee(payload.perigee_view);
  vecmem::device_vector<unsigned int> cell_keys(payload.cell_keys_view);
  vecmem::device_vector<unsigned int> ids(payload.ids_view);

  const bound_track_parameters<>& seed = seeds.at(globalIndex);
  const detray::tracking_surface sf{det, seed.surface_link()};
  const point3 pos = sf.local_to_global({}, seed.bound_local(), seed.dir());

  const scalar phi{seed.phi()};
  const scalar theta{seed.theta()};
  const scalar qop{seed.qop()};

  // Signed transverse curvature d(phi)/ds of the helix
  const scalar bz{field.at(pos[0], pos[1], pos[2])[2]};
  const scalar kappa{-qop * bz / math::sin(theta)};

  // Turning angle from the point of closest approach to the seed position
  const scalar cos_phi{math::cos(phi)};
  const scalar sin_phi{math::sin(phi)};
  const scalar a{pos[0] * cos_phi + pos[1] * sin_phi};
  const scalar b{pos[0] * sin_phi - pos[1] * cos_phi};
  const scalar dalpha{math::atan2(kappa * a, 1.f - kappa * b)};
  // Transverse path length
  const scalar s{math::fabs(kappa) > 1e-9f ? dalpha / kappa : a};

  const pkf_seed_perigee p{detail::wrap_phi(phi - dalpha), theta, qop,
                           pos[2] - s * math::cos(theta) / math::sin(theta)};
  perigee.at(globalIndex) = p;

  const details::pkf_seed_grid grid{cfg};
  cell_keys.at(globalIndex) =
      grid.theta_bin(p.theta) * grid.n_phi + grid.phi_bin(p.phi0);
  ids.at(globalIndex) = globalIndex;
}

TRACCC_HOST_DEVICE inline void mark_pkf_seed_duplicates(
    const global_index_t globalIndex, const finding_config& cfg,
    const mark_pkf_seed_duplicates_payload& payload) {
  const vecmem::device_vector<const pkf_seed_perigee> perigee(
      payload.perigee_view);
  if (globalIndex >= perigee.size()) {
    return;
  }

  const vecmem::device_vector<const unsigned int> keys(
      payload.sorted_cell_keys_view);
  const vecmem::device_vector<const unsigned int> ids(payload.sorted_ids_view);
  vecmem::device_vector<unsigned int> keep(payload.keep_view);

  const pkf_seed_perigee& p = perigee.at(globalIndex);
  const details::pkf_seed_grid grid{cfg};
  const unsigned int ip{grid.phi_bin(p.phi0)};
  const unsigned int it{grid.theta_bin(p.theta)};

  const scalar max_d2{8.f * cfg.pkf_seed_dedup_max_distance *
                      cfg.pkf_seed_dedup_max_distance};
  const scalar inv_s_phi{1.f / cfg.pkf_seed_dedup_sigma_phi0};
  const scalar inv_s_theta{1.f / cfg.pkf_seed_dedup_sigma_theta};
  const scalar inv_s_qop{1.f / cfg.pkf_seed_dedup_sigma_qop};
  const scalar inv_s_z0{1.f / cfg.pkf_seed_dedup_sigma_z0};

  bool is_duplicate{false};
  for (unsigned int t = (it > 0u ? it - 1u : 0u);
       t <= math::min(it + 1u, grid.n_theta - 1u) && !is_duplicate; ++t) {
    // Neighbouring phi cells, with the wrap at +-pi
    for (unsigned int k = 0u; k < 3u && !is_duplicate; ++k) {
      const unsigned int key{t * grid.n_phi +
                             (ip + grid.n_phi - 1u + k) % grid.n_phi};

      // First seed in the cell (binary search in the sorted keys)
      unsigned int lo{0u};
      unsigned int hi{keys.size()};
      while (lo < hi) {
        const unsigned int mid{lo + (hi - lo) / 2u};
        if (keys.at(mid) < key) {
          lo = mid + 1u;
        } else {
          hi = mid;
        }
      }

      for (unsigned int j = lo; j < keys.size() && keys.at(j) == key; ++j) {
        const unsigned int other{ids.at(j)};
        if (other >= globalIndex) {
          continue;
        }
        const pkf_seed_perigee& o = perigee.at(other);
        const scalar d_phi{detail::wrap_phi(p.phi0 - o.phi0) * inv_s_phi};
        const scalar d_theta{(p.theta - o.theta) * inv_s_theta};
        const scalar d_qop{(p.qop - o.qop) * inv_s_qop};
        const scalar d_z0{(p.z0 - o.z0) * inv_s_z0};
        if (d_phi * d_phi + d_theta * d_theta + d_qop * d_qop + d_z0 * d_z0 <
            max_d2) {
          is_duplicate = true;
          break;
        }
      }
    }
  }

  keep.at(globalIndex) = is_duplicate ? 0u : 1u;
  if (!is_duplicate) {
    vecmem::device_vector<unsigned int> n_kept(payload.n_kept_view);
    vecmem::device_atomic_ref<unsigned int>(n_kept.at(0u)).fetch_add(1u);
  }
}

}  // namespace traccc::device
