// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/device/global_index.hpp"

// Project include(s).
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/edm/track_container.hpp"
#include "traccc/edm/track_parameters.hpp"
#include "traccc/finding/candidate_link.hpp"
#include "traccc/finding/measurement_selector.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>

namespace traccc::device {

/// (Event Data) Payload for the @c traccc::device::prepare_inward_pass
/// function
struct prepare_inward_pass_payload {
  /// The smoothed tracks of the outward pass
  edm::track_container<default_algebra>::const_view tracks_view;
  /// The links of the inward pass (empty, resizable)
  vecmem::data::vector_view<candidate_link> links_view;
  /// The input parameters of the inward pass
  bound_track_parameters_collection_types::view params_view;
  /// The predicted parameters per link of the inward pass
  bound_track_parameters_collection_types::view link_predicted_parameter_view;
  /// The filtered parameters per link of the inward pass
  bound_track_parameters_collection_types::view link_filtered_parameter_view;
};

/// Create the start link and the start parameters of the inward pass for one
/// track of the outward pass.
///
/// The start parameters are the smoothed parameters of the first measurement
/// state, which contain all information of the outward pass. The start link
/// has no measurement, so that the shared measurement is not used again. The
/// seed index of the link is the index of the outward track.
///
/// @param[in] globalIndex The index of the current thread (track index)
/// @param[in,out] payload The function call payload
TRACCC_HOST_DEVICE inline void prepare_inward_pass(
    global_index_t globalIndex, const prepare_inward_pass_payload& payload);

/// (Event Data) Payload for the @c traccc::device::map_inward_tips function
struct map_inward_tips_payload {
  /// The links of the inward pass
  vecmem::data::vector_view<const candidate_link> links_view;
  /// The tips of the inward pass
  vecmem::data::vector_view<const unsigned int> tips_view;
  /// The number of candidates per tip of the inward pass
  vecmem::data::vector_view<const unsigned int> tip_lengths_view;
  /// The number of new measurements per outward track (output)
  vecmem::data::vector_view<unsigned int> n_inner_view;
  /// The tip of the inward pass per outward track (output)
  vecmem::data::vector_view<unsigned int> inward_tip_view;
};

/// Map one tip of the inward pass to its outward track.
///
/// @param[in] globalIndex The index of the current thread (tip index)
/// @param[in,out] payload The function call payload
TRACCC_HOST_DEVICE inline void map_inward_tips(
    global_index_t globalIndex, const map_inward_tips_payload& payload);

/// (Event Data) Payload for the @c traccc::device::join_inward_tracks function
struct join_inward_tracks_payload {
  /// The smoothed tracks of the outward pass
  edm::track_container<default_algebra>::const_view in_tracks_view;
  /// The link index of every track state of the outward pass
  vecmem::data::vector_view<const unsigned int> state_link_view;
  /// The links of the outward pass
  vecmem::data::vector_view<const candidate_link> outward_links_view;
  /// The Jacobians per link of the outward pass
  vecmem::data::vector_view<const bound_matrix<default_algebra>>
      outward_jacobian_view;
  /// The predicted parameters per link of the outward pass
  bound_track_parameters_collection_types::const_view outward_predicted_view;
  /// The links of the inward pass
  vecmem::data::vector_view<const candidate_link> inward_links_view;
  /// The Jacobians per link of the inward pass
  vecmem::data::vector_view<const bound_matrix<default_algebra>>
      inward_jacobian_view;
  /// The predicted parameters per link of the inward pass
  bound_track_parameters_collection_types::const_view inward_predicted_view;
  /// The filtered parameters per link of the inward pass
  bound_track_parameters_collection_types::const_view inward_filtered_view;
  /// The tip of the inward pass per outward track
  vecmem::data::vector_view<const unsigned int> inward_tip_view;
  /// Scratch space: sensitivity of the filtered state to the prior, per
  /// track state of the outward pass
  vecmem::data::vector_view<bound_matrix<default_algebra>> sensitivity_view;
  /// The joined tracks (output)
  edm::track_container<default_algebra>::view out_tracks_view;
};

/// Join the inward segment of a track to its outward segment.
///
/// The inward segment is filtered from the smoothed first state of the
/// outward segment, so its last filtered state holds all information. The
/// joined estimates are computed without a new propagation, as in
/// @c Acts::TrackletJoiner:
/// 1. MBF smoothing of the inward segment only. This gives the adjoint
///    (@f$ \hat{\lambda}_0, \hat{\Lambda}_0 @f$) on the shared state.
/// 2. Update of the shared state:
///    @f$ x_0' = x_0 - P_0 \hat{\lambda}_0 @f$,
///    @f$ P_0' = P_0 - P_0 \hat{\Lambda}_0 P_0 @f$.
/// 3. Conditioning of the outward states on the change of the shared state:
///    @f$ x_k' = x_k + T_k u @f$, @f$ P_k' = P_k + T_k w T_k^T @f$, with
///    @f$ u = -P_{p,0} \hat{\lambda}_0 @f$ and
///    @f$ w = -P_{p,0} \hat{\Lambda}_0 P_{p,0} @f$. @f$ T_k @f$ is the
///    sensitivity of the smoothed state to the prior of the outward segment.
///
/// A smoother over the joined chain would count the outward segment twice.
///
/// @param[in] globalIndex The index of the current thread (track index)
/// @param[in] calib_cfg The measurement calibration configuration
/// @param[in,out] payload The function call payload
TRACCC_HOST_DEVICE inline void join_inward_tracks(
    global_index_t globalIndex, const measurement_selector::config& calib_cfg,
    const join_inward_tracks_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/inward_pass.ipp"
