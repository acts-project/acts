// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/qualifiers.hpp"
#include "traccc/device/global_index.hpp"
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
  /// The start parameters of the inward pass, one per outward track
  bound_track_parameters_collection_types::view params_view;
};

/// Create the start link and the start parameters of the inward pass for one
/// track of the outward pass
///
/// The start parameters are the smoothed parameters of the first state of the
/// track, which hold all information of the outward pass. The start link has
/// no measurement, so that the shared measurement is not used again. The seed
/// index of the link is the index of the outward track.
///
/// @param[in] globalIndex The index of the current thread (track index)
/// @param[in,out] payload The function call payload
///
TRACCC_HOST_DEVICE inline void prepare_inward_pass(
    global_index_t globalIndex, const prepare_inward_pass_payload& payload);

/// (Event Data) Payload for the @c traccc::device::join_inward_tracks function
struct join_inward_tracks_payload {
  /// The seeds of the outward pass
  bound_track_parameters_collection_types::const_view seeds_view;
  /// The smoothed tracks of the outward pass
  edm::track_container<default_algebra>::const_view outward_tracks_view;
  /// The link index of every track state of the outward pass
  vecmem::data::vector_view<const unsigned int> state_link_view;
  /// The links of the outward pass
  vecmem::data::vector_view<const candidate_link> links_view;
  /// The Jacobian from every link of the outward pass to the next surface
  vecmem::data::vector_view<const bound_matrix<default_algebra>> jacobian_view;
  /// The predicted parameters on the next surface from every link of the
  /// outward pass
  bound_track_parameters_collection_types::const_view
      link_predicted_parameter_view;
  /// The smoothed inward segments, as built by @c build_tracks
  edm::track_container<default_algebra>::const_view inward_tracks_view;
  /// The inward segment per outward track, or the maximum unsigned int
  vecmem::data::vector_view<const unsigned int> inward_track_view;
  /// The MBF adjoint vector of every inward segment at its start link
  vecmem::data::vector_view<const bound_vector<default_algebra>>
      start_small_lambda_view;
  /// The MBF adjoint matrix of every inward segment at its start link
  vecmem::data::vector_view<const bound_matrix<default_algebra>>
      start_big_lambda_view;
  /// The joined track index per outward track, or the maximum unsigned int
  /// if the track is dropped
  vecmem::data::vector_view<const unsigned int> out_index_view;
  /// Scratch space: sensitivity of every filtered state of the outward pass
  /// to the prior of its first state
  vecmem::data::vector_view<bound_matrix<default_algebra>> sensitivity_view;
  /// The joined tracks (output)
  edm::track_container<default_algebra>::view out_tracks_view;
};

/// Join the inward segment of a track to its outward segment
///
/// The inward segment was filtered from the smoothed first state of the
/// outward segment and smoothed by @c build_tracks, so its states hold all
/// information. The joined estimates of the outward states are computed
/// without a new propagation, as in @c Acts::TrackletJoiner:
/// 1. Update of the shared (first outward) state with the adjoint of the
///    inward segment at its start link:
///    @f$ x_0' = x_0 - P_0 \hat{\lambda}_0 @f$,
///    @f$ P_0' = P_0 - P_0 \hat{\Lambda}_0 P_0 @f$.
/// 2. Conditioning of the later outward states on the change of the shared
///    state: @f$ x_k' = x_k + T_k u @f$, @f$ P_k' = P_k + T_k w T_k^T @f$,
///    with @f$ u = -P_{p,0} \hat{\lambda}_0 @f$ and
///    @f$ w = -P_{p,0} \hat{\Lambda}_0 P_{p,0} @f$.
/// The joined track holds the inward states, innermost first, followed by the
/// outward states.
///
/// @param[in] globalIndex The index of the current thread (outward track)
/// @param[in] calib_cfg The measurement calibration configuration
/// @param[in,out] payload The function call payload
///
TRACCC_HOST_DEVICE inline void join_inward_tracks(
    global_index_t globalIndex, const measurement_selector::config& calib_cfg,
    const join_inward_tracks_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/inward_pass.ipp"
