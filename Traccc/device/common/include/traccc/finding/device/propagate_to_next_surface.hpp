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
#include "traccc/edm/track_parameters.hpp"
#include "traccc/finding/candidate_link.hpp"
#include "traccc/finding/finding_config.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>

namespace traccc::device {

/// (Event Data) Payload for the @c traccc::device::propagate_to_next_surface
/// function
struct propagate_to_next_surface_payload {
  /**
   * @brief Sparse output of find_tracks
   */
  bound_track_parameters_collection_types::const_view in_params_view;

  /**
   * @brief Liveness indexed by condensed candidate ID
   */
  vecmem::data::vector_view<const unsigned int> in_params_liveness_view;

  /**
   * @brief View object to the access order of parameters so they are sorted
   */
  vecmem::data::vector_view<const unsigned int> param_ids_view;

  /**
   * @brief Map from condensed candidate ID to the find_tracks scratch slot
   */
  vecmem::data::vector_view<const unsigned int> condensed_param_map_view;

  /// Current step's links in the same sparse order as in_params_view
  vecmem::data::vector_view<const candidate_link> in_links_view;

  /// Persistent links in propagation order
  vecmem::data::vector_view<candidate_link> links_view;

  /// Filtered parameters in final link order for the MBF smoother
  bound_track_parameters_collection_types::view link_filtered_parameter_view;

  /**
   * @brief View object to the vector of predicted parameters for each link
   */
  bound_track_parameters_collection_types::view link_predicted_parameter_view;

  /**
   * @brief Index in the link vector at which the current step starts
   */
  const unsigned int curr_links_idx;

  /**
   * @brief Current CKF step number
   */
  unsigned int step;

  /**
   * @brief Total number of input track parameters
   */
  unsigned int n_in_params;

  /**
   * @brief View object to the vector of track parameters
   */
  bound_track_parameters_collection_types::view out_params_view;

  /**
   * @brief View object to the vector of track parameter liveness values
   */
  vecmem::data::vector_view<unsigned int> out_params_liveness_view;

  /**
   * @brief View object to the vector of tips
   */
  vecmem::data::vector_view<unsigned int> tips_view;

  /**
   * @brief Vector to hold the number of track states per tip
   */
  vecmem::data::vector_view<unsigned int> tip_lengths_view;

  vecmem::data::vector_view<bound_matrix<default_algebra> > jacobian_view;
};

/// Function for propagating the kalman-updated tracks to the next surface
///
/// If a track finds a surface that contains measurements, its bound track
/// parameter on the surface will be used for the next step. Otherwise, the link
/// is added into the tip link container so that we can know which links in the
/// link container are the final measurements of full tracks
///
/// @param[in] globalIndex        The index of the current thread
/// @param[in] cfg                Track finding config object
/// @param[in] det_data_ptr       Pointer to the tracking detector description
/// @param[in] field_data         View object to the magnetic field
/// @param[in,out] payload      The function call payload
///
template <typename propagator_t, typename bfield_t>
TRACCC_HOST_DEVICE inline void propagate_to_next_surface(
    global_index_t globalIndex, const finding_config& cfg,
    const typename propagator_t::detector_type* const det_data_ptr,
    const bfield_t& field_data,
    const propagate_to_next_surface_payload& payload);

}  // namespace traccc::device

// Include the implementation.
#include "./impl/propagate_to_next_surface.ipp"
