// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Local include(s).
#include "traccc/device/abstract_awaitable.hpp"
#include "traccc/device/algorithm_base.hpp"
#include "traccc/seeding/detail/hough_seeding_config.hpp"
#include "traccc/seeding/device/peak_filter.hpp"

// Project include(s).
#include "traccc/bfield/magnetic_field.hpp"
#include "traccc/device/global_index.hpp"
#include "traccc/edm/measurement_collection.hpp"
#include "traccc/edm/seed_collection.hpp"
#include "traccc/edm/spacepoint_collection.hpp"
#include "traccc/geometry/detector_buffer.hpp"
#include "traccc/utils/algorithm.hpp"
#include "traccc/utils/memory_resource.hpp"
#include "traccc/utils/messaging.hpp"

// VecMem include(s).
#include <vecmem/containers/data/vector_view.hpp>

namespace traccc::device {

// we need to template the class i guess
class hough_transform_seeding_algorithm
    : public algorithm<edm::seed_collection::buffer(
          const magnetic_field&, const edm::measurement_collection::const_view&,
          const edm::spacepoint_collection::const_view&)>,
      public messaging,
      public algorithm_base,
      public virtual abstract_awaitable {
 public:
  using config_type = traccc::hough_seeding_config;

  hough_transform_seeding_algorithm(
      const traccc::memory_resource& mr, const vecmem::copy& copy,
      const traccc::hough_seeding_config& config, int nn_device_id,
      void* nn_stream,
      std::unique_ptr<const Logger> logger = getDummyLogger().clone());

  output_type operator()(
      const magnetic_field&,
      const edm::measurement_collection::const_view& measurements,
      const edm::spacepoint_collection::const_view& spacepoints) const override;

 protected:
  struct define_plane_edges_kernel_payload {
    const hough_seeding_config& config;
    vecmem::data::vector_view<scalar>& edges_x;
    vecmem::data::vector_view<scalar>& edges_y;
  };

  struct precompute_spacepoint_variables_payload {
    const hough_seeding_config& config;
    /// The magnetic field object
    const magnetic_field& bfield;
    /// Wedges definition
    const vecmem::data::vector_view<const scalar> wedges;
    /// Invalid shift value
    const unsigned int invalid_shift;
    /// Shift map
    const vecmem::data::vector_view<const unsigned int> shift_map;
    /// The input measurements
    const edm::measurement_collection::const_view& measurements;
    /// The number of spacepoints in the event
    const edm::spacepoint_collection::const_view::size_type n_spacepoints;
    /// The number of spacepoints in the event
    const edm::spacepoint_collection::const_view& spacepoints;
    // association to wedge
    vecmem::data::vector_view<unsigned long long>& spacepoint_wedge_association;
    // the detector id to use in the HT filling
    vecmem::data::vector_view<unsigned long long>& spacepoint_detector_id;
    // the space point r
    vecmem::data::vector_view<scalar>& spacepoint_r;
    // the space point phi
    vecmem::data::vector_view<scalar>& spacepoint_phi;
    // The z-component of the bfield
    vecmem::data::vector_view<scalar>& spacepoint_bfield_z;
  };

  struct fill_hough_planes_kernel_payload {
    const hough_seeding_config& config;
    /// The number of spacepoints in the event
    const edm::spacepoint_collection::const_view::size_type n_spacepoints;
    // association to wedge
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_wedge_association;
    // the detector id to use in the HT filling
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_detector_id;
    // the space point r
    const vecmem::data::vector_view<const scalar>& spacepoint_r;
    // the space point phi
    const vecmem::data::vector_view<const scalar>& spacepoint_phi;
    // The z-component of the bfield
    const vecmem::data::vector_view<const scalar>& spacepoint_bfield_z;
    // The edges X
    const vecmem::data::vector_view<const scalar>& edges_x;
    // The edges Y
    const vecmem::data::vector_view<const scalar>& edges_y;
    /// The output hough planes
    vecmem::data::vector_view<unsigned long long>& bins;
    vecmem::data::vector_view<global_index_t>& wedge_hit_counts;
    vecmem::data::vector_view<global_index_t>& wedge_hit_ids;
  };

  struct count_bits_kernel_payload {
    // The number of entries
    const global_index_t n_entries;
    // The bit count entries
    const vecmem::data::vector_view<const unsigned long long>& bits;
    // The output counts
    vecmem::data::vector_view<unsigned short>& values;
  };

  struct count_maxima_payload {
    const hough_seeding_config& config;
    // The hough planes
    const vecmem::data::vector_view<const unsigned short>& houghplanes;
    // Thresholds
    const vecmem::data::vector_view<const unsigned short>& thresholds;
    // The count vector
    vecmem::data::vector_view<unsigned int>& count_vector;
  };

  struct find_maxima_payload {
    const hough_seeding_config& config;
    // The hough planes
    const vecmem::data::vector_view<const unsigned short>& houghplanes;
    // Thresholds
    const vecmem::data::vector_view<const unsigned short>& thresholds;
    // The global index vector
    vecmem::data::jagged_vector_view<global_index_t>& global_index;
  };

  struct take_picture_payload {
    const hough_seeding_config& config;
    // Number of maxima
    unsigned int n_maxima;
    // The hough planes
    const vecmem::data::vector_view<const unsigned short>& houghplanes;
    // The edges X
    const vecmem::data::vector_view<const scalar>& edges_x;
    // The maxima location
    const vecmem::data::jagged_vector_view<const global_index_t>& global_index;
    // The images
    vecmem::data::jagged_vector_view<scalar>& images;
    // x value of maxima
    vecmem::data::vector_view<scalar>& maxima_x;
  };

  struct evaluate_nn_payload {
    // Number of images
    unsigned int n_images;
    // The network scores
    const vecmem::data::vector_view<const scalar>& scores;
    // The NN outcome
    vecmem::data::vector_view<unsigned int>& nn_outcome;
  };

  struct count_contributing_hits_payload {
    const hough_seeding_config& config;
    // Number of images
    unsigned int n_images;
    // The edges X
    const vecmem::data::vector_view<const scalar>& edges_x;
    // The edges Y
    const vecmem::data::vector_view<const scalar>& edges_y;
    // the space point r
    const vecmem::data::vector_view<const scalar>& spacepoint_r;
    // the space point phi
    const vecmem::data::vector_view<const scalar>& spacepoint_phi;
    // The z-component of the bfield
    const vecmem::data::vector_view<const scalar>& spacepoint_bfield_z;
    // association to wedge
    const vecmem::data::vector_view<const unsigned long long>&
        spacepoint_wedge_association;
    // The maxima location
    const vecmem::data::jagged_vector_view<const global_index_t>& global_index;
    // The NN outcome
    const vecmem::data::vector_view<const unsigned int>& nn_outcome;
    // The count vector
    vecmem::data::vector_view<unsigned int>& count_vector;
    vecmem::data::vector_view<global_index_t>& wedge_hit_counts;
    vecmem::data::vector_view<global_index_t>& wedge_hit_ids;
    vecmem::data::vector_view<global_index_t>& cached_hits;
  };

  struct find_contributing_hits_payload {
    const hough_seeding_config& config;
    // Number of images
    unsigned int n_images;
    // The edges X
    const vecmem::data::vector_view<const scalar>& edges_x;
    // The edges Y
    const vecmem::data::vector_view<const scalar>& edges_y;
    // the space point r
    const vecmem::data::vector_view<const scalar>& spacepoint_r;
    // the space point phi
    const vecmem::data::vector_view<const scalar>& spacepoint_phi;
    // The z-component of the bfield
    const vecmem::data::vector_view<const scalar>& spacepoint_bfield_z;
    // The maxima location
    const vecmem::data::jagged_vector_view<const global_index_t>& global_index;
    // The hits
    vecmem::data::jagged_vector_view<global_index_t>& hits;
    const vecmem::data::vector_view<const global_index_t>& wedge_hit_counts;
    const vecmem::data::vector_view<const global_index_t>& wedge_hit_ids;
    const vecmem::data::vector_view<const global_index_t>& cached_hits;
  };

  struct compute_cottheta_matrix_payload {
    // Number of images
    const unsigned int n_images;
    // Max number of hits
    const unsigned int max_n_hits;
    // z window
    const scalar z_window;
    // The space points
    const edm::spacepoint_collection::const_view& spacepoints;
    // The space point r
    const vecmem::data::vector_view<const scalar>& spacepoint_r;
    // The NN outcome
    const vecmem::data::vector_view<const unsigned int>& nn_outcome;
    // The hits
    const vecmem::data::jagged_vector_view<const global_index_t>& hits;
    // Cot-Theta matrix for filtering
    vecmem::data::jagged_vector_view<scalar>& cot_theta_matrix;
  };

  struct select_hits_payload {
    // Number of images
    const unsigned int n_images;
    // Largest number of associated hits for a peak
    const unsigned int max_n_hits;
    // The NN outcome
    const vecmem::data::vector_view<const unsigned int>& nn_outcome;
    // The associated hits
    const vecmem::data::jagged_vector_view<const global_index_t>& hits;
    // Cot-Theta matrix for filtering
    const vecmem::data::jagged_vector_view<const scalar>& cot_theta_matrix;
    // Cot-Theta mode
    vecmem::data::vector_view<scalar>& mode_values;
    // Number of filtered hits
    vecmem::data::vector_view<unsigned int>& n_filtered_hits;
    // Most compatible hit
    vecmem::data::vector_view<global_index_t>& hit_indexes;
  };

  struct make_seeds_payload {
    // Number of images
    const unsigned int n_images;
    // The space point r
    const vecmem::data::vector_view<const scalar>& spacepoints_r;
    // The NN outcome
    const vecmem::data::vector_view<const unsigned int>& nn_outcome;
    // The hits
    const vecmem::data::jagged_vector_view<const global_index_t>& hits;
    // Cot-Theta matrix for filtering
    const vecmem::data::jagged_vector_view<const scalar>& cot_theta_matrix;
    // Mode values
    const vecmem::data::vector_view<const scalar>& mode_values;
    // Best matches
    const vecmem::data::vector_view<const global_index_t>& best_matches;
    // Filtered hits
    vecmem::data::jagged_vector_view<global_index_t>& filtered_hits;
    // Seeds
    edm::seed_collection::view& seeds;
  };

  virtual void define_plane_edges_kernel(
      const define_plane_edges_kernel_payload& payload) const = 0;
  virtual void precompute_spacepoint_variables_kernel(
      const precompute_spacepoint_variables_payload& payload) const = 0;
  virtual void fill_hough_plane_kernel(
      const fill_hough_planes_kernel_payload& payload) const = 0;
  virtual void count_bits_kernel(
      const count_bits_kernel_payload& payload) const = 0;
  virtual void count_maxima_kernel(
      const count_maxima_payload& payload) const = 0;
  virtual void find_maxima_kernel(const find_maxima_payload& payload) const = 0;
  virtual void take_picture_kernel(
      const take_picture_payload& payload) const = 0;
  virtual void evaluate_nn_kernel(const evaluate_nn_payload& payload) const = 0;
  virtual unsigned int contributing_hits_scratch_size(
      unsigned int n_spacepoints, unsigned int n_peaks) const = 0;
  virtual void count_contributing_hits_kernel(
      const count_contributing_hits_payload& payload) const = 0;
  virtual void find_contributing_hits_kernel(
      const find_contributing_hits_payload& payload) const = 0;
  virtual void compute_cottheta_matrix_kernel(
      const compute_cottheta_matrix_payload& payload) const = 0;
  virtual void select_hits_kernel(const select_hits_payload& payload) const = 0;
  virtual void make_seeds_kernel(const make_seeds_payload& payload) const = 0;

  config_type m_config;
  peak_filter m_peak_filter;
};

}  // namespace traccc::device

#include "traccc/seeding/device/impl/compute_cottheta_matrix.ipp"
#include "traccc/seeding/device/impl/count_bits.ipp"
#include "traccc/seeding/device/impl/count_contributing_hits.ipp"
#include "traccc/seeding/device/impl/count_maxima.ipp"
#include "traccc/seeding/device/impl/define_plane_edges.ipp"
#include "traccc/seeding/device/impl/evaluate_nn.ipp"
#include "traccc/seeding/device/impl/fill_hough_plane.ipp"
#include "traccc/seeding/device/impl/find_contributing_hits.ipp"
#include "traccc/seeding/device/impl/find_maxima.ipp"
#include "traccc/seeding/device/impl/hough_seeding_utilities.ipp"
#include "traccc/seeding/device/impl/make_seeds.ipp"
#include "traccc/seeding/device/impl/precompute_spacepoint_variables.ipp"
#include "traccc/seeding/device/impl/select_hits.ipp"
#include "traccc/seeding/device/impl/take_pictures.ipp"
