// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "detray/definitions/algebra.hpp"
#include "detray/definitions/detail/qualifiers.hpp"
#include "detray/propagator/base_actor.hpp"
#include "detray/utils/logging.hpp"

// Vecmem include(s)
#include <vecmem/containers/device_vector.hpp>

// System includes
#include <cassert>
#include <utility>

namespace detray::actor {

/// Actor that records sensitive or material-bearing surfaces along a
/// propagation.
template <typename sf_descriptor_t>
struct surface_sequencer : public base_actor {
  /// Buffer and collection options maintained for one propagation.
  struct state {
    /// Surface descriptor type recorded by the actor.
    using surface_type = sf_descriptor_t;
    /// Device vector storing the encountered surface sequence.
    using sequence_type = vecmem::device_vector<sf_descriptor_t>;

    /// Constructor with the vector of track states
    /// @param seq buffer used to store encountered surfaces
    DETRAY_HOST_DEVICE
    explicit state(sequence_type seq)
        : m_sequence(seq), m_n_surfaces{m_sequence.size()} {}

    /// Flags that the internal buffer has experienced an overflow
    DETRAY_HOST_DEVICE void set_overflow() { m_overflow = true; }

    /// @returns true if the internal buffer has reached its capacity
    DETRAY_HOST_DEVICE bool overflow() const { return m_overflow; }

    /// Configure whether to collect only material surfaces
    /// @param material_only true to skip sensitive surfaces without material
    DETRAY_HOST_DEVICE void collect_only_material_surfaces(bool material_only) {
      m_collect_only_material_surfaces = material_only;
    }

    /// @returns whether to only collect material surfaces
    DETRAY_HOST_DEVICE bool collect_only_material_surfaces() const {
      return m_collect_only_material_surfaces;
    }

    /// @returns access to the surface sequence buffer
    DETRAY_HOST_DEVICE const sequence_type& sequence() const {
      return m_sequence;
    }

    /// @returns access to the surface sequence buffer
    DETRAY_HOST_DEVICE sequence_type& sequence() { return m_sequence; }

    /// @returns true if the sequence buffer has no free slot left
    DETRAY_HOST_DEVICE bool is_full() const {
      return m_n_surfaces == m_sequence.capacity();
    }

    /// Append a surface to the sequence
    ///
    /// The sequence belongs to a single propagation (thread): Write into the
    /// next free slot without updating the size of the sequence buffer
    /// (avoids an atomic operation or memory fence per surface).
    /// @see finalize
    ///
    /// @param sf_desc the surface descriptor to append
    DETRAY_HOST_DEVICE void append(const sf_descriptor_t& sf_desc) {
      assert(!is_full());
      *(m_sequence.data() + m_n_surfaces) = sf_desc;
      ++m_n_surfaces;
    }

    /// Write the number of recorded surfaces into the sequence buffer
    ///
    /// @note Call this after the propagation: Before, the size of the
    /// sequence buffer does not include the recorded surfaces
    DETRAY_HOST_DEVICE void finalize() {
      if (m_sequence.capacity() > 0u) {
        m_sequence.resize_implicit(m_n_surfaces);
      }
    }

   private:
    /// Sequence of surfaces the navigation encountered
    sequence_type m_sequence;
    /// Number of surfaces in the sequence
    typename sequence_type::size_type m_n_surfaces;
    /// Internal buffer overflow
    bool m_overflow = false;
    /// Whether to collect only surfaces with material
    bool m_collect_only_material_surfaces = false;
  };

  /// Record detector surfaces in sequence if they are sensitive or
  /// have material
  /// @tparam propagator_state_t propagation state providing navigation data
  /// @param actor_state sequence buffer and collection options
  /// @param propagation current navigation and stepping state
  template <typename propagator_state_t>
    requires std::same_as<
        sf_descriptor_t,
        typename propagator_state_t::detector_type::surface_type>
  DETRAY_HOST_DEVICE void operator()(state& actor_state,
                                     propagator_state_t& propagation) const {
    const auto& navigation = propagation.navigation();

    DETRAY_VERBOSE_HOST_DEVICE(
        "Actor: Checking for next surface in sequence...");

    if (actor_state.collect_only_material_surfaces() &&
        navigation.is_on_sensitive()) {
      return;
    } else if (!(navigation.is_on_sensitive() ||
                 navigation.encountered_sf_material())) {
      return;
    }

    if (actor_state.is_full()) {
      if (actor_state.sequence().capacity() == 0) {
        DETRAY_VERBOSE_HOST_DEVICE(
            "Actor: No capacity to store surface candidate - skipping");
      } else {
        DETRAY_VERBOSE_HOST_DEVICE("Actor: Sequence overflow!");
        actor_state.set_overflow();
        propagation.navigation().exit();
        propagation.heartbeat(false);
      }
      return;
    }

    const auto& sf_desc = std::as_const(navigation).current().surface();
    assert(!sf_desc.identifier().is_invalid());

    actor_state.append(sf_desc);
    DETRAY_VERBOSE_HOST("Actor: Added surface: " << sf_desc);
  }
};

}  // namespace detray::actor
