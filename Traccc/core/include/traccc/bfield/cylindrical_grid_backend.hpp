// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Covfie include(s).
#include <covfie/core/concepts.hpp>
#include <covfie/core/qualifiers.hpp>
#include <covfie/core/utility/binary_io.hpp>
#include <covfie/core/vector.hpp>

// System include(s).
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <istream>
#include <ostream>
#include <type_traits>
#include <utility>

namespace traccc {

/// @brief Description of one axis of the grid
///
/// The tables are stored in the covfie array, at these offsets:
///  - lut + k: (first cell to try for LUT bin k, unused, unused);
///  - cells + i: (lower edge, 1 / width, first node plane) of cell i.
template <typename scalar_t>
struct cylindrical_grid_axis {
  scalar_t min, max;
  /// Inverse of the LUT bin width
  scalar_t inv_unit;
  std::uint32_t lut, cells, n_cells;
};

/// @brief Description of a non-uniform (z, r, phi) grid, with phi in [0, 2 pi]
///
/// Node (iz, ir, iphi) = (Bz, Br, Bphi) is stored in the covfie array at
/// nodes + (iz * n_r + ir) * n_phi + iphi. The cell i of an axis uses the node
/// planes p and p + 1, where p is the first node plane of the cell. Where the
/// field is continuous neighbouring cells share a plane. Where it jumps they
/// do not, such that each side has its own values.
///
/// Independent of the covfie array type, which is what allows a field to be
/// copied between host and device.
template <typename scalar_t>
struct cylindrical_grid_config {
  cylindrical_grid_axis<scalar_t> axes[3];
  std::uint32_t n_r, n_phi;
  std::uint32_t nodes;
};

/// @brief covfie layer evaluating a field stored on one non-uniform (z, r, phi) grid
///
/// Takes (x, y, z) and returns (Bx, By, Bz). (Bz, Br, Bphi) are interpolated
/// linearly in (z, r, phi) and then rotated with the phi of the position
/// itself. Positions outside of the grid are clamped onto it.
///
/// @tparam _backend_t A 1D covfie array of 3-vectors, on the host or a device
template <covfie::concepts::field_backend _backend_t>
struct cylindrical_grid_backend {
  using this_t = cylindrical_grid_backend<_backend_t>;
  static constexpr bool is_initial = false;

  using backend_t = _backend_t;
  using scalar_t = typename backend_t::covariant_output_t::scalar_t;
  using index_t = typename backend_t::contravariant_input_t::scalar_t;

  static_assert(std::is_floating_point_v<scalar_t>);
  static_assert(backend_t::contravariant_input_t::dimensions == 1);
  static_assert(backend_t::covariant_output_t::dimensions == 3);

  using contravariant_input_t =
      covfie::vector::array_vector_d<covfie::vector::vector_d<scalar_t, 3>>;
  using contravariant_output_t = typename backend_t::contravariant_input_t;
  using covariant_input_t = typename backend_t::covariant_output_t;
  using covariant_output_t =
      covfie::vector::array_vector_d<covfie::vector::vector_d<scalar_t, 3>>;

  using configuration_t = cylindrical_grid_config<scalar_t>;

  /// Not used by any of the covfie 0.16.0 layers
  static constexpr std::uint32_t IO_MAGIC_HEADER = 0xAB0200A0;

  struct owning_data_t {
    using parent_t = this_t;

    owning_data_t() = default;
    owning_data_t(const owning_data_t&) = default;
    owning_data_t(owning_data_t&&) = default;
    owning_data_t& operator=(const owning_data_t&) = default;
    owning_data_t& operator=(owning_data_t&&) = default;

    /// Copy from a field using a different array type, e.g. host to device
    template <typename T>
      requires(!std::same_as<T, owning_data_t> &&
               std::same_as<typename T::parent_t::configuration_t,
                            configuration_t>)
    explicit owning_data_t(const T& o)
        : m_config(o.m_config), m_backend(o.m_backend) {}

    explicit owning_data_t(const configuration_t& config,
                           typename backend_t::owning_data_t&& backend)
        : m_config(config), m_backend(std::move(backend)) {}

    typename backend_t::owning_data_t& get_backend() { return m_backend; }
    const typename backend_t::owning_data_t& get_backend() const {
      return m_backend;
    }
    configuration_t get_configuration() const { return m_config; }

    /// The scalars are always written in double precision, such that the file
    /// can be read in both precisions, as for the covfie array itself.
    static void write_binary(std::ostream& fs, const owning_data_t& o) {
      covfie::utility::write_io_header(fs, IO_MAGIC_HEADER);
      visit_config(o.m_config, [&fs](const auto& value) {
        using value_t = std::decay_t<decltype(value)>;
        using io_t = std::conditional_t<std::is_floating_point_v<value_t>,
                                        double, value_t>;
        const io_t out = value;
        fs.write(reinterpret_cast<const char*>(&out), sizeof(out));
      });
      backend_t::owning_data_t::write_binary(fs, o.m_backend);
      covfie::utility::write_io_footer(fs, IO_MAGIC_HEADER);
    }

    static owning_data_t read_binary(std::istream& fs) {
      covfie::utility::read_io_header(fs, IO_MAGIC_HEADER);
      configuration_t config{};
      visit_config(config, [&fs](auto& value) {
        using value_t = std::decay_t<decltype(value)>;
        using io_t = std::conditional_t<std::is_floating_point_v<value_t>,
                                        double, value_t>;
        value = static_cast<value_t>(covfie::utility::read_binary<io_t>(fs));
      });
      auto backend = backend_t::owning_data_t::read_binary(fs);
      covfie::utility::read_io_footer(fs, IO_MAGIC_HEADER);
      return owning_data_t(config, std::move(backend));
    }

    configuration_t m_config{};
    typename backend_t::owning_data_t m_backend;

   private:
    /// Call a function on each of the values of the configuration, in order
    template <typename config_t, typename function_t>
    static void visit_config(config_t& config, function_t&& function) {
      for (auto& axis : config.axes) {
        function(axis.min);
        function(axis.max);
        function(axis.inv_unit);
        function(axis.lut);
        function(axis.cells);
        function(axis.n_cells);
      }
      function(config.n_r);
      function(config.n_phi);
      function(config.nodes);
    }
  };

  struct non_owning_data_t {
    using parent_t = this_t;

    non_owning_data_t(const owning_data_t& o)
        : m_config(o.m_config), m_backend(o.m_backend) {}

    COVFIE_HOST_DEVICE typename covariant_output_t::vector_t at(
        typename contravariant_input_t::vector_t pos) const {
      const scalar_t x = pos[0];
      const scalar_t y = pos[1];
      const scalar_t r = std::sqrt(x * x + y * y);
      // phi is not defined at r = 0, where atan2 depends on the signs of the
      // zeros. Use phi = 0, consistently with the rotation below.
      scalar_t phi = r > scalar_t{0} ? std::atan2(y, x) : scalar_t{0};
      if (phi < scalar_t{0}) {
        phi += static_cast<scalar_t>(6.283185307179586);
      }

      const cell_position cz = find_cell(m_config.axes[0], pos[2]);
      const cell_position cr = find_cell(m_config.axes[1], r);
      const cell_position cphi = find_cell(m_config.axes[2], phi);

      // Interpolate (Bz, Br, Bphi)
      const scalar_t wz[2] = {scalar_t{1} - cz.fraction, cz.fraction};
      const scalar_t wr[2] = {scalar_t{1} - cr.fraction, cr.fraction};
      const scalar_t wphi[2] = {scalar_t{1} - cphi.fraction, cphi.fraction};
      scalar_t b[3] = {scalar_t{0}, scalar_t{0}, scalar_t{0}};
      for (std::uint32_t iz = 0; iz < 2; ++iz) {
        for (std::uint32_t ir = 0; ir < 2; ++ir) {
          const std::uint32_t row =
              m_config.nodes +
              ((cz.plane + iz) * m_config.n_r + cr.plane + ir) *
                  m_config.n_phi +
              cphi.plane;
          for (std::uint32_t iphi = 0; iphi < 2; ++iphi) {
            const scalar_t weight = wz[iz] * wr[ir] * wphi[iphi];
            const auto& node = m_backend.at(static_cast<index_t>(row + iphi));
            for (std::size_t i = 0; i < 3; ++i) {
              b[i] += weight * node[i];
            }
          }
        }
      }

      // Rotate to (Bx, By, Bz)
      scalar_t c{1};
      scalar_t s{0};
      if (r > scalar_t{0}) {
        c = x / r;
        s = y / r;
      }
      typename covariant_output_t::vector_t result;
      result[0] = b[1] * c - b[2] * s;
      result[1] = b[1] * s + b[2] * c;
      result[2] = b[0];
      return result;
    }

    typename backend_t::non_owning_data_t& get_backend() { return m_backend; }
    const typename backend_t::non_owning_data_t& get_backend() const {
      return m_backend;
    }

    configuration_t m_config;
    typename backend_t::non_owning_data_t m_backend;

   private:
    struct cell_position {
      /// First node plane
      std::uint32_t plane;
      /// Position inside of the cell, from 0 to 1
      scalar_t fraction;
    };

    /// Find the cell with lower edge < v <= upper edge
    COVFIE_HOST_DEVICE cell_position
    find_cell(const cylindrical_grid_axis<scalar_t>& axis, scalar_t v) const {
      // NaN gives the minimum, to keep the indices valid
      v = v > axis.min ? (v < axis.max ? v : axis.max) : axis.min;

      const auto bin =
          static_cast<std::uint32_t>((v - axis.min) * axis.inv_unit);
      auto i = static_cast<std::uint32_t>(
          m_backend.at(static_cast<index_t>(axis.lut + bin))[0]);
      // The LUT never gives a cell that is too high, and only a few edges can
      // be in the same bin
      while (i + 1 < axis.n_cells &&
             v > m_backend.at(static_cast<index_t>(axis.cells + i + 1))[0]) {
        ++i;
      }
      const auto& cell = m_backend.at(static_cast<index_t>(axis.cells + i));
      return {static_cast<std::uint32_t>(cell[2]), (v - cell[0]) * cell[1]};
    }
  };
};

}  // namespace traccc
