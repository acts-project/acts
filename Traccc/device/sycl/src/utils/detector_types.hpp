// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "traccc/definitions/primitives.hpp"
#include "traccc/geometry/detector.hpp"
#include "traccc/geometry/detector_type_list.hpp"

// System include(s).
#include <concepts>
#include <cstddef>
#include <tuple>

namespace traccc::sycl {

/*
 * SYCL requires a little bit of extra massaging to make the kernel tags
 * work...
 */

/// Kernel name tag for the detector type at position @tparam I in
/// @c traccc::detector_type_list
template <std::size_t I>
struct detector_kernel_tag {};

/// Select the kernel name tag for a detector type
///
/// @tparam T the detector type, must be in @c traccc::detector_type_list
/// @tparam list_t the list of supported detector types
template <typename T, typename list_t = traccc::detector_type_list>
struct detector_tag_selector {};

template <typename T, typename... Ts>
  requires(std::same_as<T, Ts> || ...)
struct detector_tag_selector<T, std::tuple<Ts...>> {
 private:
  /// @returns the position of @c T in the detector type list
  static consteval std::size_t index() {
    std::size_t i = 0u;
    static_cast<void>(((std::same_as<T, Ts> ? false : (++i, true)) && ...));
    return i;
  }

 public:
  using type = detector_kernel_tag<index()>;
};

template <typename T>
using detector_tag_selector_t = typename detector_tag_selector<T>::type;

}  // namespace traccc::sycl
