// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "detray/core/concepts.hpp"
#include "detray/core/detector.hpp"
#include "detray/utils/move_only_any.hpp"

// System include(s).
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <typeinfo>
#include <utility>

namespace detray {

/// Type-erased, owning host detector object (host only)
///
/// Holds a host detector of any type, e.g. selected at runtime from input
/// files. Not to be confused with the host detector type
/// @c detray::host::detector.
class any_detector {
 public:
  /// @tparam T either a detray metadata or detector type (checked by the trait)
  /// @{

  /// Set the detector object
  /// @param obj the host detector to take ownership of
  template <typename T>
  void set(detray::detector_host_t<T>&& obj) {
    m_obj.set(std::move(obj));
  }

  /// @returns whether a detector of the host detector type of @c T is stored
  template <typename T>
  bool is() const {
    return m_obj.is<detray::detector_host_t<T>>();
  }

  /// @returns the stored detector as the host detector type of @c T
  /// @throws std::logic_error if no detector is stored
  /// @throws std::bad_any_cast if the stored detector has a different type
  template <typename T>
  const detray::detector_host_t<T>& as() const {
    return m_obj.as<detray::detector_host_t<T>>();
  }
  /// @}

  /// @returns whether a detector is stored
  bool has_value() const { return m_obj.has_value(); }

  /// @returns the type information of the stored detector
  /// @throws std::logic_error if no detector is stored
  const std::type_info& type() const { return m_obj.type(); }

 private:
  /// The type-erased detector object
  move_only_any m_obj;
};

/// @brief Helper function for @c any_detector_visitor
///
/// @tparam callable_t function type, called with the detector object
/// @tparam detector_t the detector type to check in this step
/// @tparam detector_ts the remaining detector types to check
///
/// @param det the type-erased detector
/// @param callable the function to call with the detector object
///
/// @returns the result of @p callable
template <typename callable_t, detray::concepts::detector detector_t,
          detray::concepts::detector... detector_ts>
auto any_detector_visitor_helper(const any_detector& det, callable_t&& callable,
                                 std::tuple<detector_t, detector_ts...>*) {
  if (det.is<detector_t>()) {
    return callable.template operator()<detector_t>(det.as<detector_t>());
  } else {
    if constexpr (sizeof...(detector_ts) > 0) {
      return any_detector_visitor_helper(
          det, std::forward<callable_t>(callable),
          static_cast<std::tuple<detector_ts...>*>(nullptr));
    } else {
      std::stringstream exception_message;

      exception_message << "Invalid detector type ("
                        << (det.has_value() ? det.type().name() : "empty")
                        << ") received, but this type is not supported"
                        << std::endl;

      throw std::invalid_argument(exception_message.str());
    }
  }
}

/// @brief Visitor for type-erased detectors
///
/// This function takes a list of supported detector types and checks if the
/// provided detector is one of them. If it is, it will call the provided
/// callable on it and otherwise it will throw an exception.
///
/// @tparam detector_list_t @c std::tuple of the supported detector types
/// @tparam callable_t function type, called with the detector object
///
/// @param det the type-erased detector
/// @param callable the function to call with the detector object
///
/// @returns the result of @p callable
template <typename detector_list_t, typename callable_t>
auto any_detector_visitor(const any_detector& det, callable_t&& callable) {
  return any_detector_visitor_helper(det, std::forward<callable_t>(callable),
                                     static_cast<detector_list_t*>(nullptr));
}

}  // namespace detray
