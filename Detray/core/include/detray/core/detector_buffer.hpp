// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "detray/core/any_detector.hpp"
#include "detray/core/concepts.hpp"
#include "detray/core/detector.hpp"
#include "detray/utils/move_only_any.hpp"

// VecMem include(s).
#include <vecmem/memory/memory_resource.hpp>
#include <vecmem/utils/copy.hpp>

// System include(s).
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <typeinfo>
#include <utility>

namespace detray {

/// Type-erased, owning detector buffer object (host only)
class detector_buffer {
 public:
  /// @tparam T either a detray metadata or detector type (checked by the trait)
  /// @{

  /// Set the detector buffer object
  /// @param obj the detector buffer to take ownership of
  template <typename T>
  void set(detray::detector_buffer_t<T>&& obj) {
    m_obj.set(std::move(obj));
  }

  /// @returns whether a buffer of the buffer type of @c T is stored
  template <typename T>
  bool is() const {
    return m_obj.is<detray::detector_buffer_t<T>>();
  }

  /// @returns the stored buffer as the buffer type of @c T
  /// @throws std::logic_error if no buffer is stored
  /// @throws std::bad_any_cast if the stored buffer has a different type
  template <typename T>
  const detray::detector_buffer_t<T>& as() const {
    return m_obj.as<detray::detector_buffer_t<T>>();
  }

  /// @returns a view of the stored buffer as the view type of @c T
  template <typename T>
  typename detray::detector_view_t<T> as_view() const {
    return detray::get_data(as<T>());
  }
  /// @}

  /// @returns whether a buffer is stored
  bool has_value() const { return m_obj.has_value(); }

  /// @returns the type information of the stored buffer
  /// @throws std::logic_error if no buffer is stored
  const std::type_info& type() const { return m_obj.type(); }

 private:
  /// The type-erased detector buffer object
  move_only_any m_obj;
};  // class detector_buffer

/// @brief Helper function for @c detector_buffer_visitor
///
/// @tparam callable_t function type, called with the detector view
/// @tparam detector_t the detector type to check in this step
/// @tparam detector_ts the remaining detector types to check
///
/// @param detector_buffer the type-erased detector buffer
/// @param callable the function to call with the detector view
///
/// @returns the result of @p callable
template <typename callable_t, detray::concepts::detector detector_t,
          detray::concepts::detector... detector_ts>
auto detector_buffer_visitor_helper(const detector_buffer& detector_buffer,
                                    callable_t&& callable,
                                    std::tuple<detector_t, detector_ts...>*) {
  if (detector_buffer.is<detector_t>()) {
    return callable.template operator()<detector_t>(
        detector_buffer.as_view<detector_t>());
  } else {
    if constexpr (sizeof...(detector_ts) > 0) {
      return detector_buffer_visitor_helper(
          detector_buffer, std::forward<callable_t>(callable),
          static_cast<std::tuple<detector_ts...>*>(nullptr));
    } else {
      std::stringstream exception_message;

      exception_message << "Invalid detector type ("
                        << (detector_buffer.has_value()
                                ? detector_buffer.type().name()
                                : "empty")
                        << ") received, but this type is not supported"
                        << std::endl;

      throw std::invalid_argument(exception_message.str());
    }
  }
}

/// @brief Visitor for polymorphic detector buffer types
///
/// This function takes a list of supported detector types and checks if the
/// provided buffer is one of them. If it is, it will call the provided
/// callable on a view of it and otherwise it will throw an exception.
///
/// @tparam detector_list_t @c std::tuple of the supported detector types
/// @tparam callable_t function type, called with the detector view
///
/// @param detector_buffer the type-erased detector buffer
/// @param callable the function to call with the detector view
///
/// @returns the result of @p callable
template <typename detector_list_t, typename callable_t>
auto detector_buffer_visitor(const detector_buffer& detector_buffer,
                             callable_t&& callable) {
  return detector_buffer_visitor_helper(detector_buffer,
                                        std::forward<callable_t>(callable),
                                        static_cast<detector_list_t*>(nullptr));
}

/// @brief Create a detector buffer from a type-erased detector
///
/// @tparam detector_list_t @c std::tuple of the supported detector types
///
/// @param det the type-erased detector
/// @param mr the memory resource for the buffer
/// @param copy the copy object to fill the buffer
///
/// @returns the type-erased detector buffer
template <typename detector_list_t>
detector_buffer buffer_from_any_detector(const any_detector& det,
                                         vecmem::memory_resource& mr,
                                         vecmem::copy& copy) {
  return any_detector_visitor<detector_list_t>(
      det, [&mr, &copy]<detray::concepts::detector detector_t>(
               const detector_t& detector) {
        detector_buffer rv;
        rv.set<detector_t>(detray::get_buffer(detector, mr, copy));
        return rv;
      });
}

}  // namespace detray
