// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// System include(s).
#include <any>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <new>
#include <stdexcept>
#include <type_traits>
#include <typeinfo>
#include <utility>

namespace detray {

/// Type-erased, owning container for a single move-only object (host only)
class move_only_any {
 public:
  /// Empty container
  move_only_any() = default;

  /// Not copyable
  /// @{
  move_only_any(const move_only_any &) = delete;
  move_only_any &operator=(const move_only_any &) = delete;
  /// @}

  /// Construct from an object, which is moved or copied into the container
  ///
  /// @tparam obj_t type of the object
  /// @param obj the object
  template <typename obj_t>
    requires(!std::same_as<std::remove_cvref_t<obj_t>, move_only_any>)
  explicit move_only_any(obj_t &&obj) {
    using value_t = std::remove_cvref_t<obj_t>;

    void *ptr = ::operator new(sizeof(value_t), alignment<value_t>());
    try {
      ::new (ptr) value_t(std::forward<obj_t>(obj));
    } catch (...) {
      ::operator delete(ptr, alignment<value_t>());
      throw;
    }

    m_obj = ptr;
    m_type = &typeid(value_t);
    m_deleter = &delete_object<value_t>;
  }

  /// Move construction: @p other is empty afterwards
  move_only_any(move_only_any &&other) noexcept
      : m_obj(std::exchange(other.m_obj, nullptr)),
        m_type(std::exchange(other.m_type, nullptr)),
        m_deleter(std::exchange(other.m_deleter, nullptr)) {}

  /// Move assignment: @p other is empty afterwards
  move_only_any &operator=(move_only_any &&other) noexcept {
    if (this != &other) {
      reset();
      m_obj = std::exchange(other.m_obj, nullptr);
      m_type = std::exchange(other.m_type, nullptr);
      m_deleter = std::exchange(other.m_deleter, nullptr);
    }
    return *this;
  }

  /// Destroy the contained object
  ~move_only_any() { reset(); }

  /// Destroy the contained object: The container is empty afterwards
  void reset() noexcept {
    if (m_obj != nullptr) {
      assert(m_deleter != nullptr);
      m_deleter(m_obj);
    }
    m_obj = nullptr;
    m_type = nullptr;
    m_deleter = nullptr;
  }

  /// Replace the contained object
  ///
  /// The previous object is only destroyed if the new one could be
  /// constructed.
  ///
  /// @tparam obj_t type of the object
  /// @param obj the object, which is moved or copied into the container
  template <typename obj_t>
    requires(!std::same_as<std::remove_cvref_t<obj_t>, move_only_any>)
  void set(obj_t &&obj) {
    *this = move_only_any{std::forward<obj_t>(obj)};
  }

  /// @returns whether the container holds an object of type @c obj_t
  template <typename obj_t>
  bool is() const noexcept {
    return (m_type != nullptr) && (*m_type == typeid(obj_t));
  }

  /// @returns whether the container holds an object
  bool has_value() const noexcept {
    assert((m_type == nullptr) == (m_obj == nullptr));
    assert((m_type == nullptr) == (m_deleter == nullptr));
    return m_type != nullptr;
  }

  /// @returns the type information of the contained object
  /// @throws std::logic_error if the container is empty
  const std::type_info &type() const {
    if (!has_value()) {
      throw std::logic_error(
          "Type ID for `detray::move_only_any` requested, but no value "
          "exists.");
    }

    return *m_type;
  }

  /// @returns the contained object as type @c obj_t
  /// @throws std::logic_error if the container is empty
  /// @throws std::bad_any_cast if the object is not of type @c obj_t
  /// @{
  template <typename obj_t>
  const obj_t &as() const {
    if (!has_value()) {
      throw std::logic_error(
          "Value for `detray::move_only_any` requested, but no value "
          "exists.");
    }
    if (!is<obj_t>()) {
      throw std::bad_any_cast();
    }

    return *static_cast<const obj_t *>(m_obj);
  }

  template <typename obj_t>
  obj_t &as() {
    return const_cast<obj_t &>(std::as_const(*this).template as<obj_t>());
  }
  /// @}

 private:
  /// @returns the allocation alignment for type @c T
  template <typename T>
  static constexpr std::align_val_t alignment() {
    return std::align_val_t{alignof(T)};
  }

  /// Destroy an object of type @c T and free its memory
  template <typename T>
  static void delete_object(void *ptr) noexcept {
    static_cast<T *>(ptr)->~T();
    ::operator delete(ptr, alignment<T>());
  }

  /// The contained object
  void *m_obj = nullptr;
  /// Type information of the contained object
  const std::type_info *m_type = nullptr;
  /// Destroys the contained object and frees its memory
  void (*m_deleter)(void *) noexcept = nullptr;
};

}  // namespace detray
