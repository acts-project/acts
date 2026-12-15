// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Project include(s).
#include "detray/utils/move_only_any.hpp"

// Google Test include(s).
#include <gtest/gtest.h>

// System include(s).
#include <any>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

namespace {

/// Counts the destructor calls of all live and destroyed objects
struct counted {
  explicit counted(int* count) : m_count{count} {}
  counted(counted&& other) noexcept
      : m_count{std::exchange(other.m_count, nullptr)} {}
  counted(const counted&) = delete;
  counted& operator=(const counted&) = delete;
  counted& operator=(counted&&) = delete;
  ~counted() {
    if (m_count != nullptr) {
      ++(*m_count);
    }
  }
  int* m_count{nullptr};
};

/// Type with an alignment that is larger than the one from std::malloc
struct alignas(128) over_aligned {
  float value{0.f};
};

/// Type that throws when it is moved into the container
struct throwing_move {
  throwing_move() = default;
  throwing_move(throwing_move&&) {  // NOLINT
    throw std::runtime_error("construction failed");
  }
  throwing_move(const throwing_move&) = delete;
  throwing_move& operator=(const throwing_move&) = delete;
  throwing_move& operator=(throwing_move&&) = delete;
  ~throwing_move() = default;
};

}  // namespace

// Test an empty container
GTEST_TEST(detray_utils, move_only_any_empty) {
  detray::move_only_any obj{};

  EXPECT_FALSE(obj.has_value());
  EXPECT_FALSE(obj.is<int>());
  EXPECT_THROW(static_cast<void>(obj.type()), std::logic_error);
  EXPECT_THROW(static_cast<void>(obj.as<int>()), std::logic_error);

  // Reset of an empty container is allowed
  obj.reset();
  EXPECT_FALSE(obj.has_value());
}

// Test setting and accessing values
GTEST_TEST(detray_utils, move_only_any_set) {
  detray::move_only_any obj{std::make_unique<int>(3)};

  ASSERT_TRUE(obj.is<std::unique_ptr<int>>());
  EXPECT_EQ(*obj.as<std::unique_ptr<int>>(), 3);
  EXPECT_THROW(static_cast<void>(obj.as<int>()), std::bad_any_cast);

  // A const container gives only const access to the value
  const detray::move_only_any& const_obj = obj;
  static_assert(std::is_same_v<decltype(const_obj.as<int>()), const int&>);
  static_assert(std::is_same_v<decltype(obj.as<int>()), int&>);
  EXPECT_EQ(*const_obj.as<std::unique_ptr<int>>(), 3);

  // A non-const container allows to change the value
  *obj.as<std::unique_ptr<int>>() = 4;
  EXPECT_EQ(*const_obj.as<std::unique_ptr<int>>(), 4);

  // Set from an lvalue: The value is copied
  const std::string str{"detray"};
  obj.set(str);
  ASSERT_TRUE(obj.is<std::string>());
  EXPECT_EQ(obj.as<std::string>(), "detray");
  EXPECT_EQ(str, "detray");
  EXPECT_TRUE(obj.type() == typeid(std::string));

  // Reset twice
  obj.reset();
  obj.reset();
  EXPECT_FALSE(obj.has_value());
}

// Test the lifetime of the contained objects
GTEST_TEST(detray_utils, move_only_any_lifetime) {
  int n_destroyed{0};
  {
    detray::move_only_any obj{counted{&n_destroyed}};
    EXPECT_EQ(n_destroyed, 0);

    // Replace the value: The old value is destroyed once
    obj.set(counted{&n_destroyed});
    EXPECT_EQ(n_destroyed, 1);

    // Move construction and assignment do not destroy the value
    detray::move_only_any other{std::move(obj)};
    EXPECT_FALSE(obj.has_value());
    obj = std::move(other);
    EXPECT_FALSE(other.has_value());
    EXPECT_EQ(n_destroyed, 1);

    // Self move-assignment keeps the value
    detray::move_only_any& self = obj;
    obj = std::move(self);
    EXPECT_TRUE(obj.is<counted>());
    EXPECT_EQ(n_destroyed, 1);
  }
  EXPECT_EQ(n_destroyed, 2);
}

// Test the alignment of the contained object
GTEST_TEST(detray_utils, move_only_any_alignment) {
  detray::move_only_any obj{over_aligned{1.f}};

  const auto address =
      reinterpret_cast<std::uintptr_t>(&obj.as<over_aligned>());
  EXPECT_EQ(address % alignof(over_aligned), 0u);
  EXPECT_FLOAT_EQ(obj.as<over_aligned>().value, 1.f);
}

// Test that a failed construction keeps the previous value
GTEST_TEST(detray_utils, move_only_any_exception_safety) {
  detray::move_only_any obj{2};

  EXPECT_THROW(obj.set(throwing_move{}), std::runtime_error);
  ASSERT_TRUE(obj.is<int>());
  EXPECT_EQ(obj.as<int>(), 2);
}
