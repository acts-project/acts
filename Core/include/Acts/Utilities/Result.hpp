// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <concepts>
#include <exception>
#include <expected>
#include <format>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <system_error>
#include <type_traits>
#include <utility>

namespace Acts {

template <typename T, typename E = std::error_code>
class Result;

namespace detail {

template <typename T, typename E>
void checkResultValue(const std::expected<T, E>& result) {
  if (result.has_value()) {
    return;
  }
  if constexpr (std::same_as<E, std::error_code>) {
    const auto& error = result.error();
    throw std::runtime_error(
        std::format("Value called on error value: {}: {} [{}]",
                    error.category().name(), error.message(), error.value()));
  } else {
    throw std::runtime_error("Value called on error value");
  }
}

decltype(auto) checkedResultError(auto& result) noexcept {
  if (result.has_value()) {
    std::terminate();
  }
  return result.error();
}

// Share the four expected operations across value and void results. Only the
// adapters cross the boundary between std::expected and Acts::Result.
class ResultOperations {
  template <typename T, typename E>
  static Result<T, E> wrap(std::expected<T, E>&& result) {
    return Result<T, E>(std::move(result));
  }

  static auto unwrapCallback(auto&& callable) {
    return [&callable](auto&&... args) {
      return std::invoke(std::forward<decltype(callable)>(callable),
                         std::forward<decltype(args)>(args)...)
          .m_expected;
    };
  }

  template <typename Self, typename F>
  static constexpr bool valueInvocable = [] {
    using T = typename std::remove_cvref_t<Self>::ValueType;
    if constexpr (std::is_void_v<T>) {
      return std::invocable<F>;
    } else {
      return std::invocable<F, decltype(*std::declval<Self>().m_expected)>;
    }
  }();

 public:
  /// Map a successful value. A reference returned by the callable is copied
  /// into the result. For a void result, the callable takes no arguments.
  template <typename Self, typename F>
    requires(valueInvocable<Self, F>)
  auto transform(this Self&& self, F&& callable) {
    return wrap(
        std::forward<Self>(self).m_expected.transform([&](auto&&... args) {
          return std::invoke(std::forward<F>(callable),
                             std::forward<decltype(args)>(args)...);
        }));
  }

  /// Chain a callable returning an Acts::Result with the same error type.
  template <typename Self, typename F>
    requires(valueInvocable<Self, F>)
  auto andThen(this Self&& self, F&& callable) {
    return wrap(std::forward<Self>(self).m_expected.and_then(
        unwrapCallback(std::forward<F>(callable))));
  }

  /// Recover from an error with an Acts::Result of the same value type.
  template <typename Self, typename F>
    requires std::invocable<F,
                            decltype(std::declval<Self>().m_expected.error())>
  auto orElse(this Self&& self, F&& callable) {
    return wrap(std::forward<Self>(self).m_expected.or_else(
        unwrapCallback(std::forward<F>(callable))));
  }

  /// Map the error while propagating a successful value.
  template <typename Self, typename F>
    requires std::invocable<F,
                            decltype(std::declval<Self>().m_expected.error())>
  auto transformError(this Self&& self, F&& callable) {
    return wrap(std::forward<Self>(self).m_expected.transform_error(
        std::forward<F>(callable)));
  }
};

}  // namespace detail

/// Class which encapsulates either a valid result, or an error
/// @tparam T The valid result value
/// @tparam E The error, defaults to `std::error_code`
///
template <typename T, typename E>
class [[nodiscard]] Result : public detail::ResultOperations {
  friend class detail::ResultOperations;

  explicit Result(std::expected<T, E>&& result)
      : m_expected(std::move(result)) {}

  template <typename Tag, typename U>
  Result(Tag tag, U&& value) noexcept(
      std::is_nothrow_constructible_v<std::expected<T, E>, Tag, U&&>)
      : m_expected(tag, std::forward<U>(value)) {}

  template <typename U>
  using Alternative = std::conditional_t<std::is_convertible_v<U, T>, T, E>;

  template <typename U>
  using ExpectedInput =
      std::conditional_t<std::is_convertible_v<U, T>, T, std::unexpected<E>>;

  template <typename U>
  static ExpectedInput<U> toExpectedInput(U&& value) noexcept(
      noexcept(ExpectedInput<U>(Alternative<U>{std::forward<U>(value)}))) {
    return ExpectedInput<U>(Alternative<U>{std::forward<U>(value)});
  }

  template <typename U>
  static constexpr bool canConvert =
      (std::is_convertible_v<U, T> != std::is_convertible_v<U, E>) &&
      (!std::same_as<std::remove_cv_t<Alternative<U>>, bool> ||
       std::same_as<U, bool>) &&
      requires { Alternative<U>{std::declval<U>()}; };

 public:
  /// Type alias for the value type contained in successful result
  using ValueType = T;
  /// Type alias for the error type contained in failed result
  using ErrorType = E;

  /// Default construction is disallowed.
  Result() = delete;

  /// Copy construction is disallowed
  Result(const Result<T, E>& other) = delete;

  /// Assignment is disallowed
  Result<T, E>& operator=(const Result<T, E>& other) = delete;

  /// Move construction is allowed
  /// @param other The other result instance to move from
  Result(Result<T, E>&& other) = default;

  /// Move assignment requires at least one nothrow move-constructible
  /// alternative.
  /// @param other The other result instance, rvalue reference
  /// @return The assigned instance
  Result<T, E>& operator=(Result<T, E>&& other) = default;

  /// Implicitly construct from an input convertible to exactly one alternative.
  /// Narrowing conversions are excluded and a bool alternative requires a bool
  /// input. Use success() or failure() to select an alternative explicitly.
  /// @tparam U The input type
  /// @param value The value or error
  template <typename U>
    requires(canConvert<U>)
  // NOLINTNEXTLINE(google-explicit-constructor)
  Result(U value) noexcept(
      noexcept(std::expected<T, E>(toExpectedInput(std::move(value)))))
      : m_expected(toExpectedInput(std::move(value))) {}

  /// Assign a value or error using the same conversion rules as construction.
  /// @tparam U The input type
  /// @param value The value or error
  /// @return The assigned result
  template <typename U>
    requires(canConvert<U> &&
             std::is_assignable_v<std::expected<T, E>&, ExpectedInput<U>>)
  Result& operator=(U value) noexcept(
      noexcept(m_expected = toExpectedInput(std::move(value)))) {
    m_expected = toExpectedInput(std::move(value));
    return *this;
  }

  /// Static helper factory which forces assignment as valid value.
  /// @param value The valid value to assign. Will not be converted to E.
  /// @return Initialized result object
  static Result<T, E> success(T value) {
    return Result(std::in_place, std::move(value));
  }

  /// Static helper factory which forces assignment as an error.
  /// @param error The error to assign. Will not be converted to T.
  /// @return Initialized result object
  static Result<T, E> failure(E error) {
    return Result(std::unexpect, std::move(error));
  }

  /// Checks whether this result contains a valid value, and no error.
  /// @return bool Whether result contains an error or not.
  bool ok() const noexcept { return m_expected.has_value(); }

  /// Returns a reference to the valid value.
  /// @note If `!res.ok()`, this method will abort (noexcept)
  /// @return Reference to value stored in the result.
  T& operator*() noexcept { return value(); }

  /// Returns a reference to the valid value.
  /// @note If `!res.ok()`, this method will abort (noexcept)
  /// @return Reference to value stored in the result.
  const T& operator*() const noexcept { return value(); }

  /// Allows to access members of the stored object with `res->foo`
  /// similar to `std::optional`.
  /// @note If `!res.ok()`, this method will abort (noexcept)
  /// @return Pointer to value stored in the result.
  T* operator->() noexcept { return std::addressof(value()); }

  /// Allows to access members of the stored object with `res->foo`
  /// similar to `std::optional`.
  /// @note If `!res.ok()`, this method will abort (noexcept)
  /// @return Pointer to value stored in the result.
  const T* operator->() const noexcept { return std::addressof(value()); }

  /// Returns a reference to the error stored in the result.
  /// @note If `res.ok()` this method will abort (noexcept)
  /// @return Reference to the error
  E& error() & noexcept { return detail::checkedResultError(m_expected); }

  /// Returns a reference to the error stored in the result.
  /// @note If `res.ok()` this method will abort (noexcept)
  /// @return Reference to the error
  const E& error() const& noexcept {
    return detail::checkedResultError(m_expected);
  }

  /// Returns the error by-value.
  /// @note If `res.ok()` this method will abort (noexcept)
  /// @return The error
  E error() && noexcept {
    return std::move(detail::checkedResultError(m_expected));
  }

  /// Retrieves the valid value from the result object.
  /// @note This is the lvalue version, returns a reference to the value
  /// @return The valid value as a reference
  T& value() & {
    detail::checkResultValue(m_expected);
    return *m_expected;
  }

  /// Retrieves the valid value from the result object.
  /// @note This is the lvalue version, returns a reference to the value
  /// @return The valid value as a reference
  const T& value() const& {
    detail::checkResultValue(m_expected);
    return *m_expected;
  }

  /// @cond
  /// Retrieves the valid value from the result object.
  /// @note This is the rvalue version, returns the value
  /// by-value and moves out of the result.
  /// @return The valid value by value (moved)
  T value() && {
    detail::checkResultValue(m_expected);
    return std::move(*m_expected);
  }
  /// @endcond

  /// Retrieves the valid value from the result object, or returns a default
  /// value if no valid value exists.
  ///
  /// @param[in] v The default value to use if no valid value exists.
  /// @note This is the lvalue version.
  /// @note An lvalue fallback yields a reference, an rvalue fallback yields a value.
  /// @return Either the valid value, or the given substitute.
  template <typename U>
  std::conditional_t<std::is_reference_v<U>, const T&, T> valueOr(U&& v) const&
    requires(std::same_as<std::decay_t<U>, T>)
  {
    if (ok()) {
      return value();
    } else {
      return std::forward<U>(v);
    }
  }

  /// @cond
  /// Retrieves the valid value from the result object, or returns a default
  /// value if no valid value exists.
  ///
  /// @param[in] v The default value to use if no valid value exists.
  /// @return The valid value if present, otherwise the default value
  /// @note This is the rvalue version which moves the value out.
  /// @note This function always returns by value.
  template <typename U>
  T valueOr(U&& v) &&
    requires(std::same_as<std::decay_t<U>, T>)
  {
    if (ok()) {
      return std::move(*this).value();
    } else {
      return std::forward<U>(v);
    }
  }
  /// @endcond

  /// @param v The fallback value to use on failure.
  /// @return The stored value or the fallback.
  /// @deprecated Use valueOr().
  template <typename U>
  [[deprecated("Use valueOr()")]] decltype(auto) value_or(U&& v) const&
    requires(std::same_as<std::decay_t<U>, T>)
  {
    return valueOr(std::forward<U>(v));
  }

  /// @param v The fallback value to use on failure.
  /// @return The stored value or the fallback.
  /// @deprecated Use valueOr().
  template <typename U>
  [[deprecated("Use valueOr()")]] T value_or(U&& v) &&
    requires(std::same_as<std::decay_t<U>, T>)
  {
    return std::move(*this).valueOr(std::forward<U>(v));
  }

  /// @param callable Function returning a result with the same error type.
  /// @return The callback result on success, or the original error.
  /// @deprecated Use andThen().
  template <typename F>
    requires std::invocable<F, const T&>
  [[deprecated("Use andThen()")]] auto and_then(F&& callable) const& {
    return andThen(std::forward<F>(callable));
  }

  /// @param callable Function returning a result with the same error type.
  /// @return The callback result on success, or the original error.
  /// @deprecated Use andThen().
  template <typename F>
    requires std::invocable<F, T&&>
  [[deprecated("Use andThen()")]] auto and_then(F&& callable) && {
    return std::move(*this).andThen(std::forward<F>(callable));
  }

 private:
  std::expected<T, E> m_expected;
};

/// Template specialization for the void case.
/// This specialization handles the case where there is no actual return value,
/// but
/// an error might be returned. Returning the error directly would make handling
/// different from other functions using the `Result<T, E>` mechanism.
/// `Result<void, E>::value()` checks for success without returning a value.
/// The static `success` factory does not accept a value.
/// @note To ease usage, this `Result<void, E>` is default constructible in the
/// *ok*
/// state, whereas `Result<T, E>` is not.
/// @tparam E The type of the error
/// @{
template <typename E>
class [[nodiscard]] Result<void, E> : public detail::ResultOperations {
  friend class detail::ResultOperations;

  static std::expected<void, E> fromOptional(std::optional<E> error) {
    if (error) {
      return std::expected<void, E>(std::unexpect, *std::move(error));
    }
    return {};
  }

  explicit Result(std::expected<void, E>&& result)
      : m_expected(std::move(result)) {}

 public:
  /// Type alias for the value type (void) in successful result
  using ValueType = void;
  /// Type alias for the error type contained in failed result
  using ErrorType = E;

  /// Default constructor which initializes the result in the ok state.
  Result() = default;

  /// Copy constructor.
  /// @param other The other result instance to copy from
  Result(const Result<void, E>& other) = default;

  /// Copy assignment operator.
  /// @param other The other result instance to assign from
  /// @return Reference to this result instance
  Result<void, E>& operator=(const Result<void, E>& other) = default;

  /// Move constructor
  /// @param other The other result object, rvalue ref
  Result(Result<void, E>&& other) = default;

  /// Move assignment operator
  /// @param other The other result object, rvalue ref
  /// @return Reference to this result for assignment chaining
  Result<void, E>& operator=(Result<void, E>&& other) = default;

  /// Constructor from error. This implicitly requires E2 to be convertible to
  /// E.
  /// @tparam E2 The type of the actual error
  /// @param error The instance of the actual error
  template <typename E2>
  Result(E2 error) noexcept  // NOLINT(google-explicit-constructor)
                             // ^ Conversion here is crucial for ergonomics
      : m_expected(std::unexpect, std::move(error)) {}

  /// Construct from an optional error.
  /// @param error The error to store, or an empty optional for success.
  template <typename U>
    requires std::constructible_from<std::optional<E>, std::optional<U>>
  // NOLINTNEXTLINE(google-explicit-constructor)
  Result(std::optional<U> error) noexcept
      : m_expected(fromOptional(std::optional<E>(std::move(error)))) {}

  /// Construct a successful void result.
  /// @param tag The empty optional tag.
  // NOLINTNEXTLINE(google-explicit-constructor)
  Result([[maybe_unused]] std::nullopt_t tag) noexcept {}

  /// Assign from an optional error.
  /// @param error The error to store, or an empty optional for success.
  /// @return This result after assignment.
  template <typename U>
  Result& operator=(std::optional<U> error) {
    m_expected = fromOptional(std::optional<E>(std::move(error)));
    return *this;
  }

  /// Reset to success.
  /// @param tag The empty optional tag.
  /// @return This result after assignment.
  Result& operator=([[maybe_unused]] std::nullopt_t tag) noexcept {
    m_expected.emplace();
    return *this;
  }

  /// Assignment operator from an error.
  /// @tparam E2 The type of the actual error
  /// @param error The instance of the actual error
  /// @return The assigned instance
  template <typename E2>
  Result<void, E>& operator=(E2 error) {
    m_expected = std::unexpected<E>(std::in_place, std::move(error));
    return *this;
  }

  /// Static factory function to initialize the result in the ok state.
  /// @return Result object, in ok state
  static Result<void, E> success() { return Result<void, E>(); }

  /// Static factory function to initialize the result in the error state.
  /// @param error The error to initialize with.
  /// @return Result object, in error state.
  static Result<void, E> failure(E error) {
    return Result<void, E>(std::move(error));
  }

  /// Checks whether this result is in the ok state, and no error.
  /// @return bool Whether result contains an error or not.
  bool ok() const noexcept { return m_expected.has_value(); }

  /// Returns a reference to the error stored in the result.
  /// @note If `res.ok()` this method will abort (noexcept)
  /// @return Reference to the error
  E& error() & noexcept { return detail::checkedResultError(m_expected); }

  /// Returns a reference to the error stored in the result.
  /// @note If `res.ok()` this method will abort (noexcept)
  /// @return Reference to the error
  const E& error() const& noexcept {
    return detail::checkedResultError(m_expected);
  }

  /// Returns the error by-value.
  /// @note If `res.ok()` this method will abort (noexcept)
  /// @return The error by value
  E error() && noexcept {
    return std::move(detail::checkedResultError(m_expected));
  }

  /// Validates this void result and throws if an error is present
  ///
  /// This method checks if the result contains an error and throws an exception
  /// if one is found. For void results, there is no value to return - this
  /// method only performs validation.
  ///
  /// @throws std::runtime_error if the result contains an error
  void value() const { detail::checkResultValue(m_expected); }

 private:
  std::expected<void, E> m_expected;
};
/// @}

}  // namespace Acts
