// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s)
#include "detray/algebra/common/ksm/concepts.hpp"
#include "detray/algebra/common/ksm/detail/symbolic_definitions.hpp"
#include "detray/algebra/common/ksm/value.hpp"

// System include(s)
#include <concepts>

// This file describes how symbolic operations are built over values, and how
// they are resolved back down to a value.
namespace detray::algebra::ksm::detail {
/// @brief Compute the negation of a value.
template <typename value_t>
constexpr auto negate_value() {
  if constexpr (concepts::any_variable<value_t>) {
    // The negation of a variable, is simply another variable.
    static_assert(concepts::named_variable<value_t>);
    return value_t{};
  } else {
    // The negation of a constant is also just a constant with the sign
    // flipped.
    return integral_value<-value_t::value>{};
  }
}

/// @brief Resolve a symbolic operation.
///
/// @tparam symbolic_t The operation to resolve.
/// @tparam FromSameMatrix Whether all operands in the operation are from the
/// same matrix.
/// @tparam CollapseToVariable Whether to collapse values to variables, or to
/// keep them in simplified symbolic form.
template <typename symbolic_t, bool FromSameMatrix = false,
          bool CollapseToVariable = true>
constexpr auto resolve_symbolic() {
  // Check whether we are performing a division by zero statically.
  static_assert(!(symbolic_t::operation == symbolic_op::e_div &&
                  std::same_as<typename symbolic_t::operandB, zero>));

  // This code now branches (statically) across all possible operation types.
  if constexpr (symbolic_t::operation == symbolic_op::e_add) {
    // For addition, we want to model the following function, where o is an
    // arbitrary operand; if collapsing to a variable is turned on, the result
    // at the end between parentheses is returned, if different from the result
    // otherwise:
    //
    // (+) (Variable i) o = Symbolic + (Variable i) o (= AnonVariable)
    // (+) o (Variable i) = Symbolic + o (Variable i) (= AnonVariable)
    // (+) (Constant i) (Constant j) = Constant (i + j)
    // (+) oi oj = Symbolic + oi oj (= AnonVariable)
    //
    // Note that the last line is unnecessarily generic; if oi or oj are
    // symbolic operations, we can simplify further. But for now we just
    // collapse them.
    if constexpr (concepts::any_variable<typename symbolic_t::operandA> ||
                  concepts::any_variable<typename symbolic_t::operandB>) {
      if constexpr (CollapseToVariable) {
        return variable{};
      } else {
        return symbolic_t{};
      }
    } else if constexpr (concepts::constant_value<
                             typename symbolic_t::operandA> &&
                         concepts::constant_value<
                             typename symbolic_t::operandB>) {
      return integral_value<symbolic_t::operandA::value +
                            symbolic_t::operandB::value>{};
    } else {
      // Neither operand is a variable, and they are not both constants, so at
      // least one of them has to be a symbolic operation.
      static_assert(concepts::symbolic_value<typename symbolic_t::operandA> ||
                    concepts::symbolic_value<typename symbolic_t::operandB>);
      if constexpr (CollapseToVariable) {
        return variable{};
      } else {
        return symbolic_t{};
      }
    }
  } else if constexpr (symbolic_t::operation == symbolic_op::e_sub) {
    // For subtraction, we model an almost identical function as addition:
    //
    // (-) (Variable i) o = Symbolic - (Variable i) o (= AnonVariable)
    // (-) o (Variable i) = Symbolic - o (Variable i) (= AnonVariable)
    // (-) (Constant i) (Constant j) = Constant (i - j)
    // (-) oi oj = Symbolic - oi oj (= AnonVariable)
    //
    // With the critical difference that, if the objects are from the same
    // matrix, we can return zero if subtracting a variable from itself.
    if constexpr (FromSameMatrix &&
                  std::same_as<typename symbolic_t::operandA,
                               typename symbolic_t::operandB>) {
      return zero{};
    } else if constexpr (concepts::any_variable<
                             typename symbolic_t::operandA> ||
                         concepts::any_variable<
                             typename symbolic_t::operandB>) {
      if constexpr (CollapseToVariable) {
        return variable{};
      } else {
        return symbolic_t{};
      }
    } else if constexpr (concepts::constant_value<
                             typename symbolic_t::operandA> &&
                         concepts::constant_value<
                             typename symbolic_t::operandB>) {
      return integral_value<symbolic_t::operandA::value -
                            symbolic_t::operandB::value>{};
    } else {
      // As with addition: at least one operand must be a symbolic operation.
      static_assert(concepts::symbolic_value<typename symbolic_t::operandA> ||
                    concepts::symbolic_value<typename symbolic_t::operandB>);
      if constexpr (CollapseToVariable) {
        return variable{};
      } else {
        return symbolic_t{};
      }
    }
  } else if constexpr (symbolic_t::operation == symbolic_op::e_mul) {
    // For multiplication we model the following:
    //
    // (*) o (Constant 0) = Constant 0
    // (*) (Constant 0) o = Constant 0
    // (*) (Variable i) o = Symbolic * (Variable i) o (= AnonVariable)
    // (*) o (Variable i) = Symbolic * o (Variable i) (= AnonVariable)
    // (*) (Constant i) (Constant j) = Constant (i * j)
    // (*) oi oj = Symbolic * oi oj (= AnonVariable)
    if constexpr (std::same_as<typename symbolic_t::operandA, zero> ||
                  std::same_as<typename symbolic_t::operandB, zero>) {
      return zero{};
    } else if constexpr (concepts::any_variable<
                             typename symbolic_t::operandA> ||
                         concepts::any_variable<
                             typename symbolic_t::operandB>) {
      if constexpr (CollapseToVariable) {
        return variable{};
      } else {
        return symbolic_t{};
      }
    } else if constexpr (concepts::constant_value<
                             typename symbolic_t::operandA> &&
                         concepts::constant_value<
                             typename symbolic_t::operandB>) {
      return integral_value<symbolic_t::operandA::value *
                            symbolic_t::operandB::value>{};
    } else {
      // As with addition: at least one operand must be a symbolic operation.
      static_assert(concepts::symbolic_value<typename symbolic_t::operandA> ||
                    concepts::symbolic_value<typename symbolic_t::operandB>);
      if constexpr (CollapseToVariable) {
        return variable{};
      } else {
        return symbolic_t{};
      }
    }
  } else if constexpr (symbolic_t::operation == symbolic_op::e_div) {
    // For division we model the most complex function, but we simplify it
    // quite a bit:
    //
    // (/) o (Constant 0) = Error
    // (/) o (Constant 1) = o
    // (/) (Constant 0) o = Constant 0
    // (/) oi oj = Symbolic / oi oj (= AnonVariable)
    if constexpr (std::same_as<typename symbolic_t::operandB, one>) {
      return typename symbolic_t::operandA{};
    } else if constexpr (std::same_as<typename symbolic_t::operandA, zero>) {
      return zero{};
    } else {
      // Could handle division of constants here, but has only marginal returns.
      if constexpr (CollapseToVariable) {
        return variable{};
      } else {
        return symbolic_t{};
      }
    }
  }
}

/// @brief Resolver for any value, including ones that are not symbolic
/// operations.
///
/// @{
template <typename value_t, bool = false, bool = true>
struct resolve_value {};

// For symbolic operations, call into resolve_symbolic.
template <typename value_t, bool FromSameMatrix, bool CollapseToVariable>
  requires(concepts::symbolic_value<value_t>)
struct resolve_value<value_t, FromSameMatrix, CollapseToVariable> {
  using type =
      decltype(resolve_symbolic<value_t, FromSameMatrix, CollapseToVariable>());
};

// For non-operations, simply return the input!
template <typename value_t, bool FromSameMatrix, bool CollapseToVariable>
  requires(!concepts::symbolic_value<value_t>)
struct resolve_value<value_t, FromSameMatrix, CollapseToVariable> {
  using type = value_t;
};
/// @}

/// @brief Helper functions for common operations
///
/// @{
template <typename A, typename B>
  requires(concepts::value<A> && concepts::value<B>)
using value_addition = symbolic<symbolic_op::e_add, A, B>;

template <typename A, typename B>
  requires(concepts::value<A> && concepts::value<B>)
using value_subtraction = symbolic<symbolic_op::e_sub, A, B>;

template <typename A, typename B>
  requires(concepts::value<A> && concepts::value<B>)
using value_multiplication = symbolic<symbolic_op::e_mul, A, B>;

template <typename A, typename B>
  requires(concepts::value<A> && concepts::value<B>)
using value_division = symbolic<symbolic_op::e_div, A, B>;

template <typename value_t>
  requires(concepts::value<value_t>)
using value_negation = decltype(negate_value<value_t>());
/// @}
}  // namespace detray::algebra::ksm::detail
