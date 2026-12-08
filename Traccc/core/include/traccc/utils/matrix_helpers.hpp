// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// Project include(s).
#include "traccc/definitions/math.hpp"
#include "traccc/definitions/primitives.hpp"
#include "traccc/definitions/qualifiers.hpp"

// System include(s)
#include <array>
#include <cassert>
#include <cstddef>

namespace traccc {

/// @brief Compute a masked inverse of a 2x2 matrix.
///
/// For 1D measurements only the [0, 0] element of the input matrix is
/// meaningful, so we compute 1 / M[0,0] and zero out the rest. For 2D
/// measurements a regular 2x2 inverse is computed.
///
/// @param M   the 2x2 matrix to invert
/// @param dim the meaningful dimension of @c M (1 or 2)
/// @returns the masked inverse of @c M
template <detray::concepts::algebra algebra_t>
TRACCC_HOST_DEVICE inline detray::dmatrix<algebra_t, 2, 2> masked_inverse(
    const detray::dmatrix<algebra_t, 2, 2>& M, const unsigned int dim) {
  assert(dim == 1u || dim == 2u);

  detray::dmatrix<algebra_t, 2, 2> M_inv;
  if (dim == 1u) {
    assert(getter::element(M, 0u, 0u) != 0.f);
    getter::element(M_inv, 0u, 0u) = 1.f / getter::element(M, 0u, 0u);
    getter::element(M_inv, 0u, 1u) = 0.f;
    getter::element(M_inv, 1u, 0u) = 0.f;
    getter::element(M_inv, 1u, 1u) = 0.f;
  } else {
    M_inv = matrix::inverse(M);
  }
  return M_inv;
}

/// @brief Make a square matrix exactly symmetric
///
/// Replace the matrix by (M + M^T) / 2. A covariance that is computed with
/// a product like A C A^T is symmetric in exact arithmetic, but rounding
/// makes the two triangles differ slightly.
///
/// @tparam algebra_t the algebra type
/// @tparam N the matrix dimension
///
/// @param[in,out] M the matrix to symmetrize
template <detray::concepts::algebra algebra_t, std::size_t N>
TRACCC_HOST_DEVICE constexpr void symmetrize(
    detray::dmatrix<algebra_t, N, N>& M) {
  for (std::size_t i = 1u; i < N; ++i) {
    for (std::size_t j = 0u; j < i; ++j) {
      const detray::dscalar<algebra_t> m_ij{
          0.5f * (getter::element(M, i, j) + getter::element(M, j, i))};
      getter::element(M, i, j) = m_ij;
      getter::element(M, j, i) = m_ij;
    }
  }
}

/// @brief Invert a symmetric, positive definite matrix
///
/// Scale the matrix to a unit diagonal (Jacobi scaling), invert the scaled
/// matrix with a Cholesky decomposition and undo the scaling. The scaling
/// removes the large differences in scale between the track parameters,
/// which keeps the inversion stable in single precision.
///
/// @tparam algebra_t the algebra type
/// @tparam N the matrix dimension
///
/// @param[in] M the symmetric matrix to invert
/// @param[out] M_inv the inverse of @c M (only valid if the function succeeds)
///
/// @returns false if @c M is not positive definite
template <detray::concepts::algebra algebra_t, std::size_t N>
TRACCC_HOST_DEVICE inline bool cholesky_inverse(
    const detray::dmatrix<algebra_t, N, N>& M,
    detray::dmatrix<algebra_t, N, N>& M_inv) {
  using scalar_t = detray::dscalar<algebra_t>;

  // Scaling D = diag(1/sqrt(M_ii)), so that A = D M D has a unit diagonal
  std::array<scalar_t, N> d{};
  for (std::size_t i = 0u; i < N; ++i) {
    const scalar_t m_ii{getter::element(M, i, i)};
    if (!(m_ii > 0.f)) {
      return false;
    }
    d[i] = 1.f / math::sqrt(m_ii);
  }

  // Cholesky decomposition A = L L^T (lower triangle only)
  std::array<std::array<scalar_t, N>, N> L{};
  for (std::size_t i = 0u; i < N; ++i) {
    for (std::size_t j = 0u; j <= i; ++j) {
      scalar_t sum{getter::element(M, i, j) * d[i] * d[j]};
      for (std::size_t k = 0u; k < j; ++k) {
        sum -= L[i][k] * L[j][k];
      }
      if (i == j) {
        if (!(sum > 0.f)) {
          return false;
        }
        L[i][i] = math::sqrt(sum);
      } else {
        L[i][j] = sum / L[j][j];
      }
    }
  }

  // Invert L by forward substitution (lower triangle only)
  std::array<std::array<scalar_t, N>, N> L_inv{};
  for (std::size_t i = 0u; i < N; ++i) {
    L_inv[i][i] = 1.f / L[i][i];
    for (std::size_t j = 0u; j < i; ++j) {
      scalar_t sum{0.f};
      for (std::size_t k = j; k < i; ++k) {
        sum += L[i][k] * L_inv[k][j];
      }
      L_inv[i][j] = -sum * L_inv[i][i];
    }
  }

  // M^-1 = D A^-1 D with A^-1 = L^-T L^-1 (symmetric)
  for (std::size_t i = 0u; i < N; ++i) {
    for (std::size_t j = 0u; j <= i; ++j) {
      scalar_t sum{0.f};
      for (std::size_t k = i; k < N; ++k) {
        sum += L_inv[k][i] * L_inv[k][j];
      }
      getter::element(M_inv, i, j) = d[i] * sum * d[j];
      getter::element(M_inv, j, i) = getter::element(M_inv, i, j);
    }
  }

  return true;
}

}  // namespace traccc
