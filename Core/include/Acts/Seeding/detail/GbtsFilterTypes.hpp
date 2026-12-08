// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/GbtsEdge.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"

#include <array>
#include <cstdint>

namespace Acts::Experimental::detail {

/// Frame rotated so that its x axis lies along the head edge of a chain.
struct GbtsEdgeFrame final {
  /// Cosine and sine of the direction of the head edge in x-y
  float cosAngle{1};
  float sinAngle{0};

  /// @param x Global x
  /// @param y Global y
  /// @return (edgeFrameX, edgeFrameY)
  std::array<float, 2> transformToEdgeFrame(const float x,
                                            const float y) const {
    return {x * cosAngle + y * sinAngle, -x * sinAngle + y * cosAngle};
  }

  /// @param edgeFrameX Coordinate along the head edge
  /// @param edgeFrameY Coordinate across the head edge
  /// @return (x, y)
  std::array<float, 2> transformToGlobal(const float edgeFrameX,
                                         const float edgeFrameY) const {
    return {edgeFrameX * cosAngle - edgeFrameY * sinAngle,
            edgeFrameX * sinAngle + edgeFrameY * cosAngle};
  }
};

/// State of the GBTS tracking filter at the current node of a chain.
struct GbtsEdgeState final {
 public:
  GbtsEdgeState() = default;

  /// @param edge Head edge of the chain
  /// @param nodeView View of the node positions and layers
  /// @param initialTransverseVar Variance of (y' (edgeFrameY), sin(phi), q/pT)
  /// @param initialLongitudinalVar Variance of (z, cot(theta))
  void initialize(const GbtsEdge& edge, const GbtsNodeView& nodeView,
                  const std::array<float, 3>& initialTransverseVar,
                  const std::array<float, 2>& initialLongitudinalVar);

  /// Score of the chain so far
  float score{};

  /// (edgeFrameY, sin(phi) against the head edge, q/pT)
  std::array<float, 3> transverse{};
  /// (z, cot(theta))
  std::array<float, 2> longitudinal{};
  /// Covariance of `transverse`, upper triangle by rows: 00, 01, 02, 11, 12, 22
  std::array<float, 6> transverseCov{};
  /// Covariance of `longitudinal`, upper triangle by rows: 00, 01, 11
  std::array<float, 3> longitudinalCov{};
  /// Position of the state along the head edge
  float edgeFrameX{};
  /// Radius of the state
  float radius{};
  /// Frame of the head edge
  GbtsEdgeFrame edgeFrame{};
};

}  // namespace Acts::Experimental::detail
