// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/CompositeSpacePoint.hpp"
#include "Acts/Utilities/Helpers.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Geometry/GeometryContext.hpp"

#include <cstdint>
#include <concepts>
#include <span>

/// Auxiliary data structures and concepts used by the Global Pattern Finder.
///
/// This file defines the hit object used by the Global Pattern Finder, the
/// concept used to abstract the detector-specific sectorization, together
/// with the main PatternStateAux object used internally by the Global Pattern
/// Finder.

namespace Acts::Experimental::detail::v2 {
/// The hits of a layer (ordered by y) within a window around a predicted y
///  @param layer: The hits of the layer, ordered by y
///  @param yPred: The predicted y of the line at the layer
///  @param halfWidth: The half-width of the window around yPred
template <typename Hit_t>
std::span<const Hit_t> 
  hitsInWindow(std::span<const Hit_t> layer,
               const double yPred, 
               const double halfWidth) {
  const auto first{std::ranges::lower_bound(layer, yPred - halfWidth, {}, 
                                                  &Hit_t::y)};
  const auto last{std::ranges::upper_bound(first, layer.end(), yPred + halfWidth, {},
                                                 &Hit_t::y)};
  return {first, last};
}

/// Result of a weighted least-squares line fit v = v0 + slope * (u - u0), 
/// expressed at the weighted centroid of the points, where v0 and the slope
/// are uncorrelated.
struct LinearFit {
  /// Weighted centroid of the points
  Vector2 point{Vector2::Zero()};
  /// dv / du
  double slope{0.};
  /// Variances and covariance of (intercept, slope)
  double varIntercept{0.};
  double varSlope{0.};
  /// Value of the line at u
  double operator()(const double u) const;
  /// Variance of the value of the line at u
  double variance(const double u) const;
};
/// A callable mapping the elements of a range onto a Result_t
template <typename Fn_t, typename Range_t, typename Result_t>
concept RangeProjection = std::convertible_to<
    std::invoke_result_t<Fn_t&, std::ranges::range_reference_t<Range_t>>, Result_t>;
/// Weighted moments of points (u, v), accumulated relative to the first point
/// (no cancellation far from the origin), for straight-line regressions
class LineMoments {
 public:
  /// Empty moments
  LineMoments() = default;
  /// Moments of a range of objects
  ///  @param objects: The objects
  ///  @param point: Projection of an object onto its point (u, v)
  ///  @param weight: Weight of an object (1 / sigma_v^2)
  template <std::ranges::input_range Range_t, 
            RangeProjection<Range_t, Vector2> Point_t,
            RangeProjection<Range_t, double> Weight_t>
  LineMoments(Range_t&& objects, Point_t point, Weight_t weight);
  /// Adds a point with its weight
  ///  @param point: The point (u, v)
  ///  @param weight: The weight of the point (1 / sigma_v^2)
  void add(const Vector2& point, const double weight);
  /// Adds a straight line as a measurement: two points around point.x() 
  /// with the equivalent weights
  ///  @param point: The point (u, v)
  ///  @param slope: The slope of the line
  ///  @param varValue: The variance of the line's value at point.x()
  ///  @param varSlope: The variance of the line's slope
  void addLine(const Vector2& point, const double slope, 
               const double varValue, const double varSlope);
  /// Least-squares fit of v as a function of u (u exact, v measured)
  ///  @return: None if fewer than two points or all at the same u
  std::optional<LinearFit> fitLinear() const;

 private:
  Vector2 m_ref{Vector2::Zero()};
  double m_w{0.}, m_su{0.}, m_sv{0.}, m_suu{0.}, m_suv{0.};
  std::uint32_t m_n{0u};
};

}  // namespace Acts::Experimental::detail::v2
#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.ipp"
