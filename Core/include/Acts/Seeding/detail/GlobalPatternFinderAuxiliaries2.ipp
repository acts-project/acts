// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/detail/GlobalPatternFinderAuxiliaries2.hpp"

#include "Acts/Definitions/Tolerance.hpp"
#include "Acts/Seeding/detail/CompSpacePointAuxiliaries.hpp"
#include "Acts/Surfaces/detail/LineHelper.hpp"
#include "Acts/Surfaces/detail/PlanarHelper.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/StringHelpers.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"

#include <format>

namespace Acts::Experimental::detail::v2 {

/// Convert an angle to degrees (for printouts)
constexpr double inDeg(double angle) {
  return angle / UnitConstants::degree;
}

inline double LinearFit::operator()(const double u) const {
  return point.y() + slope * (u - point.x());
}
inline double LinearFit::variance(const double u) const {
  return varIntercept + square(u - point.x()) * varSlope;
}
template <std::ranges::input_range Range_t, 
          RangeProjection<Range_t, Vector2> Point_t,
          RangeProjection<Range_t, double> Weight_t>
LineMoments::LineMoments(Range_t&& objects, Point_t point, Weight_t weight) {
  for (auto&& object : objects) {
    add(std::invoke(point, object), 
        std::invoke(weight, object));
  }
}
inline void LineMoments::add(const Vector2& point, 
                             const double weight) {
  if (m_n == 0u) {
    m_ref = point;
  }
  const Vector2 d{point - m_ref};
  m_w += weight;
  m_su += weight * d.x();
  m_sv += weight * d.y();
  m_suu += weight * d.x() * d.x();
  m_suv += weight * d.x() * d.y();
  ++m_n;
}
inline void LineMoments::addLine(const Vector2& point, const double slope,
                                 const double varValue, const double varSlope) {
  const double a{std::sqrt(varValue / varSlope)};
  const Vector2 step{a, slope * a};
  const double newPointVar{0.5 / varValue};
  add(point - step, newPointVar);
  add(point + step, newPointVar);
}
inline std::optional<LinearFit> LineMoments::fitLinear() const {
  if (m_n < 2u || m_w < s_epsilon) {
    return std::nullopt;
  }
  const double cu{m_su / m_w}, cv{m_sv / m_w};
  const double muu{m_suu - m_w * cu * cu};
  const double muv{m_suv - m_w * cu * cv};
  if (muu < s_epsilon) {
    return std::nullopt;
  }
  LinearFit fit{};
  fit.point = m_ref + Vector2{cu, cv};
  fit.slope = muv / muu;
  fit.varIntercept = 1. / m_w;
  fit.varSlope = 1. / muu;
  return fit;
}
}  // namespace Acts::Experimental::detail::v2
