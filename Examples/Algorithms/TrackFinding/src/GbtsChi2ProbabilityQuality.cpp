// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/TrackFinding/GbtsChi2ProbabilityQuality.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace ActsExamples {

namespace {

/// Logarithm of the chi2 cumulative distribution for an odd ndf = 2m + 1,
/// from the regularised incomplete gamma function P(ndf / 2, chi2 / 2)
double logChi2Cdf(const double chi2, const int ndf) {
  const int m = ndf / 2;
  const double a = 0.5 * ndf;
  const double x = 0.5 * std::max(chi2, std::numeric_limits<double>::min());
  const double gammaThreeHalves = 0.5 * std::sqrt(std::numbers::pi);
  if (x < a + 1) {
    // P(a, x) = x^a e^-x / Gamma(a + 1) * sum_k x^k / ((a + 1)...(a + k)),
    // in logarithms so that a small probability keeps its precision
    double term = 1;
    double sum = 1;
    for (double ak = a + 1; term > sum * std::numeric_limits<double>::epsilon();
         ak += 1) {
      term *= x / ak;
      sum += term;
    }
    // Gamma(m + 3/2) = Gamma(3/2) * prod_{j=1}^{m} (j + 1/2)
    double gammaA1 = gammaThreeHalves;
    for (int j = 1; j <= m; ++j) {
      gammaA1 *= j + 0.5;
    }
    return a * std::log(x) - x - std::log(gammaA1) + std::log(sum);
  }
  // Q(m + 1/2, x) = erfc(sqrt(x)) + e^-x * sum_{j=1}^{m} x^(j-1/2) /
  // Gamma(j + 1/2), and P = 1 - Q is not small here
  const double sqrtX = std::sqrt(x);
  double term = sqrtX / gammaThreeHalves;
  double sum = 0;
  for (int j = 1; j <= m; ++j) {
    sum += term;
    term *= x / (j + 0.5);
  }
  return std::log1p(-(std::erfc(sqrtX) + std::exp(-x) * sum));
}

}  // namespace

float GbtsChi2ProbabilityQuality::quality(
    const Acts::Experimental::GbtsChainSummary& chain) const {
  return static_cast<float>(
      logChi2Cdf(chain.chi2Transverse + chain.chi2Longitudinal, chain.ndf));
}

std::optional<float> GbtsChi2ProbabilityQuality::bound(
    const Acts::Experimental::GbtsChainSummary& chain,
    const std::uint32_t nMoreSpacePoints) const {
  const int ndf = chain.ndf + 2 * static_cast<int>(nMoreSpacePoints);
  if (ndf < 1) {
    // no chain this short is a seed
    return std::numeric_limits<float>::lowest();
  }
  return static_cast<float>(
      logChi2Cdf(chain.chi2Transverse + chain.chi2Longitudinal, ndf));
}

}  // namespace ActsExamples
