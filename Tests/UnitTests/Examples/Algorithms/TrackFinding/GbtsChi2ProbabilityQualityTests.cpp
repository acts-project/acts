// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "ActsExamples/TrackFinding/GbtsChi2ProbabilityQuality.hpp"

#include <cmath>
#include <cstdint>
#include <limits>

#include <boost/math/special_functions/gamma.hpp>

using Acts::Experimental::GbtsChainSummary;

namespace {

const ActsExamples::GbtsChi2ProbabilityQuality chi2Probability;

GbtsChainSummary chainWith(const float chi2, const int ndf) {
  GbtsChainSummary chain;
  chain.ndf = ndf;
  chain.chi2Transverse = chi2;
  return chain;
}

}  // namespace

BOOST_AUTO_TEST_SUITE(GbtsChi2ProbabilityQualitySuite)

// The quality is the logarithm of the chi2 cumulative distribution.
BOOST_AUTO_TEST_CASE(IsTheChi2Distribution) {
  for (int ndf = 1; ndf <= 61; ndf += 2) {
    for (const float chi2 :
         {1e-3f, 0.1f, 0.5f, 1.f, 3.f, 10.f, 30.f, 60.f, 100.f, 300.f}) {
      const double expected =
          std::log(boost::math::gamma_p(0.5 * ndf, 0.5 * chi2));
      const float quality = chi2Probability.quality(chainWith(chi2, ndf));
      BOOST_CHECK_SMALL(quality - expected, 1e-4 * (1 + std::abs(expected)));
    }
  }
}

// Both chi2 sums count the same.
BOOST_AUTO_TEST_CASE(SumsTheTwoChi2s) {
  GbtsChainSummary chain = chainWith(1.f, 5);
  chain.chi2Longitudinal = 2.f;
  BOOST_CHECK_EQUAL(chi2Probability.quality(chain),
                    chi2Probability.quality(chainWith(3.f, 5)));
}

// The bound is never worse than any completion, so that the search only skips
// chains that cannot win.
BOOST_AUTO_TEST_CASE(BoundHoldsForEveryCompletion) {
  static_assert(Acts::Experimental::GbtsBoundedChainQualityConcept<
                ActsExamples::GbtsChi2ProbabilityQuality>);
  for (int ndf = 1; ndf <= 21; ndf += 2) {
    for (const float chi2 : {1e-3f, 0.5f, 3.f, 10.f, 30.f, 100.f}) {
      for (std::uint32_t nMore = 0; nMore <= 3; ++nMore) {
        const float bound = chi2Probability.bound(chainWith(chi2, ndf), nMore);
        for (std::uint32_t n = 0; n <= nMore; ++n) {
          for (const float extraChi2 : {0.f, 0.5f, 5.f}) {
            BOOST_CHECK_LE(
                bound, chi2Probability.quality(chainWith(
                           chi2 + extraChi2, ndf + 2 * static_cast<int>(n))));
          }
        }
      }
    }
  }
  // a chain too short to be a seed is never skipped
  BOOST_CHECK_EQUAL(chi2Probability.bound(chainWith(1.f, -1), 0),
                    std::numeric_limits<float>::lowest());
}

BOOST_AUTO_TEST_SUITE_END()
