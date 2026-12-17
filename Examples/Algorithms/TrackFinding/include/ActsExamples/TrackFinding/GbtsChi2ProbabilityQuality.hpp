// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/GbtsChainQuality.hpp"

#include <cstdint>
#include <optional>

namespace ActsExamples {

/// The logarithm of the chi2 cumulative distribution of a GBTS chain, the
/// probability of a chi2 below that of the chain for its ndf, which is odd.
class GbtsChi2ProbabilityQuality final
    : public Acts::Experimental::IGbtsChainQuality {
 public:
  /// @param chain The fitted chain
  /// @return The quality, lower is better
  float quality(
      const Acts::Experimental::GbtsChainSummary& chain) const override;

  /// The chi2 cannot fall, the ndf grows by two per space point, and the
  /// cumulative distribution falls with it.
  /// @param chain The fitted part of the chain
  /// @param nMoreSpacePoints Most space points the chain can still take
  /// @return The bound
  std::optional<float> bound(const Acts::Experimental::GbtsChainSummary& chain,
                             std::uint32_t nMoreSpacePoints) const override;
};

}  // namespace ActsExamples
