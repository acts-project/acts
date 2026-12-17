// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsChainQuality.hpp"

namespace Acts::Experimental {

float GbtsScoreQuality::score(const GbtsChainSummary& chain) const {
  return static_cast<float>(chain.nSpacePoints - 1) * m_cfg.addHit -
         chain.chi2Transverse * m_cfg.weightTransverse -
         chain.chi2Longitudinal * m_cfg.weightLongitudinal;
}

float GbtsScoreQuality::quality(const GbtsChainSummary& chain) const {
  return -score(chain) / static_cast<float>(chain.nSpacePoints);
}

std::optional<float> GbtsScoreQuality::bound(
    const GbtsChainSummary& chain, const std::uint32_t nMoreSpacePoints) const {
  return -(score(chain) + static_cast<float>(nMoreSpacePoints) * m_cfg.addHit) /
         static_cast<float>(chain.nSpacePoints + nMoreSpacePoints);
}

}  // namespace Acts::Experimental
