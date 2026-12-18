// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include <concepts>
#include <cstdint>

namespace Acts::Experimental {

/// A chain of the GBTS edge graph as the tracking filter has fitted it, from
/// the outer node of its head edge to its innermost node, which its quality is
/// computed from.
struct GbtsChainSummary {
  /// Number of space points of the chain
  std::uint32_t nSpacePoints{};
  /// Degrees of freedom of the fit
  int ndf{};
  /// Sum of the transverse chi2 over the chain
  float chi2Transverse{};
  /// Sum of the longitudinal chi2 over the chain
  float chi2Longitudinal{};
};

/// Quality of a GBTS chain, which picks the best chain of every head edge and
/// orders the seeds for the clone removal: `quality(chain)`, the lower, the
/// better.
template <typename quality_t>
concept GbtsChainQualityConcept =
    requires(const quality_t& quality, const GbtsChainSummary& chain) {
      { quality.quality(chain) } -> std::convertible_to<float>;
    };

/// A chain quality with a bound: `bound(chain, nMoreSpacePoints)` is the best
/// quality a chain can still reach with at most that many further space
/// points, never worse than that of any such completion. It lets the chain
/// search skip the edges that cannot beat the best chain found; the chain may
/// still be shorter than a seed. Without it every chain is tried.
template <typename quality_t>
concept GbtsBoundedChainQualityConcept =
    GbtsChainQualityConcept<quality_t> &&
    requires(const quality_t& quality, const GbtsChainSummary& chain,
             std::uint32_t nMoreSpacePoints) {
      { quality.bound(chain, nMoreSpacePoints) } -> std::convertible_to<float>;
    };

/// The default quality: the score per space point, negated. The score is
/// `addHit` per space point but the outermost minus the weighted chi2s.
class GbtsScoreQuality final {
 public:
  /// Configuration of the score.
  struct Config {
    /// Weight of the transverse chi2 in the score.
    float weightTransverse = 0.5;
    /// Weight of the longitudinal chi2 in the score.
    float weightLongitudinal = 0.5;
    /// Score a hit adds to a path before its weighted chi2 is subtracted.
    float addHit = 14.0;
  };

  /// The score with its default configuration
  GbtsScoreQuality() = default;

  /// @param config Configuration of the score
  explicit GbtsScoreQuality(const Config& config) : m_cfg(config) {}

  /// @param chain The fitted chain
  /// @return The quality, lower is better
  float quality(const GbtsChainSummary& chain) const {
    return -score(chain) / static_cast<float>(chain.nSpacePoints);
  }

  /// A hit adds at most `addHit` to the score, so the longest completion is
  /// the best: the score per point stays under `addHit`.
  /// @param chain The fitted part of the chain
  /// @param nMoreSpacePoints Most space points the chain can still take
  /// @return The bound
  float bound(const GbtsChainSummary& chain,
              std::uint32_t nMoreSpacePoints) const {
    return -(score(chain) +
             static_cast<float>(nMoreSpacePoints) * m_cfg.addHit) /
           static_cast<float>(chain.nSpacePoints + nMoreSpacePoints);
  }

  /// @return Configuration of the score
  const Config& config() const { return m_cfg; }

 private:
  /// @param chain The fitted chain
  /// @return The score of the chain
  float score(const GbtsChainSummary& chain) const {
    return static_cast<float>(chain.nSpacePoints - 1) * m_cfg.addHit -
           chain.chi2Transverse * m_cfg.weightTransverse -
           chain.chi2Longitudinal * m_cfg.weightLongitudinal;
  }

  Config m_cfg;
};

}  // namespace Acts::Experimental
