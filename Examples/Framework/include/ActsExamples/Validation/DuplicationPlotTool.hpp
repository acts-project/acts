// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Utilities/Histogram.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsExamples/EventData/SimParticle.hpp"

#include <cstddef>
#include <map>
#include <memory>
#include <string>

namespace ActsExamples {

/// Tools to make duplication ratio (formerly called duplication rate) and
/// duplication number plots to show tracking duplication.
///
/// The duplication ratio is evaluated on truth-matched reco tracks. If there
/// is more than one track matched to the same truth particle, the reco track
/// with the highest matching probability is tagged as 'real' and the others are
/// 'duplicated'.
class DuplicationPlotTool {
 public:
  using AxisVariant = Acts::Experimental::AxisVariant;
  using BoostRegularAxis = Acts::Experimental::BoostRegularAxis;
  using Efficiency1 = Acts::Experimental::Efficiency1;
  using ProfileHistogram1 = Acts::Experimental::ProfileHistogram1;

  /// @brief The nested configuration struct
  struct Config {
    std::string label = "track";
    /// Truth-particle binning (used by nDuplicated-vs-truth profiles).
    std::map<std::string, AxisVariant> varBinning = {
        {"Eta", BoostRegularAxis(40, -4, 4, "truth #eta")},
        {"Phi", BoostRegularAxis(100, -3.15, 3.15, "truth #phi")},
        {"Pt", BoostRegularAxis(40, 0, 100, "truth p_{T} [GeV/c]")},
        {"Num", BoostRegularAxis(30, -0.5, 29.5, "N")}};
    /// Reconstructed-track binning (used by duplication-ratio plots).
    std::map<std::string, AxisVariant> recoVarBinning = {
        {"Eta", BoostRegularAxis(40, -4, 4, "reco #eta")},
        {"Phi", BoostRegularAxis(100, -3.15, 3.15, "reco #phi")},
        {"Pt", BoostRegularAxis(40, 0, 100, "reco p_{T} [GeV/c]")},
        {"Num", BoostRegularAxis(30, -0.5, 29.5, "N")}};
  };

  /// Constructor
  ///
  /// @param cfg Configuration struct
  /// @param lvl Message level declaration
  DuplicationPlotTool(const Config& cfg, Acts::Logging::Level lvl);

  /// @brief fill duplication ratio w.r.t. fitted track parameters
  ///
  /// @param gctx the geometry context of the parameters
  /// @param fittedParameters fitted track parameters of this track
  /// @param status the (truth-matched) reconstructed track is duplicated or not
  void fill(const Acts::GeometryContext& gctx,
            const Acts::BoundTrackParameters& fittedParameters, bool status);

  /// Use the canonical global-spherical interpretation.
  void fill(const Acts::BoundTrackParameters& fittedParameters, bool status) {
    fill(Acts::BoundParametrization::globalSpherical(), fittedParameters,
         status);
  }

  /// @brief fill number of duplicated tracks for a truth particle seed
  ///
  /// @param truthParticle the truth Particle
  /// @param nDuplicatedTracks the number of matched tracks
  void fill(const SimParticleState& truthParticle, std::size_t nMatchedTracks);

  /// @brief Accessors for histogram maps (const reference)
  const std::map<std::string, ProfileHistogram1>& profiles() const {
    return m_profiles;
  }
  const std::map<std::string, Efficiency1>& efficiencies() const {
    return m_efficiencies;
  }

 private:
  void fill(const Acts::BoundParametrization& parametrization,
            const Acts::BoundTrackParameters& fittedParameters, bool status);

  const Acts::Logger& logger() const { return *m_logger; }

  Config m_cfg;
  std::unique_ptr<const Acts::Logger> m_logger;

  std::map<std::string, ProfileHistogram1> m_profiles;
  std::map<std::string, Efficiency1> m_efficiencies;
};

}  // namespace ActsExamples
