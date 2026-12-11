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
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/Result.hpp"
#include "Acts/Vertexing/FsmwMode1dFinder.hpp"
#include "Acts/Vertexing/IVertexSeeder.hpp"
#include "Acts/Vertexing/ImpactPointEstimator.hpp"
#include "Acts/Vertexing/Vertex.hpp"
#include "Acts/Vertexing/VertexingOptions.hpp"

#include <unordered_map>

namespace Acts {

/// @class ZScanVertexFinder
///
/// @brief Implements a vertex finder based on the mode of z0 values:
/// 1. Determines the mode value of all input track z0 values
/// 2. If no seed reference is given, returns (0,0, z0_mode) as vertex position
/// 3. If a seed reference is given, takes the returned x, y and time from it.
///
/// @ref Config::useReferenceForImpactParameters controls whether the supplied
/// reference is also used to calculate track z positions and impact-parameter
/// weights. This is independent of fitting: this seed finder rejects a
/// @ref VertexingOptions::fitConstraint.
class ZScanVertexFinder final : public IVertexSeeder {
 public:
  /// Configuration struct
  struct Config {
    /// @brief Finder configuration
    ///
    /// @param ipEst ImpactPointEstimator
    explicit Config(const ImpactPointEstimator& ipEst) : ipEstimator(ipEst) {}

    /// Impact point estimator for vertex finding
    ImpactPointEstimator ipEstimator;

    /// Mode finder for 1D z-position determination
    FsmwMode1dFinder mode1dFinder;

    /// Use reference-relative track impact parameters when the reference has
    /// nonzero x variance. Applies to @ref ZScanVertexFinder::seed(), including calls from
    /// @ref AdaptiveMultiVertexFinder and @ref IterativeVertexFinder. Direct calls to
    /// @ref ZScanVertexFinder::find() use @ref VertexingOptions::useConstraintInFit
    /// when only the legacy constraint is supplied.
    bool useReferenceForImpactParameters = true;
    /// Flag to disable all weights, set all weights to 1
    bool disableAllWeights = false;
    /// Constraint cutoff parameter for vertex fitting
    float constraintcutoff = 9.;
    /// Constraint temperature parameter for annealing
    float constrainttemp = 1.;
    /// Flag to use log(pT) for track weighting
    bool useLogPt = true;
    /// Flag to use pT for track weighting
    bool usePt = false;
    /// Minimum pT threshold for track selection
    double minPt = 0.4 * UnitConstants::GeV;
    /// Exponent used for pT weighting when usePt is enabled
    double expPt = 1.;
    /// Minimum required weight for track inclusion
    double minWeight = 0.01;

    /// Function to extract parameters from InputTrack
    InputTrack::Extractor extractParameters;
  };

  /// State struct for fulfilling interface
  struct State {};

  /// @brief Constructor for user-defined InputTrack type
  ///
  /// @param cfg Configuration object
  /// @param logger Logging instance
  explicit ZScanVertexFinder(const Config& cfg,
                             std::unique_ptr<const Logger> logger =
                                 getDefaultLogger("ZScanVertexFinder",
                                                  Logging::INFO));

  /// @brief Function that determines single vertex,
  /// based on z0 values of input tracks,
  /// using a Half Sample Mode algorithm
  ///
  /// @param trackVector Input track collection
  /// @param options Seeding options
  /// @param state State for fulfilling correct interface
  ///
  /// @return Vector of vertices, filled with a single
  ///         vertex (for consistent interfaces)
  Result<std::vector<VertexSeed>> seed(
      const std::vector<InputTrack>& trackVector,
      const VertexSeedingOptions& options,
      IVertexFinder::State& state) const override;

  /// @brief Find a seed using the legacy per-call impact-parameter flag.
  /// @param tracks Input track collection.
  /// @param options Legacy vertexing options.
  /// @param state State created by makeState().
  /// @return Seed candidates represented as vertices, or a seeding error.
  /// @deprecated Call @ref seed() with @ref VertexSeedingOptions.
  [[deprecated(
      "Call seed() with VertexSeedingOptions. When migrating a legacy "
      "constraint, set useReferenceForImpactParameters to the old "
      "useConstraintInFit value")]]
  Result<std::vector<Vertex>> find(const std::vector<InputTrack>& tracks,
                                   const VertexingOptions& options,
                                   IVertexFinder::State& state) const override;

  IVertexFinder::State makeState(
      const Acts::MagneticFieldContext& /*mctx*/) const override {
    return IVertexFinder::State{State{}};
  }

  void setTracksToRemove(
      IVertexFinder::State& /*state*/,
      const std::vector<InputTrack>& /*removedTracks*/) const override {
    // Nothing to do here
  }

 private:
  Result<std::vector<VertexSeed>> seedImpl(
      const std::vector<InputTrack>& trackVector,
      const VertexSeedingOptions& options,
      bool useReferenceForImpactParameters) const;

  Config m_cfg;

  /// Logging instance
  std::unique_ptr<const Logger> m_logger;

  /// Private access to logging instance
  const Logger& logger() const { return *m_logger; }
};

}  // namespace Acts
