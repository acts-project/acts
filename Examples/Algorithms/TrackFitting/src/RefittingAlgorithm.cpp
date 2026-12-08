// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/TrackFitting/RefittingAlgorithm.hpp"

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/EventData/MultiTrajectory.hpp"
#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/TrackProxy.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/Surfaces/PerigeeSurface.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Utilities/Result.hpp"
#include "ActsExamples/Framework/AlgorithmContext.hpp"
#include "ActsExamples/TrackFitting/RefittingCalibrator.hpp"
#include "ActsExamples/TrackFitting/TrackFitterFunction.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <system_error>
#include <utility>
#include <vector>

namespace ActsExamples {

RefittingAlgorithm::RefittingAlgorithm(
    Config config, std::unique_ptr<const Acts::Logger> logger)
    : IAlgorithm("RefittingAlgorithm", std::move(logger)),
      m_cfg(std::move(config)) {
  if (m_cfg.inputTracks.empty()) {
    throw std::invalid_argument("Missing input tracks collection");
  }
  if (m_cfg.outputTracks.empty()) {
    throw std::invalid_argument("Missing output tracks collection");
  }

  m_inputTracks.initialize(m_cfg.inputTracks);
  m_outputTracks.initialize(m_cfg.outputTracks);
}

ProcessCode RefittingAlgorithm::execute(const AlgorithmContext& ctx) const {
  const auto& inputTracks = m_inputTracks(ctx);

  auto trackContainer = std::make_shared<Acts::VectorTrackContainer>();
  auto trackStateContainer = std::make_shared<Acts::VectorMultiTrajectory>();
  TrackContainer tracks(trackContainer, trackStateContainer);

  std::shared_ptr<const Acts::Surface> perigeeSurface =
      Acts::Surface::makeShared<Acts::PerigeeSurface>(
          Acts::Vector3{0., 0., 0.});

  // The following code is only necessary if a beamspot constraint is in use but
  // unguarded for lifetime and simplicity reasons. The Core KF does not support
  // a beamspot constraint by itself but it can be achieved by injecting a fake
  // measurement on the perigee surface and processing it first in the fitter.
  // This can lead to problems if the beamspot constraint moves the initial
  // parameters too far and we start to miss following surfaces and
  // measurements. But in a refitting scenario with increased bounds and direct
  // navigation it *should* work OK.

  auto beamSpotVectorTrackStateContainer =
      std::make_shared<Acts::VectorMultiTrajectory>();
  auto beamSpotTrackState = beamSpotVectorTrackStateContainer->makeTrackState();

  const Acts::Vector2 beamSpotMeasValue{0., 0.};

  beamSpotTrackState.setReferenceSurface(perigeeSurface);

  if (m_cfg.beamSpotConstraint.has_value()) {
    ACTS_DEBUG("Using provided beam spot constraint matrix");
    beamSpotTrackState.allocateCalibrated(beamSpotMeasValue,
                                          m_cfg.beamSpotConstraint.value());
  } else {
    ACTS_DEBUG("No beam spot constraint provided, using zero matrix");
    beamSpotTrackState.allocateCalibrated(beamSpotMeasValue,
                                          Acts::SquareMatrix2::Zero());
  }

  beamSpotTrackState.setProjectorSubspaceIndices(
      std::array<std::uint8_t, 2>{Acts::eBoundLoc0, Acts::eBoundLoc1});

  Acts::SourceLink testSL{42};
  beamSpotTrackState.setUncalibratedSourceLink(std::move(testSL));

  auto beamSpotConstVectorTrackStateContainer =
      std::make_shared<Acts::ConstVectorMultiTrajectory>(
          std::move(*beamSpotVectorTrackStateContainer));

  auto beamSpotConstTrackState =
      beamSpotConstVectorTrackStateContainer->getTrackState(
          beamSpotTrackState.index());

  // Perform the fit for each input track
  std::vector<Acts::SourceLink> trackSourceLinks;
  std::vector<const Acts::Surface*> surfSequence;
  RefittingCalibrator calibrator;

  auto itrack = 0ul;
  for (const auto& track : inputTracks) {
    // Check if you are not in picking mode
    ++itrack;
    if (m_cfg.pickTrack > -1 &&
        static_cast<std::size_t>(m_cfg.pickTrack) != itrack - 1) {
      continue;
    }

    if (!track.hasReferenceSurface()) {
      ACTS_VERBOSE("Skip track " << itrack << ": missing ref surface");
      continue;
    }

    // Reusing the track parameters on the beam spot perigee is only valid if
    // the track is already expressed with respect to it.
    const auto& refSurface = track.referenceSurface();
    const bool useBeamSpotConstraint = m_cfg.beamSpotConstraint.has_value();
    if (useBeamSpotConstraint && *perigeeSurface != refSurface) {
      ACTS_ERROR("Track " << itrack
                          << " is not parametrized on the beam spot perigee "
                             "surface, cannot apply the beam spot constraint");
      return ProcessCode::ABORT;
    }

    // The fitter matches measurements by surface pointer, so with a beamspot
    // constraint the fit has to start on the very surface that carries it.
    const std::shared_ptr<const Acts::Surface> initialSurface =
        useBeamSpotConstraint ? perigeeSurface : refSurface.getSharedPtr();

    TrackFitterFunction::GeneralFitterOptions options{
        ctx.recoGeoContext,
        ctx.magFieldContext,
        ctx.calibContext,
        perigeeSurface.get(),
        Acts::PropagatorPlainOptions(ctx.recoGeoContext, ctx.magFieldContext),
        true};
    options.directNavigation = m_cfg.directNavigation;

    Acts::BoundTrackParameters initialParams(initialSurface, track.parameters(),
                                             track.covariance(),
                                             track.particleHypothesis());

    if (initialParams.covariance()) {
      for (auto i = 0ul; i < m_cfg.initialVarInflation.size(); ++i) {
        (*initialParams.covariance())(i, i) *= m_cfg.initialVarInflation.at(i);
      }
    }

    trackSourceLinks.clear();
    surfSequence.clear();

    for (auto state : track.trackStatesReversed()) {
      surfSequence.push_back(&state.referenceSurface());

      if (!state.hasCalibrated()) {
        continue;
      }

      auto sl = RefittingCalibrator::RefittingSourceLink{state};
      trackSourceLinks.push_back(Acts::SourceLink{sl});
    }

    if (surfSequence.empty()) {
      ACTS_DEBUG("Empty track " << itrack << " found.");
      continue;
    }

    if (useBeamSpotConstraint) {
      RefittingCalibrator::RefittingSourceLink beamSpotSL{
          beamSpotConstTrackState};
      trackSourceLinks.emplace_back(Acts::SourceLink{beamSpotSL});
    }

    std::ranges::reverse(surfSequence);

    ACTS_VERBOSE("Initial parameters: "
                 << initialParams.fourPosition(ctx.recoGeoContext).transpose()
                 << " -> "
                 << initialParams.direction(ctx.recoGeoContext).transpose());

    ACTS_DEBUG("Invoke fitter for track " << itrack);
    auto result = (*m_cfg.fit)(trackSourceLinks, initialParams, options,
                               calibrator, surfSequence, tracks);

    if (result.ok()) {
      // Get the fit output object
      const auto& refittedTrack = result.value();
      if (refittedTrack.hasReferenceSurface()) {
        ACTS_VERBOSE("Refitted parameters for track " << itrack);
        ACTS_VERBOSE("  " << track.parameters().transpose());
        ACTS_VERBOSE("Measurements: " << refittedTrack.nMeasurements());
        ACTS_VERBOSE("Outliers: " << refittedTrack.nOutliers());
      } else {
        ACTS_DEBUG("No refitted parameters for track " << itrack);
      }
    } else {
      ACTS_DEBUG("Fit failed for event "
                 << ctx.eventNumber << " track " << itrack << " with error: "
                 << result.error() << ", " << result.error().message());
    }
    ++itrack;
  }

  ACTS_DEBUG("Fitted tracks: " << trackContainer->size());

  if (logger().doPrint(Acts::Logging::DEBUG)) {
    std::stringstream ss;
    trackStateContainer->statistics().toStream(ss);
    ACTS_DEBUG(ss.str());
  }

  ConstTrackContainer constTracks{
      std::make_shared<Acts::ConstVectorTrackContainer>(
          std::move(*trackContainer)),
      std::make_shared<Acts::ConstVectorMultiTrajectory>(
          std::move(*trackStateContainer))};

  m_outputTracks(ctx, std::move(constTracks));
  return ProcessCode::SUCCESS;
}

}  // namespace ActsExamples
