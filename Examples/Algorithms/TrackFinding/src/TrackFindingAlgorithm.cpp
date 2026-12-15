// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "ActsExamples/TrackFinding/TrackFindingAlgorithm.hpp"

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Direction.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/MultiTrajectory.hpp"
#include "Acts/EventData/ParticleHypothesis.hpp"
#include "Acts/EventData/ProxyAccessor.hpp"
#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/TrackContainer.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/Propagator/MaterialInteractor.hpp"
#include "Acts/Propagator/Navigator.hpp"
#include "Acts/Propagator/Propagation.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/SympyStepper.hpp"
#include "Acts/Surfaces/PerigeeSurface.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/TrackFinding/CkfTrackStateCreatorBase.hpp"
#include "Acts/TrackFinding/SeedDeduplicator.hpp"
#include "Acts/TrackFitting/BetheHeitlerApprox.hpp"
#include "Acts/TrackFitting/GainMatrixUpdater.hpp"
#include "Acts/TrackFitting/GsfMixtureReduction.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/TrackHelpers.hpp"
#include "ActsExamples/EventData/IndexSourceLink.hpp"
#include "ActsExamples/EventData/Measurement.hpp"
#include "ActsExamples/EventData/Seed.hpp"
#include "ActsExamples/EventData/SpacePoint.hpp"
#include "ActsExamples/EventData/Track.hpp"
#include "ActsExamples/Framework/AlgorithmContext.hpp"
#include "ActsExamples/Framework/ProcessCode.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <ostream>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>

namespace ActsExamples {

namespace {

/// Creates track states for the measurements on a surface, restricted to the
/// current seed when `stayOnSeed` is set.
class CustomTrackStateCreator final
    : public Acts::CkfTrackStateCreatorBase<TrackContainer> {
 public:
  using CkfTrackStateCreatorBase::CkfTrackStateCreatorBase;

  const MeasurementSubset* measurements = nullptr;

  /// Resolve the seed to measurement indices once, so the per measurement
  /// check does not have to walk space points and unpack source links.
  void setSeed(const std::optional<ConstSeedProxy>& seed) {
    m_seedIndices.clear();
    if (!seed.has_value()) {
      return;
    }
    for (const ConstSpacePointProxy sp : seed->spacePoints()) {
      for (const Acts::SourceLink& sl : sp.sourceLinks()) {
        m_seedIndices.push_back(sl.get<IndexSourceLink>().index());
      }
    }
  }

  auto measurementRange(const State& state) const {
    assert(measurements != nullptr);
    auto [begin, end] = measurements->orderedIndices().equal_range(
        state.surface().geometryId());
    return std::ranges::subrange(begin, end);
  }

  Acts::SourceLink sourceLink(const State& /*state*/,
                              const IndexSourceLink& measurement) const {
    return Acts::SourceLink{measurement};
  }

  std::span<const std::uint8_t> subspaceIndices(
      const State& /*state*/, const IndexSourceLink& measurement) const {
    return measurements->getMeasurement(measurement.index()).subspaceIndices();
  }

  ConstVariableBoundMeasurementProxy preCalibrate(
      const State& /*state*/, const IndexSourceLink& measurement) const {
    // note this has to be `getMeasurement`, which takes an index into the
    // underlying container, and not `at`, which takes a position in the subset
    return measurements->getMeasurement(measurement.index());
  }

  template <typename range_t>
  Acts::Result<Candidates<range_t>> selectMeasurements(const State& state,
                                                       range_t&& range) const {
    if (!m_seedIndices.empty()) {
      auto onSeed =
          range |
          std::views::filter([this](const IndexSourceLink& measurement) {
            return std::ranges::find(m_seedIndices, measurement.index()) !=
                   m_seedIndices.end();
          });
      // only restrict the surfaces which the seed has a measurement on
      if (!std::ranges::empty(onSeed)) {
        return CkfTrackStateCreatorBase::selectMeasurements(state, onSeed);
      }
    }
    return CkfTrackStateCreatorBase::selectMeasurements(state, range);
  }

 private:
  /// measurement indices of the current seed, at most a handful
  std::vector<Index> m_seedIndices;
};

/// Count the measured local position coordinates of a measurement.
Acts::SeedDeduplicator::Weight localPositionDimension(
    const MeasurementContainer::ConstVariableProxy& measurement) {
  Acts::SeedDeduplicator::Weight dimension = 0;
  for (const auto index : measurement.subspaceIndexVector()) {
    if (index == Acts::eBoundLoc0 || index == Acts::eBoundLoc1) {
      ++dimension;
    }
  }
  return dimension;
}

/// Collect the measurement keys of all space points of a seed.
void collectSeedKeys(
    const ConstSeedProxy& seed,
    std::vector<Acts::SeedDeduplicator::MeasurementKey>& measKeys) {
  measKeys.clear();
  for (const SpacePointIndex spIndex : seed.spacePointIndices()) {
    const ConstSpacePointProxy sp =
        seed.container().spacePointContainer().at(spIndex);
    for (const Acts::SourceLink& sourceLink : sp.sourceLinks()) {
      measKeys.push_back(sourceLink.get<IndexSourceLink>().index());
    }
  }
}

/// Collect the measurement keys of a track.
///
/// Outliers count as shared measurements. This is a choice: a seed
/// measurement that the track rejected as an outlier can still make the seed a
/// duplicate.
void collectTrackKeys(
    const TrackProxy& track,
    std::vector<Acts::SeedDeduplicator::MeasurementKey>& measKeys) {
  measKeys.clear();
  for (const auto& trackState : track.trackStatesReversed()) {
    if (!trackState.hasUncalibratedSourceLink()) {
      continue;
    }
    measKeys.push_back(
        trackState.getUncalibratedSourceLink().get<IndexSourceLink>().index());
  }
}

class BranchStopper {
 public:
  using BranchStopperResult =
      Acts::CombinatorialKalmanFilterBranchStopperResult;

  struct BranchState {
    std::size_t nPixelHoles = 0;
    std::size_t nStripHoles = 0;
    // holes and outliers behind the last measurement. they end the pass, and
    // the trimming removes them unless a measurement follows
    std::size_t nTrailingHoles = 0;
    std::size_t nTrailingOutliers = 0;
    std::size_t nTrailingPixelHoles = 0;
    std::size_t nTrailingStripHoles = 0;
  };

  static constexpr Acts::ProxyAccessor<BranchState> branchStateAccessor =
      Acts::ProxyAccessor<BranchState>(Acts::hashString("MyBranchState"));

  mutable std::atomic<std::size_t> m_nStoppedBranches{0};

  explicit BranchStopper(const TrackFindingAlgorithm::Config& config)
      : m_cfg(config) {}

  // the next pass extends the track at the start of the previous one, so the
  // holes and outliers behind its last measurement stay at the end, where the
  // trimming removes them
  void startNextPass(TrackContainer::TrackProxy track) const {
    if (!m_cfg.trimTracks) {
      return;
    }
    auto& branchState = branchStateAccessor(track);
    track.nHoles() -= branchState.nTrailingHoles;
    track.nOutliers() -= branchState.nTrailingOutliers;
    branchState.nPixelHoles -= branchState.nTrailingPixelHoles;
    branchState.nStripHoles -= branchState.nTrailingStripHoles;
    branchState = BranchState{.nPixelHoles = branchState.nPixelHoles,
                              .nStripHoles = branchState.nStripHoles};
  }

  BranchStopperResult operator()(
      const TrackContainer::TrackProxy& track,
      const TrackContainer::TrackStateProxy& trackState) const {
    if (!m_cfg.trackSelectorCfg.has_value()) {
      return BranchStopperResult::Continue;
    }

    const Acts::TrackSelector::Config* singleConfig = std::visit(
        [&](const auto& config) -> const Acts::TrackSelector::Config* {
          using T = std::decay_t<decltype(config)>;
          if constexpr (std::is_same_v<T, Acts::TrackSelector::Config>) {
            return &config;
          } else if constexpr (std::is_same_v<
                                   T, Acts::TrackSelector::EtaBinnedConfig>) {
            double theta = trackState.parameters()[Acts::eBoundDir1];
            double eta = Acts::AngleHelpers::etaFromTheta(theta);
            return config.hasCuts(eta) ? &config.getCuts(eta) : nullptr;
          }
        },
        *m_cfg.trackSelectorCfg);

    if (singleConfig == nullptr) {
      ++m_nStoppedBranches;
      return BranchStopperResult::StopAndDrop;
    }

    auto& branchState = branchStateAccessor(track);
    const auto flags = trackState.typeFlags();
    if (flags.isHole() || flags.isOutlier()) {
      if (flags.isHole()) {
        ++branchState.nTrailingHoles;
      } else {
        ++branchState.nTrailingOutliers;
      }
      // count both holes and outliers as holes for pixel/strip counts
      auto volumeId = trackState.referenceSurface().geometryId().volume();
      if (Acts::rangeContainsValue(m_cfg.pixelVolumeIds, volumeId)) {
        ++branchState.nPixelHoles;
        ++branchState.nTrailingPixelHoles;
      } else if (Acts::rangeContainsValue(m_cfg.stripVolumeIds, volumeId)) {
        ++branchState.nStripHoles;
        ++branchState.nTrailingStripHoles;
      }
    } else if (flags.isMeasurement()) {
      branchState.nTrailingHoles = 0;
      branchState.nTrailingOutliers = 0;
      branchState.nTrailingPixelHoles = 0;
      branchState.nTrailingStripHoles = 0;
    }

    const bool tooManyHolesPS = branchState.nPixelHoles > m_cfg.maxPixelHoles ||
                                branchState.nStripHoles > m_cfg.maxStripHoles;

    bool enoughMeasurements =
        track.nMeasurements() >= singleConfig->minMeasurements;
    bool tooManyHoles =
        track.nHoles() > singleConfig->maxHoles || tooManyHolesPS;
    bool tooManyOutliers = track.nOutliers() > singleConfig->maxOutliers;
    bool tooManyHolesAndOutliers = (track.nHoles() + track.nOutliers()) >
                                   singleConfig->maxHolesAndOutliers;

    if (tooManyHoles || tooManyOutliers || tooManyHolesAndOutliers) {
      ++m_nStoppedBranches;
      return enoughMeasurements ? BranchStopperResult::StopAndKeep
                                : BranchStopperResult::StopAndDrop;
    }

    return BranchStopperResult::Continue;
  }

 private:
  const TrackFindingAlgorithm::Config& m_cfg;
};

}  // namespace

TrackFindingAlgorithm::TrackFindingAlgorithm(
    Config config, std::unique_ptr<const Acts::Logger> logger)
    : IAlgorithm("TrackFindingAlgorithm", std::move(logger)),
      m_cfg(std::move(config)) {
  if (m_cfg.inputMeasurements.empty()) {
    throw std::invalid_argument("Missing measurements input collection");
  }
  if (m_cfg.outputTracks.empty()) {
    throw std::invalid_argument("Missing tracks output collection");
  }

  if (m_cfg.inputInitialTrackParameters.empty()) {
    if (m_cfg.inputSeeds.empty()) {
      throw std::invalid_argument(
          "Missing initial track parameters or seeds input collection");
    }
    SeedParamsEstimator::Config estimatorCfg = m_cfg.seedParamsEstimation;
    if (estimatorCfg.trackingGeometry == nullptr) {
      estimatorCfg.trackingGeometry = m_cfg.trackingGeometry;
    }
    if (estimatorCfg.magneticField == nullptr) {
      estimatorCfg.magneticField = m_cfg.magneticField;
    }
    m_seedParamsEstimator.emplace(estimatorCfg,
                                  this->logger().cloneWithSuffix("Estimator"));
  }

  if (m_cfg.seedDeduplication && m_cfg.inputSeeds.empty()) {
    throw std::invalid_argument(
        "Missing seeds input collection. This is "
        "required for seed deduplication.");
  }
  if (m_cfg.stayOnSeed && m_cfg.inputSeeds.empty()) {
    throw std::invalid_argument(
        "Missing seeds input collection. This is "
        "required for staying on seed.");
  }
  const bool directionFromSeed = std::isfinite(m_cfg.reverseSearchMinR) ||
                                 std::isfinite(m_cfg.reverseSearchMinAbsZ) ||
                                 std::isfinite(m_cfg.inwardOnlyMinR) ||
                                 std::isfinite(m_cfg.inwardOnlyMinAbsZ);
  if (directionFromSeed && m_cfg.inputSeeds.empty()) {
    throw std::invalid_argument(
        "Missing seeds input collection. This is "
        "required for the search direction per seed.");
  }

  Acts::TrackletJoiner::Config joinerConfig;
  joinerConfig.smoothSecond = m_cfg.twoWaySmoothing;
  joinerConfig.conditionFirst = m_cfg.twoWaySmoothing;
  m_trackletJoiner = Acts::TrackletJoiner(
      joinerConfig, this->logger().clone("TrackletJoiner"));

  if (m_cfg.trackSelectorCfg.has_value()) {
    m_trackSelector = std::visit(
        [](const auto& cfg) -> std::optional<Acts::TrackSelector> {
          return Acts::TrackSelector(cfg);
        },
        m_cfg.trackSelectorCfg.value());
  }

  m_inputMeasurements.initialize(m_cfg.inputMeasurements);
  m_inputInitialTrackParameters.maybeInitialize(
      m_cfg.inputInitialTrackParameters);
  m_inputSeeds.maybeInitialize(m_cfg.inputSeeds);
  m_outputTracks.initialize(m_cfg.outputTracks);
}

ProcessCode TrackFindingAlgorithm::execute(const AlgorithmContext& ctx) const {
  // Read input data
  const auto& measurements = m_inputMeasurements(ctx);
  if (!haveSameSubspacePerSurface(measurements.container(),
                                  measurements.orderedIndices())) {
    ACTS_ERROR("Measurements on the same surface have different subspaces");
    return ProcessCode::ABORT;
  }
  const TrackParametersContainer* initialParameters = nullptr;
  const SeedContainer* seeds = nullptr;

  if (m_inputInitialTrackParameters.isInitialized()) {
    initialParameters = &m_inputInitialTrackParameters(ctx);
  }
  if (m_inputSeeds.isInitialized()) {
    seeds = &m_inputSeeds(ctx);

    if (initialParameters != nullptr &&
        initialParameters->size() != seeds->size()) {
      ACTS_ERROR("Number of initial parameters and seeds do not match. "
                 << initialParameters->size() << " != " << seeds->size());
      return ProcessCode::ABORT;
    }
  }
  const std::size_t nSeeds =
      initialParameters != nullptr ? initialParameters->size() : seeds->size();

  std::optional<SeedParamsEstimator::Cache> estimatorCache;
  if (m_seedParamsEstimator.has_value()) {
    estimatorCache = m_seedParamsEstimator->makeCache(ctx.magFieldContext);
  }

  // Construct a perigee surface as the target surface
  auto pSurface = Acts::Surface::makeShared<Acts::PerigeeSurface>(
      Acts::Vector3{0., 0., 0.});

  Acts::GainMatrixUpdater kfUpdater(m_cfg.useJosephFormulation);

  using Extensions = Acts::CombinatorialKalmanFilterExtensions<TrackContainer>;

  BranchStopper branchStopper(m_cfg);

  CustomTrackStateCreator trackStateCreator(m_cfg.trackStateCreatorCfg);
  trackStateCreator.measurements = &measurements;

  Extensions extensions;
  extensions.updater.connect<&Acts::GainMatrixUpdater::operator()<
      typename TrackContainer::TrackStateContainerBackend>>(&kfUpdater);
  extensions.branchStopper.connect<&BranchStopper::operator()>(&branchStopper);
  trackStateCreator.connect(extensions.createTrackStates);
  extensions.mixtureReducer.connect<&Acts::reduceMixtureWithKLDistance>();

  const auto betheHeitlerApprox =
      std::make_shared<Acts::PolynomialBetheHeitlerApprox>(
          Acts::makeDefaultBetheHeitlerApprox());

  auto makeOptions = [&](Acts::Direction direction, bool toPerigee,
                         bool secondPass) {
    Acts::PropagatorPlainOptions propOptions(ctx.recoGeoContext,
                                             ctx.magFieldContext);
    propOptions.maxSteps = m_cfg.maxSteps;
    propOptions.direction = direction;
    propOptions.constrainToVolumeIds = m_cfg.constrainToVolumeIds;
    propOptions.endOfWorldVolumeIds = m_cfg.endOfWorldVolumeIds;

    TrackFinderOptions options(ctx.recoGeoContext, ctx.magFieldContext,
                               ctx.calibContext, extensions, propOptions);
    // an inward pass ends at the perigee, or it would cross the beam line
    options.targetSurface = toPerigee ? pSurface.get() : nullptr;
    options.skipPrePropagationUpdate = secondPass;
    options.recordMaterialStates = m_cfg.recordMaterialStates;
    options.betheHeitlerApprox = betheHeitlerApprox;
    return options;
  };

  const TrackFinderOptions outwardFirstOptions =
      makeOptions(Acts::Direction::Forward(), false, false);
  const TrackFinderOptions inwardSecondOptions =
      makeOptions(Acts::Direction::Backward(), true, true);
  const TrackFinderOptions inwardFirstOptions =
      makeOptions(Acts::Direction::Backward(), true, false);
  const TrackFinderOptions outwardSecondOptions =
      makeOptions(Acts::Direction::Forward(), false, true);

  using Extrapolator = Acts::Propagator<Acts::SympyStepper, Acts::Navigator>;
  using ExtrapolatorOptions = Extrapolator::template Options<>;

  Extrapolator extrapolator(
      Acts::SympyStepper(m_cfg.magneticField),
      Acts::Navigator({m_cfg.trackingGeometry},
                      logger().cloneWithSuffix("Navigator")),
      logger().cloneWithSuffix("Propagator"));

  ExtrapolatorOptions extrapolationOptions(ctx.recoGeoContext,
                                           ctx.magFieldContext);
  extrapolationOptions.constrainToVolumeIds = m_cfg.constrainToVolumeIds;
  extrapolationOptions.endOfWorldVolumeIds = m_cfg.endOfWorldVolumeIds;

  // Extrapolate to the perigee with the material interaction after every step
  auto extrapolateToPerigee = [&](auto& track) {
    auto interactMaterial =
        [material = Acts::MaterialInteractor::State{}](
            auto& propagation) mutable -> Acts::Result<void> {
      return Acts::MaterialInteractor{}.act(
          propagation.state(), propagation.stepper(), propagation.navigator(),
          material, propagation.logger());
    };
    return Acts::extrapolateTrackToReferenceSurface(
        track, *pSurface, extrapolator, extrapolationOptions, interactMaterial,
        m_cfg.extrapolationStrategy, logger());
  };

  // Perform the track finding for all initial parameters
  ACTS_DEBUG("Invoke track finding with " << nSeeds << " seeds.");

  auto trackContainer = std::make_shared<Acts::VectorTrackContainer>();
  auto trackStateContainer = std::make_shared<Acts::VectorMultiTrajectory>();

  auto trackContainerTemp = std::make_shared<Acts::VectorTrackContainer>();
  auto trackStateContainerTemp =
      std::make_shared<Acts::VectorMultiTrajectory>();

  TrackContainer tracks(trackContainer, trackStateContainer);
  TrackContainer tracksTemp(trackContainerTemp, trackStateContainerTemp);

  // Note that not all backends support PODs as column types
  tracks.addColumn<BranchStopper::BranchState>("MyBranchState");
  tracksTemp.addColumn<BranchStopper::BranchState>("MyBranchState");

  tracks.addColumn<unsigned int>("trackGroup");
  tracksTemp.addColumn<unsigned int>("trackGroup");
  Acts::ProxyAccessor<unsigned int> seedNumber("trackGroup");

  unsigned int nSeed = 0;

  Acts::SeedDeduplicator seedDeduplicator(m_cfg.seedDeduplicatorCfg);
  if (m_cfg.seedDeduplication) {
    // the keys are source link indices, which index the full container also
    // for a subset
    const MeasurementContainer& allMeasurements = measurements.container();
    seedDeduplicator.reset(allMeasurements.size());
    // a pixel and a strip space point both count 2
    for (Index i = 0; i < allMeasurements.size(); ++i) {
      seedDeduplicator.setWeight(i,
                                 localPositionDimension(allMeasurements.at(i)));
    }
  }
  std::vector<Acts::SeedDeduplicator::MeasurementKey> measKeys;

  auto addTrack = [&](const TrackProxy& track) {
    ++m_nFoundTracks;

    // trim the track if requested
    if (m_cfg.trimTracks) {
      Acts::trimTrack(track, true, true, true, true);
    }
    Acts::calculateTrackQuantities(track);

    if (m_trackSelector.has_value() && !m_trackSelector->isValidTrack(track)) {
      return;
    }

    if (m_cfg.seedDeduplication) {
      collectTrackKeys(track, measKeys);
      seedDeduplicator.addTrack(measKeys);
    }

    ++m_nSelectedTracks;

    auto destProxy = tracks.makeTrack();
    // make sure we copy track states!
    destProxy.copyFrom(track);
  };

  for (std::size_t iSeed = 0; iSeed < nSeeds; ++iSeed) {
    m_nTotalSeeds++;

    bool reverse = m_cfg.reverseSearch;
    bool inwardOnly = false;

    if (seeds != nullptr) {
      const ConstSeedProxy seed = seeds->at(iSeed);

      // the outer end of the seed tells how much of the detector is left
      const ConstSpacePointProxy lastSp =
          seeds->spacePointContainer().at(seed.spacePointIndices().back());
      const double lastR = std::hypot(lastSp.x(), lastSp.y());
      const double lastAbsZ = std::abs(lastSp.z());
      if (lastR > m_cfg.inwardOnlyMinR || lastAbsZ > m_cfg.inwardOnlyMinAbsZ) {
        reverse = true;
        inwardOnly = true;
      } else if (lastR > m_cfg.reverseSearchMinR ||
                 lastAbsZ > m_cfg.reverseSearchMinAbsZ) {
        reverse = true;
      }

      if (m_cfg.seedDeduplication) {
        // skip the seed if one accepted track holds enough of its
        // measurements
        collectSeedKeys(seed, measKeys);
        if (seedDeduplicator.isDuplicate(measKeys)) {
          m_nDeduplicatedSeeds++;
          ACTS_VERBOSE("Skipping seed " << iSeed << " due to deduplication.");
          continue;
        }
      }

      if (m_cfg.stayOnSeed) {
        trackStateCreator.setSeed(seed);
      }
    }

    // Clear trackContainerTemp and trackStateContainerTemp
    tracksTemp.clear();

    const bool twoWay = m_cfg.twoWay && !inwardOnly;
    if (reverse) {
      ++m_nReverseSeeds;
    }
    if (inwardOnly) {
      ++m_nInwardOnlySeeds;
    }

    const TrackFinderOptions& firstOptions =
        reverse ? inwardFirstOptions : outwardFirstOptions;
    const TrackFinderOptions& secondOptions =
        reverse ? outwardSecondOptions : inwardSecondOptions;

    // the estimate lies on the space point the first pass starts from
    std::optional<TrackParameters> estimatedParameters;
    if (initialParameters == nullptr) {
      auto estimate = m_seedParamsEstimator->estimate(
          ctx.recoGeoContext, ctx.magFieldContext, *estimatorCache,
          seeds->at(iSeed), m_seedParamsEstimator->config().particleHypothesis,
          nullptr,
          reverse ? SeedParamsEstimator::Anchor::Last
                  : SeedParamsEstimator::Anchor::First);
      if (!estimate.ok()) {
        m_nFailedEstimates++;
        ACTS_DEBUG("No parameter estimate for seed " << iSeed);
        continue;
      }
      estimatedParameters = *estimate;
    }
    const Acts::BoundTrackParameters& firstInitialParameters =
        initialParameters != nullptr ? initialParameters->at(iSeed)
                                     : *estimatedParameters;
    ACTS_VERBOSE("Processing seed " << iSeed << " with initial parameters "
                                    << firstInitialParameters);

    const bool useBrem = m_cfg.findTracksBrem != nullptr &&
                         firstInitialParameters.particleHypothesis() ==
                             Acts::ParticleHypothesis::electron();
    const TrackFinderFunction& findTracks =
        useBrem ? *m_cfg.findTracksBrem : *m_cfg.findTracks;

    auto firstRootBranch = tracksTemp.makeTrack();
    auto firstResult = findTracks(firstInitialParameters, firstOptions,
                                  tracksTemp, firstRootBranch);
    nSeed++;

    if (!firstResult.ok()) {
      m_nFailedSeeds++;
      ACTS_WARNING("Track finding failed for seed " << iSeed << " with error"
                                                    << firstResult.error());
      continue;
    }

    auto& firstTracksForSeed = firstResult.value();
    for (auto& firstTrack : firstTracksForSeed) {
      // TODO a copy of the track should not be necessary but is the safest way
      //      with the current EDM
      // TODO a lightweight copy without copying all the track state components
      //      might be a solution
      auto trackCandidate = tracksTemp.makeTrack();
      trackCandidate.copyFrom(firstTrack);

      Acts::Result<void> firstSmoothingResult{
          Acts::smoothTrack(ctx.recoGeoContext, trackCandidate, logger())};
      if (!firstSmoothingResult.ok()) {
        m_nFailedSmoothing++;
        ACTS_ERROR("First smoothing for seed "
                   << iSeed << " and track " << firstTrack.index()
                   << " failed with error " << firstSmoothingResult.error());
        continue;
      }

      // number of second tracks found
      std::size_t nSecond = 0;
      bool joinedInPlace = false;

      // Set the seed number, this number decrease by 1 since the seed number
      // has already been updated
      seedNumber(trackCandidate) = nSeed - 1;

      if (twoWay) {
        std::optional<Acts::VectorMultiTrajectory::TrackStateProxy>
            firstMeasurementOpt;
        for (auto trackState : trackCandidate.trackStatesReversed()) {
          // We are excluding non measurement states and outlier here. Those can
          // decrease resolution because only the smoothing corrected the very
          // first prediction as filtering is not possible.
          if (trackState.typeFlags().isMeasurement()) {
            firstMeasurementOpt = trackState;
          }
        }

        if (firstMeasurementOpt.has_value()) {
          TrackContainer::TrackStateProxy firstMeasurement{
              firstMeasurementOpt.value()};
          TrackContainer::ConstTrackStateProxy firstMeasurementConst{
              firstMeasurement};

          Acts::BoundTrackParameters secondInitialParameters =
              trackCandidate.createParametersFromState(firstMeasurementConst);

          if (!secondInitialParameters.referenceSurface().insideBounds(
                  secondInitialParameters.localPosition())) {
            m_nSkippedSecondPass++;
            ACTS_DEBUG(
                "Smoothing of first pass fit produced out-of-bounds parameters "
                "relative to the surface. Skipping second pass.");
            continue;
          }

          auto secondRootBranch = tracksTemp.makeTrack();
          secondRootBranch.copyFromWithoutStates(trackCandidate);
          branchStopper.startNextPass(secondRootBranch);
          // the perigee of an inward first pass holds the first pass only
          if (reverse) {
            secondRootBranch.setReferenceSurface(nullptr);
          }
          auto secondResult = findTracks(secondInitialParameters, secondOptions,
                                         tracksTemp, secondRootBranch);

          if (!secondResult.ok()) {
            ACTS_WARNING("Second track finding failed for seed "
                         << iSeed << " with error" << secondResult.error());
          } else {
            auto& secondTracksForSeed = secondResult.value();
            for (std::size_t iSecond = 0; iSecond < secondTracksForSeed.size();
                 ++iSecond) {
              auto& secondTrack = secondTracksForSeed[iSecond];
              const bool lastSecond =
                  (iSecond + 1 == secondTracksForSeed.size());

              // join copies while more second tracks follow, the last one in
              // place. the second track is always copied, because its states
              // may be shared with sibling branches and the join reverses them
              Acts::Result<TrackContainer::TrackProxy> joinResult =
                  [&]() -> Acts::Result<TrackContainer::TrackProxy> {
                if (!lastSecond) {
                  return m_trackletJoiner.joinCopy(
                      ctx.recoGeoContext, tracksTemp, trackCandidate,
                      firstMeasurementConst, secondTrack);
                }
                auto secondTrackCopy = tracksTemp.makeTrack();
                secondTrackCopy.copyFrom(secondTrack);
                joinedInPlace = true;
                auto res = m_trackletJoiner.joinInPlace(
                    ctx.recoGeoContext, trackCandidate, firstMeasurement,
                    secondTrackCopy);
                if (!res.ok()) {
                  return res.error();
                }
                return trackCandidate;
              }();
              if (!joinResult.ok()) {
                m_nFailedSmoothing++;
                ACTS_ERROR("Joining the second pass for seed "
                           << iSeed << " and track " << secondTrack.index()
                           << " failed with error "
                           << joinResult.error().message());
                continue;
              }
              auto joinedTrack = joinResult.value();

              // the joined chain starts at the start of the first pass, so
              // put the innermost state first as in the forward search
              if (reverse) {
                joinedTrack.reverseTrackStates(true);
              }

              // an inward second pass extrapolated to the perigee unless it
              // failed
              if (!joinedTrack.hasReferenceSurface()) {
                auto secondExtrapolationResult =
                    extrapolateToPerigee(joinedTrack);
                if (!secondExtrapolationResult.ok()) {
                  m_nFailedExtrapolation++;
                  ACTS_ERROR("Second extrapolation for seed "
                             << iSeed << " and track " << secondTrack.index()
                             << " failed with error "
                             << secondExtrapolationResult.error());
                  continue;
                }
              }

              addTrack(joinedTrack);

              ++nSecond;
            }
          }
        }
      }

      // if no second track was found, we will use only the first track
      if (nSecond == 0) {
        // A failed in-place join or subsequent extrapolation may have changed
        // the states. Rebuild the first pass before using it as a fallback.
        if (joinedInPlace) {
          trackCandidate.copyFrom(firstTrack);
          auto res =
              Acts::smoothTrack(ctx.recoGeoContext, trackCandidate, logger());
          if (!res.ok()) {
            m_nFailedSmoothing++;
            ACTS_ERROR("Restoring the first pass for seed "
                       << iSeed << " failed with error " << res.error());
            continue;
          }
        }
        // restore the track to the original state
        auto tipIndex = trackCandidate.tipIndex();
        auto stemIndex = trackCandidate.stemIndex();
        trackCandidate.copyFromWithoutStates(firstTrack);
        trackCandidate.tipIndex() = tipIndex;
        trackCandidate.stemIndex() = stemIndex;

        if (reverse) {
          trackCandidate.reverseTrackStates(true);
        }

        // an inward first pass that reached the perigee holds every
        // measurement there
        if (!trackCandidate.hasReferenceSurface()) {
          auto firstExtrapolationResult = extrapolateToPerigee(trackCandidate);
          if (!firstExtrapolationResult.ok()) {
            m_nFailedExtrapolation++;
            ACTS_ERROR("Extrapolation for seed "
                       << iSeed << " and track " << firstTrack.index()
                       << " failed with error "
                       << firstExtrapolationResult.error());
            continue;
          }
        }

        addTrack(trackCandidate);
      }
    }
  }

  // Compute shared hits from all the reconstructed tracks
  if (m_cfg.computeSharedHits) {
    computeSharedHits(tracks, measurements);
  }

  ACTS_DEBUG("Finalized track finding with " << tracks.size()
                                             << " track candidates.");

  m_nStoppedBranches += branchStopper.m_nStoppedBranches;

  // only printed at debug level in finalize
  if (logger().doPrint(Acts::Logging::DEBUG)) {
    m_memoryStatistics.local().hist +=
        tracks.trackStateContainer().statistics().hist;
  }

  auto constTrackStateContainer =
      std::make_shared<Acts::ConstVectorMultiTrajectory>(
          std::move(*trackStateContainer));

  auto constTrackContainer = std::make_shared<Acts::ConstVectorTrackContainer>(
      std::move(*trackContainer));

  ConstTrackContainer constTracks{constTrackContainer,
                                  constTrackStateContainer};

  m_outputTracks(ctx, std::move(constTracks));
  return ProcessCode::SUCCESS;
}

ProcessCode TrackFindingAlgorithm::finalize() {
  ACTS_INFO("TrackFindingAlgorithm statistics:");
  ACTS_INFO("- total seeds: " << m_nTotalSeeds);
  ACTS_INFO("- deduplicated seeds: " << m_nDeduplicatedSeeds);
  ACTS_INFO("- failed seeds: " << m_nFailedSeeds);
  ACTS_INFO("- failed parameter estimates: " << m_nFailedEstimates);
  ACTS_INFO("- failed smoothing: " << m_nFailedSmoothing);
  ACTS_INFO("- failed extrapolation: " << m_nFailedExtrapolation);
  ACTS_INFO("- failure ratio seeds: " << static_cast<double>(m_nFailedSeeds) /
                                             m_nTotalSeeds);
  ACTS_INFO("- found tracks: " << m_nFoundTracks);
  ACTS_INFO("- selected tracks: " << m_nSelectedTracks);
  ACTS_INFO("- stopped branches: " << m_nStoppedBranches);
  ACTS_INFO("- skipped second pass: " << m_nSkippedSecondPass);
  ACTS_INFO("- reverse search seeds: " << m_nReverseSeeds);
  ACTS_INFO("- inward only seeds: " << m_nInwardOnlySeeds);

  auto memoryStatistics =
      m_memoryStatistics.combine([](const auto& a, const auto& b) {
        Acts::VectorMultiTrajectory::Statistics c;
        c.hist = a.hist + b.hist;
        return c;
      });
  std::stringstream ss;
  memoryStatistics.toStream(ss);
  ACTS_DEBUG("Track State memory statistics (averaged):\n" << ss.str());
  return ProcessCode::SUCCESS;
}

// TODO this is somewhat duplicated in AmbiguityResolutionAlgorithm.cpp
// TODO we should make a common implementation in the core at some point
void TrackFindingAlgorithm::computeSharedHits(
    TrackContainer& tracks, const MeasurementSubset& measurements) const {
  // Compute shared hits from all the reconstructed tracks
  // Compute nSharedhits and Update ckf results
  // hit index -> list of multi traj indexes [traj, meas]

  std::vector<std::size_t> firstTrackOnTheHit(
      measurements.container().size(), std::numeric_limits<std::size_t>::max());
  std::vector<std::size_t> firstStateOnTheHit(
      measurements.container().size(), std::numeric_limits<std::size_t>::max());

  for (auto track : tracks) {
    for (auto state : track.trackStatesReversed()) {
      if (!state.typeFlags().isMeasurement()) {
        continue;
      }

      std::size_t hitIndex = state.getUncalibratedSourceLink()
                                 .template get<IndexSourceLink>()
                                 .index();

      // Check if hit not already used
      if (firstTrackOnTheHit.at(hitIndex) ==
          std::numeric_limits<std::size_t>::max()) {
        firstTrackOnTheHit.at(hitIndex) = track.index();
        firstStateOnTheHit.at(hitIndex) = state.index();
        continue;
      }

      // if already used, control if first track state has been marked
      // as shared
      std::size_t indexFirstTrack = firstTrackOnTheHit.at(hitIndex);
      std::size_t indexFirstState = firstStateOnTheHit.at(hitIndex);

      auto firstState = tracks.getTrack(indexFirstTrack)
                            .container()
                            .trackStateContainer()
                            .getTrackState(indexFirstState);
      firstState.typeFlags().setIsSharedHit();

      // Decorate this track state
      state.typeFlags().setIsSharedHit();
    }
  }
}

}  // namespace ActsExamples
