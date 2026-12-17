// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/MultiTrajectory.hpp"
#include "Acts/EventData/TrackContainer.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/EventData/detail/CorrectedTransformationFreeToBound.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/Propagator/AdaptiveStepTolerance.hpp"
#include "Acts/Propagator/AtlasStepper.hpp"
#include "Acts/Propagator/DirectNavigator.hpp"
#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/Navigator.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/StepperStatistics.hpp"
#include "Acts/Propagator/SympyStepper.hpp"
#include "Acts/TrackFitting/GainMatrixUpdater.hpp"
#include "Acts/TrackFitting/KalmanFitter.hpp"
#include "Acts/TrackFitting/MbfSmoother.hpp"
#include "Acts/Utilities/Delegate.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsExamples/EventData/IndexSourceLink.hpp"
#include "ActsExamples/EventData/MeasurementCalibration.hpp"
#include "ActsExamples/EventData/Track.hpp"
#include "ActsExamples/TrackFitting/RefittingCalibrator.hpp"
#include "ActsExamples/TrackFitting/TrackFitterFunction.hpp"

#include <cmath>
#include <functional>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using TrackContainer =
    Acts::TrackContainer<Acts::VectorTrackContainer,
                         Acts::VectorMultiTrajectory, std::shared_ptr>;

struct SimpleReverseFilteringLogic {
  double momentumThreshold = 0;

  bool doBackwardFiltering(
      Acts::VectorMultiTrajectory::ConstTrackStateProxy trackState) const {
    auto momentum = std::abs(1 / trackState.filtered()[Acts::eBoundQOverP]);
    return (momentum <= momentumThreshold);
  }
};

struct SimpleOutlierFinder {
  double chi2Cut = std::numeric_limits<double>::infinity();

  bool isOutlier(
      Acts::VectorMultiTrajectory::ConstTrackStateProxy trackState) const {
    double chi2 = Acts::calculatePredictedChi2(trackState);
    return chi2 > chi2Cut;
  }
};

using namespace ActsExamples;

template <typename stepper_t>
struct KalmanFitterFunctionImpl final : public TrackFitterFunction {
  using Propagator = Acts::Propagator<stepper_t, Acts::Navigator>;
  using Fitter = Acts::KalmanFitter<Propagator, Acts::VectorMultiTrajectory>;
  using DirectPropagator = Acts::Propagator<stepper_t, Acts::DirectNavigator>;
  using DirectFitter =
      Acts::KalmanFitter<DirectPropagator, Acts::VectorMultiTrajectory>;

  Fitter fitter;
  DirectFitter directFitter;

  Acts::GainMatrixUpdater kfUpdater;
  Acts::MbfSmoother kfSmoother;
  SimpleReverseFilteringLogic reverseFilteringLogic;
  double reverseFilteringCovarianceScaling = 100.0;
  SimpleOutlierFinder outlierFinder;

  bool multipleScattering = false;
  bool energyLoss = false;
  Acts::FreeToBoundCorrection freeToBoundCorrection;
  Acts::AdaptiveStepToleranceConfig adaptiveStepTolerance;

  IndexSourceLink::SurfaceAccessor slSurfaceAccessor;

  mutable std::mutex statsMutex;
  mutable Acts::StepperStatistics totalStatistics;

  KalmanFitterFunctionImpl(Fitter&& f, DirectFitter&& df,
                           const Acts::TrackingGeometry& trkGeo)
      : fitter(std::move(f)),
        directFitter(std::move(df)),
        slSurfaceAccessor{trkGeo} {}

  void accumulateStatistics(const Acts::StepperStatistics& stats) const {
    std::scoped_lock lock(statsMutex);
    totalStatistics.nAttemptedSteps += stats.nAttemptedSteps;
    totalStatistics.nRejectedSteps += stats.nRejectedSteps;
    totalStatistics.nSuccessfulSteps += stats.nSuccessfulSteps;
    totalStatistics.nReverseSteps += stats.nReverseSteps;
    totalStatistics.pathLength += stats.pathLength;
    totalStatistics.absolutePathLength += stats.absolutePathLength;
  }

  Acts::StepperStatistics stepperStatistics() const override {
    std::scoped_lock lock(statsMutex);
    return totalStatistics;
  }

  template <typename calibrator_t>
  auto makeKfOptions(const GeneralFitterOptions& options,
                     const calibrator_t& calibrator,
                     Acts::StepperStatistics& stats) const {
    Acts::KalmanFitterExtensions<Acts::VectorMultiTrajectory> extensions;
    extensions.updater.connect<
        &Acts::GainMatrixUpdater::operator()<Acts::VectorMultiTrajectory>>(
        &kfUpdater);
    extensions.smoother
        .connect<&Acts::MbfSmoother::operator()<Acts::VectorMultiTrajectory>>(
            &kfSmoother);
    extensions.reverseFilteringLogic
        .connect<&SimpleReverseFilteringLogic::doBackwardFiltering>(
            &reverseFilteringLogic);
    extensions.outlierFinder.connect<&SimpleOutlierFinder::isOutlier>(
        &outlierFinder);

    Acts::KalmanFitterOptions<Acts::VectorMultiTrajectory> kfOptions(
        options.geoContext, options.magFieldContext, options.calibrationContext,
        extensions, options.propOptions, options.referenceSurface);

    kfOptions.referenceSurfaceStrategy =
        Acts::TrackExtrapolationStrategy::first;
    kfOptions.multipleScattering = multipleScattering;
    kfOptions.energyLoss = energyLoss;
    kfOptions.freeToBoundCorrection = freeToBoundCorrection;
    kfOptions.adaptiveStepTolerance = adaptiveStepTolerance;
    kfOptions.stepperStatistics = &stats;
    kfOptions.extensions.calibrator.connect<&calibrator_t::calibrate>(
        &calibrator);
    kfOptions.reverseFilteringCovarianceScaling =
        reverseFilteringCovarianceScaling;

    if (options.doRefit) {
      kfOptions.extensions.surfaceAccessor
          .connect<&RefittingCalibrator::accessSurface>();
    } else {
      kfOptions.extensions.surfaceAccessor
          .connect<&IndexSourceLink::SurfaceAccessor::operator()>(
              &slSurfaceAccessor);
    }

    return kfOptions;
  }

  TrackFitterResult operator()(const std::vector<Acts::SourceLink>& sourceLinks,
                               const TrackParameters& initialParameters,
                               const GeneralFitterOptions& options,
                               const MeasurementCalibratorAdapter& calibrator,
                               TrackContainer& tracks) const override {
    Acts::StepperStatistics stats;
    const auto kfOptions = makeKfOptions(options, calibrator, stats);
    auto res = fitter.fit(sourceLinks.begin(), sourceLinks.end(),
                          initialParameters, kfOptions, tracks);
    accumulateStatistics(stats);
    return res;
  }

  TrackFitterResult operator()(
      const std::vector<Acts::SourceLink>& sourceLinks,
      const TrackParameters& initialParameters,
      const GeneralFitterOptions& options,
      const RefittingCalibrator& calibrator,
      const std::vector<const Acts::Surface*>& surfaceSequence,
      TrackContainer& tracks) const override {
    Acts::StepperStatistics stats;
    const auto kfOptions = makeKfOptions(options, calibrator, stats);
    auto res = !options.directNavigation
                   ? fitter.fit(sourceLinks.begin(), sourceLinks.end(),
                                initialParameters, kfOptions, tracks)
                   : directFitter.fit(sourceLinks.begin(), sourceLinks.end(),
                                      initialParameters, kfOptions,
                                      surfaceSequence, tracks);
    accumulateStatistics(stats);
    return res;
  }
};

template <typename stepper_t>
std::shared_ptr<TrackFitterFunction> makeKalmanFitterFunctionImpl(
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry,
    std::shared_ptr<const Acts::MagneticFieldProvider> magneticField,
    bool multipleScattering, bool energyLoss,
    double reverseFilteringMomThreshold,
    double reverseFilteringCovarianceScaling,
    const Acts::FreeToBoundCorrection& freeToBoundCorrection, double chi2Cut,
    bool useJosephFormulation, const Acts::Logger& logger,
    const Acts::AdaptiveStepToleranceConfig& adaptiveStepTolerance) {
  using Impl = KalmanFitterFunctionImpl<stepper_t>;
  using Propagator = typename Impl::Propagator;
  using Fitter = typename Impl::Fitter;
  using DirectPropagator = typename Impl::DirectPropagator;
  using DirectFitter = typename Impl::DirectFitter;

  // Stepper should be copied into the fitters
  const stepper_t stepper(std::move(magneticField));

  // Standard fitter
  const auto& geo = *trackingGeometry;
  Acts::Navigator::Config cfg{std::move(trackingGeometry)};
  cfg.resolvePassive = false;
  cfg.resolveMaterial = true;
  cfg.resolveSensitive = true;
  Acts::Navigator navigator(cfg, logger.cloneWithSuffix("Navigator"));
  Propagator propagator(stepper, std::move(navigator),
                        logger.cloneWithSuffix("Propagator"));
  Fitter trackFitter(std::move(propagator), logger.cloneWithSuffix("Fitter"));

  // Direct fitter
  Acts::DirectNavigator directNavigator{
      logger.cloneWithSuffix("DirectNavigator")};
  DirectPropagator directPropagator(stepper, std::move(directNavigator),
                                    logger.cloneWithSuffix("DirectPropagator"));
  DirectFitter directTrackFitter(std::move(directPropagator),
                                 logger.cloneWithSuffix("DirectFitter"));

  // build the fitter function. owns the fitter object.
  auto fitterFunction = std::make_shared<Impl>(
      std::move(trackFitter), std::move(directTrackFitter), geo);
  fitterFunction->multipleScattering = multipleScattering;
  fitterFunction->energyLoss = energyLoss;
  fitterFunction->reverseFilteringLogic.momentumThreshold =
      reverseFilteringMomThreshold;
  fitterFunction->freeToBoundCorrection = freeToBoundCorrection;
  fitterFunction->reverseFilteringCovarianceScaling =
      reverseFilteringCovarianceScaling;
  fitterFunction->outlierFinder.chi2Cut = chi2Cut;
  fitterFunction->kfUpdater = Acts::GainMatrixUpdater(useJosephFormulation);
  fitterFunction->adaptiveStepTolerance = adaptiveStepTolerance;

  return fitterFunction;
}

}  // namespace

std::shared_ptr<TrackFitterFunction> ActsExamples::makeKalmanFitterFunction(
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry,
    std::shared_ptr<const Acts::MagneticFieldProvider> magneticField,
    bool multipleScattering, bool energyLoss,
    double reverseFilteringMomThreshold,
    double reverseFilteringCovarianceScaling,
    const Acts::FreeToBoundCorrection& freeToBoundCorrection, double chi2Cut,
    bool useJosephFormulation, const Acts::Logger& logger,
    const Acts::AdaptiveStepToleranceConfig& adaptiveStepTolerance,
    const std::string& stepperType) {
  if (stepperType == "sympy") {
    return makeKalmanFitterFunctionImpl<Acts::SympyStepper>(
        std::move(trackingGeometry), std::move(magneticField),
        multipleScattering, energyLoss, reverseFilteringMomThreshold,
        reverseFilteringCovarianceScaling, freeToBoundCorrection, chi2Cut,
        useJosephFormulation, logger, adaptiveStepTolerance);
  }
  if (stepperType == "eigen") {
    return makeKalmanFitterFunctionImpl<Acts::EigenStepper<>>(
        std::move(trackingGeometry), std::move(magneticField),
        multipleScattering, energyLoss, reverseFilteringMomThreshold,
        reverseFilteringCovarianceScaling, freeToBoundCorrection, chi2Cut,
        useJosephFormulation, logger, adaptiveStepTolerance);
  }
  if (stepperType == "atlas") {
    return makeKalmanFitterFunctionImpl<Acts::AtlasStepper>(
        std::move(trackingGeometry), std::move(magneticField),
        multipleScattering, energyLoss, reverseFilteringMomThreshold,
        reverseFilteringCovarianceScaling, freeToBoundCorrection, chi2Cut,
        useJosephFormulation, logger, adaptiveStepTolerance);
  }
  throw std::invalid_argument("Unknown KalmanFitter stepperType: '" +
                              stepperType +
                              "' (expected 'sympy', 'eigen', or 'atlas')");
}
