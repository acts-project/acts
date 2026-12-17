// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/EventData/detail/CorrectedTransformationFreeToBound.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Geometry/TrackingGeometry.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"
#include "Acts/Propagator/AdaptiveStepTolerance.hpp"
#include "Acts/Propagator/StepperStatistics.hpp"
#include "Acts/TrackFitting/BetheHeitlerApprox.hpp"
#include "Acts/TrackFitting/GsfOptions.hpp"
#include "Acts/Utilities/CalibrationContext.hpp"
#include "ActsExamples/EventData/MeasurementCalibration.hpp"
#include "ActsExamples/EventData/Track.hpp"
#include "ActsExamples/TrackFitting/RefittingCalibrator.hpp"

namespace ActsExamples {

/// Fit function that takes the above parameters and runs a fit
/// @note This is separated into a virtual interface to keep compilation units
/// small.
class TrackFitterFunction {
 public:
  using TrackFitterResult = Acts::Result<TrackContainer::TrackProxy>;

  struct GeneralFitterOptions {
    std::reference_wrapper<const Acts::GeometryContext> geoContext;
    std::reference_wrapper<const Acts::MagneticFieldContext> magFieldContext;
    std::reference_wrapper<const Acts::CalibrationContext> calibrationContext;
    const Acts::Surface* referenceSurface = nullptr;
    Acts::PropagatorPlainOptions propOptions;
    bool doRefit = false;
    /// Navigate a refit directly along the given surfaces. Otherwise the
    /// standard navigation is used, which also finds the material in between.
    bool directNavigation = true;

    GeneralFitterOptions(const Acts::GeometryContext& gCtx,
                         const Acts::MagneticFieldContext& mCtx,
                         const Acts::CalibrationContext& cCtx,
                         const Acts::Surface* refSurface,
                         const Acts::PropagatorPlainOptions& pOptions,
                         bool refit)
        : geoContext(gCtx),
          magFieldContext(mCtx),
          calibrationContext(cCtx),
          referenceSurface(refSurface),
          propOptions(pOptions),
          doRefit(refit) {}
  };

  virtual ~TrackFitterFunction() = default;

  virtual TrackFitterResult operator()(const std::vector<Acts::SourceLink>&,
                                       const TrackParameters&,
                                       const GeneralFitterOptions&,
                                       const MeasurementCalibratorAdapter&,
                                       TrackContainer&) const = 0;

  virtual TrackFitterResult operator()(const std::vector<Acts::SourceLink>&,
                                       const TrackParameters&,
                                       const GeneralFitterOptions&,
                                       const RefittingCalibrator&,
                                       const std::vector<const Acts::Surface*>&,
                                       TrackContainer&) const = 0;

  virtual Acts::StepperStatistics stepperStatistics() const { return {}; }
};

/// Makes a fitter function object for the Kalman Filter
///
std::shared_ptr<TrackFitterFunction> makeKalmanFitterFunction(
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry,
    std::shared_ptr<const Acts::MagneticFieldProvider> magneticField,
    bool multipleScattering = true, bool energyLoss = true,
    double reverseFilteringMomThreshold = 0.0,
    double reverseFilteringCovarianceScaling = 100.0,
    const Acts::FreeToBoundCorrection& freeToBoundCorrection =
        Acts::FreeToBoundCorrection(),
    double chi2Cut = std::numeric_limits<double>::infinity(),
    bool useJosephFormulation = false,
    const Acts::Logger& logger = *Acts::getDefaultLogger("Kalman",
                                                         Acts::Logging::INFO),
    const Acts::AdaptiveStepToleranceConfig& adaptiveStepTolerance =
        Acts::AdaptiveStepToleranceConfig(),
    const std::string& stepperType = "sympy");

/// Makes a reference trajectory fitter function object using the Kalman Filter
///
std::shared_ptr<TrackFitterFunction>
makeKalmanReferenceTrajectoryFitterFunction(
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry,
    std::shared_ptr<const Acts::MagneticFieldProvider> magneticField,
    bool multipleScattering = true, bool energyLoss = true,
    const Acts::FreeToBoundCorrection& freeToBoundCorrection =
        Acts::FreeToBoundCorrection(),
    bool useJosephFormulation = false,
    const Acts::Logger& logger = *Acts::getDefaultLogger(
        "KalmanReferenceTrajectory", Acts::Logging::INFO));

/// Available algorithms for the mixture reduction
enum class MixtureReductionAlgorithm { weightCut, KLDistance, KLDistanceNaive };

/// Makes a fitter function object for the GSF
///
/// @param trackingGeometry the trackingGeometry for the propagator
/// @param magneticField the magnetic field for the propagator
/// @param betheHeitlerApprox The object that encapsulates the approximation.
/// @param maxComponents number of maximum components in the track state
/// @param weightCutoff when to drop components
/// @param componentMergeMethod How to merge a mixture to a single set of
/// parameters and covariance
/// @param mixtureReductionAlgorithm How to reduce the number of components
/// in a mixture
/// @param reverseFilteringCovarianceScaling How the covariance matrices are
/// inflated before the reverse filtering pass
/// @param logger a logger instance
std::shared_ptr<TrackFitterFunction> makeGsfFitterFunction(
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry,
    std::shared_ptr<const Acts::MagneticFieldProvider> magneticField,
    const std::shared_ptr<const Acts::BetheHeitlerApprox>& betheHeitlerApprox,
    std::size_t maxComponents, double weightCutoff,
    Acts::ComponentMergeMethod componentMergeMethod,
    MixtureReductionAlgorithm mixtureReductionAlgorithm,
    double reverseFilteringCovarianceScaling, const Acts::Logger& logger);

/// Makes a fitter function object for the Global Chi Square Fitter (GX2F)
///
/// @param trackingGeometry the trackingGeometry for the propagator
/// @param magneticField the magnetic field for the propagator
/// @param multipleScattering bool
/// @param energyLoss bool
/// @param freeToBoundCorrection the correction for free to bound state transformations
/// @param nUpdateMax max number of iterations during the fit
/// @param relChi2changeCutOff Check for convergence (abort condition). Set to 0 to skip.
/// @param logger a logger instance
std::shared_ptr<TrackFitterFunction> makeGlobalChiSquareFitterFunction(
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry,
    std::shared_ptr<const Acts::MagneticFieldProvider> magneticField,
    bool multipleScattering = true, bool energyLoss = true,
    const Acts::FreeToBoundCorrection& freeToBoundCorrection =
        Acts::FreeToBoundCorrection(),
    std::size_t nUpdateMax = 5, double relChi2changeCutOff = 1e-7,
    const Acts::Logger& logger = *Acts::getDefaultLogger("Gx2f",
                                                         Acts::Logging::INFO));

}  // namespace ActsExamples
