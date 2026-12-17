from pathlib import Path
from typing import Callable, Optional, Union, List, Tuple
from enum import Enum
from collections import namedtuple

import acts
import acts.examples

u = acts.UnitConstants

SeedingAlgorithm = Enum(
    "SeedingAlgorithm",
    "TruthSmeared TruthEstimated HoughTransform AdaptiveHoughTransform Gbts Hashing GridTriplet OrthogonalTriplet HashingPrototype PythonCallable",
)

TrackSmearingSigmas = namedtuple(
    "TrackSmearingSigmas",
    [
        "loc0",
        "loc0PtA",
        "loc0PtB",
        "loc1",
        "loc1PtA",
        "loc1PtB",
        "time",
        "phi",
        "theta",
        "ptRel",
    ],
    defaults=[None] * 10,
)

SeedFinderConfigArg = namedtuple(
    "SeedFinderConfig",
    [
        "maxSeedsPerSpM",
        "cotThetaMax",
        "sigmaScattering",
        "radLengthPerSeed",
        "minPt",
        "impactMax",
        "deltaPhiMax",
        "interactionPointCut",
        "deltaZMin",
        "deltaZMax",
        "maxPtScattering",
        "zBinEdges",
        "zBinsCustomLooping",
        "rRangeMiddleSP",
        "useVariableMiddleSPRange",
        "binSizeR",
        "seedConfirmation",
        "centralSeedConfirmationRange",
        "forwardSeedConfirmationRange",
        "rMinMiddle",
        "rMaxMiddle",
        "helixCutTolerance",
        "toleranceParam",
        "useTimeDoubletCut",
        "doubletTimeCutNSigma",
        "useTimeTripletCut",
        "tripletTimeChi2Max",
        "deltaR",  # (min,max)
        "deltaRBottomSP",  # (min,max)
        "deltaRTopSP",  # (min,max)
        "deltaRMiddleSPRange",  # (min,max)
        "collisionRegion",  # (min,max)
        "r",  # (min,max)
        "z",  # (min,max)
    ],
    defaults=[None] * 27 + [(None, None)] * 7,
)
SeedFinderOptionsArg = namedtuple(
    "SeedFinderOptions", ["beamPos", "bFieldInZ"], defaults=[(None, None), None]
)

SeedFilterConfigArg = namedtuple(
    "SeedFilterConfig",
    [
        "impactWeightFactor",
        "zOriginWeightFactor",
        "compatSeedWeight",
        "compatSeedLimit",
        "numSeedIncrement",
        "seedWeightIncrement",
        "seedConfirmation",
        "maxSeedsPerSpMConf",
        "maxQualitySeedsPerSpMConf",
        "useDeltaRorTopRadius",
        "deltaRMin",
        "deltaInvHelixDiameter",
    ],
    defaults=[None] * 12,
)

SpacePointGridConfigArg = namedtuple(
    "SeedGridConfig",
    [
        "rMax",
        "zBinEdges",
        "phiBinDeflectionCoverage",
        "impactMax",
        "deltaRMax",
        "maxPhiBins",
        "phi",  # (min,max)
    ],
    defaults=[None] * 6 + [(None, None)] * 1,
)

SeedingAlgorithmConfigArg = namedtuple(
    "SeedingAlgorithmConfig",
    [
        "allowSeparateRMax",
        "zBinNeighborsTop",
        "zBinNeighborsBottom",
        "numPhiNeighbors",
        "useExtraCuts",
    ],
    defaults=[None] * 5,
)

TrackSelectorConfig = namedtuple(
    "TrackSelectorConfig",
    [
        "loc0",
        "loc1",
        "time",
        "eta",
        "absEta",
        "pt",
        "phi",
        "nMeasurementsMin",
        "maxHoles",
        "maxOutliers",
        "maxHolesAndOutliers",
        "maxSharedHits",
        "maxChi2",
        "nMeasurementsGroupMin",
        "requireReferenceSurface",
    ],
    defaults=[(None, None)] * 7 + [None] * 8,
)


def trackSelectorDefaultKWArgs(c):
    """
    Encapsulate this boilerplate code into a function so different uses do not get out of sync
    """
    return acts.examples.defaultKWArgs(
        loc0Min=c.loc0[0],
        loc0Max=c.loc0[1],
        loc1Min=c.loc1[0],
        loc1Max=c.loc1[1],
        timeMin=c.time[0],
        timeMax=c.time[1],
        phiMin=c.phi[0],
        phiMax=c.phi[1],
        etaMin=c.eta[0],
        etaMax=c.eta[1],
        absEtaMin=c.absEta[0],
        absEtaMax=c.absEta[1],
        ptMin=c.pt[0],
        ptMax=c.pt[1],
        minMeasurements=c.nMeasurementsMin,
        maxHoles=c.maxHoles,
        maxOutliers=c.maxOutliers,
        maxHolesAndOutliers=c.maxHolesAndOutliers,
        maxSharedHits=c.maxSharedHits,
        maxChi2=c.maxChi2,
        measurementCounter=c.nMeasurementsGroupMin,
        requireReferenceSurface=c.requireReferenceSurface,
    )


CkfConfig = namedtuple(
    "CkfConfig",
    [
        "chi2CutOffMeasurement",
        "chi2CutOffOutlier",
        "numMeasurementsCutOff",
        "maxSteps",
        "seedDeduplication",
        "stayOnSeed",
        "pixelVolumes",
        "stripVolumes",
        "maxPixelHoles",
        "maxStripHoles",
        "trimTracks",
        "recordMaterialStates",
        "useJosephFormulation",
        "constrainToVolumes",
        "endOfWorldVolumes",
        "seedDeduplicatorConfig",
        "chi2CutPerDimension",
    ],
    defaults=[
        15.0,
        25.0,
        10,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        False,
        None,
        None,
        None,
        True,
    ],
)

AmbiguityResolutionConfig = namedtuple(
    "AmbiguityResolutionConfig",
    ["maximumSharedHits", "nMeasurementsMin", "maximumIterations"],
    defaults=[None] * 3,
)

ScoreBasedAmbiguityResolutionConfig = namedtuple(
    "ScoreBasedAmbiguityResolutionConfig",
    [
        "minScore",
        "minScoreSharedTracks",
        "maxShared",
        "minUnshared",
        "maxSharedTracksPerMeasurement",
        "useAmbiguityScoring",
    ],
    defaults=[None] * 6,
)

AmbiguityResolutionMLConfig = namedtuple(
    "AmbiguityResolutionMLConfig",
    ["maximumSharedHits", "nMeasurementsMin", "maximumIterations"],
    defaults=[None] * 3,
)

SeedFilterMLDBScanConfig = namedtuple(
    "SeedFilterMLDBScanConfig",
    ["epsilonDBScan", "minPointsDBScan", "minSeedScore"],
    defaults=[None] * 3,
)

HashingTrainingConfigArg = namedtuple(
    "HashingTrainingConfig",
    ["annoySeed", "f"],
    defaults=[None] * 2,
)

HashingAlgorithmConfigArg = namedtuple(
    "HashingAlgorithmConfig",
    ["bucketSize", "zBins", "phiBins"],
    defaults=[None] * 3,
)

GbtsConfigArg = namedtuple(
    "GbtsConfig",
    ["seederConfig", "graphConfig", "useAdaptiveCuts"],
    defaults=[None] * 3,
)


class VertexFinder(Enum):
    Truth = (1,)
    AMVF = (2,)
    Iterative = (3,)


@acts.examples.NamedTypeArgs(
    seedingAlgorithm=SeedingAlgorithm,
    trackSmearingSigmas=TrackSmearingSigmas,
    seedFinderConfigArg=SeedFinderConfigArg,
    seedFinderOptionsArg=SeedFinderOptionsArg,
    seedFilterConfigArg=SeedFilterConfigArg,
    spacePointGridConfigArg=SpacePointGridConfigArg,
    seedingAlgorithmConfigArg=SeedingAlgorithmConfigArg,
    hashingTrainingConfigArg=HashingTrainingConfigArg,
    hashingAlgorithmConfigArg=HashingAlgorithmConfigArg,
    gbtsConfigArg=GbtsConfigArg,
    logLevel=acts.logging.Level,
)
def addSeeding(
    s: acts.examples.Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    field: acts.MagneticFieldProvider,
    geoSelectionConfigFile: Optional[Union[Path, str]] = None,
    stripGeoSelectionConfigFile: Optional[Union[Path, str]] = None,
    layerMappingConfigFile: Optional[Union[Path, str]] = None,
    connectorInputConfigFile: Optional[Union[Path, str]] = None,
    lutInputConfigFile: Optional[Union[Path, str]] = None,
    seedingAlgorithm: SeedingAlgorithm = SeedingAlgorithm.GridTriplet,
    trackSmearingSigmas: TrackSmearingSigmas = TrackSmearingSigmas(),
    initialSigmas: Optional[list] = None,
    initialSigmaQoverPt: Optional[float] = None,
    initialSigmaPtRel: Optional[float] = None,
    initialVarInflation: Optional[list] = None,
    seedFinderConfigArg: SeedFinderConfigArg = SeedFinderConfigArg(),
    seedFinderOptionsArg: SeedFinderOptionsArg = SeedFinderOptionsArg(),
    seedFilterConfigArg: SeedFilterConfigArg = SeedFilterConfigArg(),
    spacePointGridConfigArg: SpacePointGridConfigArg = SpacePointGridConfigArg(),
    seedingAlgorithmConfigArg: SeedingAlgorithmConfigArg = SeedingAlgorithmConfigArg(),
    houghTransformConfig: acts.examples.HoughTransformSeeder.Config = acts.examples.HoughTransformSeeder.Config(),
    adaptiveHoughTransformConfig: Optional[
        acts.examples.AdaptiveHoughTransformSeeder.Config
    ] = None,
    hashingTrainingConfigArg: Optional[
        HashingTrainingConfigArg
    ] = HashingTrainingConfigArg(),
    hashingAlgorithmConfigArg: Optional[
        HashingAlgorithmConfigArg
    ] = HashingAlgorithmConfigArg(),
    gbtsConfigArg: GbtsConfigArg = GbtsConfigArg(),
    particleHypothesis: Optional[
        acts.ParticleHypothesis
    ] = acts.ParticleHypothesis.pion,
    inputParticles: str = "particles",
    selectedParticles: str = "particles_selected",
    paramEstimationSpacePoints: Optional[acts.examples.SeedSpacePointSelection] = None,
    paramEstimationRefineIterations: Optional[int] = None,
    paramEstimationWeight: Optional[Callable] = None,
    gbtsSeedParameters: bool = False,
    outputDirRoot: Optional[Union[Path, str]] = None,
    outputDirCsv: Optional[Union[Path, str]] = None,
    trackParameterPerformance: bool = False,
    logLevel: Optional[acts.logging.Level] = None,
    rnd: Optional[acts.examples.RandomNumbers] = None,
    prefix: str = "",
    customSeeder: Optional[callable] = None,
    customSeederConfig: Optional[dict] = None,
) -> None:
    """This function steers the seeding
    Parameters
    ----------
    s: Sequencer
        the sequencer module to which we add the Seeding steps (returned from addSeeding)
    trackingGeometry : tracking geometry
    field : magnetic field
    geoSelectionConfigFile : Path|str, path, None
        Json file for space point geometry selection. Not required for SeedingAlgorithm.TruthSmeared.
    stripGeoSelectionConfigFile : Path|str, path, None
        Json file for space point geometry selection in strips. Needed for SpacePoint making.
    seedingAlgorithm : SeedingAlgorithm, Default
        seeding algorithm to use: one of Default (no truth information used), TruthSmeared, TruthEstimated
    trackSmearingSigmas : TrackSmearingSigmas(loc0, loc0PtA, loc0PtB, loc1, loc1PtA, loc1PtB, time, phi, theta, ptRel)
        TrackSmearing configuration.
        Defaults specified in Examples/Algorithms/TruthTracking/ActsExamples/TruthTracking/TrackParameterSmearing.hpp
    initialSigmas : list
        Sets the initial covariance matrix diagonal. This is ignored in case of TruthSmearing.
        Defaults specified in Examples/Algorithms/TrackFinding/include/ActsExamples/TrackFinding/SeedParamsEstimator.hpp
    initialVarInflation : list
        List of 6 scale factors to inflate the initial covariance matrix
        Defaults (all 1) specified in Examples/Algorithms/TruthTracking/ActsExamples/TruthTracking/TrackParameterSmearing.hpp
    seedFinderConfigArg : SeedFinderConfigArg(maxSeedsPerSpM, cotThetaMax, sigmaScattering, radLengthPerSeed, minPt, impactMax, deltaPhiMax, interactionPointCut, deltaZMin, deltaZMax, maxPtScattering, zBinEdges, zBinsCustomLooping, rRangeMiddleSP, useVariableMiddleSPRange, binSizeR, seedConfirmation, centralSeedConfirmationRange, forwardSeedConfirmationRange, rMinMiddle, rMaxMiddle, helixCutTolerance, toleranceParam, deltaR, deltaRBottomSP, deltaRTopSP, deltaRMiddleSPRange, collisionRegion, r, z)
        SeedFinderConfig settings. deltaR, deltaRBottomSP, deltaRTopSP, deltaRMiddleSPRange, collisionRegion, r, z.
        deltaZMin defaults to -deltaZMax when only deltaZMax is set, for the triplet seeding algorithms (GridTriplet, OrthogonalTriplet).
        Defaults specified in Core/include/Acts/Seeding/SeedFinderConfig.hpp
    seedFinderOptionsArg :  SeedFinderOptionsArg(bFieldInZ, beamPos)
        Defaults specified in Core/include/Acts/Seeding/SeedFinderConfig.hpp
    seedFilterConfigArg : SeedFilterConfigArg(compatSeedWeight, compatSeedLimit, numSeedIncrement, seedWeightIncrement, seedConfirmation, maxSeedsPerSpMConf, maxQualitySeedsPerSpMConf, useDeltaRorTopRadius, deltaInvHelixDiameter)
                                Defaults specified in Core/include/Acts/Seeding/SeedFilterConfig.hpp
    spacePointGridConfigArg : SpacePointGridConfigArg(rMax, zBinEdges, phiBinDeflectionCoverage, phi, maxPhiBins, impactMax)
                                SpacePointGridConfigArg settings. phi is specified as a tuple of (min,max).
        Defaults specified in Core/include/Acts/Seeding/SpacePointGrid.hpp
    seedingAlgorithmConfigArg : SeedingAlgorithmConfigArg(allowSeparateRMax, zBinNeighborsTop, zBinNeighborsBottom, numPhiNeighbors, useExtraCuts)
                                Defaults specified in Examples/Algorithms/TrackFinding/include/ActsExamples/TrackFinding/SeedingAlgorithm.hpp
    hashingTrainingConfigArg : HashingTrainingConfigArg(annoySeed, f)
                                Defaults specified in Examples/Algorithms/TrackFinding/include/ActsExamples/TrackFinding/HashingPrototypeSeedingAlgorithm.hpp
    hashingAlgorithmConfigArg : HashingAlgorithmConfigArg(bucketSize, zBins, phiBins)
                                Defaults specified in Examples/Algorithms/TrackFinding/include/ActsExamples/TrackFinding/HashingPrototypeSeedingAlgorithm.hpp
    gbtsConfigArg : GbtsConfigArg(seederConfig, graphConfig, useAdaptiveCuts)
                                A given config is used as is, otherwise the default one, the graphConfig with minPt from seedFinderConfigArg.
                                Defaults specified in Core/include/Acts/Seeding/GraphBasedTrackSeeder.hpp, GbtsGraphBuilder.hpp and
                                Examples/Algorithms/TrackFinding/include/ActsExamples/TrackFinding/GraphBasedSeedingAlgorithm.hpp
    particleHypothesis : Optional[acts.ParticleHypothesis]
        The hypothesis used for track finding. Defaults to pion.
    inputParticles : str, "particles"
        input particles name in the WhiteBoard
    selectedParticles : str, "particles_selected"
        selected particles name in the WhiteBoard
    paramEstimationSpacePoints : acts.examples.SeedSpacePointSelection, None
        which space points of a seed estimate its track parameters, None keeps
        the algorithm default
    paramEstimationRefineIterations : int, None
        geometric refinement iterations of the circle fit, requires
        `SeedSpacePointSelection.All`
    paramEstimationWeight : Callable, None
        relative weight of a space point in the fit, requires
        `SeedSpacePointSelection.All`, see
        `SeedParamsEstimator.inverseRadiusPowerWeight`
    gbtsSeedParameters : bool
        GBTS seeding: use the fit of the GBTS tracking filter as the track
        parameter estimate, instead of a fit to the space points (default)
    outputDirRoot : Path|str, path, None
        the output folder for ROOT output, None triggers no output
    trackParameterPerformance : bool, False
        additionally write residual/pull performance of the seed-estimated
        track parameters at the perigee, see
        `addTrackParameterPerformanceWriter`
    logLevel : acts.logging.Level, None
        logging level to override setting given in `s`
    rnd : RandomNumbers, None
        random number generator. Only used by SeedingAlgorithm.TruthSmeared.
    customSeeder : callable, None
        A custom python function that implements the seeding algorithm. Used only when seedingAlgorithm is SeedingAlgorithm.PythonCallable.
        It must accept s, spacePoints, outputSeeds, trackingGeometry, logLevel, and config as kwargs, and it must return the string key to the generated seeds collection.
    customSeederConfig : dict, None
        Configuration dictionary passed directly to the customSeeder function.
    """

    logLevel = acts.examples.defaultLogging(s, logLevel)()
    logger = acts.getDefaultLogger("addSeeding", logLevel)

    # Create starting parameters from either particle smearing or combined seed
    # finding and track parameters estimation
    if seedingAlgorithm == SeedingAlgorithm.TruthSmeared:
        logger.info("Using smeared truth particles for seeding")
        addTruthSmearedSeeding(
            s=s,
            rnd=rnd,
            selectedParticles=selectedParticles,
            trackSmearingSigmas=trackSmearingSigmas,
            initialSigmas=initialSigmas,
            initialSigmaQoverPt=initialSigmaQoverPt,
            initialSigmaPtRel=initialSigmaPtRel,
            initialVarInflation=initialVarInflation,
            particleHypothesis=particleHypothesis,
            logLevel=logLevel,
        )
    else:
        spacePoints = addSpacePointsMaking(
            s,
            trackingGeometry,
            geoSelectionConfigFile,
            stripGeoSelectionConfigFile,
            logLevel,
            prefix=prefix,
        )
        seeds = None
        perSeedParticleHypothesis = None
        # proto tracks the estimation has to filter alongside the seeds
        unestimatedProtoTracks = None
        # Run either: truth track finding or seeding
        if seedingAlgorithm == SeedingAlgorithm.TruthEstimated:
            logger.info("Using truth track finding from space points for seeding")
            (
                seeds,
                perSeedParticleHypothesis,
                unestimatedProtoTracks,
            ) = addTruthEstimatedSeeding(
                s,
                spacePoints,
                selectedParticles,
                particleHypothesis=particleHypothesis,
                logLevel=logLevel,
            )
        elif seedingAlgorithm == SeedingAlgorithm.HoughTransform:
            logger.info("Using Hough Transform seeding")
            houghTransformConfig.inputSpacePoints = [spacePoints]
            houghTransformConfig.inputMeasurements = "measurements"
            houghTransformConfig.outputProtoTracks = "protoTracks"
            houghTransformConfig.outputSeeds = "seeds"
            houghTransformConfig.trackingGeometry = trackingGeometry
            seeds = addHoughTransformSeeding(s, houghTransformConfig, logLevel)
        elif seedingAlgorithm == SeedingAlgorithm.AdaptiveHoughTransform:
            logger.info("Using Adaptive Hough Transform seeding")
            if adaptiveHoughTransformConfig is None:
                adaptiveHoughTransformConfig = (
                    acts.examples.AdaptiveHoughTransformSeeder.Config()
                )
            adaptiveHoughTransformConfig.inputSpacePoints = spacePoints
            adaptiveHoughTransformConfig.outputSeeds = "seeds"
            adaptiveHoughTransformConfig.trackingGeometry = trackingGeometry
            adaptiveHoughTransformConfig.threshold = 3
            adaptiveHoughTransformConfig.noiseThreshold = 12
            adaptiveHoughTransformConfig.phiMinBinSize = 2 * 3.14 / 257.0
            adaptiveHoughTransformConfig.qOverPtMinBinSize = 16 * 0.9 / 257.0
            adaptiveHoughTransformConfig.qOverPtMin = 1.1
            adaptiveHoughTransformConfig.doSecondPhase = True
            adaptiveHoughTransformConfig.zMinBinSize = 1 * u.mm
            adaptiveHoughTransformConfig.cotThetaMinBinSize = 0.1
            adaptiveHoughTransformConfig.deduplicate = True
            seeds = addAdaptiveHoughTransformSeeding(
                s, adaptiveHoughTransformConfig, logLevel=logLevel
            )
        elif seedingAlgorithm == SeedingAlgorithm.Gbts:
            logger.info("Using Gbts seeding")
            # output of algs changed, only one output now
            seeds = addGbtsSeeding(
                s,
                spacePoints,
                seedFinderConfigArg,
                seedFinderOptionsArg,
                trackingGeometry,
                logLevel,
                layerMappingConfigFile,
                connectorInputConfigFile,
                lutInputConfigFile,
                gbtsConfigArg,
                outputSeeds=f"{prefix}seeds",
                outputFreeParameters=(
                    f"{prefix}seedfreeparameters" if gbtsSeedParameters else None
                ),
                magneticField=field,
            )
        elif seedingAlgorithm == SeedingAlgorithm.HashingPrototype:
            logger.info("Using Hashing seeding")
            seeds, buckets = addHashingSeeding(
                s,
                spacePoints,
                seedingAlgorithmConfigArg,
                seedFinderConfigArg,
                seedFinderOptionsArg,
                seedFilterConfigArg,
                hashingTrainingConfigArg,
                hashingAlgorithmConfigArg,
                logLevel,
            )
        elif seedingAlgorithm == SeedingAlgorithm.GridTriplet:
            logger.info("Using grid triplet seeding")
            seeds = addGridTripletSeeding(
                s,
                spacePoints,
                seedingAlgorithmConfigArg,
                seedFinderConfigArg,
                seedFinderOptionsArg,
                seedFilterConfigArg,
                spacePointGridConfigArg,
                logLevel,
                outputSeeds=f"{prefix}seeds",
            )
        elif seedingAlgorithm == SeedingAlgorithm.OrthogonalTriplet:
            logger.info("Using orthogonal triplet seeding")
            seeds = addOrthogonalTripletSeeding(
                s,
                spacePoints,
                seedingAlgorithmConfigArg,
                seedFinderConfigArg,
                seedFinderOptionsArg,
                seedFilterConfigArg,
                spacePointGridConfigArg,
                logLevel,
                outputSeeds=f"{prefix}seeds",
            )
        elif seedingAlgorithm == SeedingAlgorithm.PythonCallable:
            logger.info("Using custom PythonCallable seeding")
            if customSeeder is None:
                raise ValueError(
                    "SeedingAlgorithm.PythonCallable requested customSeeder but it was None"
                )

            seeds = customSeeder(
                s=s,
                spacePoints=spacePoints,
                outputSeeds=f"{prefix}seeds",
                trackingGeometry=trackingGeometry,
                logLevel=logLevel,
                config=customSeederConfig or {},
            )
            if seeds is None:
                raise RuntimeError(
                    "customSeeder returned None; it must return the string key for the output seeds collection"
                )
        else:
            logger.fatal("unknown seedingAlgorithm {}", seedingAlgorithm)

        parEstimateAlg = acts.examples.TrackParamsEstimationAlgorithm(
            level=logLevel,
            inputSeeds=seeds,
            inputParticleHypotheses=perSeedParticleHypothesis,
            outputTrackParameters=f"{prefix}estimatedparameters",
            outputSeeds=f"{prefix}estimatedseeds",
            trackingGeometry=trackingGeometry,
            magneticField=field,
            seedParamsEstimation=acts.examples.SeedParamsEstimator.Config(
                **acts.examples.defaultKWArgs(
                    spacePointSelection=paramEstimationSpacePoints,
                    geometricRefineIterations=paramEstimationRefineIterations,
                    spacePointWeight=paramEstimationWeight,
                    initialSigmas=initialSigmas,
                    initialSigmaQoverPt=initialSigmaQoverPt,
                    initialSigmaPtRel=initialSigmaPtRel,
                    initialVarInflation=initialVarInflation,
                    particleHypothesis=particleHypothesis,
                )
            ),
            **acts.examples.defaultKWArgs(
                # a seed without an estimate drops its proto track too, so the
                # truth fitters keep a parameter set per proto track
                inputProtoTracks=unestimatedProtoTracks,
                outputProtoTracks=(
                    "truth_particle_tracks"
                    if unestimatedProtoTracks is not None
                    else None
                ),
                inputFreeParameters=(
                    f"{prefix}seedfreeparameters"
                    if gbtsSeedParameters and seedingAlgorithm == SeedingAlgorithm.Gbts
                    else None
                ),
            ),
        )
        s.addAlgorithm(parEstimateAlg)

        protoTracks = f"{prefix}seed-protoTracks"
        s.addAlgorithm(
            acts.examples.SeedsToProtoTracks(
                level=logLevel,
                inputSeeds=f"{prefix}estimatedseeds",
                outputProtoTracks=protoTracks,
            )
        )

        tracks = f"{prefix}seed-tracks"
        s.addAlgorithm(
            acts.examples.SeedsToTracks(
                level=logLevel,
                inputSeeds=f"{prefix}estimatedseeds",
                inputTrackParameters=f"{prefix}estimatedparameters",
                outputTracks=tracks,
                trackingGeometry=trackingGeometry,
            )
        )

        s.addAlgorithm(
            acts.examples.TrackTruthMatcher(
                level=logLevel,
                inputTracks=tracks,
                inputParticles=selectedParticles,
                inputMeasurementParticlesMap="measurement_particles_map",
                outputTrackParticleMatching=f"{prefix}seed_particle_matching",
                outputParticleTrackMatching=f"{prefix}particle_seed_matching",
                matchingRatio=1.0,
                doubleMatching=False,
            )
        )

        if outputDirRoot is not None:
            addSeedPerformanceWriters(
                s,
                outputDirRoot,
                tracks,
                protoTracks,
                selectedParticles,
                inputParticles,
                parEstimateAlg.config.outputTrackParameters,
                logLevel,
                prefix=prefix,
            )

            if trackParameterPerformance:
                # the estimate sits on the bottom space point's sensor and has
                # to be moved to a common surface to be comparable to truth.
                # `first` because only the innermost state carries parameters.
                extrapolatedTracks = f"{prefix}seed-tracks-perigee"
                s.addAlgorithm(
                    acts.examples.TrackExtrapolationAlgorithm(
                        level=logLevel,
                        inputTracks=tracks,
                        outputTracks=extrapolatedTracks,
                        targetSurface=acts.Surface.createPerigee(acts.Vector3(0, 0, 0)),
                        trackingGeometry=trackingGeometry,
                        magneticField=field,
                        strategy=acts.examples.TrackExtrapolationStrategy.first,
                    )
                )

                addTrackParameterPerformanceWriter(
                    s,
                    outputDirRoot,
                    tracks=extrapolatedTracks,
                    particles=selectedParticles,
                    trackParticleMatching=f"{prefix}seed_particle_matching",
                    outputName="seedparams",
                    logLevel=logLevel,
                    prefix=prefix,
                )

        if outputDirCsv is not None:
            outputDirCsv = Path(outputDirCsv)

            if not outputDirCsv.exists():
                outputDirCsv.mkdir()

            csvSeedWriter = acts.examples.CsvSeedWriter(
                level=logLevel,
                inputTrackParameters=parEstimateAlg.config.outputTrackParameters,
                inputSeeds=seeds,
                inputSimHits="simhits",
                inputMeasurementParticlesMap="measurement_particles_map",
                inputMeasurementSimHitsMap="measurement_simhits_map",
                outputDir=str(outputDirCsv),
                fileName=str(f"seed.csv"),
            )
            s.addWriter(csvSeedWriter)

    return s


def addGbtsTraining(
    s: acts.examples.Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    magneticField: acts.MagneticFieldProvider,
    selectedParticles: str = "particles_selected",
    geometryFile: str = "gbts_layers.json",
    outputConnectionTable: str = "layer_connection_table.json",
    probThreshold: float = 1e-4,
    doSymmetrization: bool = False,
    useLayerTilt: bool = False,
    minSeedLevel: Optional[int] = None,
    logLevel: acts.logging.Level = None,
):
    logLevel = acts.examples.defaultLogging(s, logLevel)()

    gbtsBinConnectionToolConfig = acts.examples.GbtsBinConnectionToolConfig(
        probThreshold=probThreshold,
        doSymmetrization=doSymmetrization,
    )

    alg = acts.examples.GbtsTrainingAlgorithm(
        level=logLevel,
        inputParticles=selectedParticles,
        inputParticleMeasurementsMap="particle_measurements_map",
        inputMeasurements="measurements",
        inputSimHits="simhits",
        inputMeasurementSimHitsMap="measurement_simhits_map",
        gbtsBinConnectionToolConfig=gbtsBinConnectionToolConfig,
        geometryFileDir=str(geometryFile),
        trackingGeometry=trackingGeometry,
        outputFileDir=str(outputConnectionTable),
        useLayerTilt=useLayerTilt,
        magneticField=magneticField,
        **acts.examples.defaultKWArgs(minSeedLevel=minSeedLevel),
    )

    s.addAlgorithm(alg)
    return alg


def addTruthSmearedSeeding(
    s: acts.examples.Sequencer,
    rnd: Optional[acts.examples.RandomNumbers],
    selectedParticles: str,
    trackSmearingSigmas: TrackSmearingSigmas,
    initialSigmas: Optional[List[float]],
    initialSigmaQoverPt: Optional[float],
    initialSigmaPtRel: Optional[float],
    initialVarInflation: Optional[List[float]],
    particleHypothesis: Optional[acts.ParticleHypothesis],
    logLevel: acts.logging.Level = None,
):
    """adds algorithm that would mimic detector response uncertainties for truth seeding
    For parameters description see addSeeding
    """

    rnd = rnd or acts.examples.RandomNumbers(seed=42)

    trkParamExtractor = acts.examples.ParticleTrackParamExtractor(
        level=logLevel,
        inputParticles=selectedParticles,
        outputTrackParameters="trueparameters",
    )
    s.addAlgorithm(trkParamExtractor)

    # Smearing track parameters
    trkSmear = acts.examples.TrackParameterSmearing(
        level=logLevel,
        inputTrackParameters=trkParamExtractor.config.outputTrackParameters,
        outputTrackParameters="estimatedparameters",
        randomNumbers=rnd,
        # gaussian sigmas to smear particle parameters
        **acts.examples.defaultKWArgs(
            sigmaLoc0=trackSmearingSigmas.loc0,
            sigmaLoc0PtA=trackSmearingSigmas.loc0PtA,
            sigmaLoc0PtB=trackSmearingSigmas.loc0PtB,
            sigmaLoc1=trackSmearingSigmas.loc1,
            sigmaLoc1PtA=trackSmearingSigmas.loc1PtA,
            sigmaLoc1PtB=trackSmearingSigmas.loc1PtB,
            sigmaTime=trackSmearingSigmas.time,
            sigmaPhi=trackSmearingSigmas.phi,
            sigmaTheta=trackSmearingSigmas.theta,
            sigmaPtRel=trackSmearingSigmas.ptRel,
            initialSigmas=initialSigmas,
            initialSigmaQoverPt=initialSigmaQoverPt,
            initialSigmaPtRel=initialSigmaPtRel,
            initialVarInflation=initialVarInflation,
            particleHypothesis=particleHypothesis,
        ),
    )
    s.addAlgorithm(trkSmear)

    truthTrkFndAlg = acts.examples.TruthTrackFinder(
        level=logLevel,
        inputParticles=selectedParticles,
        inputMeasurements="measurements",
        inputParticleMeasurementsMap="particle_measurements_map",
        inputSimHits="simhits",
        inputMeasurementSimHitsMap="measurement_simhits_map",
        outputProtoTracks="truth_particle_tracks",
    )
    s.addAlgorithm(truthTrkFndAlg)


def addTruthEstimatedSeeding(
    sequence: acts.examples.Sequencer,
    spacePoints: str,
    inputParticles: str,
    particleHypothesis: Optional[acts.ParticleHypothesis] = None,
    logLevel: acts.logging.Level = None,
):
    """adds truth seeding
    For parameters description see addSeeding
    """
    logLevel = acts.examples.defaultLogging(sequence, logLevel)()

    truthSeeding = acts.examples.TruthSeedingAlgorithm(
        level=logLevel,
        inputParticles=inputParticles,
        inputParticleMeasurementsMap="particle_measurements_map",
        inputSpacePoints=spacePoints,
        inputSimHits="simhits",
        inputMeasurementSimHitsMap="measurement_simhits_map",
        outputParticles="truth_seeded_particles",
        outputProtoTracks="truth_seeded_particle_tracks",
        outputSeeds="seeds",
        outputParticleHypotheses="seed_particle_hypotheses",
        **acts.examples.defaultKWArgs(
            particleHypothesis=particleHypothesis,
        ),
    )
    sequence.addAlgorithm(truthSeeding)

    return (
        truthSeeding.config.outputSeeds,
        truthSeeding.config.outputParticleHypotheses,
        truthSeeding.config.outputProtoTracks,
    )


def addSpacePointsMaking(
    sequence: acts.examples.Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    geoSelectionConfigFile: Union[Path, str],
    stripGeoSelectionConfigFile: Union[Path, str],
    logLevel: acts.logging.Level = None,
    prefix: str = "",
    stripVertex: acts.Vector3 = None,
    stripLengthTolerance: float = None,
    stripLengthGapTolerance: float = None,
):
    """adds space points making
    For parameters description see addSeeding

    stripVertex, stripLengthTolerance and stripLengthGapTolerance configure the
    strip space point formation; see Acts::StripSpacePointBuilder.
    """
    import acts.examples.json

    logLevel = acts.examples.defaultLogging(sequence, logLevel)()
    stripOptions = {
        name: value
        for name, value in (
            ("stripVertex", stripVertex),
            ("stripLengthTolerance", stripLengthTolerance),
            ("stripLengthGapTolerance", stripLengthGapTolerance),
        )
        if value is not None
    }
    spAlg = acts.examples.SpacePointMaker(
        level=logLevel,
        inputMeasurements=f"{prefix}measurement_subset",
        outputSpacePoints=f"{prefix}spacepoints",
        trackingGeometry=trackingGeometry,
        geometrySelection=acts.examples.json.readJsonGeometryList(
            str(geoSelectionConfigFile)
        ),
        stripGeometrySelection=(
            acts.examples.json.readJsonGeometryList(str(stripGeoSelectionConfigFile))
            if stripGeoSelectionConfigFile
            else []
        ),
        **stripOptions,
    )
    sequence.addAlgorithm(spAlg)
    return spAlg.config.outputSpacePoints


def addStandardSeeding(
    sequence: acts.examples.Sequencer,
    spacePoints: str,
    seedingAlgorithmConfigArg: SeedingAlgorithmConfigArg,
    seedFinderConfigArg: SeedFinderConfigArg,
    seedFinderOptionsArg: SeedFinderOptionsArg,
    seedFilterConfigArg: SeedFilterConfigArg,
    spacePointGridConfigArg: SpacePointGridConfigArg,
    logLevel: acts.logging.Level = None,
    outputSeeds: str = "seeds",
):
    """adds standard seeding
    For parameters description see addSeeding
    """
    logLevel = acts.examples.defaultLogging(sequence, logLevel)()

    seedFinderConfig = acts.examples.SeedFinderConfig(
        **acts.examples.defaultKWArgs(
            rMin=seedFinderConfigArg.r[0],
            rMax=seedFinderConfigArg.r[1],
            deltaRMin=seedFinderConfigArg.deltaR[0],
            deltaRMax=seedFinderConfigArg.deltaR[1],
            deltaRMinTopSP=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRTopSP[0] is None
                else seedFinderConfigArg.deltaRTopSP[0]
            ),
            deltaRMaxTopSP=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRTopSP[1] is None
                else seedFinderConfigArg.deltaRTopSP[1]
            ),
            deltaRMinBottomSP=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRBottomSP[0] is None
                else seedFinderConfigArg.deltaRBottomSP[0]
            ),
            deltaRMaxBottomSP=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRBottomSP[1] is None
                else seedFinderConfigArg.deltaRBottomSP[1]
            ),
            deltaRMiddleMinSPRange=seedFinderConfigArg.deltaRMiddleSPRange[0],
            deltaRMiddleMaxSPRange=seedFinderConfigArg.deltaRMiddleSPRange[1],
            collisionRegionMin=seedFinderConfigArg.collisionRegion[0],
            collisionRegionMax=seedFinderConfigArg.collisionRegion[1],
            zMin=seedFinderConfigArg.z[0],
            zMax=seedFinderConfigArg.z[1],
            maxSeedsPerSpM=seedFinderConfigArg.maxSeedsPerSpM,
            cotThetaMax=seedFinderConfigArg.cotThetaMax,
            sigmaScattering=seedFinderConfigArg.sigmaScattering,
            radLengthPerSeed=seedFinderConfigArg.radLengthPerSeed,
            minPt=seedFinderConfigArg.minPt,
            impactMax=seedFinderConfigArg.impactMax,
            interactionPointCut=seedFinderConfigArg.interactionPointCut,
            deltaZMax=seedFinderConfigArg.deltaZMax,
            maxPtScattering=seedFinderConfigArg.maxPtScattering,
            zBinEdges=seedFinderConfigArg.zBinEdges,
            zBinsCustomLooping=seedFinderConfigArg.zBinsCustomLooping,
            rRangeMiddleSP=seedFinderConfigArg.rRangeMiddleSP,
            useVariableMiddleSPRange=seedFinderConfigArg.useVariableMiddleSPRange,
            binSizeR=seedFinderConfigArg.binSizeR,
            seedConfirmation=seedFinderConfigArg.seedConfirmation,
            centralSeedConfirmationRange=seedFinderConfigArg.centralSeedConfirmationRange,
            forwardSeedConfirmationRange=seedFinderConfigArg.forwardSeedConfirmationRange,
        ),
    )
    seedFinderOptions = acts.SeedFinderOptions(
        **acts.examples.defaultKWArgs(
            beamPos=(
                acts.Vector2(0.0, 0.0)
                if seedFinderOptionsArg.beamPos == (None, None)
                else acts.Vector2(
                    seedFinderOptionsArg.beamPos[0], seedFinderOptionsArg.beamPos[1]
                )
            ),
            bFieldInZ=seedFinderOptionsArg.bFieldInZ,
        )
    )
    seedFilterConfig = acts.SeedFilterConfig(
        **acts.examples.defaultKWArgs(
            maxSeedsPerSpM=seedFinderConfig.maxSeedsPerSpM,
            deltaRMin=(
                seedFinderConfig.deltaRMin
                if seedFilterConfigArg.deltaRMin is None
                else seedFilterConfigArg.deltaRMin
            ),
            impactWeightFactor=seedFilterConfigArg.impactWeightFactor,
            zOriginWeightFactor=seedFilterConfigArg.zOriginWeightFactor,
            compatSeedWeight=seedFilterConfigArg.compatSeedWeight,
            compatSeedLimit=seedFilterConfigArg.compatSeedLimit,
            numSeedIncrement=seedFilterConfigArg.numSeedIncrement,
            seedWeightIncrement=seedFilterConfigArg.seedWeightIncrement,
            seedConfirmation=seedFilterConfigArg.seedConfirmation,
            centralSeedConfirmationRange=seedFinderConfig.centralSeedConfirmationRange,
            forwardSeedConfirmationRange=seedFinderConfig.forwardSeedConfirmationRange,
            maxSeedsPerSpMConf=seedFilterConfigArg.maxSeedsPerSpMConf,
            maxQualitySeedsPerSpMConf=seedFilterConfigArg.maxQualitySeedsPerSpMConf,
            useDeltaRorTopRadius=seedFilterConfigArg.useDeltaRorTopRadius,
        )
    )

    gridConfig = acts.SpacePointGridConfig(
        **acts.examples.defaultKWArgs(
            minPt=seedFinderConfig.minPt,
            rMax=(
                seedFinderConfig.rMax
                if spacePointGridConfigArg.rMax is None
                else spacePointGridConfigArg.rMax
            ),
            zMax=seedFinderConfig.zMax,
            zMin=seedFinderConfig.zMin,
            deltaRMax=(
                seedFinderConfig.deltaRMax
                if spacePointGridConfigArg.deltaRMax is None
                else spacePointGridConfigArg.deltaRMax
            ),
            cotThetaMax=seedFinderConfig.cotThetaMax,
            phiMin=spacePointGridConfigArg.phi[0],
            phiMax=spacePointGridConfigArg.phi[1],
            maxPhiBins=spacePointGridConfigArg.maxPhiBins,
            impactMax=spacePointGridConfigArg.impactMax,
            zBinEdges=spacePointGridConfigArg.zBinEdges,
            phiBinDeflectionCoverage=spacePointGridConfigArg.phiBinDeflectionCoverage,
        )
    )

    gridOptions = acts.SpacePointGridOptions(
        **acts.examples.defaultKWArgs(
            bFieldInZ=seedFinderOptions.bFieldInZ,
        )
    )

    seedingAlg = acts.examples.SeedingAlgorithm(
        level=logLevel,
        inputSpacePoints=spacePoints,
        outputSeeds=outputSeeds,
        **acts.examples.defaultKWArgs(
            allowSeparateRMax=seedingAlgorithmConfigArg.allowSeparateRMax,
            zBinNeighborsTop=seedingAlgorithmConfigArg.zBinNeighborsTop,
            zBinNeighborsBottom=seedingAlgorithmConfigArg.zBinNeighborsBottom,
            numPhiNeighbors=seedingAlgorithmConfigArg.numPhiNeighbors,
            useExtraCuts=seedingAlgorithmConfigArg.useExtraCuts,
        ),
        gridConfig=gridConfig,
        gridOptions=gridOptions,
        seedFilterConfig=seedFilterConfig,
        seedFinderConfig=seedFinderConfig,
        seedFinderOptions=seedFinderOptions,
    )
    sequence.addAlgorithm(seedingAlg)

    return seedingAlg.config.outputSeeds


def addGridTripletSeeding(
    sequence: acts.examples.Sequencer,
    spacePoints: str,
    seedingAlgorithmConfigArg: SeedingAlgorithmConfigArg,
    seedFinderConfigArg: SeedFinderConfigArg,
    seedFinderOptionsArg: SeedFinderOptionsArg,
    seedFilterConfigArg: SeedFilterConfigArg,
    spacePointGridConfigArg: SpacePointGridConfigArg,
    logLevel: acts.logging.Level = None,
    outputSeeds: str = "seeds",
    inputVertices: str = "",
    vertexZNSigma: float = 3.0,
    vertexZMargin: float = 0.0,
):
    """adds grid triplet seeding
    For parameters description see addSeeding
    """
    logLevel = acts.examples.defaultLogging(sequence, logLevel)()

    seedingAlg = acts.examples.GridTripletSeedingAlgorithm(
        level=logLevel,
        inputSpacePoints=spacePoints,
        outputSeeds=outputSeeds,
        inputVertices=inputVertices,
        vertexZNSigma=vertexZNSigma,
        vertexZMargin=vertexZMargin,
        **acts.examples.defaultKWArgs(
            bFieldInZ=seedFinderOptionsArg.bFieldInZ,
            minPt=seedFinderConfigArg.minPt,
            cotThetaMax=seedFinderConfigArg.cotThetaMax,
            impactMax=seedFinderConfigArg.impactMax,
            deltaRMin=seedFinderConfigArg.deltaR[0],
            deltaRMax=seedFinderConfigArg.deltaR[1],
            deltaRMinTop=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRTopSP[0] is None
                else seedFinderConfigArg.deltaRTopSP[0]
            ),
            deltaRMaxTop=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRTopSP[1] is None
                else seedFinderConfigArg.deltaRTopSP[1]
            ),
            deltaRMinBottom=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRBottomSP[0] is None
                else seedFinderConfigArg.deltaRBottomSP[0]
            ),
            deltaRMaxBottom=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRBottomSP[1] is None
                else seedFinderConfigArg.deltaRBottomSP[1]
            ),
            rMin=seedFinderConfigArg.r[0],
            rMax=seedFinderConfigArg.r[1],
            zMin=seedFinderConfigArg.z[0],
            zMax=seedFinderConfigArg.z[1],
            phiMin=spacePointGridConfigArg.phi[0],
            phiMax=spacePointGridConfigArg.phi[1],
            phiBinDeflectionCoverage=spacePointGridConfigArg.phiBinDeflectionCoverage,
            maxPhiBins=spacePointGridConfigArg.maxPhiBins,
            zBinEdges=(
                spacePointGridConfigArg.zBinEdges
                if spacePointGridConfigArg.zBinEdges is not None
                else seedFinderConfigArg.zBinEdges
            ),
            zBinsCustomLooping=seedFinderConfigArg.zBinsCustomLooping,
            rMinMiddle=seedFinderConfigArg.rMinMiddle,
            rMaxMiddle=seedFinderConfigArg.rMaxMiddle,
            useVariableMiddleSPRange=seedFinderConfigArg.useVariableMiddleSPRange,
            rRangeMiddleSP=seedFinderConfigArg.rRangeMiddleSP,
            deltaRMiddleMinSPRange=seedFinderConfigArg.deltaRMiddleSPRange[0],
            deltaRMiddleMaxSPRange=seedFinderConfigArg.deltaRMiddleSPRange[1],
            # deltaZ is a signed doublet cut (DoubletSeedFinder.cpp); deltaZMax
            # alone historically meant "maximum |deltaZ|", so when deltaZMin is
            # not given explicitly it defaults to -deltaZMax rather than the
            # C++ default of -inf, to keep the cut symmetric.
            deltaZMin=(
                seedFinderConfigArg.deltaZMin
                if seedFinderConfigArg.deltaZMin is not None
                else (
                    -seedFinderConfigArg.deltaZMax
                    if seedFinderConfigArg.deltaZMax is not None
                    else None
                )
            ),
            deltaZMax=seedFinderConfigArg.deltaZMax,
            interactionPointCut=seedFinderConfigArg.interactionPointCut,
            collisionRegionMin=seedFinderConfigArg.collisionRegion[0],
            collisionRegionMax=seedFinderConfigArg.collisionRegion[1],
            helixCutTolerance=seedFinderConfigArg.helixCutTolerance,
            sigmaScattering=seedFinderConfigArg.sigmaScattering,
            radLengthPerSeed=seedFinderConfigArg.radLengthPerSeed,
            toleranceParam=seedFinderConfigArg.toleranceParam,
            deltaInvHelixDiameter=seedFilterConfigArg.deltaInvHelixDiameter,
            compatSeedWeight=seedFilterConfigArg.compatSeedWeight,
            impactWeightFactor=seedFilterConfigArg.impactWeightFactor,
            zOriginWeightFactor=seedFilterConfigArg.zOriginWeightFactor,
            maxSeedsPerSpM=seedFinderConfigArg.maxSeedsPerSpM,
            compatSeedLimit=seedFilterConfigArg.compatSeedLimit,
            seedWeightIncrement=seedFilterConfigArg.seedWeightIncrement,
            numSeedIncrement=seedFilterConfigArg.numSeedIncrement,
            seedConfirmation=seedFinderConfigArg.seedConfirmation,
            centralSeedConfirmationRange=seedFinderConfigArg.centralSeedConfirmationRange,
            forwardSeedConfirmationRange=seedFinderConfigArg.forwardSeedConfirmationRange,
            maxSeedsPerSpMConf=seedFilterConfigArg.maxSeedsPerSpMConf,
            maxQualitySeedsPerSpMConf=seedFilterConfigArg.maxQualitySeedsPerSpMConf,
            useDeltaRinsteadOfTopRadius=seedFilterConfigArg.useDeltaRorTopRadius,
            useTimeDoubletCut=seedFinderConfigArg.useTimeDoubletCut,
            doubletTimeCutNSigma=seedFinderConfigArg.doubletTimeCutNSigma,
            useTimeTripletCut=seedFinderConfigArg.useTimeTripletCut,
            tripletTimeChi2Max=seedFinderConfigArg.tripletTimeChi2Max,
            useExtraCuts=seedingAlgorithmConfigArg.useExtraCuts,
            numPhiNeighbors=seedingAlgorithmConfigArg.numPhiNeighbors,
            zBinNeighborsTop=seedingAlgorithmConfigArg.zBinNeighborsTop,
            zBinNeighborsBottom=seedingAlgorithmConfigArg.zBinNeighborsBottom,
        ),
    )
    sequence.addAlgorithm(seedingAlg)

    return seedingAlg.config.outputSeeds


def addOrthogonalTripletSeeding(
    sequence: acts.examples.Sequencer,
    spacePoints: str,
    seedingAlgorithmConfigArg: SeedingAlgorithmConfigArg,
    seedFinderConfigArg: SeedFinderConfigArg,
    seedFinderOptionsArg: SeedFinderOptionsArg,
    seedFilterConfigArg: SeedFilterConfigArg,
    spacePointGridConfigArg: SpacePointGridConfigArg,
    logLevel: acts.logging.Level = None,
    outputSeeds: str = "seeds",
):
    """adds orthogonal triplet seeding
    For parameters description see addSeeding
    """
    logLevel = acts.examples.defaultLogging(sequence, logLevel)()

    seedingAlg = acts.examples.OrthogonalTripletSeedingAlgorithm(
        level=logLevel,
        inputSpacePoints=spacePoints,
        outputSeeds=outputSeeds,
        **acts.examples.defaultKWArgs(
            bFieldInZ=seedFinderOptionsArg.bFieldInZ,
            minPt=seedFinderConfigArg.minPt,
            cotThetaMax=seedFinderConfigArg.cotThetaMax,
            impactMax=seedFinderConfigArg.impactMax,
            deltaRMin=seedFinderConfigArg.deltaR[0],
            deltaRMax=seedFinderConfigArg.deltaR[1],
            deltaRMinTop=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRTopSP[0] is None
                else seedFinderConfigArg.deltaRTopSP[0]
            ),
            deltaRMaxTop=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRTopSP[1] is None
                else seedFinderConfigArg.deltaRTopSP[1]
            ),
            deltaRMinBottom=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRBottomSP[0] is None
                else seedFinderConfigArg.deltaRBottomSP[0]
            ),
            deltaRMaxBottom=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRBottomSP[1] is None
                else seedFinderConfigArg.deltaRBottomSP[1]
            ),
            rMin=seedFinderConfigArg.r[0],
            rMax=seedFinderConfigArg.r[1],
            zMin=seedFinderConfigArg.z[0],
            zMax=seedFinderConfigArg.z[1],
            phiMin=spacePointGridConfigArg.phi[0],
            phiMax=spacePointGridConfigArg.phi[1],
            # Note: OrthogonalTripletSeedingAlgorithm is KD-tree based and has
            # no grid/bin-finder config (no phiBinDeflectionCoverage,
            # maxPhiBins, zBinEdges, zBinsCustomLooping, zBinNeighborsTop/
            # Bottom, numPhiNeighbors); do not forward those here.
            rMinMiddle=seedFinderConfigArg.rMinMiddle,
            rMaxMiddle=seedFinderConfigArg.rMaxMiddle,
            useVariableMiddleSPRange=seedFinderConfigArg.useVariableMiddleSPRange,
            rRangeMiddleSP=seedFinderConfigArg.rRangeMiddleSP,
            deltaRMiddleMinSPRange=seedFinderConfigArg.deltaRMiddleSPRange[0],
            deltaRMiddleMaxSPRange=seedFinderConfigArg.deltaRMiddleSPRange[1],
            # See addGridTripletSeeding for why deltaZMin falls back to
            # -deltaZMax rather than the C++ default.
            deltaZMin=(
                seedFinderConfigArg.deltaZMin
                if seedFinderConfigArg.deltaZMin is not None
                else (
                    -seedFinderConfigArg.deltaZMax
                    if seedFinderConfigArg.deltaZMax is not None
                    else None
                )
            ),
            deltaZMax=seedFinderConfigArg.deltaZMax,
            interactionPointCut=seedFinderConfigArg.interactionPointCut,
            collisionRegionMin=seedFinderConfigArg.collisionRegion[0],
            collisionRegionMax=seedFinderConfigArg.collisionRegion[1],
            helixCutTolerance=seedFinderConfigArg.helixCutTolerance,
            sigmaScattering=seedFinderConfigArg.sigmaScattering,
            radLengthPerSeed=seedFinderConfigArg.radLengthPerSeed,
            toleranceParam=seedFinderConfigArg.toleranceParam,
            deltaInvHelixDiameter=seedFilterConfigArg.deltaInvHelixDiameter,
            compatSeedWeight=seedFilterConfigArg.compatSeedWeight,
            impactWeightFactor=seedFilterConfigArg.impactWeightFactor,
            zOriginWeightFactor=seedFilterConfigArg.zOriginWeightFactor,
            maxSeedsPerSpM=seedFinderConfigArg.maxSeedsPerSpM,
            compatSeedLimit=seedFilterConfigArg.compatSeedLimit,
            seedWeightIncrement=seedFilterConfigArg.seedWeightIncrement,
            numSeedIncrement=seedFilterConfigArg.numSeedIncrement,
            seedConfirmation=seedFinderConfigArg.seedConfirmation,
            centralSeedConfirmationRange=seedFinderConfigArg.centralSeedConfirmationRange,
            forwardSeedConfirmationRange=seedFinderConfigArg.forwardSeedConfirmationRange,
            maxSeedsPerSpMConf=seedFilterConfigArg.maxSeedsPerSpMConf,
            maxQualitySeedsPerSpMConf=seedFilterConfigArg.maxQualitySeedsPerSpMConf,
            useDeltaRinsteadOfTopRadius=seedFilterConfigArg.useDeltaRorTopRadius,
            useExtraCuts=seedingAlgorithmConfigArg.useExtraCuts,
        ),
    )
    sequence.addAlgorithm(seedingAlg)

    return seedingAlg.config.outputSeeds


def addOrthogonalSeeding(
    sequence: acts.examples.Sequencer,
    spacePoints: str,
    seedFinderConfigArg: SeedFinderConfigArg,
    seedFinderOptionsArg: SeedFinderOptionsArg,
    seedFilterConfigArg: SeedFilterConfigArg,
    logLevel: acts.logging.Level = None,
):
    """adds orthogonal seeding algorithm
    For parameters description see addSeeding
    """
    logLevel = acts.examples.defaultLogging(sequence, logLevel)()
    seedFinderConfig = acts.examples.SeedFinderOrthogonalConfig(
        **acts.examples.defaultKWArgs(
            rMin=seedFinderConfigArg.r[0],
            rMax=seedFinderConfigArg.r[1],
            deltaRMinTopSP=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRTopSP[0] is None
                else seedFinderConfigArg.deltaRTopSP[0]
            ),
            deltaRMaxTopSP=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRTopSP[1] is None
                else seedFinderConfigArg.deltaRTopSP[1]
            ),
            deltaRMinBottomSP=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRBottomSP[0] is None
                else seedFinderConfigArg.deltaRBottomSP[0]
            ),
            deltaRMaxBottomSP=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRBottomSP[1] is None
                else seedFinderConfigArg.deltaRBottomSP[1]
            ),
            collisionRegionMin=seedFinderConfigArg.collisionRegion[0],
            collisionRegionMax=seedFinderConfigArg.collisionRegion[1],
            zMin=seedFinderConfigArg.z[0],
            zMax=seedFinderConfigArg.z[1],
            maxSeedsPerSpM=seedFinderConfigArg.maxSeedsPerSpM,
            cotThetaMax=seedFinderConfigArg.cotThetaMax,
            sigmaScattering=seedFinderConfigArg.sigmaScattering,
            radLengthPerSeed=seedFinderConfigArg.radLengthPerSeed,
            minPt=seedFinderConfigArg.minPt,
            impactMax=seedFinderConfigArg.impactMax,
            deltaPhiMax=seedFinderConfigArg.deltaPhiMax,
            interactionPointCut=seedFinderConfigArg.interactionPointCut,
            deltaZMax=seedFinderConfigArg.deltaZMax,
            maxPtScattering=seedFinderConfigArg.maxPtScattering,
            rRangeMiddleSP=seedFinderConfigArg.rRangeMiddleSP,
            useVariableMiddleSPRange=seedFinderConfigArg.useVariableMiddleSPRange,
            seedConfirmation=seedFinderConfigArg.seedConfirmation,
            centralSeedConfirmationRange=seedFinderConfigArg.centralSeedConfirmationRange,
            forwardSeedConfirmationRange=seedFinderConfigArg.forwardSeedConfirmationRange,
        ),
    )
    seedFinderOptions = acts.SeedFinderOptions(
        **acts.examples.defaultKWArgs(
            beamPos=(
                acts.Vector2(0.0, 0.0)
                if seedFinderOptionsArg.beamPos == (None, None)
                else acts.Vector2(
                    seedFinderOptionsArg.beamPos[0], seedFinderOptionsArg.beamPos[1]
                )
            ),
            bFieldInZ=seedFinderOptionsArg.bFieldInZ,
        )
    )
    seedFilterConfig = acts.SeedFilterConfig(
        **acts.examples.defaultKWArgs(
            maxSeedsPerSpM=seedFinderConfig.maxSeedsPerSpM,
            deltaRMin=(
                seedFinderConfigArg.deltaR[0]
                if seedFilterConfigArg.deltaRMin is None
                else seedFilterConfigArg.deltaRMin
            ),
            impactWeightFactor=seedFilterConfigArg.impactWeightFactor,
            zOriginWeightFactor=seedFilterConfigArg.zOriginWeightFactor,
            compatSeedWeight=seedFilterConfigArg.compatSeedWeight,
            compatSeedLimit=seedFilterConfigArg.compatSeedLimit,
            numSeedIncrement=seedFilterConfigArg.numSeedIncrement,
            seedWeightIncrement=seedFilterConfigArg.seedWeightIncrement,
            seedConfirmation=seedFilterConfigArg.seedConfirmation,
            maxSeedsPerSpMConf=seedFilterConfigArg.maxSeedsPerSpMConf,
            maxQualitySeedsPerSpMConf=seedFilterConfigArg.maxQualitySeedsPerSpMConf,
            useDeltaRorTopRadius=seedFilterConfigArg.useDeltaRorTopRadius,
        )
    )
    seedingAlg = acts.examples.SeedingOrthogonalAlgorithm(
        level=logLevel,
        inputSpacePoints=spacePoints,
        outputSeeds="seeds",
        seedFilterConfig=seedFilterConfig,
        seedFinderConfig=seedFinderConfig,
        seedFinderOptions=seedFinderOptions,
    )
    sequence.addAlgorithm(seedingAlg)

    return seedingAlg.config.outputSeeds


def addHashingSeeding(
    sequence: acts.examples.Sequencer,
    spacePoints: str,
    seedingAlgorithmConfigArg: SeedingAlgorithmConfigArg,
    seedFinderConfigArg: SeedFinderConfigArg,
    seedFinderOptionsArg: SeedFinderOptionsArg,
    seedFilterConfigArg: SeedFilterConfigArg,
    hashingTrainingConfigArg: HashingTrainingConfigArg,
    hashingAlgorithmConfigArg: HashingAlgorithmConfigArg,
    logLevel: acts.logging.Level = None,
    outputSeeds: str = "seeds",
):
    """adds Hashing seeding
    For parameters description see addSeeding docstring
    """
    logLevel = acts.examples.defaultLogging(sequence, logLevel)()
    from acts.examples.hashing import HashingPrototypeSeedingAlgorithm

    seedingAlg = HashingPrototypeSeedingAlgorithm(
        level=logLevel,
        inputSpacePoints=spacePoints,
        outputSeeds=outputSeeds,
        outputBuckets="spacepoint_buckets",
        **acts.examples.defaultKWArgs(
            bFieldInZ=seedFinderOptionsArg.bFieldInZ,
            minPt=seedFinderConfigArg.minPt,
            cotThetaMax=seedFinderConfigArg.cotThetaMax,
            impactMax=seedFinderConfigArg.impactMax,
            deltaRMin=seedFinderConfigArg.deltaR[0],
            deltaRMax=seedFinderConfigArg.deltaR[1],
            deltaRMinTop=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRTopSP[0] is None
                else seedFinderConfigArg.deltaRTopSP[0]
            ),
            deltaRMaxTop=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRTopSP[1] is None
                else seedFinderConfigArg.deltaRTopSP[1]
            ),
            deltaRMinBottom=(
                seedFinderConfigArg.deltaR[0]
                if seedFinderConfigArg.deltaRBottomSP[0] is None
                else seedFinderConfigArg.deltaRBottomSP[0]
            ),
            deltaRMaxBottom=(
                seedFinderConfigArg.deltaR[1]
                if seedFinderConfigArg.deltaRBottomSP[1] is None
                else seedFinderConfigArg.deltaRBottomSP[1]
            ),
            rMin=seedFinderConfigArg.r[0],
            interactionPointCut=seedFinderConfigArg.interactionPointCut,
            collisionRegionMin=seedFinderConfigArg.collisionRegion[0],
            collisionRegionMax=seedFinderConfigArg.collisionRegion[1],
            helixCutTolerance=None,
            sigmaScattering=seedFinderConfigArg.sigmaScattering,
            radLengthPerSeed=seedFinderConfigArg.radLengthPerSeed,
            toleranceParam=None,
            deltaInvHelixDiameter=None,
            compatSeedWeight=seedFilterConfigArg.compatSeedWeight,
            impactWeightFactor=seedFilterConfigArg.impactWeightFactor,
            zOriginWeightFactor=seedFilterConfigArg.zOriginWeightFactor,
            maxSeedsPerSpM=seedFinderConfigArg.maxSeedsPerSpM,
            compatSeedLimit=seedFilterConfigArg.compatSeedLimit,
            seedWeightIncrement=seedFilterConfigArg.seedWeightIncrement,
            numSeedIncrement=seedFilterConfigArg.numSeedIncrement,
            seedConfirmation=seedFinderConfigArg.seedConfirmation,
            centralSeedConfirmationRange=seedFinderConfigArg.centralSeedConfirmationRange,
            forwardSeedConfirmationRange=seedFinderConfigArg.forwardSeedConfirmationRange,
            maxSeedsPerSpMConf=seedFilterConfigArg.maxSeedsPerSpMConf,
            maxQualitySeedsPerSpMConf=seedFilterConfigArg.maxQualitySeedsPerSpMConf,
            useDeltaRinsteadOfTopRadius=seedFilterConfigArg.useDeltaRorTopRadius,
            useExtraCuts=seedingAlgorithmConfigArg.useExtraCuts,
            annoySeed=hashingTrainingConfigArg.annoySeed,
            f=hashingTrainingConfigArg.f,
            bucketSize=hashingAlgorithmConfigArg.bucketSize,
            zBins=hashingAlgorithmConfigArg.zBins,
            phiBins=hashingAlgorithmConfigArg.phiBins,
            layerRMin=None,
            layerRMax=None,
            layerZMin=None,
            layerZMax=None,
        ),
    )
    sequence.addAlgorithm(seedingAlg)

    return seedingAlg.config.outputSeeds, seedingAlg.config.outputBuckets


def addHoughTransformSeeding(
    sequence: acts.examples.Sequencer,
    config: acts.examples.HoughTransformSeeder.Config,
    logLevel: acts.logging.Level = None,
):
    """
    Configures HoughTransform (HT) for seeding, instead of extra proxy config objects it takes
    directly the HT example algorithm config.
    """
    logLevel = acts.examples.defaultLogging(sequence, logLevel)()
    ht = acts.examples.HoughTransformSeeder(config=config, level=logLevel)
    sequence.addAlgorithm(ht)
    # potentially HT can be extended to also produce seeds, but it is not implemented yet
    # configuration option (outputSeeds) exists
    return ht.config.outputSeeds


def addAdaptiveHoughTransformSeeding(
    sequence: acts.examples.Sequencer,
    config: acts.examples.AdaptiveHoughTransformSeeder.Config,
    logLevel: acts.logging.Level = None,
):
    """
    Configures AdaptiveHoughTransform (AHT) for seeding, instead of extra proxy config objects it takes
    directly the AHT example algorithm config.
    """
    logLevel = acts.examples.defaultLogging(sequence, logLevel)()
    ht = acts.examples.AdaptiveHoughTransformSeeder(config=config, level=logLevel)
    sequence.addAlgorithm(ht)
    # potentially HT can be extended to also produce proto-tracks, but it is not implemented yet
    # configuration option (outputSeeds) exists and is used
    return ht.config.outputSeeds


def addGbtsSeeding(
    sequence: acts.examples.Sequencer,
    spacePoints: str,
    seedFinderConfigArg: SeedFinderConfigArg,
    seedFinderOptionsArg: SeedFinderOptionsArg,
    trackingGeometry: acts.TrackingGeometry,
    logLevel: acts.logging.Level = None,
    layerMappingConfigFile: Union[Path, str] = None,
    connectorInputConfigFile: Union[Path, str] = None,
    lutInputConfigFile: Optional[Union[Path, str]] = None,
    gbtsConfigArg: GbtsConfigArg = GbtsConfigArg(),
    outputSeeds: str = "seeds",
    outputFreeParameters: Optional[str] = None,
    magneticField: Optional[acts.MagneticFieldProvider] = None,
):
    """Gbts seeding"""

    logLevel = acts.examples.defaultLogging(sequence, logLevel)()
    layerMappingFile = str(layerMappingConfigFile)  # turn path into string
    connectorInputFileStr = str(connectorInputConfigFile)
    lutInputConfigFileStr = str(lutInputConfigFile)
    seedFinderConfig = gbtsConfigArg.seederConfig
    if seedFinderConfig is None:
        seedFinderConfig = acts.examples.GraphBasedSeedingConfig()

    graphConfig = gbtsConfigArg.graphConfig
    if graphConfig is None:
        graphConfig = acts.examples.GbtsGraphBuilderConfig(
            **acts.examples.defaultKWArgs(
                minPt=seedFinderConfigArg.minPt,
            ),
        )

    seedingAlg = acts.examples.GraphBasedSeedingAlgorithm(
        level=logLevel,
        inputSpacePoints=spacePoints,
        outputSeeds=outputSeeds,
        seedFinderConfig=seedFinderConfig,
        graphConfig=graphConfig,
        layerMappingFile=layerMappingFile,
        connectorInputFile=connectorInputFileStr,
        lutInputFile=lutInputConfigFileStr,
        trackingGeometry=trackingGeometry,
        inputClusters="clusters",
        **acts.examples.defaultKWArgs(
            bFieldInZ=seedFinderOptionsArg.bFieldInZ,
            collisionRegionMin=seedFinderConfigArg.collisionRegion[0],
            collisionRegionMax=seedFinderConfigArg.collisionRegion[1],
            useAdaptiveCuts=gbtsConfigArg.useAdaptiveCuts,
            outputFreeParameters=outputFreeParameters,
            magneticField=magneticField,
        ),
    )

    sequence.addAlgorithm(seedingAlg)
    return seedingAlg.config.outputSeeds


def addSeedPerformanceWriters(
    sequence: acts.examples.Sequencer,
    outputDirRoot: Union[Path, str],
    tracks: str,
    protoTracks: str,
    selectedParticles: str,
    inputParticles: str,
    outputTrackParameters: str,
    logLevel: acts.logging.Level = None,
    prefix: str = "",
):
    """Writes seeding related performance output"""
    customLogLevel = acts.examples.defaultLogging(sequence, logLevel)
    RootPatternRecognitionPerformanceWriter, RootTrackParameterWriter = (
        acts.examples._tryImportRoot(
            "RootPatternRecognitionPerformanceWriter", "RootTrackParameterWriter"
        )
    )
    outputDirRoot = Path(outputDirRoot)
    if not outputDirRoot.exists():
        outputDirRoot.mkdir()

    sequence.addWriter(
        RootPatternRecognitionPerformanceWriter(
            level=customLogLevel(),
            inputTracks=tracks,
            inputParticles=selectedParticles,
            inputTrackParticleMatching=f"{prefix}seed_particle_matching",
            inputParticleTrackMatching=f"{prefix}particle_seed_matching",
            inputParticleMeasurementsMap="particle_measurements_map",
            label="seed",
            filePath=str(outputDirRoot / f"performance_{prefix}seeding.root"),
        )
    )

    sequence.addWriter(
        RootTrackParameterWriter(
            level=customLogLevel(),
            inputTrackParameters=outputTrackParameters,
            inputProtoTracks=protoTracks,
            inputParticles=inputParticles,
            inputSimHits="simhits",
            inputMeasurementParticlesMap="measurement_particles_map",
            inputMeasurementSimHitsMap="measurement_simhits_map",
            filePath=str(outputDirRoot / f"{prefix}estimatedparams.root"),
            treeName="estimatedparams",
        )
    )


def addTrackParameterPerformanceWriter(
    sequence: acts.examples.Sequencer,
    outputDirRoot: Union[Path, str],
    tracks: str,
    particles: str,
    trackParticleMatching: str,
    resPlotToolConfig=None,
    outputName: str = "trackparams",
    logLevel: acts.logging.Level = None,
    prefix: str = "",
):
    """Writes residual/pull performance of the track parameters against truth.

    The tracks are expected to be truth matched and to carry their parameters
    on a common surface already, typically a perigee. A seed estimate sits on
    the bottom space point's sensor and has to be moved there first, see
    `acts.examples.TrackExtrapolationAlgorithm`; comparing on the sensor
    instead would mean expressing the truth particle by a straight-line
    intersection that ignores the bending in between.

    Parameters
    ----------
    trackParticleMatching : str
        Truth matching of `tracks`, e.g. from `acts.examples.TrackTruthMatcher`.
    resPlotToolConfig : Optional[acts.examples.root.ResPlotToolConfig]
        Residual and pull binning. The defaults are cut for fitted tracks, so a
        seed estimate usually needs wider residual axes.
    """
    customLogLevel = acts.examples.defaultLogging(sequence, logLevel)
    RootTrackParameterPerformanceWriter = acts.examples._tryImportRoot(
        "RootTrackParameterPerformanceWriter"
    )

    outputDirRoot = Path(outputDirRoot)
    if not outputDirRoot.exists():
        outputDirRoot.mkdir()

    sequence.addWriter(
        RootTrackParameterPerformanceWriter(
            level=customLogLevel(),
            inputTracks=tracks,
            inputParticles=particles,
            inputTrackParticleMatching=trackParticleMatching,
            filePath=str(outputDirRoot / f"performance_{prefix}{outputName}.root"),
            **acts.examples.defaultKWArgs(
                resPlotToolConfig=resPlotToolConfig,
            ),
        )
    )


acts.examples.NamedTypeArgs(
    config=SeedFilterMLDBScanConfig,
)


def addSeedFilterML(
    s,
    config: SeedFilterMLDBScanConfig = SeedFilterMLDBScanConfig(),
    onnxModelFile: Optional[Union[Path, str]] = None,
    logLevel: Optional[acts.logging.Level] = None,
    outputDirRoot: Optional[Union[Path, str]] = None,
    outputDirCsv: Optional[Union[Path, str]] = None,
) -> None:
    customLogLevel = acts.examples.defaultLogging(s, logLevel)()
    from acts.examples.onnx import SeedFilterMLAlgorithm

    inputParticles = "particles"
    selectedParticles = "particles_selected"
    seeds = "seeds"
    estParams = "estimatedparameters"
    protoTracks = "seed-protoTracks-ML"
    tracks = "seed-tracks-ML"

    filterML = SeedFilterMLAlgorithm(
        level=customLogLevel,
        inputTrackParameters="estimatedparameters",
        inputSeeds="seeds",
        inputSeedFilterNN=onnxModelFile,
        outputTrackParameters="filtered-parameters",
        outputSeeds="filtered-seeds",
        **acts.examples.defaultKWArgs(
            epsilonDBScan=config.epsilonDBScan,
            minPointsDBScan=config.minPointsDBScan,
            minSeedScore=config.minSeedScore,
        ),
    )
    s.addAlgorithm(filterML)
    s.addWhiteboardAlias(seeds, "filtered-seeds")
    s.addWhiteboardAlias("estimatedparameters", "filtered-parameters")

    s.addAlgorithm(
        acts.examples.SeedsToProtoTracks(
            level=customLogLevel,
            inputSeeds=seeds,
            outputProtoTracks=protoTracks,
        )
    )

    s.addAlgorithm(
        acts.examples.ProtoTracksToTracks(
            level=customLogLevel,
            inputProtoTracks=protoTracks,
            inputTrackParameters="estimatedparameters",
            outputTracks=tracks,
        )
    )

    s.addAlgorithm(
        acts.examples.TrackTruthMatcher(
            level=customLogLevel,
            inputTracks=tracks,
            inputParticles=selectedParticles,
            inputMeasurementParticlesMap="measurement_particles_map",
            outputTrackParticleMatching="seed_particle_matching",
            outputParticleTrackMatching="particle_seed_matching",
            matchingRatio=1.0,
            doubleMatching=False,
        )
    )

    if outputDirRoot is not None:
        addSeedPerformanceWriters(
            s,
            outputDirRoot,
            tracks,
            selectedParticles,
            inputParticles,
            estParams,
            customLogLevel,
        )

    if outputDirCsv is not None:
        outputDirCsv = Path(outputDirCsv)

        if not outputDirCsv.exists():
            outputDirCsv.mkdir()

        csvSeedWriter = acts.examples.CsvSeedWriter(
            level=customLogLevel,
            inputTrackParameters=estParams,
            inputSeeds=seeds,
            inputSimHits="simhits",
            inputMeasurementParticlesMap="measurement_particles_map",
            inputMeasurementSimHitsMap="measurement_simhits_map",
            outputDir=str(outputDirCsv),
            fileName=str(f"seed.csv"),
        )
        s.addWriter(csvSeedWriter)

    return s


def addKalmanTracks(
    s: acts.examples.Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    field: acts.MagneticFieldProvider,
    reverseFilteringMomThreshold: float = 0 * u.GeV,
    reverseFilteringCovarianceScaling: float = 100.0,
    inputProtoTracks: str = "truth_particle_tracks",
    multipleScattering: bool = True,
    energyLoss: bool = True,
    clusters: str = None,
    calibrator: acts.examples.MeasurementCalibrator = acts.examples.makePassThroughCalibrator(),
    linkForward: bool = False,
    referenceSurface: acts.Surface = acts.Surface.createPerigee(acts.Vector3(0, 0, 0)),
    useJosephFormulation: bool = False,
    useReferenceTrajectory: bool = False,
    adaptiveStepTolerance: Optional[acts.examples.AdaptiveStepToleranceConfig] = None,
    stepperType: str = "sympy",
    logLevel: Optional[acts.logging.Level] = None,
) -> None:
    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    kalmanOptions = {
        "multipleScattering": multipleScattering,
        "energyLoss": energyLoss,
        "reverseFilteringMomThreshold": reverseFilteringMomThreshold,
        "reverseFilteringCovarianceScaling": reverseFilteringCovarianceScaling,
        "freeToBoundCorrection": acts.examples.FreeToBoundCorrection(False),
        "level": customLogLevel(),
        "chi2Cut": float("inf"),
        "useJosephFormulation": useJosephFormulation,
        "adaptiveStepTolerance": (
            adaptiveStepTolerance
            if adaptiveStepTolerance is not None
            else acts.examples.AdaptiveStepToleranceConfig()
        ),
        "stepperType": stepperType,
    }
    fitFunction = acts.examples.makeKalmanFitterFunction(
        trackingGeometry, field, **kalmanOptions
    )

    if useReferenceTrajectory:
        kalmanOptions = {
            "multipleScattering": multipleScattering,
            "energyLoss": energyLoss,
            "freeToBoundCorrection": acts.examples.FreeToBoundCorrection(False),
            "level": customLogLevel(),
            "useJosephFormulation": useJosephFormulation,
        }
        fitFunction = acts.examples.makeKalmanReferenceTrajectoryFitterFunction(
            trackingGeometry, field, **kalmanOptions
        )

    fitAlg = acts.examples.TrackFittingAlgorithm(
        level=customLogLevel(),
        inputMeasurements="measurements",
        inputProtoTracks=inputProtoTracks,
        inputInitialTrackParameters="estimatedparameters",
        inputClusters=clusters if clusters is not None else "",
        outputTracks="kf_tracks",
        pickTrack=-1,
        fit=fitFunction,
        calibrator=calibrator,
        linkForward=linkForward,
        referenceSurface=referenceSurface,
    )
    s.addAlgorithm(fitAlg)
    s.addWhiteboardAlias("tracks", fitAlg.config.outputTracks)

    matchAlg = acts.examples.TrackTruthMatcher(
        level=customLogLevel(),
        inputTracks=fitAlg.config.outputTracks,
        inputParticles="particles",
        inputMeasurementParticlesMap="measurement_particles_map",
        outputTrackParticleMatching="kf_track_particle_matching",
        outputParticleTrackMatching="kf_particle_track_matching",
        doubleMatching=True,
    )
    s.addAlgorithm(matchAlg)
    s.addWhiteboardAlias(
        "track_particle_matching", matchAlg.config.outputTrackParticleMatching
    )
    s.addWhiteboardAlias(
        "particle_track_matching", matchAlg.config.outputParticleTrackMatching
    )

    return s


def addTruthTrackingGsf(
    s: acts.examples.Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    field: acts.MagneticFieldProvider,
    inputProtoTracks: str = "truth_particle_tracks",
    logLevel: Optional[acts.logging.Level] = None,
) -> None:
    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    # NOTE we specify clampToRange as True to silence warnings in the test about
    # queries to the loss distribution outside the specified range, since no dedicated
    # approximation for the ODD is done yet.
    bha = acts.examples.loadBetheHeitlerApproxFromJson(
        str(
            Path(__file__).resolve().parent.parent.parent.parent
            / "Examples/Configs/betheHeitler_geantSim_cdf_nC6_O5.json"
        ),
        clamp_to_range=True,
        no_change_limit=0.0001,
        single_gaussian_limit=0.002,
    )

    gsfOptions = {
        "betheHeitlerApprox": bha,
        "maxComponents": 12,
        "componentMergeMethod": acts.examples.ComponentMergeMethod.maxWeight,
        "mixtureReductionAlgorithm": acts.examples.MixtureReductionAlgorithm.KLDistance,
        "weightCutoff": 1.0e-4,
        "reverseFilteringCovarianceScaling": 100.0,
        "level": customLogLevel(),
    }

    gsfAlg = acts.examples.TrackFittingAlgorithm(
        level=customLogLevel(),
        inputMeasurements="measurements",
        inputProtoTracks=inputProtoTracks,
        inputInitialTrackParameters="estimatedparameters",
        outputTracks="gsf_tracks",
        pickTrack=-1,
        fit=acts.examples.makeGsfFitterFunction(trackingGeometry, field, **gsfOptions),
        calibrator=acts.examples.makePassThroughCalibrator(),
    )
    s.addAlgorithm(gsfAlg)
    s.addWhiteboardAlias("tracks", gsfAlg.config.outputTracks)

    matchAlg = acts.examples.TrackTruthMatcher(
        level=customLogLevel(),
        inputTracks=gsfAlg.config.outputTracks,
        inputParticles="particles",
        inputMeasurementParticlesMap="measurement_particles_map",
        outputTrackParticleMatching="gsf_track_particle_matching",
        outputParticleTrackMatching="gsf_particle_track_matching",
        doubleMatching=True,
    )
    s.addAlgorithm(matchAlg)
    s.addWhiteboardAlias(
        "track_particle_matching", matchAlg.config.outputTrackParticleMatching
    )
    s.addWhiteboardAlias(
        "particle_track_matching", matchAlg.config.outputParticleTrackMatching
    )

    return s


@acts.examples.NamedTypeArgs(
    trackSelectorConfig=TrackSelectorConfig,
    ckfConfig=CkfConfig,
)
def addCKFTracks(
    s: acts.examples.Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    field: acts.MagneticFieldProvider,
    trackSelectorConfig: Optional[
        Union[TrackSelectorConfig, List[TrackSelectorConfig]]
    ] = None,
    ckfConfig: CkfConfig = CkfConfig(),
    twoWay: bool = True,
    twoWaySmoothing: bool = True,
    reverseSearch: bool = False,
    reverseSearchRZBoundary: Optional[Tuple[float, float]] = None,
    inwardOnlyRZBoundary: Optional[Tuple[float, float]] = None,
    seedParamsEstimation: Optional[acts.examples.SeedParamsEstimator.Config] = None,
    outputDirCsv: Optional[Union[Path, str]] = None,
    outputDirRoot: Optional[Union[Path, str]] = None,
    writeTrackSummary: bool = True,
    writeTrackStates: bool = False,
    writePerformance: bool = True,
    writeCovMat=False,
    writeMatchingDetails: bool = False,
    logLevel: Optional[acts.logging.Level] = None,
    prefix: str = "",
) -> None:
    """This function steers the seeding

    Parameters
    ----------
    s: Sequencer
        the sequencer module to which we add the Seeding steps (returned from addSeeding)
    trackingGeometry : tracking geometry
    field : magnetic field
    outputDirCsv : Path|str, path, None
        the output folder for the Csv output, None triggers no output
    outputDirRoot : Path|str, path, None
        the output folder for ROOT output, None triggers no output
    trackSelectorConfig : TrackSelectorConfig(loc0, loc1, time, eta, absEta, pt, phi, minMeasurements)
        TrackSelector configuration. Each range is specified as a tuple of (min,max).
        Specify as a list(TrackSelectorConfig) for eta-dependent cuts, with binning specified by absEta[1].
        Defaults of no cuts specified in Examples/Algorithms/TruthTracking/ActsExamples/TruthTracking/TrackSelector.hpp
    reverseSearch : bool, False
        search every seed inward first, from its last space point
    reverseSearchRZBoundary : (r, |z|), None
        search a seed inward first if its last space point lies beyond r or |z|
    inwardOnlyRZBoundary : (r, |z|), None
        search a seed inward only if its last space point lies beyond r or |z|
    seedParamsEstimation : SeedParamsEstimator.Config, None
        estimate the initial parameters from the seeds in the track finding, on
        the space point the search starts from, instead of using the estimate
        of `addSeeding`. The reverse search options need it.
    writeTrackSummary : bool, True
        write tracksummary_ckf.root ntuple?
    writeTrackStates : bool, False
        write trackstates_ckf.root ntuple? This can be quite large.
    writePerformance : bool, True
        write performance_fitting_ckf.root and performance_finding_ckf.root ntuples?
    writeCovMat : bool, False
        write covaraiance matrices to tracksummary_ckf.root ntuple?
    """

    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    tslist = (
        []
        if trackSelectorConfig is None
        else (
            [trackSelectorConfig]
            if type(trackSelectorConfig) is TrackSelectorConfig
            else trackSelectorConfig
        )
    )

    if len(tslist) > 1:
        cutSets = []
        for c in tslist:
            defKW = trackSelectorDefaultKWArgs(c)
            defKW.pop("absEtaMax", None)
            cutSets += [acts.TrackSelector.Config(**(defKW))]
    else:
        cutSets = [
            acts.TrackSelector.Config(**(trackSelectorDefaultKWArgs(c))) for c in tslist
        ]

    if len(tslist) == 0:
        trkSelCfg = None
    elif len(tslist) == 1:
        trkSelCfg = cutSets[0]
    else:
        trkSelCfg = acts.TrackSelector.EtaBinnedConfig(
            cutSets=cutSets,
            absEtaEdges=[cutSets[0].absEtaMin] + [c.absEta[1] for c in tslist],
        )

    reverseSearchMinR, reverseSearchMinAbsZ = reverseSearchRZBoundary or (None, None)
    inwardOnlyMinR, inwardOnlyMinAbsZ = inwardOnlyRZBoundary or (None, None)
    directionFromSeed = (
        reverseSearchRZBoundary is not None or inwardOnlyRZBoundary is not None
    )
    if (reverseSearch or directionFromSeed) and seedParamsEstimation is None:
        raise ValueError(
            "The reverse search starts on the last space point of the seed, "
            "which needs seedParamsEstimation"
        )

    # Set up the track finding algorithm with CKF
    # It takes all the source links created from truth hit smearing, seeds from
    # truth particle smearing and source link selection config
    trackFinder = acts.examples.TrackFindingAlgorithm(
        level=customLogLevel(),
        # The chi2 cuts are the cuts for 1D measurements. With
        # chi2CutPerDimension every measurement dimension uses the cut with the
        # same p-value.
        trackStateCreatorCfg=acts.examples.CkfTrackStateCreatorConfig(
            chi2CutOffMeasurement=ckfConfig.chi2CutOffMeasurement,
            chi2CutOffOutlier=ckfConfig.chi2CutOffOutlier,
            maxBranchesPerSurface=ckfConfig.numMeasurementsCutOff,
            chi2CutPerDimension=ckfConfig.chi2CutPerDimension,
        ),
        inputMeasurements=f"{prefix}measurement_subset",
        inputInitialTrackParameters=(
            f"{prefix}estimatedparameters" if seedParamsEstimation is None else ""
        ),
        inputSeeds=(
            f"{prefix}estimatedseeds"
            if ckfConfig.seedDeduplication
            or ckfConfig.stayOnSeed
            or seedParamsEstimation is not None
            else ""
        ),
        outputTracks=f"{prefix}ckf_tracks",
        findTracks=acts.examples.TrackFindingAlgorithm.makeTrackFinderFunction(
            trackingGeometry, field, customLogLevel()
        ),
        findTracksBrem=acts.examples.TrackFindingAlgorithm.makeBremTrackFinderFunction(
            trackingGeometry, field, customLogLevel()
        ),
        **acts.examples.defaultKWArgs(
            trackingGeometry=trackingGeometry,
            magneticField=field,
            trackSelectorCfg=trkSelCfg,
            maxSteps=ckfConfig.maxSteps,
            twoWay=twoWay,
            twoWaySmoothing=twoWaySmoothing,
            seedParamsEstimation=seedParamsEstimation,
            reverseSearch=reverseSearch,
            reverseSearchMinR=reverseSearchMinR,
            reverseSearchMinAbsZ=reverseSearchMinAbsZ,
            inwardOnlyMinR=inwardOnlyMinR,
            inwardOnlyMinAbsZ=inwardOnlyMinAbsZ,
            seedDeduplication=ckfConfig.seedDeduplication,
            seedDeduplicatorCfg=ckfConfig.seedDeduplicatorConfig,
            stayOnSeed=ckfConfig.stayOnSeed,
            pixelVolumeIds=ckfConfig.pixelVolumes,
            stripVolumeIds=ckfConfig.stripVolumes,
            maxPixelHoles=ckfConfig.maxPixelHoles,
            maxStripHoles=ckfConfig.maxStripHoles,
            trimTracks=ckfConfig.trimTracks,
            recordMaterialStates=ckfConfig.recordMaterialStates,
            useJosephFormulation=ckfConfig.useJosephFormulation,
            constrainToVolumeIds=ckfConfig.constrainToVolumes,
            endOfWorldVolumeIds=ckfConfig.endOfWorldVolumes,
        ),
    )
    s.addAlgorithm(trackFinder)
    s.addWhiteboardAlias(f"{prefix}tracks", trackFinder.config.outputTracks)

    matchAlg = acts.examples.TrackTruthMatcher(
        level=customLogLevel(),
        inputTracks=trackFinder.config.outputTracks,
        inputParticles="particles",
        inputMeasurementParticlesMap="measurement_particles_map",
        outputTrackParticleMatching=f"{prefix}ckf_track_particle_matching",
        outputParticleTrackMatching=f"{prefix}ckf_particle_track_matching",
        doubleMatching=True,
    )
    s.addAlgorithm(matchAlg)
    s.addWhiteboardAlias(
        "track_particle_matching", matchAlg.config.outputTrackParticleMatching
    )
    s.addWhiteboardAlias(
        "particle_track_matching", matchAlg.config.outputParticleTrackMatching
    )

    addTrackWriters(
        s,
        name=f"{prefix}ckf",
        tracks=trackFinder.config.outputTracks,
        outputDirCsv=outputDirCsv,
        outputDirRoot=outputDirRoot,
        writeSummary=writeTrackSummary,
        writeStates=writeTrackStates,
        writeFitterPerformance=writePerformance,
        writeMatchingDetails=writeMatchingDetails,
        writeFinderPerformance=writePerformance,
        writeCovMat=writeCovMat,
        logLevel=logLevel,
    )

    return s


def addGx2fTracks(
    s: acts.examples.Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    field: acts.MagneticFieldProvider,
    inputProtoTracks: str = "truth_particle_tracks",
    multipleScattering: bool = False,
    energyLoss: bool = False,
    nUpdateMax: int = 5,
    relChi2changeCutOff: float = 1e-7,
    clusters: str = None,
    calibrator: acts.examples.MeasurementCalibrator = acts.examples.makePassThroughCalibrator(),
    logLevel: Optional[acts.logging.Level] = None,
) -> None:
    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    gx2fOptions = {
        "multipleScattering": multipleScattering,
        "energyLoss": energyLoss,
        "freeToBoundCorrection": acts.examples.FreeToBoundCorrection(False),
        "nUpdateMax": nUpdateMax,
        "relChi2changeCutOff": relChi2changeCutOff,
        "level": customLogLevel(),
    }

    fitAlg = acts.examples.TrackFittingAlgorithm(
        level=customLogLevel(),
        inputMeasurements="measurements",
        inputProtoTracks=inputProtoTracks,
        inputInitialTrackParameters="estimatedparameters",
        inputClusters=clusters if clusters is not None else "",
        outputTracks="gx2f_tracks",
        pickTrack=-1,
        fit=acts.examples.makeGlobalChiSquareFitterFunction(
            trackingGeometry, field, **gx2fOptions
        ),
        calibrator=calibrator,
    )
    s.addAlgorithm(fitAlg)
    s.addWhiteboardAlias("tracks", fitAlg.config.outputTracks)

    matchAlg = acts.examples.TrackTruthMatcher(
        level=customLogLevel(),
        inputTracks=fitAlg.config.outputTracks,
        inputParticles="particles",
        inputMeasurementParticlesMap="measurement_particles_map",
        outputTrackParticleMatching="gx2f_track_particle_matching",
        outputParticleTrackMatching="gx2f_particle_track_matching",
        doubleMatching=True,
    )
    s.addAlgorithm(matchAlg)
    s.addWhiteboardAlias(
        "track_particle_matching", matchAlg.config.outputTrackParticleMatching
    )
    s.addWhiteboardAlias(
        "particle_track_matching", matchAlg.config.outputParticleTrackMatching
    )

    return s


def addTrackWriters(
    s: acts.examples.Sequencer,
    name: str,
    tracks: str = "tracks",
    outputDirCsv: Optional[Union[Path, str]] = None,
    outputDirRoot: Optional[Union[Path, str]] = None,
    writeSummary: bool = True,
    writeStates: bool = False,
    writeFitterPerformance: bool = False,
    writeFinderPerformance: bool = False,
    writeFinderNTuple: bool = False,
    logLevel: Optional[acts.logging.Level] = None,
    writeCovMat=False,
    writeMatchingDetails: bool = False,
    label: str = "track",
):
    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    if outputDirRoot is not None:
        (
            RootTrackSummaryWriter,
            RootTrackStatesWriter,
            RootTrackParameterPerformanceWriter,
            RootPatternRecognitionPerformanceWriter,
            RootTrackFinderNTupleWriter,
        ) = acts.examples._tryImportRoot(
            "RootTrackSummaryWriter",
            "RootTrackStatesWriter",
            "RootTrackParameterPerformanceWriter",
            "RootPatternRecognitionPerformanceWriter",
            "RootTrackFinderNTupleWriter",
        )
        outputDirRoot = Path(outputDirRoot)
        if not outputDirRoot.exists():
            outputDirRoot.mkdir()

        if writeSummary:
            trackSummaryWriter = RootTrackSummaryWriter(
                level=customLogLevel(),
                inputTracks=tracks,
                inputParticles="particles_selected",
                inputTrackParticleMatching="track_particle_matching",
                filePath=str(outputDirRoot / f"tracksummary_{name}.root"),
                treeName="tracksummary",
                writeCovMat=writeCovMat,
            )
            s.addWriter(trackSummaryWriter)

        if writeStates:
            trackStatesWriter = RootTrackStatesWriter(
                level=customLogLevel(),
                inputTracks=tracks,
                inputParticles="particles_selected",
                inputTrackParticleMatching="track_particle_matching",
                inputSimHits="simhits",
                inputMeasurementSimHitsMap="measurement_simhits_map",
                filePath=str(outputDirRoot / f"trackstates_{name}.root"),
                treeName="trackstates",
            )
            s.addWriter(trackStatesWriter)

        if writeFitterPerformance:
            trackParameterPerformanceWriter = RootTrackParameterPerformanceWriter(
                level=customLogLevel(),
                inputTracks=tracks,
                inputParticles="particles_selected",
                inputTrackParticleMatching="track_particle_matching",
                filePath=str(outputDirRoot / f"performance_fitting_{name}.root"),
            )
            s.addWriter(trackParameterPerformanceWriter)

        if writeFinderPerformance:
            trackFinderPerfWriter = RootPatternRecognitionPerformanceWriter(
                level=customLogLevel(),
                inputTracks=tracks,
                inputParticles="particles_selected",
                inputTrackParticleMatching="track_particle_matching",
                inputParticleTrackMatching="particle_track_matching",
                inputParticleMeasurementsMap="particle_measurements_map",
                label=label,
                filePath=str(outputDirRoot / f"performance_finding_{name}.root"),
                writeMatchingDetails=writeMatchingDetails,
            )
            s.addWriter(trackFinderPerfWriter)

        if writeFinderNTuple:
            nTupleWriter = RootTrackFinderNTupleWriter(
                level=customLogLevel(),
                inputTracks="tracks",
                inputParticles="particles_selected",
                inputParticleMeasurementsMap="particle_measurements_map",
                inputTrackParticleMatching="track_particle_matching",
                filePath=str(Path(outputDirRoot) / f"ntuple_finding_{name}.root"),
            )
            s.addWriter(nTupleWriter)

    if outputDirCsv is not None:
        outputDirCsv = Path(outputDirCsv)
        if not outputDirCsv.exists():
            outputDirCsv.mkdir()

        if writeSummary:
            csvWriter = acts.examples.CsvTrackWriter(
                level=customLogLevel(),
                inputTracks=tracks,
                inputMeasurementParticlesMap="measurement_particles_map",
                outputDir=str(outputDirCsv),
                fileName=str(f"tracks_{name}.csv"),
            )
            s.addWriter(csvWriter)

            trackParameterWriter = acts.examples.CsvTrackParameterWriter(
                level=customLogLevel(),
                inputTracks=tracks,
                outputDir=str(outputDirCsv),
                outputStem=str(f"track_parameters_{name}"),
            )
            s.addWriter(trackParameterWriter)


@acts.examples.NamedTypeArgs(
    trackSelectorConfig=TrackSelectorConfig,
)
def addTrackSelection(
    s: acts.examples.Sequencer,
    trackSelectorConfig: TrackSelectorConfig,
    inputTracks: str,
    outputTracks: str,
    logLevel: Optional[acts.logging.Level] = None,
) -> acts.examples.TrackSelectorAlgorithm:
    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    # single cut config for implicit single bin eta configuration
    selectorConfig = acts.TrackSelector.Config(
        **trackSelectorDefaultKWArgs(trackSelectorConfig)
    )

    trackSelector = acts.examples.TrackSelectorAlgorithm(
        level=customLogLevel(),
        inputTracks=inputTracks,
        outputTracks=outputTracks,
        selectorConfig=selectorConfig,
    )

    s.addAlgorithm(trackSelector)

    return trackSelector


GnnBackend = Enum("GnnBackend", "Torch Onnx")


def addGnn(
    s: acts.examples.Sequencer,
    graphConstructor,
    edgeClassifiers: list,
    trackBuilder,
    nodeFeatures: list,
    featureScales: list,
    inputSpacePoints: str = "spacepoints",
    inputClusters: str = "",
    outputDirRoot: Optional[Union[Path, str]] = None,
    device=None,
    shrinkNodes: bool = False,
    retainMemPool: bool = False,
    geometryIdMap=None,
    writeMatchingDetails: bool = False,
    logLevel: Optional[acts.logging.Level] = None,
) -> acts.examples.Sequencer:
    """
    Add GNN track finding with custom stage implementations.

    This is a flexible low-level API that accepts pre-configured GNN stage components.
    For examples of how to configure stages, see gnn_metric_learning.py and gnn_module_map.py.

    Args:
        s: Sequencer to add algorithms to
        graphConstructor: Graph construction stage (TorchMetricLearning, ModuleMapCuda, etc.)
        edgeClassifiers: List of edge classification stages (run sequentially)
        trackBuilder: Track building stage (BoostTrackBuilding, CudaTrackBuilding, etc.)
        nodeFeatures: List of node features to extract from space points/clusters
        featureScales: Scaling factors for each feature
        inputSpacePoints: Name of input space point collection (default: "spacepoints")
        inputClusters: Name of input cluster collection (default: "")
        outputDirRoot: Optional output directory for performance ROOT files
        device: acts.gnn.Device to run the GNN pipeline on (default: acts.gnn.Device.Cuda())
        shrinkNodes: Remove unused nodes before each edge classification step
        retainMemPool: Keep freed memory in the device's default CUDA memory
                       pool instead of releasing it at every synchronization.
                       Affects all users of that pool, for the rest of the process
        geometryIdMap: Athena <-> ACTS geometry identifier map, needed when the
                       measurements are on ACTS surfaces but the module map uses
                       Athena identifiers
        logLevel: Logging level
    """
    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    # Validate that nodeFeatures and featureScales have matching lengths
    if len(nodeFeatures) != len(featureScales):
        raise ValueError(
            f"nodeFeatures and featureScales must have the same length "
            f"(got {len(nodeFeatures)} and {len(featureScales)})"
        )

    if device is None:
        from acts.gnn import Device

        device = Device.Cuda()

    # GNN track finding algorithm
    findingAlg = acts.examples.gnn.TrackFindingAlgorithmGnn(
        level=customLogLevel(),
        inputSpacePoints=inputSpacePoints,
        inputClusters=inputClusters,
        outputProtoTracks="gnn-protoTracks",
        graphConstructor=graphConstructor,
        edgeClassifiers=edgeClassifiers,
        trackBuilder=trackBuilder,
        nodeFeatures=nodeFeatures,
        featureScales=featureScales,
        device=device,
        shrinkNodes=shrinkNodes,
        retainMemPool=retainMemPool,
        geometryIdMap=geometryIdMap,
    )
    s.addAlgorithm(findingAlg)
    s.addWhiteboardAlias("protoTracks", findingAlg.config.outputProtoTracks)

    # Convert proto tracks to tracks
    convAlg = acts.examples.ProtoTracksToTracks(
        level=customLogLevel(),
        inputProtoTracks=findingAlg.config.outputProtoTracks,
        inputMeasurements="measurement_subset",
        outputTracks="gnn-tracks",
    )
    s.addAlgorithm(convAlg)
    s.addWhiteboardAlias("tracks", convAlg.config.outputTracks)

    # Truth matching
    matchAlg = acts.examples.TrackTruthMatcher(
        level=customLogLevel(),
        inputTracks=convAlg.config.outputTracks,
        inputParticles="particles",
        inputMeasurementParticlesMap="measurement_particles_map",
        outputTrackParticleMatching="gnn_track_particle_matching",
        outputParticleTrackMatching="gnn_particle_track_matching",
        doubleMatching=False,
    )
    s.addAlgorithm(matchAlg)
    s.addWhiteboardAlias(
        "track_particle_matching", matchAlg.config.outputTrackParticleMatching
    )
    s.addWhiteboardAlias(
        "particle_track_matching", matchAlg.config.outputParticleTrackMatching
    )

    addTrackWriters(
        s,
        name="gnn",
        tracks=convAlg.config.outputTracks,
        outputDirRoot=outputDirRoot,
        outputDirCsv=None,
        writeFinderPerformance=True,
        writeSummary=False,
        writeFinderNTuple=True,
        writeMatchingDetails=writeMatchingDetails,
    )

    return s


@acts.examples.NamedTypeArgs(
    config=AmbiguityResolutionConfig,
)
def addAmbiguityResolution(
    s,
    config: AmbiguityResolutionConfig = AmbiguityResolutionConfig(),
    tracks: Optional[str] = None,
    outputDirCsv: Optional[Union[Path, str]] = None,
    outputDirRoot: Optional[Union[Path, str]] = None,
    writeTrackSummary: bool = True,
    writeTrackStates: bool = False,
    writePerformance: bool = True,
    writeCovMat=False,
    writeMatchingDetails: bool = False,
    logLevel: Optional[acts.logging.Level] = None,
    prefix: str = "",
) -> None:
    from acts.examples import GreedyAmbiguityResolutionAlgorithm

    if tracks is None:
        tracks = f"{prefix}tracks"

    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    alg = GreedyAmbiguityResolutionAlgorithm(
        level=customLogLevel(),
        inputTracks=tracks,
        outputTracks=f"{prefix}ambi_tracks",
        **acts.examples.defaultKWArgs(
            maximumSharedHits=config.maximumSharedHits,
            nMeasurementsMin=config.nMeasurementsMin,
            maximumIterations=config.maximumIterations,
        ),
    )
    s.addAlgorithm(alg)
    s.addWhiteboardAlias(f"{prefix}tracks", alg.config.outputTracks)

    matchAlg = acts.examples.TrackTruthMatcher(
        level=customLogLevel(),
        inputTracks=alg.config.outputTracks,
        inputParticles="particles",
        inputMeasurementParticlesMap="measurement_particles_map",
        outputTrackParticleMatching=f"{prefix}ambi_track_particle_matching",
        outputParticleTrackMatching=f"{prefix}ambi_particle_track_matching",
        doubleMatching=True,
    )
    s.addAlgorithm(matchAlg)
    s.addWhiteboardAlias(
        "track_particle_matching", matchAlg.config.outputTrackParticleMatching
    )
    s.addWhiteboardAlias(
        "particle_track_matching", matchAlg.config.outputParticleTrackMatching
    )

    addTrackWriters(
        s,
        name=f"{prefix}ambi",
        tracks=alg.config.outputTracks,
        outputDirCsv=outputDirCsv,
        outputDirRoot=outputDirRoot,
        writeSummary=writeTrackSummary,
        writeStates=writeTrackStates,
        writeFitterPerformance=writePerformance,
        writeMatchingDetails=writeMatchingDetails,
        writeFinderPerformance=writePerformance,
        writeCovMat=writeCovMat,
        logLevel=logLevel,
    )

    return s


@acts.examples.NamedTypeArgs(
    config=ScoreBasedAmbiguityResolutionConfig,
)
def addScoreBasedAmbiguityResolution(
    s,
    config: ScoreBasedAmbiguityResolutionConfig = ScoreBasedAmbiguityResolutionConfig(),
    tracks: str = "tracks",
    outputDirCsv: Optional[Union[Path, str]] = None,
    outputDirRoot: Optional[Union[Path, str]] = None,
    ambiVolumeFile: Optional[Union[Path, str]] = None,
    writeTrackSummary: bool = True,
    writeTrackStates: bool = False,
    writePerformance: bool = True,
    writeCovMat=False,
    writeMatchingDetails: bool = False,
    logLevel: Optional[acts.logging.Level] = None,
) -> None:
    from acts.examples import ScoreBasedAmbiguityResolutionAlgorithm

    customLogLevel = acts.examples.defaultLogging(s, acts.logging.INFO)

    algScoreBased = ScoreBasedAmbiguityResolutionAlgorithm(
        level=customLogLevel(),
        inputTracks=tracks,
        configFile=ambiVolumeFile,
        outputTracks="ambiTracksScoreBased",
        **acts.examples.defaultKWArgs(
            minScore=config.minScore,
            minScoreSharedTracks=config.minScoreSharedTracks,
            maxShared=config.maxShared,
            minUnshared=config.minUnshared,
            maxSharedTracksPerMeasurement=config.maxSharedTracksPerMeasurement,
            useAmbiguityScoring=config.useAmbiguityScoring,
        ),
    )
    s.addAlgorithm(algScoreBased)
    s.addWhiteboardAlias("tracks", algScoreBased.config.outputTracks)

    matchAlg = acts.examples.TrackTruthMatcher(
        level=customLogLevel(),
        inputTracks=algScoreBased.config.outputTracks,
        inputParticles="particles",
        inputMeasurementParticlesMap="measurement_particles_map",
        outputTrackParticleMatching="ambi_scorebased_track_particle_matching",
        outputParticleTrackMatching="ambi_scorebased_particle_track_matching",
        doubleMatching=True,
    )
    s.addAlgorithm(matchAlg)
    s.addWhiteboardAlias(
        "track_particle_matching", matchAlg.config.outputTrackParticleMatching
    )
    s.addWhiteboardAlias(
        "particle_track_matching", matchAlg.config.outputParticleTrackMatching
    )

    addTrackWriters(
        s,
        name="ambi_scorebased",
        tracks=algScoreBased.config.outputTracks,
        outputDirCsv=outputDirCsv,
        outputDirRoot=outputDirRoot,
        writeSummary=writeTrackSummary,
        writeStates=writeTrackStates,
        writeFitterPerformance=writePerformance,
        writeMatchingDetails=writeMatchingDetails,
        writeFinderPerformance=writePerformance,
        writeCovMat=writeCovMat,
        logLevel=logLevel,
    )

    return s


@acts.examples.NamedTypeArgs(
    config=AmbiguityResolutionMLConfig,
)
def addAmbiguityResolutionML(
    s,
    config: AmbiguityResolutionMLConfig = AmbiguityResolutionMLConfig(),
    tracks: str = "tracks",
    onnxModelFile: Optional[Union[Path, str]] = None,
    outputDirCsv: Optional[Union[Path, str]] = None,
    outputDirRoot: Optional[Union[Path, str]] = None,
    writeTrackSummary: bool = True,
    writeTrackStates: bool = False,
    writePerformance: bool = True,
    writeCovMat=False,
    writeMatchingDetails: bool = False,
    logLevel: Optional[acts.logging.Level] = None,
) -> None:
    from acts.examples.onnx import AmbiguityResolutionMLAlgorithm
    from acts.examples import GreedyAmbiguityResolutionAlgorithm

    customLogLevel = acts.examples.defaultLogging(s, logLevel)
    algML = AmbiguityResolutionMLAlgorithm(
        level=customLogLevel(),
        inputTracks=tracks,
        inputDuplicateNN=onnxModelFile,
        outputTracks="ambiTracksML",
        **acts.examples.defaultKWArgs(
            nMeasurementsMin=config.nMeasurementsMin,
        ),
    )

    algGreedy = GreedyAmbiguityResolutionAlgorithm(
        level=customLogLevel(),
        inputTracks=algML.config.outputTracks,
        outputTracks="ambiTracksMLGreedy",
        **acts.examples.defaultKWArgs(
            maximumSharedHits=config.maximumSharedHits,
            nMeasurementsMin=config.nMeasurementsMin,
            maximumIterations=config.maximumIterations,
        ),
    )

    s.addAlgorithm(algML)
    s.addAlgorithm(algGreedy)

    s.addWhiteboardAlias("tracks", algGreedy.config.outputTracks)

    matchAlg = acts.examples.TrackTruthMatcher(
        level=customLogLevel(),
        inputTracks=algGreedy.config.outputTracks,
        inputParticles="particles",
        inputMeasurementParticlesMap="measurement_particles_map",
        outputTrackParticleMatching="ambiML_track_particle_matching",
        outputParticleTrackMatching="ambiML_particle_track_matching",
        doubleMatching=True,
    )
    s.addAlgorithm(matchAlg)
    s.addWhiteboardAlias(
        "track_particle_matching", matchAlg.config.outputTrackParticleMatching
    )
    s.addWhiteboardAlias(
        "particle_track_matching", matchAlg.config.outputParticleTrackMatching
    )

    addTrackWriters(
        s,
        name="ambiML",
        tracks=algGreedy.config.outputTracks,
        outputDirCsv=outputDirCsv,
        outputDirRoot=outputDirRoot,
        writeSummary=writeTrackSummary,
        writeStates=writeTrackStates,
        writeFitterPerformance=writePerformance,
        writeMatchingDetails=writeMatchingDetails,
        writeFinderPerformance=writePerformance,
        writeCovMat=writeCovMat,
        logLevel=logLevel,
    )

    return s


@acts.examples.NamedTypeArgs(
    trackSelectorConfig=TrackSelectorConfig,
)
def addVertexFitting(
    s,
    field,
    tracks: Optional[str] = "tracks",
    trackParameters: Optional[str] = None,
    outputProtoVertices: str = "protovertices",
    outputVertices: str = "vertices",
    outputVertexTruthMatching="vertex_truth_matching",
    outputTruthVertexMatching="truth_vertex_matching",
    vertexFinder: VertexFinder = VertexFinder.Truth,
    maxIterations: Optional[int] = None,
    initialVariances: Optional[List[float]] = None,
    useTime: Optional[bool] = False,
    seeder: Optional[
        acts.examples.VertexSeedFinder
    ] = acts.examples.VertexSeedFinder.GaussianSeeder,
    spatialBinExtent: Optional[float] = None,
    temporalBinExtent: Optional[float] = None,
    simultaneousSeeds: Optional[int] = None,
    tracksMaxZinterval: Optional[float] = None,
    spatialWindow: Optional[List[float]] = None,
    temporalWindow: Optional[List[float]] = None,
    trackSelectorConfig: Optional[TrackSelectorConfig] = None,
    writeTrackInfo: bool = False,
    outputDirRoot: Optional[Union[Path, str]] = None,
    outputDirCsv: Optional[Union[Path, str]] = None,
    logLevel: Optional[acts.logging.Level] = None,
) -> None:
    """This function steers the vertex fitting

    Parameters
    ----------
    s: Sequencer
        the sequencer module to which we add the Seeding steps (returned from
        addVertexFitting)
    field : magnetic field
    outputDirRoot : Path|str, path, None
        the output folder for ROOT output, None triggers no output
    outputDirCsv : Path|str, path, None
        the output folder for the CSV output, None triggers no output
    vertexFinder : VertexFinder, Truth
        vertexFinder algorithm: one of Truth, AMVF, Iterative
    seeder : enum member
        determines vertex seeder for AMVF, can be acts.seeder.GaussianSeeder or
        acts.seeder.AdaptiveGridSeeder
    useTime : bool, False
        determines whether time information is used in vertex seeder, finder,
        and fitter
        only implemented for the AMVF and the AdaptiveGridSeeder
    spatialBinExtent : float, None
        spatial bin extent for the AdaptiveGridSeeder
    temporalBinExtent : float, None
        temporal bin extent for the AdaptiveGridSeeder
    logLevel : acts.logging.Level, None
        logging level to override setting given in `s`
    """
    from acts.examples import (
        TruthVertexFinder,
        VertexFitterAlgorithm,
        IterativeVertexFinderAlgorithm,
        AdaptiveMultiVertexFinderAlgorithm,
        CsvVertexWriter,
        VertexTruthMatcher,
    )

    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    if tracks is not None and trackSelectorConfig is not None:
        trackSelector = addTrackSelection(
            s,
            trackSelectorConfig,
            inputTracks=tracks,
            outputTracks="selectedTracksVertexing",
            logLevel=customLogLevel(),
        )
        tracks = trackSelector.config.outputTracks

    if trackParameters is None:
        converter = acts.examples.TracksToParameters(
            level=customLogLevel(),
            inputTracks=tracks,
            outputTrackParameters="selectedTracksParametersVertexing",
        )
        s.addAlgorithm(converter)
        trackParameters = converter.config.outputTrackParameters

    tracks = tracks if tracks is not None else ""
    inputParticles = "particles"
    selectedParticles = "particles_selected"
    inputTruthVertices = "vertices_truth"

    if vertexFinder == VertexFinder.Truth:
        findVertices = TruthVertexFinder(
            level=customLogLevel(),
            inputTracks=tracks,
            inputTrackParticleMatching="track_particle_matching",
            outputProtoVertices=outputProtoVertices,
            excludeSecondaries=True,
        )
        s.addAlgorithm(findVertices)
        fitVertices = VertexFitterAlgorithm(
            level=customLogLevel(),
            inputTrackParameters=trackParameters,
            inputProtoVertices=findVertices.config.outputProtoVertices,
            outputVertices=outputVertices,
            bField=field,
        )
        s.addAlgorithm(fitVertices)
    elif vertexFinder == VertexFinder.Iterative:
        findVertices = IterativeVertexFinderAlgorithm(
            level=customLogLevel(),
            inputTrackParameters=trackParameters,
            outputProtoVertices=outputProtoVertices,
            outputVertices=outputVertices,
            bField=field,
        )
        s.addAlgorithm(findVertices)
    elif vertexFinder == VertexFinder.AMVF:
        findVertices = AdaptiveMultiVertexFinderAlgorithm(
            level=customLogLevel(),
            inputTrackParameters=trackParameters,
            inputTruthParticles=selectedParticles,
            inputTruthVertices=inputTruthVertices,
            outputProtoVertices=outputProtoVertices,
            outputVertices=outputVertices,
            bField=field,
            seedFinder=seeder,
            **acts.examples.defaultKWArgs(
                maxIterations=maxIterations,
                initialVariances=initialVariances,
                useTime=useTime,
                spatialBinExtent=spatialBinExtent,
                temporalBinExtent=temporalBinExtent,
                simultaneousSeeds=simultaneousSeeds,
                tracksMaxZinterval=tracksMaxZinterval,
                temporalWindow=temporalWindow,
                spatialWindow=spatialWindow,
            ),
        )
        s.addAlgorithm(findVertices)
    else:
        raise RuntimeError("Invalid finder argument")

    s.addAlgorithm(
        VertexTruthMatcher(
            level=customLogLevel(),
            inputVertices=outputVertices,
            inputTracks=tracks,
            inputParticles=inputParticles,
            inputTrackParticleMatching="track_particle_matching",
            outputVertexTruthMatching=outputVertexTruthMatching,
            outputTruthVertexMatching=outputTruthVertexMatching,
        )
    )

    if outputDirCsv is not None:
        outputDirCsv = Path(outputDirCsv)
        if not outputDirCsv.exists():
            outputDirCsv.mkdir()
        s.addWriter(
            CsvVertexWriter(
                level=customLogLevel(),
                inputVertices=outputVertices,
                outputDir=str(outputDirCsv),
                outputStem="vertices",
            )
        )

    if outputDirRoot is not None:
        RootVertexNTupleWriter = acts.examples._tryImportRoot("RootVertexNTupleWriter")
        outputDirRoot = Path(outputDirRoot)
        if not outputDirRoot.exists():
            outputDirRoot.mkdir()
        s.addWriter(
            RootVertexNTupleWriter(
                level=customLogLevel(),
                inputVertices=outputVertices,
                inputTracks=tracks,
                inputTruthVertices=inputTruthVertices,
                inputParticles=inputParticles,
                inputSelectedParticles=selectedParticles,
                inputTrackParticleMatching="track_particle_matching",
                inputVertexTruthMatching=outputVertexTruthMatching,
                bField=field,
                writeTrackInfo=writeTrackInfo,
                treeName="vertexing",
                filePath=str(outputDirRoot / "performance_vertexing.root"),
            )
        )

    return s


def addHoughVertexFinding(
    s,
    outputDirRoot: Optional[Union[Path, str]] = None,
    logLevel: Optional[acts.logging.Level] = None,
    inputSpacePoints: Optional[str] = "spacepoints",
    outputVertices: Optional[str] = "fittedHoughVertices",
) -> None:
    from acts.examples import HoughVertexFinderAlgorithm

    customLogLevel = acts.examples.defaultLogging(s, logLevel)

    findHoughVertex = HoughVertexFinderAlgorithm(
        level=customLogLevel(),
        inputSpacePoints=inputSpacePoints,
        outputVertices=outputVertices,
    )
    s.addAlgorithm(findHoughVertex)

    inputParticles = "particles"
    selectedParticles = "particles_selected"
    inputTruthVertices = "vertices_truth"

    if outputDirRoot is not None:
        RootVertexNTupleWriter = acts.examples._tryImportRoot("RootVertexNTupleWriter")
        outputDirRoot = Path(outputDirRoot)
        if not outputDirRoot.exists():
            outputDirRoot.mkdir()

        s.addWriter(
            RootVertexNTupleWriter(
                level=customLogLevel(),
                inputParticles=inputParticles,
                inputSelectedParticles=selectedParticles,
                inputTracks="",
                inputTrackParticleMatching="",
                writeTrackInfo=False,
                inputTruthVertices=inputTruthVertices,
                inputVertices=outputVertices,
                treeName="houghvertexing",
                filePath=str(outputDirRoot / "performance_houghvertexing.root"),
            )
        )

    return s
