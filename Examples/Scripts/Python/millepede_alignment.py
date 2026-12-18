#!/usr/bin/env python3

import os
import argparse
import pathlib
from pathlib import Path

import acts
import acts.mille
import acts.examples

from alignment_visualisation import (
    AlignmentResultSeries,
    drawAlignmentResult,
    PerformanceScenario,
    drawResiduals,
    drawTrackParameterResiduals,
    drawTrackParameterVsTruth,
)
import numpy as np

from acts.examples import (
    Sequencer,
)

from acts.examples.alignmentmillepede import (
    MillePedeAlignmentSandbox,
    ActsSolverFromMille,
    MillePedeSolverAlgorithm,
)
from acts.mille import (
    MillePedeSolverConfig,
    readMillePedeResult,
    MillePedeSteeringConfig,
)
from alignmentExampleUtils import (
    telescopeLocal6Dof,
    makeFixedModules,
    generateRandomisedShifts,
    getTelescopeDetector,
    addMisalignmentDeco,
    addTrackingSequence,
    addAlignmentCorrections,
)


# Add the alignment sandbox algorithm
def addAlignmentSandbox(
    s: Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    magField: acts.MagneticFieldProvider,
    fixModules: set,
    inputMeasurements: str = "measurements",
    inputTracks: str = "ckf_tracks",
    logLevel: acts.logging.Level = acts.logging.INFO,
    milleOutput: str = "MilleBinary.root",
    discardUnconstrainedTrackPar: bool = True,
    outFileInternalSolving: str = "ActsInternalAlignment_Result.txt",
    outFileDecomposition: str = "ActsInternalAlignment_Eigenvals.txt",
):
    sandbox = MillePedeAlignmentSandbox(
        level=logLevel,
        milleOutput=milleOutput,
        inputMeasurements=inputMeasurements,
        inputTracks=inputTracks,
        trackingGeometry=trackingGeometry,
        magneticField=magField,
        fixModules=fixModules,
        discardUnconstrainedTrackPar=discardUnconstrainedTrackPar,
        outFileInternalSolving=(
            outFileInternalSolving if outFileInternalSolving is not None else ""
        ),
        outFileDecomposition=(
            outFileDecomposition if outFileDecomposition is not None else ""
        ),
    )
    s.addAlgorithm(sandbox)
    return s


def addMillePedeSolver(
    s: Sequencer,
    steerCfg: MillePedeSteeringConfig,
    solverCfg: MillePedeSolverConfig,
    logLevel: acts.logging.Level = acts.logging.INFO,
):
    solver = MillePedeSolverAlgorithm(
        level=logLevel, solverConfig=solverCfg, steeringConfig=steerCfg
    )
    s.addAlgorithm(solver)
    return s


def addSolverFromMille(
    s: Sequencer,
    trackingGeometry: acts.TrackingGeometry,
    magField: acts.MagneticFieldProvider,
    fixModules: set,
    logLevel: acts.logging.Level = acts.logging.INFO,
    milleInput: str = "MilleBinary.root",
    outFile: str = "ActsAlignmentViaMille.txt",
):

    solver = ActsSolverFromMille(
        level=logLevel,
        milleInput=milleInput,
        trackingGeometry=trackingGeometry,
        magneticField=magField,
        fixModules=fixModules,
        outFile=outFile,
    )
    s.addAlgorithm(solver)
    return s


def main():

    logger = acts.getDefaultLogger("MillePedeResultReader", acts.logging.INFO)

    parser = argparse.ArgumentParser(
        description="MillePede alignment demo with the Telescope Detector"
    )
    parser.add_argument(
        "--output",
        "-o",
        help="Output directory",
        type=pathlib.Path,
        default=pathlib.Path.cwd() / "mpali_output",
    )
    parser.add_argument(
        "--events", "-n", help="Number of events", type=int, default=2000
    )
    parser.add_argument("--skip", "-s", help="Number of events", type=int, default=0)
    parser.add_argument(
        "--nLayers", "-l", type=int, default=10, help="Number of tracker layers"
    )
    parser.add_argument(
        "--fixLayers",
        "-f",
        type=int,
        default=[0, 5, 9],
        nargs="+",
        help="Tracker layers to fix (at least 3 for stable fit!)",
    )
    parser.add_argument(
        "--sigmaTranslation",
        "-t",
        type=float,
        default=50.0e-3,
        help="Sigma of the random module translations per d.o.f",
    )
    parser.add_argument(
        "--sigmaRotation",
        "-r",
        type=float,
        default=5.0e-4,
        help="Sigma of the random module rotations per d.o.f",
    )
    parser.add_argument(
        "--doParResiduals",
        default=True,
        type=bool,
        help="Draw 1D track parameter truth residuals",
    )
    parser.add_argument(
        "--doDiffParResiduals",
        default=False,
        type=bool,
        help="Draw 1D track parameter truth residuals",
    )
    parser.add_argument("--nthreads", default=8, help="Number of threads")
    parser.add_argument(
        "--validPlots",
        "-v",
        nargs="+",
        choices=["corrs", "res", "pars", "diffpars"],
        default=["corrs", "res", "pars", "diffpars"],
        help="Validation plots to produce. corrs: Alignment corrections. res: Unbiased hit residuals. pars: Track parameter validation. diffpars: Differential track parameter validation.",
    )
    args = parser.parse_args()

    needResiduals = (
        "pars" in args.validPlots
        or "diffpars" in args.validPlots
        or "res" in args.validPlots
    )

    # Generate random alignment offsets from the passed
    # parameters
    injectedMisalignments = generateRandomisedShifts(
        layersToTouch=range(args.nLayers),
        amplitudeShift=args.sigmaTranslation,
        amplitudeRot=args.sigmaRotation,
        fixedLayerList=args.fixLayers,
    )

    # book the output dir
    outputDir = args.output
    os.makedirs(outputDir, exist_ok=True)

    # Set file locations for results
    milleBinaryName = outputDir / "MilleBinary.root"
    actsInternalSolution = outputDir / "ActsInternalAlignment.txt"
    actsViaMilleSolution = outputDir / "ActsViaMilleAlignment.txt"
    millePedeSolution = outputDir / "MillePedeAlignment.txt"

    # configure the solver and steering file for Millepede.
    # For this example, we use the defaults for everything and
    # only touch the file names
    solverCfg = MillePedeSolverConfig(
        steeringFile=str(outputDir / "mpsteer.txt"),
        workDir="mpTmp",
        resFileName=str(millePedeSolution),
        redirectStdout=str(outputDir / "MillepedeAlignment.log"),
    )

    steerCfg = MillePedeSteeringConfig(
        inputFiles=[str(milleBinaryName)],
    )

    ##### First (of 3 event loops):
    # Misaligned simulation, nominal geo in reco
    # Will write alignment fit inputs and solve

    s = Sequencer(
        events=args.events,
        skip=args.skip,
        numThreads=args.nthreads,
        # temporarily disabled due to "bug" in
        # space point grid
        trackFpes=False,
        outputDir=str(outputDir),
    )

    # instantiate detector and field

    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * acts.UnitConstants.T))
    detector = getTelescopeDetector(nLayers=args.nLayers)
    trackingGeometry = detector.trackingGeometry()

    # Add a context with the alignment shift - sim and digi will "see" the
    # distorted detector, reconstruction will not
    addMisalignmentDeco(detector, trackingGeometry, injectedMisalignments, s)

    # Add single particle generation, FATRAS, and reco
    # via CKF
    addTrackingSequence(
        s, field, detector, outputDirPerf=outputDir, writePerf=needResiduals
    )

    # Build a list of geoID for the user-fixed layers
    fixedModuleIds = makeFixedModules(args.fixLayers)

    # Add our alignment sandbox (Mille writer,
    # ACTS-internal alignment
    addAlignmentSandbox(
        s,
        trackingGeometry,
        field,
        fixedModuleIds,
        milleOutput=str(milleBinaryName),
        outFileInternalSolving=str(actsInternalSolution),
    )

    # Read back Mille and solve in ACTS
    addSolverFromMille(
        s,
        trackingGeometry,
        field,
        fixedModuleIds,
        milleInput=str(milleBinaryName),
        outFile=str(actsViaMilleSolution),
    )

    # and solve within Millepede
    addMillePedeSolver(
        s,
        solverCfg=solverCfg,
        steerCfg=steerCfg,
    )

    # run first event loop
    s.run()

    # read the results - all solvers follow the Millepede convention,
    # so we can read them the same way
    res_actsInternal = readMillePedeResult(str(actsInternalSolution), logger)
    res_actsViaMille = readMillePedeResult(str(actsViaMilleSolution), logger)
    res_MillepedeII = readMillePedeResult(str(millePedeSolution), logger)

    injectionForPlots = {}
    for injection in injectedMisalignments:
        injection.addToInjectionMap(injectionForPlots)

    # formats for the alignment result plots
    fmtActs = {"fmt": "o", "color": "k", "markersize": 5}
    fmtActsMille = {"fmt": "o", "color": "blue", "markersize": 5}
    fmtInjected = {
        "marker": "s",
        "markeredgecolor": "#f31d1d",
        "markerfacecolor": "none",
        "linestyle": "none",
        "markersize": 11,
        "markeredgewidth": 1.6,
    }
    fmtMP2 = {"fmt": "o", "color": "red", "markersize": 5}

    # package the three solver results and the injection for plotting
    def alignmentSeries(resActsInternal, resActsViaMille, resMillepedeII):
        return [
            AlignmentResultSeries.fromMillepede(
                "ACTS-internal", resActsInternal, fmtActs
            ),
            AlignmentResultSeries.fromMillepede(
                "ACTS via Mille", resActsViaMille, fmtActsMille
            ),
            AlignmentResultSeries("Injected", injectionForPlots, fmt=fmtInjected),
            # Millepede-II uses the opposite sign convention
            AlignmentResultSeries.fromMillepede(
                "ACTS with Millepede-II", resMillepedeII, fmtMP2, sign=-1.0
            ),
        ]

    # visualise the fit outcome!
    if "corrs" in args.validPlots:
        drawAlignmentResult(
            alignmentSeries(res_actsInternal, res_actsViaMille, res_MillepedeII),
            args.fixLayers,
            xLim=(
                -3 * args.sigmaTranslation * 1.0e3,
                3 * args.sigmaTranslation * 1.0e3,
            ),
            extraText=[
                f"ACTS Telescope detector,  {args.events} tracks",
                "Alignment with three fixed layers",
            ],
            fname=outputDir / "AlignmentResult",
        )

    ##### Second (of 3 event loops):
    # Misaligned simulation, alignment corrections in reco
    # Will write alignment fit inputs and solve again,
    # targeting a zero-correction.

    s2 = Sequencer(
        events=args.events,
        skip=args.skip,
        numThreads=args.nthreads,
        trackFpes=False,
        outputDir=str(outputDir / "postFit"),
    )
    # Add a context with the alignment shift - sim and digi will "see" the
    # distorted detector, reconstruction will not
    addMisalignmentDeco(detector, trackingGeometry, injectedMisalignments, s2)

    # Add a reco context with the corrections from the first fit.
    # This will correct the reconstruction for the fitted distortions.
    # The "-1" is to account for Millepede's sign convention.
    addAlignmentCorrections(
        s2,
        detector,
        trackingGeometry,
        res_MillepedeII,
        args.nLayers,
        args.fixLayers,
        -1.0,
    )

    # Add single particle generation, FATRAS,
    # and reco via CKF
    addTrackingSequence(
        s2,
        field,
        detector,
        outputDirPerf=outputDir / "postFit",
        writePerf=needResiduals,
    )

    # Add our alignment sandbox (Mille writer,
    # ACTS-internal alignment
    addAlignmentSandbox(
        s2,
        trackingGeometry,
        field,
        fixedModuleIds,
        milleOutput=str(milleBinaryName),
        outFileInternalSolving=str(actsInternalSolution),
    )

    # Read back Mille and solve in ACTS
    addSolverFromMille(
        s2,
        trackingGeometry,
        field,
        fixedModuleIds,
        milleInput=str(milleBinaryName),
        outFile=str(actsViaMilleSolution),
    )

    # and solve within Millepede
    addMillePedeSolver(
        s2,
        solverCfg=solverCfg,
        steerCfg=steerCfg,
    )
    s2.run()

    res_actsInternal_post = readMillePedeResult(str(actsInternalSolution), logger)
    res_actsViaMille_post = readMillePedeResult(str(actsViaMilleSolution), logger)
    res_MillepedeII_post = readMillePedeResult(str(millePedeSolution), logger)

    # visualise the outcome - should now be close to zero
    if "corrs" in args.validPlots:
        drawAlignmentResult(
            alignmentSeries(
                res_actsInternal_post, res_actsViaMille_post, res_MillepedeII_post
            ),
            args.fixLayers,
            xLim=(
                -3 * args.sigmaTranslation * 1.0e3,
                3 * args.sigmaTranslation * 1.0e3,
            ),
            extraText=[
                f"ACTS Telescope detector,  {args.events} tracks",
                "Alignment with three fixed layers",
                "After alignment corrections",
            ],
            fname=outputDir / "AlignmentResults_PostFit",
        )

    if not needResiduals:
        return
    ##### Final (of 3 event loops):
    # Ideal geometry in both sim and reco
    # Used to obtain "best-case" residuals.

    s3 = Sequencer(
        events=args.events,
        skip=args.skip,
        numThreads=args.nthreads,
        trackFpes=False,
        outputDir=str(outputDir),
    )

    addTrackingSequence(
        s3, field, detector, outputDirPerf=outputDir / "Ideal", writePerf=needResiduals
    )
    s3.run()

    # Collect the results from all three loops and compare
    # tracking performance
    scenarios = [
        PerformanceScenario(
            "Before Alignment",
            outputDir,
            {"linewidth": 1.6, "color": "r", "histtype": "step"},
        ),
        PerformanceScenario(
            "After Alignment",
            outputDir / "postFit",
            {"linewidth": 1.6, "color": "k", "histtype": "step"},
        ),
        PerformanceScenario(
            "Ideal Geometry",
            outputDir / "Ideal",
            {"linewidth": 1.0, "color": "0.85", "histtype": "stepfilled", "zorder": 0},
        ),
    ]
    extraText = ["ACTS Telescope Detector", f"{args.events} Tracks"]

    if "res" in args.validPlots:
        drawResiduals(
            scenarios,
            args.nLayers,
            outputDir / "UnbiasedResiduals",
            extraText=extraText,
        )
    # perigee track parameters w.r.t. truth

    if "pars" in args.validPlots:
        drawTrackParameterResiduals(
            scenarios,
            plotDir=outputDir / "TrackParameterResiduals",
            extraText=extraText,
        )

    if "diffpars" in args.validPlots:
        drawTrackParameterVsTruth(
            scenarios,
            plotDir=outputDir / "TrackParameterVsTruth",
            extraText=extraText,
        )


if __name__ == "__main__":
    main()
