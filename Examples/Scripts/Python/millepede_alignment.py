#!/usr/bin/env python3

from math import modf
from pprint import pprint
from typing import Any
import os
import argparse
import pathlib
from pathlib import Path

import acts
import acts.mille
import acts.examples

from alignment_visualisation import plotAlignImpacts, telescopeDofLabels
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
        outFileInternalSolving=outFileInternalSolving,
        outFileDecomposition=outFileDecomposition,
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


def drawResult(
    paramsActs,
    paramsActsMille,
    paramsMP2,
    truthInjected=None,
    fixedLayers=None,
    fname="AlignmentResults",
    title=None,
    xLim=None,
    extraText=None,
):
    assert len(paramsActs) == len(paramsActsMille) and len(paramsActs) == len(paramsMP2)

    # sort by label index
    actsInfo = np.array([[p.label, p.val, p.sigma] for p in paramsActs], dtype=float)
    actsMilleInfo = np.array(
        [[p.label, p.val, p.sigma] for p in paramsActsMille], dtype=float
    )
    mp2Info = np.array([[p.label, p.val, p.sigma] for p in paramsMP2], dtype=float)

    actsInfo = actsInfo[np.argsort(actsInfo[:, 0])]
    actsMilleInfo = actsMilleInfo[np.argsort(actsMilleInfo[:, 0])]
    mp2Info = mp2Info[np.argsort(mp2Info[:, 0])]
    labels = actsInfo[:, 0]
    central = np.zeros(shape=(4, len(labels)), dtype=float)
    sigma = np.zeros(shape=(4, len(labels)), dtype=float)
    central[0] = actsInfo[:, 1]
    central[1] = actsMilleInfo[:, 1]
    central[3] = mp2Info[:, 1] * -1  # sign convention different
    alphaNumLabels = telescopeDofLabels(labels, fixedLayers)
    if truthInjected is not None:
        for k, v in truthInjected.items():
            central[2, np.where(labels == k)] = v
    sigmaToUpdate = np.where(np.isfinite(actsInfo[:, 2])) and np.where(
        actsInfo[:, 2] > 0
    )
    sigma[0, sigmaToUpdate] = actsInfo[sigmaToUpdate, 2]

    sigmaToUpdate = np.where(np.isfinite(actsMilleInfo[:, 2])) and np.where(
        actsMilleInfo[:, 2] > 0
    )
    sigma[1, sigmaToUpdate] = actsMilleInfo[sigmaToUpdate, 2]

    sigmaToUpdate = np.where(np.isfinite(mp2Info[:, 2])) and np.where(mp2Info[:, 2] > 0)
    sigma[3, sigmaToUpdate] = mp2Info[sigmaToUpdate, 2]

    formatDict = [
        {"label": "ACTS-internal", "fmt": "o", "color": "k", "markersize": 5},
        {"label": "ACTS via Mille", "fmt": "o", "color": "blue", "markersize": 5},
        {
            "label": "Injected",
            "marker": "s",
            "markeredgecolor": "#f31d1d",
            "markerfacecolor": "none",
            "linestyle": "none",
            "markersize": 11,
            "markeredgewidth": 1.6,
        },
        {
            "label": "ACTS with Millepede-II",
            "fmt": "o",
            "color": "red",
            "markersize": 5,
        },
    ]
    plotAlignImpacts(
        alphaNumLabels,
        central,
        sigma,
        formatDict,
        fname,
        title=title,
        xLim=xLim,
        extraText=extraText,
    )


def main():

    # Top level settings
    nLayers = 10
    fixLayers = [0, 5, 9]

    injectedMisalignments = generateRandomisedShifts(
        layersToTouch=range(nLayers),
        amplitudeShift=50.0e-3,
        amplitudeRot=1.0e-4,
        fixedLayerList=fixLayers,
    )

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

    args = parser.parse_args()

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
        steeringFile="mpsteer.txt",
        workDir="mpTmp",
        resFileName=str(millePedeSolution),
        redirectStdout=str(outputDir / "MillepedeAlignment.log"),
    )

    steerCfg = MillePedeSteeringConfig(
        inputFiles=[str(milleBinaryName)],
    )

    # More Boilerplate code - for setting up the sequence

    s = Sequencer(
        events=args.events,
        skip=args.skip,
        numThreads=8,
        trackFpes=False,
        outputDir=str(outputDir),
    )

    # Can also use zero-field - but not healthy for track covariance.
    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * acts.UnitConstants.T))

    detector = getTelescopeDetector(nLayers=nLayers)

    trackingGeometry = detector.trackingGeometry()

    # Add a context with the alignment shift - sim and digi will "see" the
    # distorted detector, reconstruction will not
    addMisalignmentDeco(detector, trackingGeometry, injectedMisalignments, s)

    # Add single particle generation, FATRAS, and reco
    # via CKF
    addTrackingSequence(s, field, detector)

    fixedModuleIds = makeFixedModules(fixLayers)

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

    s.run()

    # read the results - all solvers follow the Millepede convention,
    # so we can read them the same way
    res_actsInternal = readMillePedeResult(str(actsInternalSolution), logger)
    res_actsViaMille = readMillePedeResult(str(actsViaMilleSolution), logger)
    res_MillepedeII = readMillePedeResult(str(millePedeSolution), logger)

    injectionForPlots = {}
    for injection in injectedMisalignments:
        injection.addToInjectionMap(injectionForPlots)

    # visualise the outcome!
    drawResult(
        res_actsInternal,
        res_actsViaMille,
        res_MillepedeII,
        injectionForPlots,
        fixLayers,
        xLim=(-200, 200),
        extraText=[
            f"ACTS Telescope detector,  {args.events} tracks",
            "Alignment with three fixed layers",
        ],
    )


if __name__ == "__main__":
    main()
