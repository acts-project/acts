#!/usr/bin/env python3

#########################
# Demo of how to determine and
# apply equality constraints when
# running alignment fits with
# Millepede-II.
#########################

import os
import argparse
from pathlib import Path

import acts
import acts.mille
import acts.examples

import numpy as np

from acts.examples import Sequencer

from acts.mille import (
    readMillePedeResult,
    runMillePedeSolver,
    generateMillePedeSteeringFile,
    MillePedeEqualityConstraint,
    MillePedeParameterSeed,
    MillePedeSolutionStrategy,
    MillePedeSteeringConfig,
    MillePedeSolverConfig,
)

from millepede_alignment import addAlignmentSandbox
from alignmentExampleUtils import (
    generateRandomisedShifts,
    getTelescopeDetector,
    addMisalignmentDeco,
    addTrackingSequence,
    generateRandomisedShifts,
    addAlignmentCorrections,
)


from telescope_alignment_visualiser import plot_all_modes

from alignment_visualisation import (
    AlignmentResultSeries,
    drawAlignmentResult,
    projectOutConstraints,
    PerformanceScenario,
    drawResiduals,
    drawTrackParameterResiduals,
    drawTrackParameterVsTruth,
)


# Helper class to express an eigenvector in the Millepede alignment
class mpEigenVec:
    def __init__(
        self,
        index: int,
        EV: float,
        labels=None,
        components=None,
        component_dic: dict = {},
    ):
        self.index = index
        self.EV = EV
        if labels is not None and components is not None:
            self.labels = labels
            self.components = components
        elif len(component_dic) > 0:
            self.labels = np.array([l for l in component_dic.keys()], dtype=int)
            self.components = np.array([v for v in component_dic.values()], dtype=float)

    # for printout purposes, suppress all minor components so that the dominant direction
    # becomes immediately visible to the reader
    def prune(self, threshold=0.01):
        relevant = np.where(np.abs(self.components) > threshold)
        return mpEigenVec(
            self.index,
            self.EV,
            self.labels[relevant],
            self.components[relevant]
            / np.linalg.vector_norm(self.components[relevant]),
        )

    # print helper
    def print(self):
        print(
            f"EV # {self.index} with EV {self.EV:.2f} has labels \n   {self.labels}\n and components \n   {np.round(self.components,3)}\n "
        )


# helper function - read back eigenvectors written by MP-II
def readEvFile(fname):
    # The format consists of a header "Eigenvector <INDEX> with eigenvalue <value> "
    # followed by a set of "label  value" pairs, multiple possible pert line.
    with open(fname, "r") as fin:
        evs = []
        theIndex = None
        theVal = None
        elements = {}
        for li in fin.readlines():
            spl = li.split()
            # header line
            if "Eigenvector" in li:
                if theIndex is not None and theVal is not None:
                    evs.append(mpEigenVec(theIndex, theVal, component_dic=elements))
                    elements.clear()
                theIndex = int(spl[1])
                theVal = float(spl[4])
            # part of an ongoing eigenvector - account for multiple pairs per line
            elif len(spl) > 1:
                elements.update(
                    {
                        int(spl[2 * k]): float(spl[2 * k + 1])
                        for k in range(int(len(spl) / 2))
                    }
                )
    return evs


def main():

    logger = acts.getDefaultLogger(
        "MillePedeAlignmentConstraintDemo", acts.logging.INFO
    )
    parser = argparse.ArgumentParser(
        description="MillePede alignment demo with the Telescope Detector and equality constraints"
    )
    parser.add_argument(
        "--output",
        "-o",
        help="Output directory",
        type=Path,
        default=Path.cwd() / "mpali_output_consDemo",
    )
    parser.add_argument(
        "--events", "-n", help="Number of events", type=int, default=2000
    )
    parser.add_argument("--skip", "-s", help="Number of events", type=int, default=0)
    parser.add_argument(
        "--nLayers", "-l", type=int, default=10, help="Number of tracker layers"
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
        "--validPlots",
        "-v",
        nargs="+",
        choices=["corrs", "res", "pars", "diffpars", "modes"],
        default=["corrs", "res", "pars", "diffpars", "modes"],
        help="Validation plots to produce. corrs: Alignment corrections. res: Unbiased hit residuals. pars: Track parameter validation. diffpars: Differential track parameter validation. modes: Weak mode visualisation.",
    )

    parser.add_argument("--nthreads", default=8, help="Number of threads")

    args = parser.parse_args()
    needResiduals = (
        "pars" in args.validPlots
        or "diffpars" in args.validPlots
        or "res" in args.validPlots
    )

    # generate misalignment map
    injectedMisalignments = generateRandomisedShifts(
        layersToTouch=range(args.nLayers),
        amplitudeShift=args.sigmaTranslation,
        amplitudeRot=args.sigmaRotation,
        fixedLayerList=[],
    )

    # book an output folder
    outputDir = args.output
    os.makedirs(outputDir, exist_ok=True)

    # Set file locations for results
    milleBinaryName = outputDir / "MilleBinary.root"
    millePedeSolution = outputDir / "MillePedeAlignment.txt"
    millePedeSolutionSoftMode = outputDir / "MillePedeAlignment.SoftModeCut.txt"
    millePedeEigenvectors = outputDir / "MillePedeEV.txt"
    # More Boilerplate code - for setting up the sequence

    s = Sequencer(
        events=args.events,
        skip=args.skip,
        trackFpes=False,
        numThreads=args.nthreads,
        outputDir=str(outputDir),
    )

    # Can also use zero-field - but not healthy for track covariance.
    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * acts.UnitConstants.T))

    # build the detector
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

    # And add our alignment sandbox
    addAlignmentSandbox(
        s,
        trackingGeometry,
        field,
        fixModules=set(),
        milleOutput=str(milleBinaryName),
        outFileInternalSolving=None,
        outFileDecomposition=None,
    )

    # We do not schedule the solver algorithm.
    # Instead, let's use the MP tooling directly
    # in python via the bindings!

    # run the sequence - generates alignment binary
    s.run()

    ##### First solver run.
    # We pretend we don't know what our tracker is doing.
    # In such a case, it can be instructive to run an
    # Eigendecomposition of the alignment matrix to
    # probe for singular and weak modes.
    # We will do so and then constrain them in a
    # second fit.
    ###########################
    print("\n=== Running initial fit to discover singular modes === ")

    # We already know a trivial 3D translation
    # or rotation of the entire tracker is singular.
    # To save time, lock it down already in
    # iteration 1.
    constraintsStep1 = []
    for j in range(6):
        # build constraints: The sum of all layer movements
        # along each of the three axes must be zero
        # (equivalent: centre of gravity is fixed).
        eqc = MillePedeEqualityConstraint()
        eqc.labelsAndWeights = [(1 + 6 * k + j, 1) for k in range(args.nLayers)]
        eqc.constraint = 0.0
        constraintsStep1.append(eqc)

    # configure the solver and steering file for Millepede.
    # For this example, we use the defaults for everything and
    # only touch the file names
    steerCfgStep1 = MillePedeSteeringConfig(
        inputFiles=[str(milleBinaryName)],
        # the "Diagonalization" strategy performs eigenvector decomposition,
        # which is the diagnostic tool we want.
        strategy=MillePedeSolutionStrategy.Diagonalization,
        # tell MP to give up after one iteration - we do not yet expect
        # it to be able to converge given singular modes.
        extraLines=["subido"],
        constraints=constraintsStep1,
    )
    # generate the steering file
    fnameSteerStep1 = outputDir / "steerStep1.txt"
    generateMillePedeSteeringFile(fnameSteerStep1, steerCfgStep1, logger)

    # and configure the solver to use our steering.
    # Also tell it that it should relocate
    # the eigenvector file to a place where
    # we can pick it up for analysis.
    solverCfgStep1 = MillePedeSolverConfig(
        steeringFile=str(fnameSteerStep1),
        workDir="mpTmpConstraints/Step1",
        evFileName=str(millePedeEigenvectors),
        redirectStdout=str(outputDir / "MillepedeAlignmentStep1.log"),
    )
    # and run the first alignment fit
    runMillePedeSolver(solverCfgStep1, logger)

    # now read back the eigenvectors
    theEVset = readEvFile(millePedeEigenvectors)

    # print the least constrained modes - in a
    # compressed form limited to the leading components.
    # The cut-off value to use can be adjusted - in this example,
    # all "good" eigenmodes are well above 500, while
    # the three remaining singular modes are all below 1.
    theFilteredEv = [e for e in theEVset if e.EV < 500.0]
    print("\n=== Found the following weak / singular modes: ===")
    for thing in theFilteredEv:
        thing.prune(0.03).print()

    # and also make plots of the least constrained eigenmodes
    if "modes" in args.validPlots:
        plot_all_modes(theFilteredEv, args.nLayers, outputDir / "WeakModes")
        print("Please see also 'alignment_mode_XYZ.png' in your working dir")

    # Here, we would usually analyse the result and try to understand the Eigenmodes.
    # In this example, we pretend to have already done this.
    # If you look at the printouts or plots, you will see
    # three additional near-singular modes in addition to
    # the three translations we manually vetoed:
    # - a longitudinal telescope mode along y
    # - two transverse telescope (or shear) modes along x/z as function of y

    # For fun, you can disable the constraints in step 1 and see
    # the global translation / rotation modes appear!

    # now form constraints from the additional discovered modes.
    constraints = []
    for EV in theFilteredEv:
        constraints.append(MillePedeEqualityConstraint())
        # this way, we can automate the constraint creation
        # using the prior problem analysis.
        constraints[-1].labelsAndWeights = [
            (EV.labels[i], EV.components[i]) for i in range(len(EV.components))
        ]
        constraints[-1].constraint = 0.0

    # Now we can run the second and final alignment fit.

    print("\n=== Running second fit to perform the alignment with constraints === ")
    # New steering config - add the newly found extra constraints.
    # This time, we can use the standard "inversion" solver.
    steerCfgStep2 = MillePedeSteeringConfig(
        inputFiles=[str(milleBinaryName)],
        strategy=MillePedeSolutionStrategy.Inversion,
        constraints=constraints + constraintsStep1,
    )
    # generate the steering file
    fnameSteerStep2 = outputDir / "steerStep2.txt"
    generateMillePedeSteeringFile(fnameSteerStep2, steerCfgStep2, logger)

    # and configure the solver
    solverCfgStep2 = MillePedeSolverConfig(
        steeringFile=str(fnameSteerStep2),
        workDir="mpTmpConstraints/Step2",
        resFileName=str(millePedeSolution),
        redirectStdout=str(outputDir / "MillepedeAlignmentStep2.log"),
    )
    # run the final fit
    runMillePedeSolver(solverCfgStep2, logger)

    ###########
    # Finally, let's try an alternative approach:
    # We can effectively suppress singular / weak
    # modes by adding a penalty term to the objective
    # function that inhibits excessive movement.
    # ATLAS calls this soft mode cut, Millepede
    # has a "regularization"
    # setting that is a close analogue.

    print("\n=== Running alignment with soft mode cut === ")

    # Seed all fit parameters with a small pre-sigma that will
    # constrain them. Use different values for translations
    # and rotations to account for their different units
    preSigmas = []
    for label in range(args.nLayers * 6):
        s = MillePedeParameterSeed()
        s.label = 1 + label
        # 100 microns or 2 mrad
        s.preSigma = 0.1 if label % 6 < 3 else 0.002
        preSigmas.append(s)

    # Third steering config - this time using pre-sigmas
    # for regularisation.
    # We again use the standard "inversion" solver.
    steerCfgSoftModeCut = MillePedeSteeringConfig(
        inputFiles=[str(milleBinaryName)],
        strategy=MillePedeSolutionStrategy.Inversion,
        # this enables regularisation.
        # First parameter: Strength
        # Second parameter: Default pre-sigma.
        # The penalty term will take the form
        # <strength> x sum (parameter^2)/pre_sigma^2
        # Here, we use the per-parameter pre-sigmas
        # from above rather than the default value.
        extraLines=["regularisation 1  1."],
        seeds=preSigmas,
    )
    # generate the steering file
    fnameSteerSoftModeCut = outputDir / "steerSoftModeCut.txt"
    generateMillePedeSteeringFile(fnameSteerSoftModeCut, steerCfgSoftModeCut, logger)

    # and configure the solver
    solverCfgSoftMode = MillePedeSolverConfig(
        steeringFile=str(fnameSteerSoftModeCut),
        workDir="mpTmpConstraints/SoftModeCut",
        resFileName=str(millePedeSolutionSoftMode),
        redirectStdout=str(outputDir / "MillepedeAlignmentSoftMode.log"),
    )
    # run the final fit
    runMillePedeSolver(solverCfgSoftMode, logger)

    # read the results - all solvers follow the Millepede convention,
    # so we can read them the same way
    res_MPII_constraints = readMillePedeResult(str(millePedeSolution), logger)
    res_MPII_softMode = readMillePedeResult(str(millePedeSolutionSoftMode), logger)

    injectionForPlots = {}
    for injection in injectedMisalignments:
        injection.addToInjectionMap(injectionForPlots)

    # formats for the alignment result plots
    fmtMP2 = {"fmt": "o", "color": "black", "markersize": 5}
    fmtInjected = {
        "marker": "s",
        "markeredgecolor": "#f31d1d",
        "markerfacecolor": "none",
        "linestyle": "none",
        "markersize": 11,
        "markeredgewidth": 1.6,
    }

    # Package a Millepede-II result with the injection for plotting.
    # The fit can not see the directions blinded by the constraints,
    # so we compare to the injection projected into the permitted sub-space.
    def alignmentSeries(resMillepedeII, usedConstraints):
        return [
            # Millepede-II uses the opposite sign convention
            AlignmentResultSeries.fromMillepede(
                "Millepede-II", resMillepedeII, fmtMP2, sign=-1.0
            ),
            AlignmentResultSeries(
                "Injected" + (", Projected" if len(usedConstraints) > 0 else ""),
                projectOutConstraints(injectionForPlots, usedConstraints),
                fmt=fmtInjected,
            ),
        ]

    if "corrs" in args.validPlots:
        # visualise the outcome!
        drawAlignmentResult(
            alignmentSeries(res_MPII_constraints, constraints + constraintsStep1),
            xLim=(
                -3.0 * args.sigmaTranslation * 1.0e3,
                3.0 * args.sigmaTranslation * 1.0e3,
            ),
            fname=outputDir / "AlignmentWithConstraints",
            extraText=[
                f"ACTS Telescope detector, {args.events} tracks",
                "Alignment with equality constraints",
            ],
        )
        drawAlignmentResult(
            alignmentSeries(res_MPII_softMode, constraintsStep1),
            xLim=(
                -3.0 * args.sigmaTranslation * 1.0e3,
                3.0 * args.sigmaTranslation * 1.0e3,
            ),
            fname=outputDir / "AlignmentWithSoftMode",
            extraText=[
                f"ACTS Telescope detector, {args.events} tracks",
                "Alignment with soft mode cut",
            ],
        )
    if not needResiduals:
        return

    ## Validation: Let's run 3 more event loops
    # - ideal geo
    # - correction via constrained alignment
    # - correction via soft mode alignment

    sIdeal = Sequencer(
        events=args.events,
        skip=args.skip,
        trackFpes=False,
        numThreads=args.nthreads,
        outputDir=str(outputDir),
    )

    addTrackingSequence(
        sIdeal,
        field,
        detector,
        outputDirPerf=outputDir / "Ideal",
        writePerf=needResiduals,
    )
    sIdeal.run()

    sCorrCons = Sequencer(
        events=args.events,
        skip=args.skip,
        trackFpes=False,
        numThreads=args.nthreads,
        outputDir=str(outputDir),
    )
    addMisalignmentDeco(detector, trackingGeometry, injectedMisalignments, sCorrCons)
    addAlignmentCorrections(
        sCorrCons,
        detector,
        trackingGeometry,
        res_MPII_constraints,
        args.nLayers,
        set({}),
        -1.0,
    )
    addTrackingSequence(
        sCorrCons,
        field,
        detector,
        outputDirPerf=outputDir / "CorrCons",
        writePerf=needResiduals,
    )
    sCorrCons.run()

    sCorrSoftMode = Sequencer(
        events=args.events,
        skip=args.skip,
        trackFpes=False,
        numThreads=args.nthreads,
        outputDir=str(outputDir),
    )
    addMisalignmentDeco(
        detector, trackingGeometry, injectedMisalignments, sCorrSoftMode
    )
    addAlignmentCorrections(
        sCorrSoftMode,
        detector,
        trackingGeometry,
        res_MPII_softMode,
        args.nLayers,
        set({}),
        -1.0,
    )
    addTrackingSequence(
        sCorrSoftMode,
        field,
        detector,
        outputDirPerf=outputDir / "CorrSoftMode",
        writePerf=needResiduals,
    )
    sCorrSoftMode.run()

    # now we can compare the results
    # Collect the results from the four loops and compare
    # tracking performance
    scenarios = [
        PerformanceScenario(
            "No Alignment",
            outputDir,
            {"linewidth": 1.6, "color": "r", "histtype": "step"},
        ),
        PerformanceScenario(
            "Alignment - Constraints",
            outputDir / "CorrCons",
            {"linewidth": 1.6, "color": "k", "histtype": "step"},
        ),
        PerformanceScenario(
            "Alignment - SoftMode",
            outputDir / "CorrSoftMode",
            {"linewidth": 1.6, "color": "b", "histtype": "step"},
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
