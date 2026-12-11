#!/usr/bin/env python3
"""The trackfinding chain: generation of a sample of physmon_samples.py,
simulation, digitization, seeding and CKF, then the ambiguity resolution and
vertexing the chain has. TRACKFINDING holds what runs on each sample; physmon
reads it to know which jobs to run and which of their files to compare.

    physmon_trackfinding.py <outdir> --sample <sample> [--seeding <seeding>]
"""

import tempfile
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import acts
from acts.examples.simulation import (
    addFatras,
    addDigitization,
    addDigiParticleSelection,
    ParticleSelectorConfig,
)
from acts.examples.reconstruction import (
    addSeeding,
    TrackSmearingSigmas,
    SeedFinderConfigArg,
    SeedFinderOptionsArg,
    SeedingAlgorithm,
    GbtsConfigArg,
    CkfConfig,
    addCKFTracks,
    TrackSelectorConfig,
    addAmbiguityResolution,
    AmbiguityResolutionConfig,
    addAmbiguityResolutionML,
    AmbiguityResolutionMLConfig,
    VertexFinder,
    addVertexFitting,
)
from acts.examples.odd import getOpenDataDetectorDirectory

from physmon_common import SRC_DIR, copyOutputs, makeSetup, selectedSeedings
from physmon_samples import SAMPLES

u = acts.UnitConstants

# ---- every chain -------------------------------------------------------------

# Starting uncertainties of the estimated seed parameters, the same in every
# trackfinding chain.
SEED_PARAMETER_SIGMAS = dict(
    initialSigmas=[
        1 * u.mm,
        1 * u.mm,
        1 * u.degree,
        1 * u.degree,
        0 * u.e / u.GeV,
        1 * u.ns,
    ],
    initialSigmaQoverPt=0.1 * u.e / u.GeV,
    initialSigmaPtRel=0.1,
    initialVarInflation=[1.0] * 6,
)

CKF = dict(
    chi2CutOffMeasurement=15.0,
    chi2CutOffOutlier=25.0,
    numMeasurementsCutOff=10,
)

# ---- seeding algorithms ------------------------------------------------------

GBTS_LAYER_MAP = SRC_DIR / "Examples/Configs/odd-gbts-layer-map.json"
GBTS_CONNECTION_TABLE = SRC_DIR / "Examples/Configs/odd-gbts-connection-table.json"


def seedingSettings(seeding):
    """The addSeeding arguments that only this seeding algorithm needs."""
    spreadTriplet = acts.examples.SeedSpacePointSelection.SpreadTriplet
    if seeding == SeedingAlgorithm.TruthSmeared:
        return dict(
            # zero everything so the CKF has a chance to find the measurements
            trackSmearingSigmas=TrackSmearingSigmas(
                loc0=0,
                loc0PtA=0,
                loc0PtB=0,
                loc1=0,
                loc1PtA=0,
                loc1PtB=0,
                time=0,
                phi=0,
                theta=0,
                ptRel=0,
            ),
        )
    if seeding == SeedingAlgorithm.TruthEstimated:
        return dict(paramEstimationSpacePoints=spreadTriplet)
    if seeding == SeedingAlgorithm.Gbts:
        return dict(
            paramEstimationSpacePoints=spreadTriplet,
            layerMappingConfigFile=GBTS_LAYER_MAP,
            connectorInputConfigFile=GBTS_CONNECTION_TABLE,
            gbtsConfigArg=GbtsConfigArg(
                graphConfig=acts.examples.GbtsGraphBuilderConfig(
                    minPt=0.9 * u.GeV,
                    z0HistogramMaxBarrelOrder=-1,
                ),
                useAdaptiveCuts=False,
            ),
            gbtsSeedParameters=True,
        )
    return {}


def hasSeeds(seeding):
    """TruthSmeared starts the CKF from smeared truth parameters, without seeds."""
    return seeding != SeedingAlgorithm.TruthSmeared


# ---- ambiguity solvers and vertexers -----------------------------------------


@dataclass
class PhysmonAmbiguitySolver:
    """
    title     its name in the summary
    add       the ACTS function that adds it to the sequencer, run on the CKF
              tracks
    settings  the further arguments of the function
    """

    title: str
    add: Callable
    settings: dict


AMBISOLVER = PhysmonAmbiguitySolver(
    title="Ambisolver",
    add=addAmbiguityResolution,
    settings=dict(
        config=AmbiguityResolutionConfig(
            maximumSharedHits=3,
            maximumIterations=100000,
            nMeasurementsMin=6,
        ),
    ),
)
AMBISOLVER_ML = PhysmonAmbiguitySolver(
    title="ML ambisolver",
    add=addAmbiguityResolutionML,
    settings=dict(
        config=AmbiguityResolutionMLConfig(
            maximumSharedHits=3, maximumIterations=1000000, nMeasurementsMin=6
        ),
        onnxModelFile=getOpenDataDetectorDirectory() / "data/duplicateClassifier.onnx",
    ),
)


@dataclass
class PhysmonVertexer:
    """
    title     its name in the summary
    settings  the addVertexFitting arguments
    """

    title: str
    settings: dict


# ---- the track finding of each sample ----------------------------------------


@dataclass
class PhysmonTrackFinding:
    """
    The track finding chain on a sample of physmon_samples.py:
    events            the events it runs
    mem_mb            the memory each of its jobs reserves, see producer() in
                      CI/physmon/jobs.py
    seeding           the seeding algorithms, each run on its own with --seeding
    particleSelection the particles the performance is measured for
    seedFinder        the seed finder settings of the triplet seeding algorithms
    trackSelection    the CKF tracks that are kept
    ambiguitySolvers  run in this order on the CKF tracks, keyed by the name
                      their ACTS function gives their files,
                      performance_{finding,fitting}_<name>.root
    vertexing         vertex finders, keyed by the name of their output
                      directory, histogrammed with
                      CI/physmon/config/vertexing_<sample>.yml
    """

    events: int
    mem_mb: int
    seeding: list[SeedingAlgorithm]
    particleSelection: ParticleSelectorConfig
    seedFinder: SeedFinderConfigArg
    trackSelection: TrackSelectorConfig
    ambiguitySolvers: dict[str, PhysmonAmbiguitySolver] = field(default_factory=dict)
    vertexing: dict[str, PhysmonVertexer] = field(default_factory=dict)


TRACKFINDING = {
    "1muon": PhysmonTrackFinding(
        events=10000,
        mem_mb=1000,
        seeding=[
            SeedingAlgorithm.TruthSmeared,
            SeedingAlgorithm.TruthEstimated,
            SeedingAlgorithm.GridTriplet,
            SeedingAlgorithm.OrthogonalTriplet,
            SeedingAlgorithm.Gbts,
        ],
        particleSelection=ParticleSelectorConfig(
            pt=(0.9 * u.GeV, None),
            measurements=(9, None),
            removeNeutral=True,
        ),
        seedFinder=SeedFinderConfigArg(
            r=(33 * u.mm, 200 * u.mm),
            deltaR=(1 * u.mm, 300 * u.mm),
            collisionRegion=(-250 * u.mm, 250 * u.mm),
            z=(-2000 * u.mm, 2000 * u.mm),
            maxSeedsPerSpM=1,
            sigmaScattering=5,
            radLengthPerSeed=0.1,
            minPt=0.5 * u.GeV,
            impactMax=3 * u.mm,
        ),
        trackSelection=TrackSelectorConfig(
            pt=(0.9 * u.GeV, None),
            loc0=(-4.0 * u.mm, 4.0 * u.mm),
            nMeasurementsMin=6,
            maxHoles=2,
            maxOutliers=2,
        ),
    ),
    # only the name in the summary of the GSF fits of physmon_trackfitting.py
    "10muon_50vertices": PhysmonTrackFinding(
        events=3,
        mem_mb=1100,
        seeding=[SeedingAlgorithm.GridTriplet],
        particleSelection=ParticleSelectorConfig(
            pt=(0.9 * u.GeV, None),
            measurements=(9, None),
            removeNeutral=True,
        ),
        seedFinder=SeedFinderConfigArg(
            r=(33 * u.mm, 200 * u.mm),
            deltaR=(1 * u.mm, 300 * u.mm),
            collisionRegion=(-250 * u.mm, 250 * u.mm),
            z=(-2000 * u.mm, 2000 * u.mm),
            maxSeedsPerSpM=1,
            sigmaScattering=5,
            radLengthPerSeed=0.1,
            minPt=0.5 * u.GeV,
            impactMax=3 * u.mm,
        ),
        trackSelection=TrackSelectorConfig(
            pt=(0.9 * u.GeV, None),
            loc0=(-4.0 * u.mm, 4.0 * u.mm),
            nMeasurementsMin=6,
            maxHoles=2,
            maxOutliers=2,
        ),
        ambiguitySolvers={"ambi": AMBISOLVER},
        # The seeder and useTime only have an effect on VertexFinder.AMVF:
        # VertexFinder.IVF always uses acts.examples.VertexSeedFinder.GaussianSeeder
        # (Python binding is not implemented).
        vertexing={
            "ivf_notime": PhysmonVertexer(
                title="Vertexing IVF, no time",
                settings=dict(vertexFinder=VertexFinder.Iterative),
            ),
            "amvf_gauss_notime": PhysmonVertexer(
                title="Vertexing AMVF Gauss, no time",
                settings=dict(
                    vertexFinder=VertexFinder.AMVF,
                    seeder=acts.examples.VertexSeedFinder.GaussianSeeder,
                    # Time seeding not implemented for the Gaussian seeder
                    useTime=False,
                ),
            ),
            "amvf_grid_time": PhysmonVertexer(
                title="Vertexing AMVF grid, time",
                settings=dict(
                    vertexFinder=VertexFinder.AMVF,
                    seeder=acts.examples.VertexSeedFinder.AdaptiveGridSeeder,
                    useTime=True,
                ),
            ),
        },
    ),
    "ttbar_pu200": PhysmonTrackFinding(
        events=3,
        mem_mb=1800,
        seeding=[SeedingAlgorithm.GridTriplet],
        particleSelection=ParticleSelectorConfig(
            pt=(0.5 * u.GeV, None),
            measurements=(9, None),
            removeNeutral=True,
        ),
        seedFinder=SeedFinderConfigArg(
            r=(33 * u.mm, 200 * u.mm),
            deltaR=(20 * u.mm, 80 * u.mm),
            collisionRegion=(-250 * u.mm, 250 * u.mm),
            z=(-2000 * u.mm, 2000 * u.mm),
            maxSeedsPerSpM=1,
            sigmaScattering=3,
            radLengthPerSeed=0.05,
            minPt=0.5 * u.GeV,
            impactMax=5 * u.mm,
        ),
        trackSelection=TrackSelectorConfig(
            pt=(0.5 * u.GeV, None),
            loc0=(-4.0 * u.mm, 4.0 * u.mm),
            nMeasurementsMin=6,
            maxHoles=2,
            maxOutliers=2,
        ),
        ambiguitySolvers={"ambiML": AMBISOLVER_ML, "ambi": AMBISOLVER},
        vertexing={
            "amvf_gauss_notime": PhysmonVertexer(
                title="Vertexing AMVF Gauss, no time",
                settings=dict(
                    vertexFinder=VertexFinder.AMVF,
                    seeder=acts.examples.VertexSeedFinder.GaussianSeeder,
                    # Time seeding not implemented for the Gaussian seeder
                    useTime=False,
                ),
            ),
            "amvf_grid_time": PhysmonVertexer(
                title="Vertexing AMVF grid, time",
                settings=dict(
                    vertexFinder=VertexFinder.AMVF,
                    seeder=acts.examples.VertexSeedFinder.AdaptiveGridSeeder,
                    useTime=True,
                    spatialBinExtent=30 * u.um,
                ),
            ),
        },
    ),
}


# ---- the files physmon keeps of a chain, without .root -----------------------

SEEDING_PERFORMANCE = "performance_seeding"
CKF_PERFORMANCE = {
    "finding": "performance_finding_ckf",
    "fitting": "performance_fitting_ckf",
}
TRACK_SUMMARY = "tracksummary_ckf"


def ambiguityPerformance(solver, step):
    """The finding or fitting performance of an ambiguity solver, by its key in
    PhysmonTrackFinding.ambiguitySolvers."""
    return f"performance_{step}_{solver}"


def vertexingPerformance(vertexer):
    """The ntuple of a vertex finder, by its key in PhysmonSample.vertexing."""
    return f"{vertexer}/performance_vertexing"


# ---- the chain ---------------------------------------------------------------


def run_ckf_tracking(setup, sample, chain, seeding, outdir):
    with tempfile.TemporaryDirectory() as temp:
        s = acts.examples.Sequencer(
            events=chain.events,
            numThreads=1 if sample.singleThread else setup.threads,
            logLevel=acts.logging.INFO,
        )

        tp = Path(temp)

        for d in setup.decorators:
            s.addContextDecorator(d)

        rnd = acts.examples.RandomNumbers(seed=42)

        sample.generate(s, rnd, tp)

        addFatras(
            s,
            setup.trackingGeometry,
            setup.field,
            rnd=rnd,
        )

        addDigitization(
            s,
            setup.trackingGeometry,
            setup.field,
            digiConfigFile=setup.digiConfig,
            rnd=rnd,
        )

        addDigiParticleSelection(s, chain.particleSelection)

        addSeeding(
            s,
            setup.trackingGeometry,
            setup.field,
            seedingAlgorithm=seeding,
            rnd=rnd,  # only used by SeedingAlgorithm.TruthSmeared
            outputDirRoot=tp,
            seedFinderConfigArg=chain.seedFinder,
            seedFinderOptionsArg=SeedFinderOptionsArg(bFieldInZ=setup.bFieldInZ),
            geoSelectionConfigFile=setup.geoSel,
            **SEED_PARAMETER_SIGMAS,
            **seedingSettings(seeding),
        )

        addCKFTracks(
            s,
            setup.trackingGeometry,
            setup.field,
            chain.trackSelection,
            CkfConfig(
                **CKF,
                seedDeduplication=hasSeeds(seeding),
                stayOnSeed=hasSeeds(seeding),
            ),
            outputDirRoot=tp,
        )

        # The files of the chain that physmon keeps; without seeds there is
        # no seeding performance.
        outputs = [SEEDING_PERFORMANCE] if hasSeeds(seeding) else []
        outputs += [TRACK_SUMMARY, *CKF_PERFORMANCE.values()]

        for name, solver in chain.ambiguitySolvers.items():
            solver.add(s, tracks="ckf_tracks", outputDirRoot=tp, **solver.settings)
            outputs += [
                ambiguityPerformance(name, step) for step in ["finding", "fitting"]
            ]

        if chain.vertexing:
            s.addAlgorithm(
                acts.examples.TracksToParameters(
                    level=acts.logging.INFO,
                    inputTracks="tracks",
                    outputTrackParameters="trackParameters",
                )
            )

        for name, vertexer in chain.vertexing.items():
            addVertexFitting(
                s,
                setup.field,
                trackParameters="trackParameters",
                outputProtoVertices=f"{name}_protovertices",
                outputVertices=f"{name}_vertices",
                outputVertexTruthMatching=f"{name}_vertex_truth_matching",
                outputTruthVertexMatching=f"{name}_truth_vertex_matching",
                outputDirRoot=tp / name,
                writeTrackInfo=True,
                **vertexer.settings,
            )
            outputs.append(vertexingPerformance(name))

        s.run()

        copyOutputs([f"{output}.root" for output in outputs], tp, outdir)


if __name__ == "__main__":
    # every seeding algorithm of a chain, each once
    seedings = dict.fromkeys(
        seeding for chain in TRACKFINDING.values() for seeding in chain.seeding
    )
    setup = makeSetup(seedings=list(seedings), samples=list(TRACKFINDING))
    sample = SAMPLES[setup.sample]
    chain = TRACKFINDING[setup.sample]
    for seeding, outdir in selectedSeedings(setup, chain.seeding):
        run_ckf_tracking(setup, sample, chain, seeding, outdir)
