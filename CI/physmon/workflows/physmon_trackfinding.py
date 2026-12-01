#!/usr/bin/env python3
"""The trackfinding chain of every physmon sample: generation, simulation,
digitization, seeding and CKF, then the ambiguity resolution and vertexing a
sample has. All settings are in this file: first what every sample uses, then
the samples, then what a seeding algorithm adds.

    physmon_trackfinding.py <outdir> --sample <sample> [--seeding <seeding>]
"""

import tempfile
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import acts
from acts.examples.simulation import (
    addParticleGun,
    MomentumConfig,
    EtaConfig,
    PhiConfig,
    ParticleConfig,
    addPythia8,
    ParticleSelectorConfig,
    addGenParticleSelection,
    addFatras,
    addDigitization,
    addDigiParticleSelection,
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
    addAmbiguityResolution,
    AmbiguityResolutionConfig,
    addAmbiguityResolutionML,
    AmbiguityResolutionMLConfig,
    addVertexFitting,
    VertexFinder,
    TrackSelectorConfig,
)
from acts.examples.odd import getOpenDataDetectorDirectory

from physmon_common import SRC_DIR, copyOutputs, makeSetup, selectedSeedings

u = acts.UnitConstants

# ---- every sample ------------------------------------------------------------

PARTICLE_SELECTION = ParticleSelectorConfig(
    pt=(0.9 * u.GeV, None),
    measurements=(9, None),
    removeNeutral=True,
)

SEED_FINDER = SeedFinderConfigArg(
    r=(33 * u.mm, 200 * u.mm),
    deltaR=(1 * u.mm, 300 * u.mm),
    collisionRegion=(-250 * u.mm, 250 * u.mm),
    z=(-2000 * u.mm, 2000 * u.mm),
    maxSeedsPerSpM=1,
    sigmaScattering=5,
    radLengthPerSeed=0.1,
    minPt=0.5 * u.GeV,
    impactMax=3 * u.mm,
)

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

TRACK_SELECTION = TrackSelectorConfig(
    pt=(0.9 * u.GeV, None),
    loc0=(-4.0 * u.mm, 4.0 * u.mm),
    nMeasurementsMin=6,
    maxHoles=2,
    maxOutliers=2,
)

AMBIGUITY_RESOLUTION = AmbiguityResolutionConfig(
    maximumSharedHits=3,
    maximumIterations=100000,
    nMeasurementsMin=6,
)

# The seeder and useTime only have an effect on VertexFinder.AMVF: VertexFinder.IVF
# always uses acts.examples.VertexSeedFinder.GaussianSeeder (Python binding is
# not implemented).
IVF_NOTIME = dict(vertexFinder=VertexFinder.Iterative)
AMVF_GAUSS_NOTIME = dict(
    vertexFinder=VertexFinder.AMVF,
    seeder=acts.examples.VertexSeedFinder.GaussianSeeder,
    useTime=False,  # Time seeding not implemented for the Gaussian seeder
)
AMVF_GRID_TIME = dict(
    vertexFinder=VertexFinder.AMVF,
    seeder=acts.examples.VertexSeedFinder.AdaptiveGridSeeder,
    useTime=True,
)

# ---- the samples -------------------------------------------------------------


def muonGun(muons, vertices):
    """Generates `muons` muons at each of `vertices` vertices."""

    def generate(s, rnd, outdir):
        addParticleGun(
            s,
            MomentumConfig(1.0 * u.GeV, 10.0 * u.GeV, transverse=True),
            EtaConfig(-3.0, 3.0, uniform=True),
            PhiConfig(0.0, 360.0 * u.degree),
            ParticleConfig(muons, acts.PdgParticle.eMuon, randomizeCharge=True),
            vtxGen=acts.examples.GaussianVertexGenerator(
                mean=acts.Vector4(0, 0, 0, 0),
                stddev=acts.Vector4(
                    0.0125 * u.mm, 0.0125 * u.mm, 55.5 * u.mm, 1.0 * u.ns
                ),
            ),
            multiplicity=vertices,
            rnd=rnd,
        )

    return generate


def ttbarWithPileup200(s, rnd, outdir):
    addPythia8(
        s,
        hardProcess=["Top:qqbar2ttbar=on"],
        npileup=200,
        vtxGen=acts.examples.GaussianVertexGenerator(
            mean=acts.Vector4(0, 0, 0, 0),
            stddev=acts.Vector4(0.0125 * u.mm, 0.0125 * u.mm, 55.5 * u.mm, 5.0 * u.ns),
        ),
        rnd=rnd,
        outputDirRoot=outdir,
    )

    addGenParticleSelection(
        s,
        ParticleSelectorConfig(
            rho=(0.0, 24 * u.mm),
            absZ=(0.0, 1.0 * u.m),
        ),
    )


@dataclass
class Sample:
    """
    generate          adds the event generation to the sequencer
    seeding           the seeding algorithms, each run on its own with --seeding
    singleThread      runs with one thread whatever --threads says
    ambiguityResolutionML, ambiguityResolution
                      run in this order on the CKF tracks, if given
    vertexing         vertex finders, keyed by the name of their output
                      directory and file
    """

    generate: Callable
    events: int
    seeding: list[SeedingAlgorithm]
    particleSelection: ParticleSelectorConfig = PARTICLE_SELECTION
    seedFinder: SeedFinderConfigArg = SEED_FINDER
    trackSelection: TrackSelectorConfig = TRACK_SELECTION
    singleThread: bool = False
    ambiguityResolutionML: AmbiguityResolutionMLConfig | None = None
    ambiguityResolution: AmbiguityResolutionConfig | None = None
    vertexing: dict = field(default_factory=dict)


SAMPLES = {
    "1muon": Sample(
        generate=muonGun(muons=1, vertices=1),
        events=10000,
        seeding=[
            SeedingAlgorithm.TruthSmeared,
            SeedingAlgorithm.TruthEstimated,
            SeedingAlgorithm.GridTriplet,
            SeedingAlgorithm.OrthogonalTriplet,
            SeedingAlgorithm.Gbts,
        ],
    ),
    "4muon_50vertices": Sample(
        generate=muonGun(muons=10, vertices=50),
        events=3,
        seeding=[SeedingAlgorithm.GridTriplet],
        ambiguityResolution=AMBIGUITY_RESOLUTION,
        vertexing={
            "ivf_notime": IVF_NOTIME,
            "amvf_gauss_notime": AMVF_GAUSS_NOTIME,
            "amvf_grid_time": AMVF_GRID_TIME,
        },
    ),
    "ttbar_pu200": Sample(
        generate=ttbarWithPileup200,
        events=3,
        seeding=[SeedingAlgorithm.GridTriplet],
        particleSelection=PARTICLE_SELECTION._replace(pt=(0.5 * u.GeV, None)),
        seedFinder=SEED_FINDER._replace(
            deltaR=(20 * u.mm, 80 * u.mm),
            sigmaScattering=3,
            radLengthPerSeed=0.05,
            impactMax=5 * u.mm,
        ),
        trackSelection=TRACK_SELECTION._replace(pt=(0.5 * u.GeV, None)),
        # Running with a single thread to avoid rance conditions with Pythia8, see https://github.com/acts-project/acts/issues/3963
        singleThread=True,
        ambiguityResolutionML=AmbiguityResolutionMLConfig(
            maximumSharedHits=3, maximumIterations=1000000, nMeasurementsMin=6
        ),
        ambiguityResolution=AMBIGUITY_RESOLUTION,
        vertexing={
            "amvf_gauss_notime": AMVF_GAUSS_NOTIME,
            "amvf_grid_time": AMVF_GRID_TIME | dict(spatialBinExtent=30 * u.um),
        },
    ),
}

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
                seederConfig=acts.examples.GraphBasedSeedingConfig(
                    minSeedLevel=2,
                ),
                graphConfig=acts.examples.GbtsGraphBuilderConfig(
                    minPt=0.9 * u.GeV,
                    z0HistogramMaxBarrelOrder=-1,
                ),
                useAdaptiveCuts=False,
            ),
            gbtsSeedParameters=True,
        )
    return {}


# ---- the chain ---------------------------------------------------------------


def run_ckf_tracking(setup, sample, seeding, outdir):
    # TruthSmeared starts the CKF from smeared truth parameters, without seeds
    hasSeeds = seeding != SeedingAlgorithm.TruthSmeared

    with tempfile.TemporaryDirectory() as temp:
        s = acts.examples.Sequencer(
            events=sample.events,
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

        addDigiParticleSelection(s, sample.particleSelection)

        addSeeding(
            s,
            setup.trackingGeometry,
            setup.field,
            seedingAlgorithm=seeding,
            rnd=rnd,  # only used by SeedingAlgorithm.TruthSmeared
            outputDirRoot=tp,
            seedFinderConfigArg=sample.seedFinder,
            seedFinderOptionsArg=SeedFinderOptionsArg(bFieldInZ=setup.bFieldInZ),
            geoSelectionConfigFile=setup.geoSel,
            **SEED_PARAMETER_SIGMAS,
            **seedingSettings(seeding),
        )

        addCKFTracks(
            s,
            setup.trackingGeometry,
            setup.field,
            sample.trackSelection,
            CkfConfig(**CKF, seedDeduplication=hasSeeds, stayOnSeed=hasSeeds),
            outputDirRoot=tp,
        )

        # The files of the chain that physmon keeps; without seeds there is
        # no seeding performance.
        outputs = ["performance_seeding.root"] if hasSeeds else []
        outputs += [
            "tracksummary_ckf.root",
            "performance_finding_ckf.root",
            "performance_fitting_ckf.root",
        ]

        if sample.ambiguityResolutionML is not None:
            addAmbiguityResolutionML(
                s,
                sample.ambiguityResolutionML,
                tracks="ckf_tracks",
                outputDirRoot=tp,
                onnxModelFile=getOpenDataDetectorDirectory()
                / "data/duplicateClassifier.onnx",
            )
            outputs += [
                "performance_finding_ambiML.root",
                "performance_fitting_ambiML.root",
            ]

        if sample.ambiguityResolution is not None:
            addAmbiguityResolution(
                s,
                sample.ambiguityResolution,
                tracks="ckf_tracks",
                outputDirRoot=tp,
            )
            outputs += [
                "performance_finding_ambi.root",
                "performance_fitting_ambi.root",
            ]

        if sample.vertexing:
            s.addAlgorithm(
                acts.examples.TracksToParameters(
                    level=acts.logging.INFO,
                    inputTracks="tracks",
                    outputTrackParameters="trackParameters",
                )
            )

        for name, settings in sample.vertexing.items():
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
                **settings,
            )
            outputs.append(f"{name}/performance_vertexing.root")

        s.run()

        copyOutputs(outputs, tp, outdir)


# every seeding algorithm of a sample, each once
seedings = dict.fromkeys(
    seeding for entry in SAMPLES.values() for seeding in entry.seeding
)
setup = makeSetup(seedings=list(seedings), samples=list(SAMPLES))
sample = SAMPLES[setup.sample]
for seeding, outdir in selectedSeedings(setup, sample.seeding):
    run_ckf_tracking(setup, sample, seeding, outdir)
