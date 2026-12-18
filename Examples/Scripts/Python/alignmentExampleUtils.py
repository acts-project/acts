#!/usr/bin/env python3

import enum
from pathlib import Path

import acts
import acts.mille
import acts.examples
import numpy as np


from acts.examples import (
    TelescopeDetector,
    RandomNumbers,
    GaussianVertexGenerator,
)

from acts.examples.alignment import (
    AlignmentDecorator,
    GeoIdAlignmentStore,
    AlignmentGeneratorLocal6Dof,
)
from acts.examples.simulation import (
    MomentumConfig,
    EtaConfig,
    PhiConfig,
    ParticleConfig,
    ParticleSelectorConfig,
    addParticleGun,
    addFatras,
    addDigitization,
    addDigiParticleSelection,
)
from acts.examples.reconstruction import (
    addSeeding,
    CkfConfig,
    addCKFTracks,
    TrackSelectorConfig,
    SeedingAlgorithm,
    TrackSelectorConfig,
    addSeeding,
    SeedingAlgorithm,
    SeedFinderConfigArg,
    SeedFinderOptionsArg,
    SeedingAlgorithm,
    CkfConfig,
    addCKFTracks,
    TrackSelectorConfig,
)


# helper class for a telescope misalignment injection.
class telescopeMisalignment:
    def __init__(self, layer, fixedLayerList=[], nDofPerLayer=6):
        self.ID = acts.GeometryIdentifier(layer=2 * layer + 2, volume=1, sensitive=1)
        # sensitive layers on telescope count in steps of 2
        # each has nDofPerLayer indices
        # each fixed layer is skipped
        self.startIndex = (
            nDofPerLayer * (layer - len([l for l in fixedLayerList if l < layer])) + 1
        )


class telescopeLocal6Dof(telescopeMisalignment):
    def __init__(self, layer, shift, rot, fixedLayerList=[], nDofPerLayer=6):
        super().__init__(layer, fixedLayerList, nDofPerLayer)
        self.shift = shift
        self.rot = rot
        self.indexShift = self.startIndex
        self.indexRot = self.startIndex + 3

    def addToGenerator(
        self,
        generatorMap: dict,
    ):
        leShift = AlignmentGeneratorLocal6Dof()
        leShift.shift = self.shift
        leShift.rot = self.rot
        generatorMap[self.ID] = leShift

    def addToInjectionMap(self, map: dict):
        for k in range(3):
            map[self.indexShift + k] = self.shift[k]
            map[self.indexRot + k] = self.rot[k]

    # Example for reading back an alignment result into a set of generators
    # to apply alignment corrections. The preferred approach would
    # be to directly populate an IoV map, but this also works.
    # The sign convention is used to adapt factors of "-1" between
    # the ACTS and Millepede sign conventions for the residuals.
    # Pass +1 for the ACTS solver and -1 for Millepede.
    def readBackFromResults(self, alignmentResults: list, signConvention=1.0):
        resDic = {par.label: par.val for par in alignmentResults}

        def getIfFound(dic, index, signConvention):
            try:
                return signConvention * dic[index]
            except KeyError:
                return 0.0

        self.shift = acts.Vector3(
            *(getIfFound(resDic, self.indexShift + k, signConvention) for k in range(3))
        )
        self.rot = acts.Vector3(
            *(getIfFound(resDic, self.indexRot + k, signConvention) for k in range(3))
        )


def generateRandomisedShifts(
    layersToTouch: list, amplitudeShift=50.0e-3, amplitudeRot=1.0e-4, fixedLayerList=[]
):
    rng = np.random.default_rng(seed=42)  # what else
    shifts = rng.normal(0, amplitudeShift, size=3 * len(layersToTouch))
    rots = rng.normal(0, amplitudeRot, size=3 * len(layersToTouch))
    shifts = shifts.reshape((len(layersToTouch), 3))
    rots = rots.reshape((len(layersToTouch), 3))
    return [
        telescopeLocal6Dof(
            layer=l,
            shift=acts.Vector3(shifts[i]),
            rot=acts.Vector3(rots[i]),
            fixedLayerList=fixedLayerList,
        )
        for i, l in enumerate(layersToTouch)
        if not l in fixedLayerList
    ]


# Parse a set of Millepede-parameters generated in a
# prior alignment fit and convert them to alignment
# generators to emulate a run with updated alignment.
def addAlignmentCorrections(
    s,
    detector,
    trackingGeometry,
    correctionsFromFit: list,
    nLayers=10,
    fixedLayerList=[],
    signConvention=1.0,
    nDofPerLayer=6,
):
    generators = {}
    for layer in range(nLayers):
        if layer in fixedLayerList:
            continue
        trans = acts.Vector3(0.0, 0.0, 0.0)
        rot = acts.Vector3(0.0, 0.0, 0.0)
        tele = telescopeLocal6Dof(layer, trans, rot, fixedLayerList)
        tele.readBackFromResults(correctionsFromFit, signConvention)
        tele.addToGenerator(generators)

    # now add some boilerplate code to make this happen
    alignDecoConfig = AlignmentDecorator.Config()
    dg = acts.GeometryContext.dangerouslyDefaultConstruct()
    alignDecoConfig.nominalStore = GeoIdAlignmentStore(
        trackingGeometry, acts.GeometryContext.dangerouslyDefaultConstruct()
    )
    alignDecoConfig.iovGenerators = [((0, 10000000), generators)]
    # While the misalignment is injected to the sim, we apply the
    # alignment correction to the reco, as it would be done
    # in real life.
    alignDecoConfig.target = AlignmentDecorator.Target.eReco
    alignDeco = AlignmentDecorator(alignDecoConfig, acts.logging.WARNING)

    s.addContextDecorator(alignDeco)


def makeFixedModules(fixedLayers):
    return set(
        {
            acts.GeometryIdentifier(layer=2 * l + 2, volume=1, sensitive=1)
            for l in fixedLayers
        }
    )


# Helper to instantiate a telescope detector.
# The square sensors are oriented in the global
# y-direction and cover the x-z plane.
# You can change the number of layers by resizing
# the "bounds", "stereos" and "positions" arrays accordingly.
#
# By default, will be digitised as 50 x 50 pixel grid.
#
# The "layer" field of the geo ID of this detector
# will move in steps of 2 for each module (2,4,6,..,18 for 9 layers).
# Everything is located in volume "1".
#
# In the alignment, at least 4 layers are expected (layer ID 8 will
# be fixed as the alignment reference).
def getTelescopeDetector(nLayers=10, spacing=30.0, size=200.0):
    bounds = [size, size]
    positions = [spacing * i for i in range(1, nLayers + 1)]
    stereos = [0] * len(positions)
    detector = TelescopeDetector(
        bounds=bounds, positions=positions, stereos=stereos, rotDirection=1
    )

    return detector


def addMisalignmentDeco(detector, trackingGeometry, misalignments, seq):
    # Instantiate the telescope detector - with alignment enabled
    decorators = detector.contextDecorators()
    generators = {}
    for m in misalignments:
        m.addToGenerator(generators)
    print(generators)

    # now add some boilerplate code to make this happen
    alignDecoConfig = AlignmentDecorator.Config()
    dg = acts.GeometryContext.dangerouslyDefaultConstruct()
    alignDecoConfig.nominalStore = GeoIdAlignmentStore(
        trackingGeometry, acts.GeometryContext.dangerouslyDefaultConstruct()
    )
    alignDecoConfig.iovGenerators = [((0, 10000000), generators)]
    alignDecoConfig.target = AlignmentDecorator.Target.eSim
    alignDeco = AlignmentDecorator(alignDecoConfig, acts.logging.WARNING)

    seq.addContextDecorator(alignDeco)


def addTrackingSequence(s, field, detector, outputDirPerf=".", writePerf=True):
    u = acts.UnitConstants

    rnd = RandomNumbers(seed=42)

    trackingGeometry = detector.trackingGeometry()

    # Run particle gun and fire some muons at our telescope
    addParticleGun(
        s,
        MomentumConfig(
            10 * u.GeV,
            100 * u.GeV,
            transverse=True,
        ),
        EtaConfig(-0.3, 0.3),
        # aim roughly along +Y...
        PhiConfig(60 * u.degree, 120 * u.degree),
        ParticleConfig(1, acts.PdgParticle.eMuon, randomizeCharge=True),
        vtxGen=GaussianVertexGenerator(
            mean=acts.Vector4(0, 0, 0, 0),
            stddev=acts.Vector4(5.0 * u.mm, 0.0 * u.mm, 5.0 * u.mm, 0.0 * u.ns),
        ),
        multiplicity=1,
        rnd=rnd,
    )
    # fast sim
    addFatras(
        s,
        trackingGeometry,
        field,
        enableInteractions=True,
        outputDirRoot=None,
        outputDirCsv=None,
        outputDirObj=None,
        rnd=rnd,
    )

    # digitise with the default 50x50 pixel config
    srcdir = Path(__file__).resolve().parent.parent.parent.parent
    addDigitization(
        s,
        trackingGeometry,
        field,
        digiConfigFile=srcdir / "Examples/Configs/telescope-digi-smearing-config.json",
        outputDirRoot=None,
        outputDirCsv=None,
        rnd=rnd,
    )
    addDigiParticleSelection(
        s,
        ParticleSelectorConfig(
            measurements=(3, None),
            removeNeutral=True,
        ),
    )

    # Run grid seeder
    addSeeding(
        s,
        trackingGeometry,
        field,
        # Settings copied from existing snippet, slightly adapted
        seedFinderConfigArg=SeedFinderConfigArg(
            r=(20 * u.mm, 200 * u.mm),
            deltaR=(1 * u.mm, 300 * u.mm),
            collisionRegion=(-250 * u.mm, 250 * u.mm),
            z=(-100 * u.mm, 100 * u.mm),
            maxSeedsPerSpM=1,
            sigmaScattering=5,
            radLengthPerSeed=0.1,
            minPt=0.5 * u.GeV,
            impactMax=3 * u.mm,
        ),
        # why do we need to specify this here again? Not taken from event context?
        seedFinderOptionsArg=SeedFinderOptionsArg(bFieldInZ=2 * u.T),
        seedingAlgorithm=SeedingAlgorithm.GridTriplet,
        initialSigmas=[
            3 * u.mm,
            3 * u.mm,
            1 * u.degree,
            1 * u.degree,
            0 * u.e / u.GeV,
            1 * u.ns,
        ],
        initialSigmaQoverPt=0.1 * u.e / u.GeV,
        initialSigmaPtRel=0.1,
        initialVarInflation=[1.0] * 6,
        # This file should be adapted if you add layers and want to include
        # them in the seeding.
        geoSelectionConfigFile=srcdir
        / "Examples/Configs/telescope-seeding-config.json",
        outputDirRoot=None,
    )

    # Add CKF track finding
    addCKFTracks(
        s,
        trackingGeometry,
        field,
        TrackSelectorConfig(),
        CkfConfig(
            chi2CutOffMeasurement=150.0,
            chi2CutOffOutlier=250.0,
            numMeasurementsCutOff=50,
            seedDeduplication=(True),
            stayOnSeed=True,
        ),
        outputDirRoot=outputDirPerf,
        writePerformance=writePerf,
        writeTrackSummary=writePerf,
        writeTrackStates=writePerf,
    )
