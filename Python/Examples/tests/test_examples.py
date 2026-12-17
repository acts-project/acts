from pathlib import Path
import os
import json
import functools
import tarfile
import urllib.request
import subprocess
import sys
import re
import collections
import shutil

import pytest

from helpers import (
    geant4Enabled,
    geomodelEnabled,
    dd4hepEnabled,
    hepmc3Enabled,
    pythia8Enabled,
    gnnEnabled,
    onnxEnabled,
    hashingSeedingEnabled,
    tracccCudaEnabled,
    tracccHipEnabled,
    assert_entries,
    AssertCollectionExistsAlg,
)

import acts
from acts.examples import (
    Sequencer,
    GenericDetector,
)

u = acts.UnitConstants


@pytest.fixture
def field():
    return acts.ConstantBField(acts.Vector3(0, 0, 2 * u.T))


@pytest.fixture
def seq():
    return Sequencer(events=10, numThreads=1)


def assert_csv_output(csv_path, stem):
    __tracebackhide__ = True
    # print(list(csv_path.iterdir()))
    assert len([f for f in csv_path.iterdir() if f.name.endswith(stem + ".csv")]) > 0
    assert all(
        [
            f.stat().st_size > 100
            for f in csv_path.iterdir()
            if f.name.endswith(stem + ".csv")
        ]
    )


def assert_has_entries(root_file, tree_name):
    __tracebackhide__ = True
    assert_entries(root_file, tree_name, non_zero=True)


@pytest.mark.slow
@pytest.mark.skipif(not pythia8Enabled, reason="Pythia8 not set up")
def test_pythia8(tmp_path, seq, assert_root_hash):
    from pythia8 import runPythia8

    (tmp_path / "csv").mkdir()

    assert not (tmp_path / "particles.root").exists()
    assert len(list((tmp_path / "csv").iterdir())) == 0

    events = seq.config.events

    vtxGen = acts.examples.GaussianVertexGenerator(
        stddev=acts.Vector4(50 * u.um, 50 * u.um, 150 * u.mm, 0),
        mean=acts.Vector4(0, 0, 0, 0),
    )

    runPythia8(
        str(tmp_path), outputRoot=True, outputCsv=True, vtxGen=vtxGen, s=seq
    ).run()

    fp = tmp_path / "particles.root"
    assert fp.exists()
    assert fp.stat().st_size > 2**10 * 50
    assert_entries(fp, "particles", events)
    assert_root_hash(fp.name, fp)

    assert len(list((tmp_path / "csv").iterdir())) > 0
    assert_csv_output(tmp_path / "csv", "particles")


def test_fatras(trk_geo, tmp_path, field, assert_root_hash):
    from fatras import runFatras

    csv = tmp_path / "csv"
    csv.mkdir()

    nevents = 10

    root_files = [
        (
            "particles_simulation.root",
            "particles",
        ),
        (
            "hits.root",
            "hits",
        ),
    ]

    assert len(list(csv.iterdir())) == 0
    for rf, _ in root_files:
        assert not (tmp_path / rf).exists()

    seq = Sequencer(events=nevents)
    runFatras(trk_geo, field, str(tmp_path), s=seq).run()

    assert_csv_output(csv, "particles_simulated")
    assert_csv_output(csv, "hits")
    for f, tn in root_files:
        rfp = tmp_path / f
        assert rfp.exists()
        assert rfp.stat().st_size > 2**10 * 10

        assert_has_entries(rfp, tn)
        assert_root_hash(f, rfp)


@pytest.mark.slow
@pytest.mark.odd
@pytest.mark.skipif(not geant4Enabled, reason="Geant4 not set up")
@pytest.mark.skipif(not dd4hepEnabled, reason="DD4hep not set up")
@pytest.mark.xdist_group("heavy")
def test_geant4(tmp_path, assert_root_hash):
    # This test literally only ensures that the geant 4 example can run without erroring out

    csv = tmp_path / "csv"
    csv.mkdir()

    root_files = [
        "particles_simulation.root",
        "hits.root",
    ]

    assert len(list(csv.iterdir())) == 0
    for rf in root_files:
        assert not (tmp_path / rf).exists()

    script = (
        Path(__file__).parent.parent.parent.parent
        / "Examples"
        / "Scripts"
        / "Python"
        / "geant4.py"
    )
    assert script.exists()
    env = os.environ.copy()
    env["ACTS_LOG_FAILURE_THRESHOLD"] = "WARNING"
    try:
        subprocess.check_call(
            [sys.executable, str(script)],
            cwd=tmp_path,
            env=env,
            stderr=subprocess.STDOUT,
        )
    except subprocess.CalledProcessError as e:
        if e.output is not None:
            print(e.output.decode("utf-8"))
        if e.stderr is not None:
            print(e.stderr.decode("utf-8"))
        raise

    assert_csv_output(csv, "particles_simulated")
    assert_csv_output(csv, "hits")
    for f in root_files:
        rfp = tmp_path / f
        assert rfp.exists()
        assert rfp.stat().st_size > 2**10 * 10

        assert_root_hash(f, rfp)


def test_seeding(tmp_path, trk_geo, field, assert_root_hash):
    from seeding import runSeeding

    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * acts.UnitConstants.T))

    csv = tmp_path / "csv"
    csv.mkdir()

    seq = Sequencer(events=10, numThreads=1)

    root_files = [
        (
            "estimatedparams.root",
            "estimatedparams",
        ),
        (
            "performance_seeding.root",
            None,
        ),
        (
            "particles.root",
            "particles",
        ),
        (
            "particles_simulation.root",
            "particles",
        ),
    ]

    for fn, _ in root_files:
        fp = tmp_path / fn
        assert not fp.exists()

    assert len(list(csv.iterdir())) == 0

    runSeeding(trk_geo, field, outputDir=str(tmp_path), s=seq).run()

    for fn, tn in root_files:
        fp = tmp_path / fn
        assert fp.exists()
        assert fp.stat().st_size > 100

        if tn is not None:
            assert_has_entries(fp, tn)
            assert_root_hash(fn, fp)

    assert_csv_output(csv, "particles")
    assert_csv_output(csv, "particles_simulated")


@pytest.mark.slow
@pytest.mark.skipif(not hashingSeedingEnabled, reason="HashingSeeding not set up")
def test_hashing_seeding(tmp_path, trk_geo, field, assert_root_hash):
    from hashing_seeding import runHashingSeeding, Config

    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * acts.UnitConstants.T))

    seq = Sequencer(events=10, numThreads=1)

    rnd = acts.examples.RandomNumbers(seed=4242)

    root_files = [
        (
            "estimatedparams.root",
            "estimatedparams",
        ),
        (
            "performance_seeding.root",
            None,
        ),
    ]

    for fn, _ in root_files:
        fp = tmp_path / fn
        assert not fp.exists(), f"{fp} exists"

    config = Config(
        mu=50,
    )

    _, _, digiConfig, geoSelectionConfigFile = config.getDetectorInfo()

    runHashingSeeding(
        10,
        trk_geo,
        field,
        outputDir=str(tmp_path),
        saveFiles=True,
        npileup=config.mu,
        seedingAlgorithm=config.seedingAlgorithm,
        maxSeedsPerSpM=config.maxSeedsPerSpM,
        digiConfig=digiConfig,
        geoSelectionConfigFile=geoSelectionConfigFile,
        config=config,
        s=seq,
        rnd=rnd,
    ).run()

    del seq

    for fn, tn in root_files:
        fp = tmp_path / fn
        assert fp.exists(), f"{fp} does not exist"
        assert fp.stat().st_size > 100, f"{fp} is too small: {fp.stat().st_size} bytes"

        if tn is not None:
            assert_has_entries(fp, tn)
            assert_root_hash(fn, fp)

    assert_csv_output(tmp_path, "particles_simulated")
    assert_csv_output(tmp_path, "seed")


def test_seeding_orthogonal(tmp_path, trk_geo, field, assert_root_hash):
    from seeding import runSeeding, SeedingAlgorithm

    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * acts.UnitConstants.T))

    csv = tmp_path / "csv"
    csv.mkdir()

    seq = Sequencer(events=10, numThreads=1)

    root_files = [
        (
            "estimatedparams.root",
            "estimatedparams",
        ),
        (
            "performance_seeding.root",
            None,
        ),
        (
            "particles.root",
            "particles",
        ),
        (
            "particles_simulation.root",
            "particles",
        ),
    ]

    for fn, _ in root_files:
        fp = tmp_path / fn
        assert not fp.exists()

    assert len(list(csv.iterdir())) == 0

    runSeeding(
        trk_geo,
        field,
        outputDir=str(tmp_path),
        s=seq,
        seedingAlgorithm=SeedingAlgorithm.OrthogonalTriplet,
    ).run()

    for fn, tn in root_files:
        fp = tmp_path / fn
        assert fp.exists()
        assert fp.stat().st_size > 100

        if tn is not None:
            assert_has_entries(fp, tn)
            assert_root_hash(fn, fp)

    assert_csv_output(csv, "particles")
    assert_csv_output(csv, "particles_simulated")


def test_itk_seeding(tmp_path, trk_geo, field, assert_root_hash):
    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * acts.UnitConstants.T))

    csv = tmp_path / "csv"
    csv.mkdir()

    seq = Sequencer(events=10, numThreads=1)

    root_files = [
        (
            "estimatedparams.root",
            "estimatedparams",
        ),
        (
            "performance_seeding.root",
            None,
        ),
        (
            "particles.root",
            "particles",
        ),
        (
            "particles_simulation.root",
            "particles",
        ),
    ]

    for fn, _ in root_files:
        fp = tmp_path / fn
        assert not fp.exists()

    assert len(list(csv.iterdir())) == 0

    rnd = acts.examples.RandomNumbers(seed=42)

    from acts.examples.simulation import (
        addParticleGun,
        EtaConfig,
        MomentumConfig,
        ParticleConfig,
        addFatras,
        addDigitization,
        ParticleSelectorConfig,
        addDigiParticleSelection,
    )

    addParticleGun(
        seq,
        MomentumConfig(1.0 * u.GeV, 10.0 * u.GeV, True),
        EtaConfig(-4.0, 4.0, True),
        ParticleConfig(1, acts.PdgParticle.eMuon, True),
        outputDirCsv=tmp_path / "csv",
        outputDirRoot=str(tmp_path),
        rnd=rnd,
    )

    addFatras(
        seq,
        trk_geo,
        field,
        outputDirCsv=tmp_path / "csv",
        outputDirRoot=str(tmp_path),
        rnd=rnd,
    )

    srcdir = Path(__file__).resolve().parent.parent.parent.parent
    addDigitization(
        seq,
        trk_geo,
        field,
        digiConfigFile=srcdir / "Examples/Configs/generic-digi-smearing-config.json",
        rnd=rnd,
    )

    addDigiParticleSelection(
        seq,
        ParticleSelectorConfig(
            pt=(0.9 * u.GeV, None),
            eta=(-4, 4),
            measurements=(9, None),
            removeNeutral=True,
        ),
    )

    from acts.examples.reconstruction import (
        addSeeding,
    )
    from acts.examples.itk import itkSeedingAlgConfig, InputSpacePointsType

    addSeeding(
        seq,
        trk_geo,
        field,
        *itkSeedingAlgConfig(InputSpacePointsType.PixelSpacePoints),
        acts.logging.VERBOSE,
        geoSelectionConfigFile=srcdir / "Examples/Configs/generic-seeding-config.json",
        outputDirRoot=str(tmp_path),
    )

    seq.run()

    for fn, tn in root_files:
        fp = tmp_path / fn
        assert fp.exists()
        assert fp.stat().st_size > 100

        if tn is not None:
            assert_has_entries(fp, tn)
            assert_root_hash(fn, fp)

    assert_csv_output(csv, "particles")
    assert_csv_output(csv, "particles_simulated")


@pytest.mark.slow
def test_propagation(tmp_path, trk_geo, field, seq, assert_root_hash):
    from propagation import runPropagation

    root_files = [
        (
            "propagation_summary.root",
            "propagation_summary",
            10000,
        )
    ]

    for fn, _, _ in root_files:
        fp = tmp_path / fn
        assert not fp.exists()

    runPropagation(trk_geo, field, str(tmp_path), s=seq).run()

    for fn, tn, ee in root_files:
        fp = tmp_path / fn
        assert fp.exists()
        assert fp.stat().st_size > 2**10 * 50
        assert_entries(fp, tn, ee)
        assert_root_hash(fn, fp)


def test_particle_gun(tmp_path, assert_root_hash):
    from particle_gun import runParticleGun

    s = Sequencer(events=20, numThreads=-1)

    csv_dir = tmp_path / "csv"
    root_file = tmp_path / "particles.root"

    assert not csv_dir.exists()
    assert not root_file.exists()

    runParticleGun(str(tmp_path), s=s).run()

    assert csv_dir.exists()
    assert root_file.exists()

    assert len([f for f in csv_dir.iterdir() if f.name.endswith("particles.csv")]) > 0
    assert all([f.stat().st_size > 100 for f in csv_dir.iterdir()])

    assert root_file.stat().st_size > 200
    assert_entries(root_file, "particles", 20)
    assert_root_hash(root_file.name, root_file)


ACTS_DIR = Path(__file__).parent.parent.parent.parent
CONFIG_DIR = ACTS_DIR / "Examples/Configs"
DIGI_SHARE_DIR = (
    Path(__file__).parent.parent.parent.parent
    / "Examples/Algorithms/Digitization/share"
)


@pytest.mark.parametrize(
    "digi_config_file",
    [
        CONFIG_DIR / "generic-digi-smearing-config.json",
        CONFIG_DIR / "generic-digi-geometric-config.json",
    ],
    ids=["smeared", "geometric"],
)
def test_digitization_example(trk_geo, tmp_path, assert_root_hash, digi_config_file):
    from digitization import runDigitization

    s = Sequencer(events=10, numThreads=-1)

    csv_dir = tmp_path / "csv"
    root_file = tmp_path / "measurements.root"
    cluster_file = tmp_path / "clusters.root"

    assert not root_file.exists()
    assert not cluster_file.exists()
    assert not csv_dir.exists()

    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * u.T))
    runDigitization(
        trk_geo, field, outputDir=tmp_path, digiConfigFile=digi_config_file, s=s
    )

    s.run()

    assert root_file.exists()
    assert cluster_file.exists()
    assert csv_dir.exists()

    assert len(list(csv_dir.iterdir())) == 3 * s.config.events
    assert all(f.stat().st_size > 50 for f in csv_dir.iterdir())

    assert_root_hash(root_file.name, root_file)
    assert_root_hash(cluster_file.name, cluster_file)


@pytest.mark.parametrize(
    "digi_config_file",
    [
        CONFIG_DIR / "generic-digi-smearing-config.json",
        CONFIG_DIR / "generic-digi-geometric-config.json",
        pytest.param(
            (ACTS_DIR / "Examples/Configs" / "odd-digi-smearing-config.json"),
            marks=[
                pytest.mark.odd,
            ],
        ),
        pytest.param(
            (ACTS_DIR / "Examples/Configs" / "odd-digi-smearing-config-notime.json"),
            marks=[
                pytest.mark.odd,
            ],
        ),
        pytest.param(
            (ACTS_DIR / "Examples/Configs" / "odd-digi-geometric-config.json"),
            marks=[
                pytest.mark.odd,
            ],
        ),
        pytest.param(
            (ACTS_DIR / "Examples/Configs" / "odd-digi-geometric-config-notime.json"),
            marks=[
                pytest.mark.odd,
            ],
        ),
    ],
    ids=[
        "generic-smeared",
        "generic-geometric",
        "odd-smeared",
        "odd-smeared-notime",
        "odd-geometric",
        "odd-geometric-notime",
    ],
)
def test_digitization_example_input_parsing(digi_config_file):
    from acts.examples.json import readDigiConfigFromJson

    readDigiConfigFromJson(str(digi_config_file))


@pytest.mark.parametrize(
    "digi_config_file",
    [
        CONFIG_DIR / "generic-digi-smearing-config.json",
        CONFIG_DIR / "generic-digi-geometric-config.json",
    ],
    ids=["smeared", "geometric"],
)
def test_digitization_example_input(
    trk_geo, tmp_path, assert_root_hash, digi_config_file
):
    from particle_gun import runParticleGun
    from digitization import runDigitization

    ptcl_dir = tmp_path / "ptcl"
    ptcl_dir.mkdir()
    pgs = Sequencer(events=20, numThreads=-1)
    runParticleGun(str(ptcl_dir), s=pgs)

    pgs.run()

    s = Sequencer(numThreads=-1)

    csv_dir = tmp_path / "csv"
    root_file = tmp_path / "measurements.root"
    cluster_file = tmp_path / "clusters.root"

    assert not root_file.exists()
    assert not cluster_file.exists()
    assert not csv_dir.exists()

    assert_root_hash(
        "particles.root",
        ptcl_dir / "particles.root",
    )

    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * u.T))
    runDigitization(
        trk_geo,
        field,
        outputDir=tmp_path,
        digiConfigFile=digi_config_file,
        particlesInput=ptcl_dir / "particles.root",
        s=s,
        doMerge=True,
    )

    s.run()

    assert root_file.exists()
    assert cluster_file.exists()
    assert csv_dir.exists()

    assert len(list(csv_dir.iterdir())) == 3 * pgs.config.events
    assert all(f.stat().st_size > 50 for f in csv_dir.iterdir())

    assert_root_hash(root_file.name, root_file)
    assert_root_hash(cluster_file.name, cluster_file)


def test_digitization_config_example(trk_geo, tmp_path):
    from digitization_config import runDigitizationConfig

    out_file = tmp_path / "output.json"
    assert not out_file.exists()

    input = (
        Path(__file__).parent
        / "../../../Examples/Configs/generic-digi-smearing-config.json"
    )
    assert input.exists(), input.resolve()

    runDigitizationConfig(trk_geo, input=input, output=out_file)

    assert out_file.exists()

    with out_file.open() as fh:
        data = json.load(fh)
    assert len(data.keys()) == 2
    assert data["acts-geometry-hierarchy-map"]["format-version"] == 0
    assert (
        data["acts-geometry-hierarchy-map"]["value-identifier"]
        == "digitization-configuration"
    )
    assert len(data["entries"]) == 27


@pytest.mark.parametrize(
    "truthSmeared,truthEstimated",
    [
        [False, False],
        [False, True],
        [True, False],
    ],
    ids=["full_seeding", "truth_estimated", "truth_smeared"],
)
@pytest.mark.slow
def test_ckf_tracks_example(
    tmp_path, assert_root_hash, truthSmeared, truthEstimated, detector_config
):
    csv = tmp_path / "csv"

    assert not csv.exists()

    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * u.T))
    events = 100
    s = Sequencer(events=events, numThreads=-1)

    root_files = [
        (
            "performance_finding_ckf.root",
            None,
        ),
        (
            "trackstates_ckf.root",
            "trackstates",
        ),
        (
            "tracksummary_ckf.root",
            "tracksummary",
        ),
    ]

    if not truthSmeared:
        root_files += [
            (
                "performance_seeding.root",
                None,
            ),
        ]

    for rf, _ in root_files:
        assert not (tmp_path / rf).exists()

    from ckf_tracks import runCKFTracks

    with detector_config.detector:
        runCKFTracks(
            detector_config.trackingGeometry,
            detector_config.decorators,
            field=field,
            outputCsv=True,
            outputDir=tmp_path,
            geometrySelection=detector_config.geometrySelection,
            digiConfigFile=detector_config.digiConfigFile,
            truthSmearedSeeded=truthSmeared,
            truthEstimatedSeeded=truthEstimated,
            s=s,
        )

        s.run()

    assert csv.exists()
    for rf, tn in root_files:
        rp = tmp_path / rf
        assert rp.exists()
        if tn is not None:
            assert_root_hash(rf, rp)

    assert (
        len([f for f in csv.iterdir() if f.name.endswith("tracks_ckf.csv")]) == events
    )
    assert all([f.stat().st_size > 300 for f in csv.iterdir()])


def test_ckf_seed_deduplication_measurement_subset(generic_detector_config):
    """CKF with seed deduplication on a real measurement subset.

    Source links of a subset keep their original-container indices, so the
    seed deduplicator has to cover the full container, not only the subset.
    Every fourth measurement is dropped, so most indices are past the subset
    size.
    """
    from acts.examples import (
        ConstTrackContainer,
        IndexSourceLink,
        MeasurementContainer,
        MeasurementSubset,
        ReadDataHandle,
        WriteDataHandle,
    )
    from acts.examples.simulation import (
        addParticleGun,
        MomentumConfig,
        EtaConfig,
        PhiConfig,
        ParticleConfig,
        addFatras,
        addDigitization,
        ParticleSelectorConfig,
        addDigiParticleSelection,
    )
    from acts.examples.reconstruction import (
        addSeeding,
        SeedFinderConfigArg,
        SeedFinderOptionsArg,
        addCKFTracks,
        CkfConfig,
    )

    prefix = "subset_"
    dropEvery = 4

    class DropMeasurements(acts.examples.IAlgorithm):
        def __init__(self):
            super().__init__(name="DropMeasurements", level=acts.logging.INFO)
            self._measurements = ReadDataHandle(
                self, MeasurementContainer, "InputMeasurements"
            )
            self._measurements.initialize("measurements")
            self._subset = WriteDataHandle(
                self, MeasurementSubset, "OutputMeasurementSubset"
            )
            self._subset.initialize(f"{prefix}measurement_subset")

        def execute(self, context):
            measurements = self._measurements(context.eventStore)
            indices = [i for i in range(len(measurements)) if i % dropEvery != 0]
            self._subset(context, MeasurementSubset(measurements, indices))
            return acts.examples.ProcessCode.SUCCESS

    class CheckTracks(acts.examples.IAlgorithm):
        nTracks = 0

        def __init__(self):
            super().__init__(name="CheckTracks", level=acts.logging.INFO)
            self._tracks = ReadDataHandle(self, ConstTrackContainer, "InputTracks")
            self._tracks.initialize(f"{prefix}ckf_tracks")

        def execute(self, context):
            tracks = self._tracks(context.eventStore)
            for track in tracks:
                for state in track.trackStates:
                    if not state.hasUncalibratedSourceLink:
                        continue
                    sourceLink = IndexSourceLink.fromSourceLink(
                        state.uncalibratedSourceLink
                    )
                    # the CKF only picks measurements from the subset
                    assert sourceLink.index() % dropEvery != 0
            CheckTracks.nTracks += len(tracks)
            return acts.examples.ProcessCode.SUCCESS

    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * u.T))
    rnd = acts.examples.RandomNumbers(seed=42)
    s = Sequencer(events=3, numThreads=1)

    with generic_detector_config.detector:
        trackingGeometry = generic_detector_config.trackingGeometry

        addParticleGun(
            s,
            MomentumConfig(1 * u.GeV, 10 * u.GeV, transverse=True),
            EtaConfig(-2.0, 2.0, uniform=True),
            PhiConfig(0.0, 360.0 * u.degree),
            ParticleConfig(4, acts.PdgParticle.eMuon, randomizeCharge=True),
            multiplicity=5,
            rnd=rnd,
        )
        addFatras(s, trackingGeometry, field, rnd=rnd)
        addDigitization(
            s,
            trackingGeometry,
            field,
            digiConfigFile=generic_detector_config.digiConfigFile,
            rnd=rnd,
        )
        addDigiParticleSelection(
            s,
            ParticleSelectorConfig(
                pt=(0.5 * u.GeV, None),
                measurements=(9, None),
                removeNeutral=True,
            ),
        )

        s.addAlgorithm(DropMeasurements())

        addSeeding(
            s,
            trackingGeometry,
            field,
            SeedFinderConfigArg(
                r=(None, 200 * u.mm),
                deltaR=(1 * u.mm, 300 * u.mm),
                collisionRegion=(-250 * u.mm, 250 * u.mm),
                z=(-2000 * u.mm, 2000 * u.mm),
                maxSeedsPerSpM=1,
                sigmaScattering=5,
                radLengthPerSeed=0.1,
                minPt=500 * u.MeV,
                impactMax=3 * u.mm,
            ),
            SeedFinderOptionsArg(bFieldInZ=2 * u.T, beamPos=(0.0, 0.0)),
            geoSelectionConfigFile=generic_detector_config.geometrySelection,
            prefix=prefix,
        )
        addCKFTracks(
            s,
            trackingGeometry,
            field,
            ckfConfig=CkfConfig(
                chi2CutOffMeasurement=15.0,
                chi2CutOffOutlier=25.0,
                numMeasurementsCutOff=10,
                seedDeduplication=True,
                stayOnSeed=True,
            ),
            prefix=prefix,
        )

        s.addAlgorithm(CheckTracks())

        s.run()

    assert CheckTracks.nTracks > 0


@pytest.mark.pypi
def test_pypi_finding_fitting_demo(tmp_path, generic_detector_config):
    """Pytest wrapper for pypi_finding_fitting_demo.py, the script used as
    the cibuildwheel wheel smoke test. Exercises particle gun -> Fatras ->
    digitization -> pure-Python proto-tracking/fitting -> truth matching
    -> performance histograms, using only what's in the wheel (no ROOT).
    """
    srcdir = Path(__file__).resolve().parent.parent.parent.parent

    with generic_detector_config.detector:
        from pypi_finding_fitting_demo import runPypiFindingFittingDemo

        field = acts.ConstantBField(acts.Vector3(0.0, 0.0, 2.0 * u.T))
        geoSelectionConfigFile = (
            srcdir / "Examples/Configs/generic-pixel-sstrips-lstrips-spacepoints.json"
        )

        s, perfWriterFinder, perfWriterFitter = runPypiFindingFittingDemo(
            trackingGeometry=generic_detector_config.trackingGeometry,
            field=field,
            digiConfigFile=generic_detector_config.digiConfigFile,
            geoSelectionConfigFile=geoSelectionConfigFile,
            outputDir=tmp_path,
            decorators=generic_detector_config.decorators,
            s=Sequencer(events=1, numThreads=1, logLevel=acts.logging.INFO),
        )
        s.run()

        finderHistograms = perfWriterFinder.histograms()
        fitterHistograms = perfWriterFitter.histograms()

        assert len(finderHistograms) == 79
        assert len(fitterHistograms) == 236

        expectedKeys = {
            "nStates_vs_eta",
            "pixel_nStates_vs_eta",
            "sstrip_nStates_vs_eta",
            "lstrip_nStates_vs_eta",
        }
        assert expectedKeys <= set(finderHistograms), (
            f"missing per-subdetector histograms: "
            f"{expectedKeys - set(finderHistograms)}"
        )

        finderStats = perfWriterFinder.stats()
        expectedStatsKeys = {
            "nTotalTracks",
            "nTotalMatchedTracks",
            "nTotalFakeTracks",
            "nTotalDuplicateTracks",
            "nTotalUnmatchedTracks",
            "nTotalTracksMissingRefSurface",
            "nTotalMeasurements",
            "nTotalOutliers",
            "nTotalHoles",
            "nTotalSharedHits",
            "nTotalParticles",
            "nTotalMatchedParticles",
            "nTotalDuplicateParticles",
            "nTotalFakeParticles",
            "nTotalQualityTracks",
            "efficiencyTracks",
            "fakeRatioTracks",
            "duplicateRatioTracks",
            "efficiencyParticles",
            "fakeRatioParticles",
            "duplicateRatioParticles",
            "meanCompleteness",
            "meanPurity",
            "subDetectors",
        }
        assert expectedStatsKeys <= set(
            finderStats
        ), f"missing stats keys: {expectedStatsKeys - set(finderStats)}"
        assert finderStats["nTotalTracks"] > 0

        expectedSubDetectorKeys = {
            "nTrackStates",
            "nMeasurements",
            "nOutliers",
            "nHoles",
            "nSharedHits",
        }
        assert set(finderStats["subDetectors"]) == {"pixel", "sstrip", "lstrip"}
        for name, sub in finderStats["subDetectors"].items():
            assert expectedSubDetectorKeys <= set(sub), (
                f"missing stats keys for {name}: "
                f"{expectedSubDetectorKeys - set(sub)}"
            )


@pytest.mark.skipif(not dd4hepEnabled, reason="DD4hep not set up")
@pytest.mark.odd
@pytest.mark.slow
def test_full_chain_odd_example(tmp_path):
    # This test literally only ensures that the full chain example can run without erroring out

    script = (
        Path(__file__).parent.parent.parent.parent
        / "Examples"
        / "Scripts"
        / "Python"
        / "full_chain_odd.py"
    )
    assert script.exists()
    env = os.environ.copy()
    env["ACTS_LOG_FAILURE_THRESHOLD"] = "ERROR"
    try:
        subprocess.check_call(
            [sys.executable, str(script), "-n1"],
            cwd=tmp_path,
            env=env,
            stderr=subprocess.STDOUT,
        )
    except subprocess.CalledProcessError as e:
        if e.output is not None:
            print(e.output.decode("utf-8"))
        raise


@pytest.mark.parametrize(
    "backend",
    [
        pytest.param(
            "cuda",
            marks=pytest.mark.skipif(
                not tracccCudaEnabled,
                reason="traccc CUDA backend / CUDA device not available",
            ),
        ),
        pytest.param(
            "hip",
            marks=pytest.mark.skipif(
                not tracccHipEnabled,
                reason="traccc HIP backend / HIP device not available",
            ),
        ),
    ],
)
@pytest.mark.skipif(not dd4hepEnabled, reason="DD4hep not set up")
@pytest.mark.odd
@pytest.mark.slow
def test_full_chain_odd_traccc_example(tmp_path, backend):
    script = (
        Path(__file__).parent.parent.parent.parent
        / "Examples"
        / "Scripts"
        / "Python"
        / "full_chain_odd_traccc.py"
    )
    assert script.exists()
    env = os.environ.copy()
    env["ACTS_LOG_FAILURE_THRESHOLD"] = "ERROR"
    try:
        subprocess.check_call(
            [
                sys.executable,
                str(script),
                f"--backend={backend}",
                "-n1",
                "--gun-multiplicity=10",
                f"--output={tmp_path}",
            ],
            cwd=tmp_path,
            env=env,
            stderr=subprocess.STDOUT,
        )
    except subprocess.CalledProcessError as e:
        if e.output is not None:
            print(e.output.decode("utf-8"))
        raise

    for name in ["tracksummary_traccc.root", "performance_finding_traccc.root"]:
        assert (tmp_path / name).exists()


@pytest.mark.skipif(
    not dd4hepEnabled or not geant4Enabled, reason="DD4hep and/or Geant4 not set up"
)
@pytest.mark.slow
@pytest.mark.xdist_group("heavy")
def test_full_chain_odd_example_pythia_geant4(tmp_path):
    # This test literally only ensures that the full chain example can run without erroring out

    script = (
        Path(__file__).parent.parent.parent.parent
        / "Examples"
        / "Scripts"
        / "Python"
        / "full_chain_odd.py"
    )
    assert script.exists()
    env = os.environ.copy()
    env["ACTS_LOG_FAILURE_THRESHOLD"] = "ERROR"
    try:
        stdout = subprocess.check_output(
            [
                sys.executable,
                str(script),
                "-n1",
                "--geant4",
                "--ttbar",
                "--ttbar-pu",
                "10",
            ],
            cwd=tmp_path,
            env=env,
            stderr=subprocess.STDOUT,
        )
        stdout = stdout.decode("utf-8")
    except subprocess.CalledProcessError as e:
        print(e.output.decode("utf-8"))
        raise

    # collect and compare known errors
    errors = []
    error_regex = re.compile(r"^\d\d:\d\d:\d\d\s+(\w+)\s+ERROR\s+", re.MULTILINE)
    for match in error_regex.finditer(stdout):
        (algo,) = match.groups()
        errors.append(algo)
    errors = collections.Counter(errors)
    assert dict(errors) == {}, stdout


@pytest.mark.skipif(not dd4hepEnabled, reason="DD4hep not set up")
@pytest.mark.skipif(not onnxEnabled, reason="ONNX plugin not enabled")
@pytest.mark.slow
def test_ML_Ambiguity_Solver(tmp_path, assert_root_hash):
    # This test literally only ensures that the full chain example can run without erroring out

    root_file = "performance_finding_ambiML.root"
    output_dir = "odd_output"
    assert not (tmp_path / root_file).exists()

    script = (
        Path(__file__).parent.parent.parent.parent
        / "Examples"
        / "Scripts"
        / "Python"
        / "full_chain_odd.py"
    )
    assert script.exists()
    env = os.environ.copy()
    env["ACTS_LOG_FAILURE_THRESHOLD"] = "ERROR"
    try:
        subprocess.check_call(
            [
                sys.executable,
                str(script),
                "-n1",
                "--ambi-solver",
                "ML",
                "--output-root",
            ],
            cwd=tmp_path,
            env=env,
            stderr=subprocess.STDOUT,
        )
    except subprocess.CalledProcessError as e:
        if e.output is not None:
            print(e.output.decode("utf-8"))
        raise

    rfp = tmp_path / output_dir / root_file
    assert rfp.exists()

    assert_root_hash(root_file, rfp)


def test_bfield_writing(tmp_path, seq, assert_root_hash):
    from bfield_writing import runBFieldWriting

    root_files = [
        ("solenoid.root", "solenoid", 100),
        ("solenoid2.root", "solenoid", 100),
    ]

    for fn, _, _ in root_files:
        fp = tmp_path / fn
        assert not fp.exists()

    runBFieldWriting(outputDir=tmp_path, rewrites=1)

    for fn, tn, ee in root_files:
        fp = tmp_path / fn
        assert fp.exists()
        assert fp.stat().st_size > 2**10 * 2
        assert_entries(fp, tn, ee)
        assert_root_hash(fn, fp)


def assert_gnn_output(output_dir: Path):
    """Smoke check for the ROOT files written by the GNN chain.

    Deliberately not a hash comparison. The GPU CI pool is heterogeneous, and
    the ONNX backend is not bit-stable across GPU architectures: Ampere runs
    GEMMs in TF32 by default while Turing has no TF32 at all, so a reference
    hash recorded on one card does not hold on the other.

    Both files are opened and both ntuple trees are looked up, so a chain that
    crashed or a writer that produced nothing still fails here. The entry
    counts are printed but not asserted on: the metric learning chain currently
    finds no tracks at all (acts-project/acts#5911), and the reference hashes
    this replaces pinned exactly that empty output. Assert on the counts again
    once that is fixed.
    """
    import uproot

    perf_file = output_dir / "performance_finding_gnn.root"
    ntuple_file = output_dir / "ntuple_finding_gnn.root"

    for f in (perf_file, ntuple_file):
        assert f.exists(), f"{f} was not written"

    with uproot.open(perf_file) as rf:
        assert len(rf.keys()) > 0, f"{perf_file} has no content"

    with uproot.open(ntuple_file) as rf:
        for tree in ("track_finder_tracks", "track_finder_particles"):
            print(f"{ntuple_file.name}:{tree} has {rf[tree].num_entries} entries")


@pytest.mark.parametrize("hardware", ["cpu", "gpu"])
@pytest.mark.skipif(not gnnEnabled, reason="Gnn environment not set up")
def test_gnn_metric_learning(tmp_path, trk_geo, field, assert_root_hash, hardware):
    """Test GNN track finding with metric learning graph construction"""
    if hardware == "cpu":
        pytest.skip("CPU not yet supported")

    root_files = ["performance_finding_gnn.root", "ntuple_finding_gnn.root"]
    for f in root_files:
        assert not (tmp_path / f).exists()

    # Check if models exist using MODEL_STORAGE environment variable
    model_storage = os.environ.get("MODEL_STORAGE")
    assert model_storage is not None, "MODEL_STORAGE environment variable is not set"
    ci_models = Path(model_storage)

    model_subdir = "torchscript_models"
    model_ext = "pt"
    filter_name = "filter"

    assert (ci_models / "torchscript_models/embed.pt").exists()
    assert (ci_models / f"{model_subdir}/{filter_name}.{model_ext}").exists()
    assert (ci_models / f"{model_subdir}/gnn.{model_ext}").exists()

    repo_root = Path(__file__).parent.parent.parent.parent
    script = repo_root / "Examples/Scripts/Python/gnn.py"
    assert script.exists()
    env = os.environ.copy()
    env["ACTS_LOG_FAILURE_THRESHOLD"] = "WARNING"
    env["MODEL_STORAGE"] = model_storage

    if hardware == "cpu":
        env["CUDA_VISIBLE_DEVICES"] = ""

    try:
        subprocess.check_call(
            [sys.executable, str(script)],
            cwd=tmp_path,
            env=env,
            stderr=subprocess.STDOUT,
        )
    except subprocess.CalledProcessError as e:
        if e.output is not None:
            print(e.output.decode("utf-8"))
        raise

    assert_gnn_output(tmp_path)
    for f in root_files:
        assert_root_hash(f, tmp_path / f)


@pytest.mark.odd
@pytest.mark.parametrize("hardware", ["gpu"])
@pytest.mark.skipif(not gnnEnabled, reason="Gnn environment not set up")
def test_gnn_shrink_nodes_same_output(tmp_path, hardware):
    """Verify that shrinkNodes=True produces the same tracks as shrinkNodes=False"""
    from helpers.hash_root import hash_root_file
    from gnn_module_map_odd import runGnnModuleMap
    from acts.examples.odd import getOpenDataDetector

    model_storage = os.environ.get("MODEL_STORAGE")
    assert model_storage is not None, "MODEL_STORAGE environment variable is not set"
    ci_models = Path(model_storage)

    module_map = str(ci_models / "module_map_odd_2k_events.1e-03.float.v1_3_PATCH")
    gnn_model = str(ci_models / "gnn_odd_module_map.pt")
    assert Path(module_map + ".doublets.root").exists()
    assert Path(module_map + ".triplets.root").exists()
    assert Path(gnn_model).exists()

    repo_root = Path(__file__).parent.parent.parent.parent

    output_dirs = {}
    for shrink in (False, True):
        out = tmp_path / ("shrink" if shrink else "noshrink")
        out.mkdir()
        detector = getOpenDataDetector()
        field = acts.ConstantBField(acts.Vector3(0, 0, 2 * u.T))
        s = Sequencer(events=2, numThreads=1)
        with detector:
            runGnnModuleMap(
                trackingGeometry=detector.trackingGeometry(),
                field=field,
                geometrySelection=str(
                    repo_root / "Examples/Configs/odd-seeding-config.json"
                ),
                stripGeometrySelection=str(
                    repo_root / "Examples/Configs/odd-strip-spacepoint-selection.json"
                ),
                digiConfigFile=str(
                    repo_root / "Examples/Configs/odd-digi-smearing-config.json"
                ),
                moduleMapPath=module_map,
                gnnModel=gnn_model,
                outputDir=out,
                shrinkNodes=shrink,
                s=s,
            )
        del s  # Ensure ROOT TFile is closed (happens in sequencer destructor)
        output_dirs[shrink] = out

    root_files = ["performance_finding_gnn.root", "ntuple_finding_gnn.root"]
    for fname in root_files:
        h_no_shrink = hash_root_file(output_dirs[False] / fname)
        h_shrink = hash_root_file(output_dirs[True] / fname)
        assert h_no_shrink == h_shrink, (
            f"shrinkNodes changed output for {fname}: " f"{h_no_shrink} != {h_shrink}"
        )


@pytest.mark.odd
@pytest.mark.skipif(not gnnEnabled, reason="Gnn environment not set up")
@pytest.mark.parametrize("backend", ["torch", "onnx"])
@pytest.mark.parametrize("hardware", ["gpu"])
def test_gnn_module_map(tmp_path, assert_root_hash, backend, hardware):
    """Test GNN track finding with module map graph construction on ODD"""
    from gnn_module_map_odd import runGnnModuleMap
    from acts.examples.odd import getOpenDataDetector

    # Get model storage from MODEL_STORAGE environment variable
    model_storage = os.environ.get("MODEL_STORAGE")
    assert model_storage is not None, "MODEL_STORAGE environment variable is not set"
    ci_models = Path(model_storage)

    # Map backend to file extension
    model_ext = ".pt" if backend == "torch" else ".onnx"

    # Dict of required files - used for checking and as kwargs
    required_files = {
        "moduleMapPath": str(
            ci_models / "module_map_odd_2k_events.1e-03.float.v1_3_PATCH"
        ),
        "gnnModel": str(ci_models / f"gnn_odd_module_map{model_ext}"),
    }

    repo_root = Path(__file__).parent.parent.parent.parent

    # Check if all required files exist
    assert Path(required_files["moduleMapPath"] + ".doublets.root").exists()
    assert Path(required_files["moduleMapPath"] + ".triplets.root").exists()
    assert Path(required_files["gnnModel"]).exists()

    # Set up ODD detector
    detector = getOpenDataDetector()
    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * u.T))
    seq = Sequencer(events=5, numThreads=1)

    # Run GNN module map workflow
    with detector:
        runGnnModuleMap(
            trackingGeometry=detector.trackingGeometry(),
            field=field,
            geometrySelection=str(
                repo_root / "Examples/Configs/odd-seeding-config.json"
            ),
            stripGeometrySelection=str(
                repo_root / "Examples/Configs/odd-strip-spacepoint-selection.json"
            ),
            digiConfigFile=str(
                repo_root / "Examples/Configs/odd-digi-smearing-config.json"
            ),
            outputDir=tmp_path,
            s=seq,
            **required_files,
        )

    # Verify output
    assert_gnn_output(tmp_path)
    assert_root_hash("ntuple_finding_gnn.root", tmp_path / "ntuple_finding_gnn.root")
    assert_root_hash(
        "performance_finding_gnn.root", tmp_path / "performance_finding_gnn.root"
    )


@pytest.mark.odd
@pytest.mark.skipif(not gnnEnabled, reason="Gnn environment not set up")
@pytest.mark.parametrize("useEdgeLayerConnector", [False, True])
def test_gnn4itk_example(tmp_path, assert_root_hash, useEdgeLayerConnector):
    from gnn4itk_example import runGNN4ITk
    from acts.examples.odd import getOpenDataDetector, getOpenDataDetectorDirectory
    from acts.examples.simulation import (
        addParticleGun,
        ParticleConfig,
        EtaConfig,
        PhiConfig,
        MomentumConfig,
        addFatras,
        addDigitization,
    )
    from acts.examples.reconstruction import addSpacePointsMaking
    from acts.examples.root import RootAthenaDumpWriter

    model_storage = os.environ.get("MODEL_STORAGE")
    assert model_storage is not None, "MODEL_STORAGE environment variable is not set"
    ci_models = Path(model_storage)

    model = ci_models / "gnn_odd_module_map.onnx"
    module_map = str(ci_models / "module_map_odd_2k_events.1e-03.float.v1_3_PATCH")

    assert model.exists()
    assert Path(module_map + ".doublets.root").exists(), (
        module_map + ".doublets.root does not exist"
    )
    assert Path(module_map + ".triplets.root").exists()

    repo_root = Path(__file__).parent.parent.parent.parent
    odd_dir = getOpenDataDetectorDirectory()

    digi_config = odd_dir / "config/odd-digi-smearing-config.json"
    pixel_geo_selection = repo_root / "Examples/Configs/odd-seeding-config.json"
    strip_geo_selection = (
        repo_root / "Examples/Configs/odd-strip-spacepoint-selection.json"
    )

    dump_file = tmp_path / "athena_dump.root"

    detector = getOpenDataDetector()
    field = acts.ConstantBField(acts.Vector3(0, 0, 2 * u.T))
    rnd = acts.examples.RandomNumbers(seed=42)

    with detector:
        s = Sequencer(events=1, numThreads=1, logLevel=acts.logging.WARNING)
        addParticleGun(
            s,
            ParticleConfig(num=4, pdg=acts.PdgParticle.eMuon, randomizeCharge=True),
            EtaConfig(-2.0, 2.0, uniform=True),
            MomentumConfig(1.0 * u.GeV, 100.0 * u.GeV, transverse=True),
            PhiConfig(0.0, 360.0 * u.degree),
            vtxGen=acts.examples.GaussianVertexGenerator(
                mean=acts.Vector4(0, 0, 0, 0),
                stddev=acts.Vector4(0, 0, 0, 0),
            ),
            multiplicity=1,
            rnd=rnd,
        )
        addFatras(
            s,
            detector.trackingGeometry(),
            field,
            rnd=rnd,
            enableInteractions=True,
        )
        addDigitization(
            s,
            detector.trackingGeometry(),
            field,
            digiConfigFile=digi_config,
            rnd=rnd,
        )
        addSpacePointsMaking(
            s,
            detector.trackingGeometry(),
            geoSelectionConfigFile=pixel_geo_selection,
            stripGeoSelectionConfigFile=strip_geo_selection,
        )
        s.addWriter(
            RootAthenaDumpWriter(
                level=acts.logging.WARNING,
                inputParticles="particles_simulated",
                inputClusters="clusters",
                inputMeasurements="measurements",
                inputMeasParticleMap="measurement_particles_map",
                inputSpacePoints="spacepoints",
                filePath=str(dump_file),
            )
        )
        s.run()

    assert dump_file.exists()

    runGNN4ITk(
        inputRootDump=dump_file,
        moduleMapPath=module_map,
        gnnModel=model,
        outputDir=tmp_path,
        events=1,
        useEdgeLayerConnector=useEdgeLayerConnector,
        logLevel=acts.logging.INFO,
    )


@pytest.mark.odd
def test_strip_space_points(detector_config, field, tmp_path, assert_root_hash):
    if detector_config.name == "generic":
        pytest.skip("No strip space point formation for the generic detector currently")

    from strip_space_points import createStripSpacePoints

    s = Sequencer(events=20, numThreads=-1)

    config_path = Path(__file__).parent.parent.parent.parent / "Examples" / "Configs"

    geo_selection = config_path / "odd-strip-spacepoint-selection.json"
    digi_config_file = config_path / "odd-digi-smearing-config.json"

    with detector_config.detector:
        createStripSpacePoints(
            trackingGeometry=detector_config.trackingGeometry,
            field=field,
            digiConfigFile=digi_config_file,
            geoSelection=geo_selection,
            outputDir=tmp_path,
            s=s,
        ).run()

    root_file = "strip_space_points.root"
    rfp = tmp_path / root_file

    assert_root_hash(root_file, rfp)


@pytest.mark.skipif(not geant4Enabled, reason="Geant4 not set up")
@pytest.mark.skipif(not geomodelEnabled, reason="Geomodel not set up")
@pytest.mark.slow
@pytest.mark.xdist_group("heavy")
def test_geomodel_G4(tmp_path):
    script = (
        Path(__file__).parent.parent.parent.parent
        / "Examples"
        / "Scripts"
        / "Python"
        / "geomodel_G4.py"
    )
    assert script.exists()
    # Prepare arguments for the script
    mockup_det = "Muon"
    out_dir = tmp_path / "geomodel_g4_out"
    out_dir.mkdir()
    args = [
        "python3",
        str(script),
        "--mockupDetector",
        str(mockup_det),
        "--outDir",
        str(out_dir),
        # The script defaults to 100 events, which made this the slowest and
        # most memory-hungry test; only the output is checked here.
        "--nEvents",
        "5",
    ]
    subprocess.check_call(args)

    assert (out_dir / "obj").exists()


@pytest.mark.skipif(not geant4Enabled, reason="Geant4 not set up")
@pytest.mark.skipif(not geomodelEnabled, reason="Geomodel not set up")
@pytest.mark.slow
@pytest.mark.xdist_group("heavy")
def test_geomodel_G4_propagation(tmp_path):
    script = (
        Path(__file__).parent.parent.parent.parent
        / "Examples"
        / "Scripts"
        / "Python"
        / "propagate_mockup.py"
    )
    assert script.exists()
    mockup_det = "Muon"
    out_dir = tmp_path / "geomodel_g4_muon_propagation"
    out_dir.mkdir()
    args = [
        "python3",
        str(script),
        "--mockupDetector",
        str(mockup_det),
        "--outDir",
        str(out_dir),
    ]
    subprocess.check_call(args)

    assert out_dir.exists()
