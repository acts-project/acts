#!/usr/bin/env python3
"""The truth tracking fits: each fit of FITS runs one truth tracking function
of Examples/Scripts/Python and writes <fit>_performance_trackfitting.root.
physmon reads FITS to know which jobs to run and which of their files to
compare.

    physmon_trackfitting.py <outdir> --fit <fit> [--input <simulation>]
"""

import shutil
import tempfile
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import acts
from truth_tracking_gsf import runTruthTrackingGsf
from truth_tracking_gsf_refitting import runRefittingGsf
from truth_tracking_gx2f import runTruthTrackingGx2f
from truth_tracking_kalman import runTruthTrackingKalman
from truth_tracking_kalman_refitting import runRefittingKf

from physmon_common import makeSetup

u = acts.UnitConstants


@dataclass
class PhysmonSimulation:
    """
    script  the workflow script that simulates the events a fit reads, of the
            sample of the fit given with --sample; it writes to
            data/simulation/<sample> and is never compared
    mem_mb  the memory its job reserves
    """

    script: str
    mem_mb: int


GSF_SIMULATION = PhysmonSimulation(script="simulation_gsf", mem_mb=1400)


@dataclass
class PhysmonFit:
    """
    title            its name in the summary
    sample           the sample it is shown under in the summary, see SAMPLES in
                     physmon_samples.py; a fit with a simulation reads the
                     events of the sample, the others generate their own
    run              the truth tracking function
    performanceFile  the performance file the function writes
    checks           the histcmp config in CI/physmon/config
    mem_mb           the memory its job reserves, see producer() in
                     CI/physmon/jobs.py
    settings         the further arguments of the function
    simulation       read its events from this simulation, passed with --input
    """

    title: str
    sample: str
    run: Callable
    performanceFile: str
    checks: str
    mem_mb: int
    settings: dict = field(default_factory=dict)
    simulation: PhysmonSimulation | None = None


FITS = {
    "kf": PhysmonFit(
        title="KF",
        sample="1muon",
        run=runTruthTrackingKalman,
        performanceFile="performance_kf.root",
        checks="trackfitting_kf.toml",
        mem_mb=1600,
        settings=dict(
            reverseFilteringMomThreshold=0 * u.GeV,  # use direct smoothing
            reverseFilteringCovarianceScaling=100.0,
        ),
    ),
    "gx2f": PhysmonFit(
        title="GX2F",
        sample="1muon",
        run=runTruthTrackingGx2f,
        performanceFile="performance_gx2f.root",
        checks="trackfitting_gx2f.toml",
        mem_mb=1600,
    ),
    "kfrefit": PhysmonFit(
        title="KF refit",
        sample="1muon",
        run=runRefittingKf,
        performanceFile="performance_kf_refit.root",
        checks="trackfitting_kf.toml",
        mem_mb=1600,
        settings=dict(
            reverseFilteringMomThreshold=float("inf"),  # use reverse kf smoothing
            reverseFilteringCovarianceScaling=100.0,
        ),
    ),
    "gsf": PhysmonFit(
        title="GSF",
        sample="1electron",
        run=runTruthTrackingGsf,
        performanceFile="performance_gsf.root",
        checks="trackfitting_gsf.toml",
        mem_mb=1800,
        simulation=GSF_SIMULATION,
    ),
    "gsfrefit": PhysmonFit(
        title="GSF refit",
        sample="1electron",
        run=runRefittingGsf,
        performanceFile="performance_gsf_refit.root",
        checks="trackfitting_gsf.toml",
        mem_mb=1800,
        simulation=GSF_SIMULATION,
    ),
}


def run_fit(setup, name, fit):
    inputs = {}
    if fit.simulation is not None:
        simDir = setup.input / "simulation"
        inputs = dict(
            inputParticlePath=simDir / "particles_simulation.root",
            inputSimHitsPath=simDir / "hits.root",
            decorators=setup.decorators,
        )
        for path in [inputs["inputParticlePath"], inputs["inputSimHitsPath"]]:
            assert path.exists(), f"Simulation not found: {path}"

    with tempfile.TemporaryDirectory() as temp:
        s = acts.examples.Sequencer(
            events=10000,
            numThreads=setup.threads,
            logLevel=acts.logging.INFO,
        )

        tp = Path(temp)
        fit.run(
            trackingGeometry=setup.trackingGeometry,
            field=setup.field,
            digiConfigFile=setup.digiConfig,
            outputDir=tp,
            s=s,
            **inputs,
            **fit.settings,
        )

        s.run()

        perf_file = tp / fit.performanceFile
        assert perf_file.exists(), "Performance file not found"
        shutil.copy(perf_file, setup.outdir / f"{name}_performance_trackfitting.root")


if __name__ == "__main__":
    setup = makeSetup(fits=list(FITS))
    run_fit(setup, setup.fit, FITS[setup.fit])
