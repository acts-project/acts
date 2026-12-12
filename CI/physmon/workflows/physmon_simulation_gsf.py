#!/usr/bin/env python3

from pathlib import Path
import acts
from acts.examples.simulation import addGeant4
from physmon_common import makeSetup
from physmon_samples import SAMPLES

u = acts.UnitConstants
setup = makeSetup(samples=list(SAMPLES))

# Create output directory for simulation files
outputDir = setup.outdir / "simulation"
outputDir.mkdir(parents=True, exist_ok=True)

# Single-threaded sequencer (Geant4 requirement)
s = acts.examples.Sequencer(
    events=10000,
    numThreads=1,  # Geant4 must run single-threaded
    logLevel=acts.logging.INFO,
)

# Add context decorators
for d in setup.decorators:
    s.addContextDecorator(d)

rnd = acts.examples.RandomNumbers(seed=42)

SAMPLES[setup.sample].generate(s, rnd, outputDir)

# Geant4 simulation
addGeant4(
    s,
    setup.detector,
    setup.trackingGeometry,
    setup.field,
    rnd,
    killVolume=setup.trackingGeometry.highestTrackingVolume,
    killAfterTime=25 * u.ns,
    killSecondaries=True,
    outputDirRoot=outputDir,  # Enable ROOT output
)

# Run simulation
s.run()

print(f"Simulation complete. Output files:")
print(f"  - {outputDir / 'particles_simulation.root'}")
print(f"  - {outputDir / 'hits.root'}")
