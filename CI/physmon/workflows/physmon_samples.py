"""The physmon samples: the events each generates and its name in the summary.
The workflow scripts run on them by their name, e.g. the TRACKFINDING of
physmon_trackfinding.py, and physmon reads them for the summary."""

from collections.abc import Callable
from dataclasses import dataclass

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
)

u = acts.UnitConstants


@dataclass
class PhysmonSample:
    """
    title         its name in the summary
    generate      adds the event generation to the sequencer:
                  generate(s, rnd, outdir)
    singleThread  its generation only runs with one thread
    """

    title: str
    generate: Callable
    singleThread: bool = False


def muonGun(particles, vertices):
    """Generates `particles` muons at each of `vertices` vertices."""

    def generate(s, rnd, outdir):
        addParticleGun(
            s,
            MomentumConfig(1.0 * u.GeV, 10.0 * u.GeV, transverse=True),
            EtaConfig(-3.0, 3.0, uniform=True),
            PhiConfig(0.0, 360.0 * u.degree),
            ParticleConfig(particles, acts.PdgParticle.eMuon, randomizeCharge=True),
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


def electronGun(particles):
    """Generates `particles` electrons at the origin, as truth_tracking_gsf.py
    does."""

    def generate(s, rnd, outdir):
        addParticleGun(
            s,
            ParticleConfig(
                num=particles, pdg=acts.PdgParticle.eElectron, randomizeCharge=True
            ),
            EtaConfig(-3.0, 3.0, uniform=True),
            MomentumConfig(1.0 * u.GeV, 100.0 * u.GeV, transverse=True),
            PhiConfig(0.0, 360.0 * u.degree),
            vtxGen=acts.examples.GaussianVertexGenerator(
                mean=acts.Vector4(0, 0, 0, 0),
                stddev=acts.Vector4(0, 0, 0, 0),
            ),
            multiplicity=1,
            rnd=rnd,
        )

    return generate


def ttbarWithPileup(pileup):
    """Generates a ttbar event with `pileup` pileup events."""

    def generate(s, rnd, outdir):
        addPythia8(
            s,
            hardProcess=["Top:qqbar2ttbar=on"],
            npileup=pileup,
            vtxGen=acts.examples.GaussianVertexGenerator(
                mean=acts.Vector4(0, 0, 0, 0),
                stddev=acts.Vector4(
                    0.0125 * u.mm, 0.0125 * u.mm, 55.5 * u.mm, 5.0 * u.ns
                ),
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

    return generate


SAMPLES = {
    "1muon": PhysmonSample(
        title="Single muon",
        generate=muonGun(particles=1, vertices=1),
    ),
    "1electron": PhysmonSample(
        title="Single electron",
        generate=electronGun(particles=1),
    ),
    "10muon_50vertices": PhysmonSample(
        title="10 muons &times; 50 vertices",
        generate=muonGun(particles=10, vertices=50),
    ),
    "ttbar_pu200": PhysmonSample(
        title="tt&#772;, &langle;&mu;&rangle; = 200",
        generate=ttbarWithPileup(pileup=200),
        # Running with a single thread to avoid rance conditions with Pythia8, see https://github.com/acts-project/acts/issues/3963
        singleThread=True,
    ),
}
