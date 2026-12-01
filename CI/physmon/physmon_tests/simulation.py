"""Simulation: histograms of the ntuples of a simulation script."""

from __future__ import annotations

from dataclasses import dataclass

from physmon_tests.common import Test, compare, plot


@dataclass(kw_only=True)
class Simulation(Test):
    """
    ntuples  by the generic_plotter config in CI/physmon/config they are
             histogrammed with; an ntuple <tree>_<what> has the tree <tree>
             and is "<Tree> <what>" in the summary
    """

    script: str
    ntuples: dict[str, list[str]]

    def add(self) -> None:
        job = self.producer(self.script, "simulation")
        for config, ntuples in self.ntuples.items():
            for ntuple in ntuples:
                compare(
                    "Simulation",
                    ntuple.replace("_", " ").capitalize(),
                    job,
                    plot=plot(job, ntuple, ntuple.split("_")[0], config),
                )
