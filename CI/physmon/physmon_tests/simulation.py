"""Simulation: histograms of the ntuples of a simulation script."""

from __future__ import annotations

from dataclasses import dataclass

from physmon_tests.common import Test, compare, plot


@dataclass(kw_only=True)
class PhysmonSimulation(Test):
    """
    ntuples  each a dict: data/simulation/<name>.root of the script, histogrammed
             from its <tree> with the generic_plotter <config> in
             CI/physmon/config, and its <title> in the summary
    """

    script: str
    ntuples: list[dict]

    def add(self) -> None:
        job = self.producer(script=self.script, path="simulation")
        for ntuple in self.ntuples:
            histograms = plot(
                job=job,
                ntuple=ntuple["name"],
                tree=ntuple["tree"],
                config=ntuple["config"],
            )
            compare(
                group="Simulation",
                title=ntuple["title"],
                producer=job,
                plot=histograms,
            )
