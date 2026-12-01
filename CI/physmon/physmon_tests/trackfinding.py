"""Track finding: the chain from seeding to the CKF of physmon_trackfinding.py."""

from __future__ import annotations

from dataclasses import dataclass, field

from physmon_tests.common import Test, compare, plot, sample_name

AMBIGUITY_SOLVER_TITLES = {"ambi": "Ambisolver", "ambiML": "ML ambisolver"}
VERTEXING_TITLES = {
    "ivf_notime": "Vertexing IVF, no time",
    "amvf_gauss_notime": "Vertexing AMVF Gauss, no time",
    "amvf_grid_time": "Vertexing AMVF grid, time",
}
# starts the CKF from smeared truth parameters
WITHOUT_SEEDING_STEP = ["TruthSmeared"]


@dataclass(kw_only=True)
class PhysmonTrackFinding(Test):
    """
    sample             the short name of the sample (see SAMPLES)
    seeding            the `SeedingAlgorithm`s, each a job of its own that
                       writes to data/trackfinding/<sample>/<seeding>
    ambiguity_solvers  compared: performance_finding_<solver>
    vertexing          histogrammed with `vertexing_config` and compared:
                       <vertexer>/performance_vertexing
    """

    sample: str
    seeding: list[str]
    ambiguity_solvers: list[str] = field(default_factory=list)
    vertexing: list[str] = field(default_factory=list)
    vertexing_config: str | None = None

    def add(self) -> None:
        sample = sample_name(self.sample)
        for seeding in self.seeding:
            job = self.producer(
                script="trackfinding",
                path=f"trackfinding/{self.sample}/{seeding}",
                seeding=seeding,
                sample=self.sample,
            )
            group = f"{seeding} seeding"
            if seeding not in WITHOUT_SEEDING_STEP:
                compare(
                    group=group,
                    title="Seeding performance",
                    producer=job,
                    file="performance_seeding",
                    sample=sample,
                    config="default.toml",
                )
            for step in ["finding", "fitting"]:
                compare(
                    group=group,
                    title=f"CKF {step} performance",
                    producer=job,
                    file=f"performance_{step}_ckf",
                    sample=sample,
                    config="default.toml",
                )
            compare(
                group=group,
                title="CKF track summary",
                producer=job,
                plot=plot(
                    job=job,
                    ntuple="tracksummary_ckf",
                    tree="tracksummary",
                    config="tracksummary_ckf.yml",
                ),
                sample=sample,
                group_report=True,
            )
            for solver in self.ambiguity_solvers:
                compare(
                    group=group,
                    title=f"{AMBIGUITY_SOLVER_TITLES[solver]} finding performance",
                    producer=job,
                    file=f"performance_finding_{solver}",
                    sample=sample,
                )
            for vertexer in self.vertexing:
                compare(
                    group=group,
                    title=VERTEXING_TITLES[vertexer],
                    producer=job,
                    plot=plot(
                        job=job,
                        ntuple=f"{vertexer}/performance_vertexing",
                        tree="vertexing",
                        config=self.vertexing_config,
                    ),
                    sample=sample,
                )
