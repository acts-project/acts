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
                "trackfinding",
                f"trackfinding/{self.sample}/{seeding}",
                seeding,
                sample=self.sample,
            )
            group = f"{seeding} seeding"
            if seeding not in WITHOUT_SEEDING_STEP:
                compare(
                    group,
                    "Seeding performance",
                    job,
                    "performance_seeding",
                    sample=sample,
                    config="default.toml",
                )
            for step in ["finding", "fitting"]:
                compare(
                    group,
                    f"CKF {step} performance",
                    job,
                    f"performance_{step}_ckf",
                    sample=sample,
                    config="default.toml",
                )
            compare(
                group,
                "CKF track summary",
                job,
                plot=plot(
                    job, "tracksummary_ckf", "tracksummary", "tracksummary_ckf.yml"
                ),
                sample=sample,
                group_report=True,
            )
            for solver in self.ambiguity_solvers:
                compare(
                    group,
                    f"{AMBIGUITY_SOLVER_TITLES[solver]} finding performance",
                    job,
                    f"performance_finding_{solver}",
                    sample=sample,
                )
            for vertexer in self.vertexing:
                compare(
                    group,
                    VERTEXING_TITLES[vertexer],
                    job,
                    plot=plot(
                        job,
                        f"{vertexer}/performance_vertexing",
                        "vertexing",
                        self.vertexing_config,
                    ),
                    sample=sample,
                )
