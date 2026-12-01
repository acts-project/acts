"""Truth tracking: fits of truth tracks, and their performance."""

from __future__ import annotations

from dataclasses import dataclass, field

from physmon_tests.common import Test, compare, sample_name


@dataclass(kw_only=True)
class PhysmonTruthTracking(Test):
    """
    sample     the short name of the sample (see SAMPLES)
    fitters    each run by trackfitting_<fitter>, "<FITTER>" in the summary,
               writes data/truthtracking/<sample>/<fitter>_*
    refitters  each run by trackrefitting_<fitter>, "<FITTER> refit",
               writes data/truthtracking/<sample>/<fitter>refit_*

    Both are checked with CI/physmon/config/trackfitting_<fitter>.toml;
    mem_mb is that of the largest.
    """

    sample: str
    fitters: list[str]
    refitters: list[str] = field(default_factory=list)

    def add(self) -> None:
        for script, fitters, suffix in [
            ("trackfitting", self.fitters, ""),
            ("trackrefitting", self.refitters, "refit"),
        ]:
            for fitter in fitters:
                prefix = f"{fitter}{suffix}"
                compare(
                    "Truth tracking",
                    f"{fitter.upper()} {suffix}".strip(),
                    self.producer(
                        f"{script}_{fitter}",
                        f"truthtracking/{self.sample}",
                        prefix=prefix,
                    ),
                    f"{prefix}_performance_trackfitting",
                    sample=sample_name(self.sample),
                    config=f"trackfitting_{fitter}.toml",
                )


@dataclass(kw_only=True)
class PhysmonFitterComparison(Test):
    """Two fits by one script, compared with each other; it never fails. The
    fitters are given by their names in the summary; each fit writes
    data/truthtracking/<sample>/<first>vs<second>_performance_trackfitting_<fitter>.
    """

    sample: str
    script: str
    title: str
    fitters: tuple[str, str]

    def add(self) -> None:
        prefix = "vs".join(self.fitters).lower()
        first, second = (
            f"{prefix}_performance_trackfitting_{fitter.lower()}"
            for fitter in self.fitters
        )
        compare(
            "Truth tracking",
            self.title,
            self.producer(self.script, f"truthtracking/{self.sample}", prefix=prefix),
            first,
            sample=sample_name(self.sample),
            config="info_only.toml",
            reference_file=second,
            labels=(self.fitters[1], self.fitters[0]),
            info_only=True,
        )
