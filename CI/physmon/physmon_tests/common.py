"""The jobs every type of test is made of.

A job is named <kind>/<path>: its log is logs/<kind>/<path>.log, and

    producer/<path>   runs a workflow script, which writes to data/<path>/,
                      <type>/<sample>/<parameter> for a test of a sample, or
                      with a prefix to data/<directory>/<prefix>_*
    plot/<path>       histograms an ntuple into data/<path>.root
    histcmp/<path>    compares data/<path>.root with its reference and writes
                      html/<path>.html

Test.producer(), plot() and compare() create them and return the job, so that
the next one can wait for it. The jobs run in the output directory, physmon/.
"""

from __future__ import annotations

import html
from dataclasses import dataclass, field
from pathlib import Path

from runner import Job

PHYSMON = Path(__file__).resolve().parent.parent
REPOSITORY = PHYSMON.parent.parent
REFDIR = PHYSMON / "reference"
REFMANIFEST = PHYSMON / "reference.sha256"
WORKFLOWS = PHYSMON / "workflows"
REFERENCE_TOOL = ["uv", "run", "--no-project", str(PHYSMON / "reference.py")]

# measured peaks: 0.2 and 1.4 GB
PLOT_MEM_MB = 300
HISTCMP_MEM_MB = 1500

# The samples by their short name in the config, with their name in the summary.
SAMPLES = {
    "1muon": "Single muon",
    "1electron": "Single electron",
    "10muon_50vertices": "10 muons &times; 50 vertices",
    "ttbar_pu200": "tt&#772;, &langle;&mu;&rangle; = 200",
}

TESTS: list[Test] = []  # every test, in the order it was created
PRODUCERS: dict[str, Job] = {}  # by path, so that tests share a script's job
COMPARISONS: list[Comparison] = []


def sample_name(sample: str) -> str:
    if sample not in SAMPLES:
        raise KeyError(f"unknown sample {sample!r}, not one of {list(SAMPLES)}")
    return SAMPLES[sample]


def full_title(group: str, sample: str | None, title: str) -> str:
    """The name of a comparison as plain text, for histcmp and the logs."""
    return html.unescape(", ".join(filter(None, [group, sample])) + f" | {title}")


@dataclass
class Comparison:
    """A row of the summary, under the row of its group and sample."""

    group: str
    sample: str | None
    title: str
    job: Job  # the histcmp
    producer: Job
    plot: Job | None
    has_reference: bool
    info_only: bool  # never fails the run
    group_report: bool  # the row of its group links to its report
    part: str = ""  # the part it belongs to, set when the part is loaded

    @property
    def path(self) -> str:
        return self.job.name.partition("/")[2]

    @property
    def full_title(self) -> str:
        return full_title(self.group, self.sample, self.title)

    @property
    def steps(self) -> dict[str, Job | None]:
        return {
            "upstream": self.producer.after[0] if self.producer.after else None,
            "producer": self.producer,
            "plot": self.plot,
            "histcmp": self.job,
        }


@dataclass(kw_only=True)
class Test:
    """What the workflow scripts of a test need. Creating a test adds it to TESTS.

    mem_mb    the peak memory a job reserves: the higher of the peaks measured
              in CI and locally, plus 25%. CI needs more, because resolving the
              masked FPEs loads debug info.
    gpu       runs only with --gpu
    requires  Python modules, e.g. acts.examples.onnx of a plugin; without
              them the test does not run
    input     the Input whose output the scripts read
    workflows the directory of its workflow scripts, e.g. a plugin's
              Plugins/<Plugin>/physmon/workflows
    """

    mem_mb: int
    gpu: bool = False
    requires: list[str] = field(default_factory=list)
    input: Input | None = None
    workflows: Path = WORKFLOWS

    def __post_init__(self) -> None:
        TESTS.append(self)

    def add(self) -> None:
        """Creates the jobs of the test."""

    def producer(
        self,
        script: str,
        path: str,
        seeding: str | None = None,
        prefix: str | None = None,
        sample: str | None = None,
    ) -> Job:
        """The job of <workflows>/physmon_<script>.py, which writes to
        data/<path>, with a prefix to data/<path>/<prefix>_*. The seeding is the
        `SeedingAlgorithm` it runs, for a script with several, the sample the
        one it runs, for a script of several samples; the input's directory is
        passed with --input."""
        name = "/".join(filter(None, [path, prefix]))
        if name not in PRODUCERS:
            file = self.workflows / f"physmon_{script}.py"
            command = ["python3", str(file), f"data/{path}", "--threads", "1"]
            if sample:
                command += ["--sample", sample]
            if seeding:
                command += ["--seeding", seeding]
            if prefix:
                command += ["--prefix", f"{prefix}_"]
            if self.input:
                command += ["--input", self.input.job().output]
            PRODUCERS[name] = Job(
                name=f"producer/{name}",
                command=command,
                mem_mb=self.mem_mb,
                after=[self.input.job()] if self.input else [],
                output=f"data/{path}",
                gpu=self.gpu,
                requires=self.requires,
            )
        return PRODUCERS[name]


@dataclass(kw_only=True)
class Input(Test):
    """A script whose output, data/<path>, only other tests read."""

    script: str
    path: str

    def job(self) -> Job:
        return self.producer(script=self.script, path=self.path)


def plot(job: Job, ntuple: str, tree: str, config: str) -> Job:
    """Histograms <ntuple>.root of the job into <ntuple>_hist.root with the
    generic_plotter config in CI/physmon/config, and removes the large ntuple."""
    source = f"{job.output}/{ntuple}.root"
    histograms = f"{job.output}/{ntuple}_hist.root"
    return Job(
        name="plot/" + histograms[len("data/") : -len(".root")],
        command=[
            "python3",
            str(REPOSITORY / "Examples/Scripts/generic_plotter.py"),
            source,
            tree,
            histograms,
            "--silent",
            "--config",
            str(PHYSMON / "config" / config),
        ],
        mem_mb=PLOT_MEM_MB,
        after=[job],
        output=histograms,
        removes=[source],
    )


def compare(
    group: str,
    title: str,
    producer: Job,
    file: str | None = None,
    plot: Job | None = None,
    sample: str | None = None,
    config: str = "standard.toml",
    info_only: bool = False,
    group_report: bool = False,
    reference_file: str | None = None,
    labels: tuple[str, str] = ("reference", "monitored"),
) -> None:
    """Compares <file>.root of the producer, or the histograms of the plot, with
    their reference: the file of the same path in CI/physmon/reference, or
    <reference_file>.root of the producer. `config` holds the histcmp checks."""
    monitored = plot.output if plot else f"{producer.output}/{file}.root"
    path = monitored[len("data/") : -len(".root")]
    reference = str(REFDIR / f"{path}.root")
    if reference_file:
        reference = f"{producer.output}/{reference_file}.root"
    report = f"html/{path}.html"
    histcmp = Job(
        name=f"histcmp/{path}",
        command=[
            "histcmp",
            monitored,
            reference,
            "--jobs",
            "1",
            f"--label-reference={labels[0]}",
            f"--label-monitored={labels[1]}",
            f"--title={full_title(group, sample, title)}",
            # much faster than the default voxel renderer
            "--renderer-3d",
            "scatter",
            "-o",
            report,
            "--config",
            str(PHYSMON / "config" / config),
        ],
        mem_mb=HISTCMP_MEM_MB,
        after=[plot or producer],
        output=report,
    )
    COMPARISONS.append(
        Comparison(
            group=group,
            sample=sample,
            title=title,
            job=histcmp,
            producer=producer,
            plot=plot,
            has_reference=not reference_file,
            info_only=info_only,
            group_report=group_report,
        )
    )
