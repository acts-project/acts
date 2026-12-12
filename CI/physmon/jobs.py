"""The jobs every test is made of.

A job is named <kind>/<path>: its log is logs/<kind>/<path>.log, and

    producer/<path>   runs a workflow script, which writes to data/<path>/,
                      <type>/<sample>/<parameter> for a test of a sample, or
                      with a fit or prefix to data/<directory>/<fit or prefix>_*
    plot/<path>       histograms an ntuple into data/<path>.root
    histcmp/<path>    compares data/<path>.root with its reference and writes
                      html/<path>.html

producer(), plot() and compare() create them and return the job, so that the
next one can wait for it. The jobs run in the output directory, physmon/.
"""

from __future__ import annotations

import html
import importlib
import shlex
import sys
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType

from runner import Job

PHYSMON = Path(__file__).resolve().parent
REPOSITORY = PHYSMON.parent.parent
REFDIR = PHYSMON / "reference"
REFMANIFEST = PHYSMON / "reference.sha256"
WORKFLOWS = PHYSMON / "workflows"
REFERENCE_TOOL = ["uv", "run", "--no-project", str(PHYSMON / "reference.py")]

# measured peaks: 0.2 and 1.4 GB
PLOT_MEM_MB = 300
HISTCMP_MEM_MB = 1500

PRODUCERS: dict[str, Job] = {}  # by path, so that tests share a script's job
COMPARISONS: list[Comparison] = []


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


def workflow(script: str, workflows: Path = WORKFLOWS) -> ModuleType:
    """Imports <workflows>/physmon_<script>.py, for the tables of what it runs,
    e.g. the SAMPLES of physmon_samples.py."""
    for directory in [workflows, PHYSMON, REPOSITORY / "Examples/Scripts/Python"]:
        if str(directory) not in sys.path:
            sys.path.append(str(directory))
    return importlib.import_module(f"physmon_{script}")


def producer(
    script: str,
    path: str,
    mem_mb: int,
    sample: str | None = None,
    seeding: str | None = None,
    fit: str | None = None,
    prefix: str | None = None,
    input: Job | None = None,
    gpu: bool = False,
    requires: list[str] | None = None,
    workflows: Path = WORKFLOWS,
) -> Job:
    """The job of <workflows>/physmon_<script>.py, which writes to data/<path>,
    with a fit or prefix to data/<path>/<fit or prefix>_*, so that the jobs of
    one sample share its directory. sample, seeding and fit select what a
    script of several runs; the output of the input job is passed with
    --input.

    mem_mb    the peak memory the job reserves: the higher of the peaks
              measured in CI and locally, plus 25%. CI needs more, because
              resolving the masked FPEs loads debug info.
    gpu       runs only with --gpu
    requires  Python modules, e.g. acts.examples.onnx of a plugin; without
              them the job does not run
    workflows the directory of the script, e.g. a plugin's
              Plugins/<Plugin>/physmon/workflows
    """
    name = "/".join(filter(None, [path, fit or prefix]))
    file = workflows / f"physmon_{script}.py"
    command = ["python3", str(file), f"data/{path}", "--threads", "1"]
    if sample:
        command += ["--sample", sample]
    if seeding:
        command += ["--seeding", seeding]
    if fit:
        command += ["--fit", fit]
    if prefix:
        command += ["--prefix", f"{prefix}_"]
    if input:
        command += ["--input", input.output]
    if name in PRODUCERS:
        # a test that shares the job of another must ask for the same job
        if PRODUCERS[name].command != command:
            raise ValueError(
                f"physmon: two different jobs are called producer/{name}: "
                f"{shlex.join(PRODUCERS[name].command)} and {shlex.join(command)}"
            )
        return PRODUCERS[name]
    PRODUCERS[name] = Job(
        name=f"producer/{name}",
        command=command,
        mem_mb=mem_mb,
        after=[input] if input else [],
        output=f"data/{path}",
        gpu=gpu,
        requires=requires or [],
    )
    return PRODUCERS[name]


def config_file(config: str) -> Path:
    """A plotter or histcmp config in CI/physmon/config, or an absolute path."""
    path = PHYSMON / "config" / config
    if not path.exists():
        raise FileNotFoundError(f"physmon: no config {path}")
    return path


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
            str(config_file(config)),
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
            str(config_file(config)),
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
