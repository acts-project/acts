#!/usr/bin/env python3
"""Runs the physmon tests side by side, and writes the summary.

    CI/physmon/run_physmon.py [--part <part> ...] [target ...]

The tests come in parts: CI/physmon/parts/<part>.py, and a plugin's
Plugins/<Plugin>/physmon/part.py as the part <plugin>; --list-parts prints
them. --part runs only those parts, by default every part runs. A target runs
only the comparisons whose name contains it, e.g. `Gbts`; --list prints them
with their jobs. A failed job does not stop the run, but makes the
exit code non-zero. A job that needs a GPU without --gpu, or a Python module
that cannot be imported, does not run, which is no failure.

    CI/physmon/run_physmon.py --combine <outdir> ...

writes one summary of runs that each ran some parts, e.g. one CI job per part.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

from physmon_tests.common import (
    COMPARISONS,
    PHYSMON,
    REFDIR,
    REFERENCE_TOOL,
    REFMANIFEST,
    REPOSITORY,
    TESTS,
    Comparison,
)
from runner import Job, Runner, with_dependencies
from summary import combine_summaries, write_summary

OUTDIR = Path("physmon")

RESERVED_MEM_MB = 4000  # for the rest of the machine


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("targets", nargs="*", default=[""])
    parser.add_argument(
        "--cpus",
        type=int,
        # hardware threads it may use, fewer when it is pinned
        default=getattr(os, "process_cpu_count", os.cpu_count)(),
        help="jobs that run at the same time at most (default: the CPUs it may use)",
    )
    memory_mb = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") // 2**20
    parser.add_argument(
        "--mem-mb",
        type=int,
        default=memory_mb - RESERVED_MEM_MB,
        help="memory the jobs may reserve together "
        f"(default: the memory of the machine minus {RESERVED_MEM_MB} MB)",
    )
    parser.add_argument(
        "--gpu", action="store_true", help="run the jobs that need a GPU, one at a time"
    )
    parser.add_argument("--list", action="store_true", help="print the jobs and exit")
    parser.add_argument(
        "--part",
        action="append",
        dest="parts",
        help="run only this part, can be given more than once (default: every part)",
    )
    parser.add_argument(
        "--list-parts", action="store_true", help="print the parts and exit"
    )
    parser.add_argument(
        "--artifact",
        default="physmon",
        help="the name of the CI artifact the run is uploaded as, which the "
        "summary links to on GitHub (default: %(default)s)",
    )
    parser.add_argument(
        "--combine",
        nargs="+",
        type=Path,
        metavar="DIR",
        help="write one summary of the earlier runs in these output directories "
        "instead of running, e.g. of the CI jobs of several parts",
    )
    return parser.parse_args()


def find_parts() -> dict[str, Path]:
    """Every part by its name, the parts of physmon first."""
    parts = {path.stem: path for path in sorted((PHYSMON / "parts").glob("*.py"))}
    for path in sorted((REPOSITORY / "Plugins").glob("*/physmon/part.py")):
        name = path.parent.parent.name.lower()
        if name in parts:
            sys.exit(f"physmon: two parts are called {name}: {parts[name]}, {path}")
        parts[name] = path
    return parts


def load_parts(parts: dict[str, Path]) -> None:
    """Creates the tests of each part, and their jobs."""
    for name, path in parts.items():
        first_test, first_comparison = len(TESTS), len(COMPARISONS)
        spec = importlib.util.spec_from_file_location(f"physmon_part_{name}", path)
        spec.loader.exec_module(importlib.util.module_from_spec(spec))
        for test in TESTS[first_test:]:
            test.add()
        for comp in COMPARISONS[first_comparison:]:
            comp.part = name


def importable(module: str) -> bool:
    try:
        return importlib.util.find_spec(module) is not None
    except ImportError:
        return False


def mark_not_run(jobs: list[Job], gpu: bool) -> None:
    for job in jobs:
        missing = [module for module in job.requires if not importable(module)]
        if job.gpu and not gpu:
            job.not_run = "needs a GPU"
        elif missing:
            job.not_run = f"needs {missing[0]}"


def job_environment() -> dict:
    """With the directories the workflow scripts import from, appended so that
    they cannot shadow ACTS or ROOT."""
    env = dict(os.environ)
    imports = [PHYSMON, REPOSITORY / "Examples/Scripts/Python"]
    env["PYTHONPATH"] = os.pathsep.join(
        filter(None, [env.get("PYTHONPATH"), *map(str, imports)])
    )
    return env


def reference_tool(*arguments) -> None:
    subprocess.run([*REFERENCE_TOOL, *map(str, arguments)], check=True)


def write_reference_candidate(comparisons: list[Comparison]) -> None:
    """The manifest if every failing comparison were accepted, which
    `reference.py update` publishes, and the manifest the run used."""
    results = [
        {
            "title": comp.full_title,
            "report": comp.job.output,
            "failed": comp.job.failed,
            "reference": f"{comp.path}.root" if comp.has_reference else None,
        }
        for comp in comparisons
        if not (comp.job.not_run and not comp.job.failed)
    ]
    (OUTDIR / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    shutil.copy(REFMANIFEST, OUTDIR / "reference.sha256")
    reference_tool(
        "candidate",
        "--manifest",
        REFMANIFEST,
        "--results",
        OUTDIR / "results.json",
        "--data-dir",
        OUTDIR / "data",
        "--output",
        OUTDIR / "reference-candidate.sha256",
    )


def main() -> int:
    args = parse_arguments()
    if args.combine:
        return 1 if combine_summaries(args.combine, OUTDIR) else 0
    parts = find_parts()
    if args.list_parts:
        for name, path in parts.items():
            print(f"{name}: {path.relative_to(REPOSITORY)}")
        return 0
    unknown = [part for part in args.parts or [] if part not in parts]
    if unknown:
        sys.exit(f"physmon: no part {', '.join(unknown)}, see --list-parts")
    selected = {name: parts[name] for name in args.parts or parts}
    load_parts(selected)
    comparisons = [
        comp
        for comp in COMPARISONS
        if any(target in comp.path for target in args.targets)
    ]
    if not comparisons:
        sys.exit(f"physmon: no comparison name contains {' or '.join(args.targets)}")

    if args.list:
        for comp in comparisons:
            print(f"{comp.path} (part {comp.part})")
            for job in filter(None, comp.steps.values()):
                print(f"  {job.name}{' (GPU)' * job.gpu}: {shlex.join(job.command)}")
        return 0

    # ACTS_PHYSMON_NO_FETCH=1 uses CI/physmon/reference as it is on disk.
    if not os.environ.get("ACTS_PHYSMON_NO_FETCH"):
        reference_tool("pull", "--manifest", REFMANIFEST, "--reference-dir", REFDIR)

    jobs = with_dependencies([comp.job for comp in comparisons])
    mark_not_run(jobs, args.gpu)
    runner = Runner(OUTDIR, args.cpus, int(args.gpu), args.mem_mb, job_environment())
    print(f"physmon: {len(jobs)} jobs, {runner}", flush=True)
    runner.run(jobs)

    write_reference_candidate(comparisons)
    failed = write_summary(comparisons, jobs, list(selected), args.artifact, OUTDIR)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
