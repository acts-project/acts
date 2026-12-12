"""Runs jobs side by side within a number of CPUs, GPUs and a memory budget.

A job is a command, run without a shell, that starts once the jobs it waits
for have succeeded and a CPU, its memory and, if it needs one, a GPU are free.
What it prints goes to logs/<name>.log. A job does not run if an input failed
or did not run, or if the caller marked it `not_run` before run().
"""

from __future__ import annotations

import concurrent.futures
import os
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path

INPUT_FAILED = "an input failed"


@dataclass(eq=False)
class Job:
    name: str
    command: list[str]
    mem_mb: int
    after: list[Job] = field(default_factory=list)
    output: str = ""  # its directory exists when the job starts
    gpu: bool = False
    requires: list[str] = field(default_factory=list)  # Python modules
    removes: list[str] = field(default_factory=list)  # once it succeeded

    exit_code: int | None = None
    not_run: str = ""
    max_rss_mb: int = 0

    @property
    def done(self) -> bool:
        return self.exit_code is not None or bool(self.not_run)

    @property
    def failed(self) -> bool:
        return self.exit_code not in (None, 0) or self.not_run == INPUT_FAILED


def with_dependencies(jobs: list[Job]) -> list[Job]:
    """The jobs and all jobs they wait for, each once, inputs first."""
    selected: list[Job] = []
    for job in jobs:
        for needed in [*with_dependencies(job.after), job]:
            if needed not in selected:
                selected.append(needed)
    return selected


class Runner:
    def __init__(self, directory: Path, cpus: int, gpus: int, mem_mb: int, env: dict):
        self.directory = directory
        self.cpus, self.gpus, self.mem_mb = cpus, gpus, mem_mb
        self.env = env

    def __str__(self) -> str:
        return f"{self.cpus} CPUs, {self.gpus} GPUs, {self.mem_mb} MB"

    def fits(self, job: Job, running: list[Job]) -> bool:
        """A job above the whole budget runs alone."""
        if job.gpu and sum(other.gpu for other in running) >= self.gpus:
            return False
        reserved = sum(other.mem_mb for other in running)
        return not running or (
            len(running) < self.cpus and reserved + job.mem_mb <= self.mem_mb
        )

    def execute(self, job: Job) -> None:
        print(f"physmon: start {job.name}", flush=True)
        log_path = self.directory / "logs" / f"{job.name}.log"
        for path in [log_path, self.directory / job.output]:
            path.parent.mkdir(parents=True, exist_ok=True)
        start = time.monotonic()
        with open(log_path, "w") as log:
            try:
                process = subprocess.Popen(
                    job.command,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    env=self.env,
                    cwd=self.directory,
                )
            except OSError as error:  # e.g. the program is not installed
                print(f"physmon: cannot start {job.command[0]}: {error}", file=log)
                job.exit_code = 127
            else:
                # unlike wait(), wait4() also gives the peak memory
                _, status, usage = os.wait4(process.pid, 0)
                process.returncode = job.exit_code = os.waitstatus_to_exitcode(status)
                job.max_rss_mb = usage.ru_maxrss // 1024
        if job.exit_code == 0:
            for path in job.removes:
                (self.directory / path).unlink()
        print(
            f"physmon: {'done' if job.exit_code == 0 else 'FAILED'} {job.name} "
            f"after {time.monotonic() - start:.0f} s, {job.max_rss_mb} of {job.mem_mb} MB",
            flush=True,
        )

    def run(self, jobs: list[Job]) -> None:
        waiting = list(jobs)
        running: dict[concurrent.futures.Future, Job] = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=self.cpus) as pool:
            while waiting or running:
                for job in list(waiting):
                    if not all(needed.done for needed in job.after):
                        continue
                    if any(needed.failed for needed in job.after):
                        job.not_run = INPUT_FAILED
                    for needed in job.after:
                        job.not_run = job.not_run or needed.not_run
                    if job.not_run:
                        waiting.remove(job)
                    elif self.fits(job, list(running.values())):
                        waiting.remove(job)
                        running[pool.submit(self.execute, job)] = job
                if running:
                    finished, _ = concurrent.futures.wait(
                        running, return_when=concurrent.futures.FIRST_COMPLETED
                    )
                    for future in finished:
                        del running[future]
                        future.result()  # raises an error of the runner itself
