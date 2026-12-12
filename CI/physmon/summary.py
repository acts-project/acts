"""Writes the physmon summary, summary.md and summary.html: a row per group of
comparisons, followed by a row per comparison with the result of each step.
A comparison that did not run (no GPU, or a plugin not built) is left out.

A run also writes its table as summary.json, so that the summary of several
runs, e.g. one CI job per part, can be combined into one."""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

HERALD_URL = "https://acts-herald.app.cern.ch/view/{repo}/runs/{run_id}/artifacts/{artifact}/{path}"

PASSED = "✅"
FAILED = "🔴"
INFO_ONLY = "🔵"

HEADER = ["", "Comparison", "Upstream", "Producer", "Plot", "Histcmp", "Report"]
STEPS = ["upstream", "producer", "plot", "histcmp"]
CASCADE_NOTE = (
    f"An asterisk ({FAILED}\\*) marks a step that failed after an earlier step "
    "of its row failed."
)


def failed(comp) -> bool:
    return not comp.info_only and any(job.failed for job in comp.steps.values() if job)


def not_run(comp) -> bool:
    return bool(comp.job.not_run) and not comp.job.failed


def icon(comps: list) -> str:
    if any(map(failed, comps)):
        return FAILED
    return INFO_ONLY if all(comp.info_only for comp in comps) else PASSED


def comparison_row(comp) -> list[tuple[str, str | None]]:
    """Cells as (text, link): the icon of each step links to its log."""
    row = [(icon([comp]), None), (comp.title, None)]
    failed_before = False
    for kind in STEPS:
        job = comp.steps[kind]
        if job is None:
            row.append(("&mdash;", None))
        else:
            text = PASSED if not job.failed else FAILED + "\\*" * failed_before
            log = f"logs/{job.name}.log" if job.exit_code is not None else None
            row.append((text, log))
            failed_before = failed_before or job.failed
    row.append(("report", comp.job.output) if not comp.job.not_run else ("", None))
    return row


def group_row(group: str, sample: str | None, comps: list) -> list:
    reports = [c.job.output for c in comps if c.group_report and not c.job.not_run]
    name = f"<b>{group}</b>" + (f" &mdash; {sample}" if sample else "")
    return [(icon(comps), None), (name, None), *[("", None)] * len(STEPS)] + [
        ("report", reports[0]) if reports else ("", None)
    ]


def rows(comparisons: list) -> list[list]:
    groups: dict[tuple, list] = {}
    for comp in comparisons:
        groups.setdefault((comp.group, comp.sample), []).append(comp)
    return [
        row
        for (group, sample), comps in groups.items()
        for row in [group_row(group, sample, comps), *map(comparison_row, comps)]
    ]


def notes(comparisons: list) -> list[str]:
    needed = sorted(
        {c.job.not_run.removeprefix("needs ") for c in comparisons if not_run(c)}
    )
    if not needed:
        return [CASCADE_NOTE]
    left_out = sum(map(not_run, comparisons))
    return [
        CASCADE_NOTE,
        f"Not shown: {left_out} comparison(s) that did not run, for want of "
        f"{', '.join(needed)}.",
    ]


MEMORY_NOTE = (
    "These jobs used more memory than they reserve. Raise their `mem_mb`, in "
    "the table of their workflow script or in their part, or PLOT_MEM_MB / "
    "HISTCMP_MEM_MB in CI/physmon/jobs.py:"
)


def over_memory(jobs: list) -> list[str]:
    return [
        f"{job.name}: {job.max_rss_mb} of {job.mem_mb} MB"
        for job in jobs
        if job.max_rss_mb > job.mem_mb
    ]


def markdown(
    table: list[list], parts: list[str], notes: list[str], over: list[str]
) -> str:
    def link(text: str, path: str | None) -> str:
        return f"[{text}]({path})" if path else text

    def line(cells: list[str]) -> str:
        return "| " + " | ".join(cells) + " |"

    lines = ["# physmon summary", "", f"Parts: {', '.join(parts)}", "", line(HEADER)]
    lines.append(line([":---:", ":---"] + [":---:"] * (len(HEADER) - 2)))
    lines += [line([link(*cell) for cell in row]) for row in table]
    lines += ["", *(f"*{note}*" for note in notes)]
    if over:
        lines += ["", "## Memory", "", MEMORY_NOTE, "", *(f"- {job}" for job in over)]
    return "\n".join(lines) + "\n"


def html(table: list[list], parts: list[str], notes: list[str], over: list[str]) -> str:
    def unescape(text: str) -> str:
        return text.replace("\\*", "*")  # the asterisk escaped for markdown

    def line(cells: list[str], tag: str = "td") -> str:
        return "<tr>" + "".join(f"<{tag}>{cell}</{tag}>" for cell in cells) + "</tr>"

    def link(text: str, path: str | None) -> str:
        return f'<a href="{path}">{unescape(text)}</a>' if path else unescape(text)

    lines = [
        "<!DOCTYPE html>",
        '<html><head><title>physmon summary</title><meta charset="UTF-8"><style>',
        "body{font-family:sans-serif;margin:2em} table{border-collapse:collapse}",
        "th,td{border:1px solid #ccc;padding:.3em .6em;text-align:center}",
        "td:nth-child(2){text-align:left}",
        "</style></head><body><h1>physmon summary</h1>",
        f"<p>Parts: {', '.join(parts)}</p><table>",
        line(HEADER, "th"),
        *(line([link(*cell) for cell in row]) for row in table),
        "</table>",
        *(f"<p><em>{unescape(note)}</em></p>" for note in notes),
    ]
    if over:
        memory_note = re.sub(r"`([^`]+)`", r"<code>\1</code>", MEMORY_NOTE)
        lines += ["<h2>Memory</h2>", f"<p>{memory_note}</p>", "<ul>"]
        lines += [f"<li>{job}</li>" for job in over] + ["</ul>"]
    lines.append("</body></html>")
    return "\n".join(lines) + "\n"


def render(runs: list[tuple[Path, dict]], outdir: Path) -> None:
    """Writes summary.md and summary.html of the runs, each its output
    directory and its summary.json. On GitHub the markdown links to the files
    in the CI artifact of each run, otherwise both link relative to outdir."""

    def local(directory: Path, path: str | None) -> str | None:
        return os.path.relpath(directory / path, outdir) if path else None

    def herald(artifact: str, path: str | None) -> str | None:
        if not path:
            return None
        return HERALD_URL.format(
            repo=os.environ["GITHUB_REPOSITORY"],
            run_id=os.environ["GITHUB_RUN_ID"],
            artifact=artifact,
            path=path,
        )

    def table(on_github: bool) -> list[list]:
        return [
            [
                (
                    text,
                    (
                        herald(run["artifact"], path)
                        if on_github
                        else local(directory, path)
                    ),
                )
                for text, path in row
            ]
            for directory, run in runs
            for row in run["rows"]
        ]

    markdown_table = table(on_github="GITHUB_ACTIONS" in os.environ)
    html_table = table(on_github=False)
    parts = [part for _, run in runs for part in run["parts"]]
    run_notes = list(dict.fromkeys(note for _, run in runs for note in run["notes"]))
    over = [job for _, run in runs for job in run["over"]]
    (outdir / "summary.md").write_text(markdown(markdown_table, parts, run_notes, over))
    (outdir / "summary.html").write_text(html(html_table, parts, run_notes, over))


def write_summary(
    comparisons: list, jobs: list, parts: list[str], artifact: str, outdir: Path
) -> bool:
    """Writes summary.json, summary.md and summary.html; True if a comparison
    failed. `artifact` is the name of the CI artifact the run is uploaded as."""
    run = {
        "artifact": artifact,
        "parts": parts,
        "failed": any(map(failed, comparisons)),
        "rows": rows([comp for comp in comparisons if not not_run(comp)]),
        "notes": notes(comparisons),
        "over": over_memory(jobs),
    }
    (outdir / "summary.json").write_text(json.dumps(run, indent=1) + "\n")
    render([(outdir, run)], outdir)
    for comp in filter(failed, comparisons):
        print(f"physmon: FAIL {comp.full_title}", file=sys.stderr)
    return run["failed"]


def combine_summaries(directories: list[Path], outdir: Path) -> bool:
    """Writes the summary of the runs in the directories, in that order; True
    if a comparison of one of them failed."""
    runs = [
        (directory, json.loads((directory / "summary.json").read_text()))
        for directory in directories
    ]
    outdir.mkdir(parents=True, exist_ok=True)
    render(runs, outdir)
    return any(run["failed"] for _, run in runs)
