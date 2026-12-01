"""Writes the physmon summary, summary.md and summary.html: a row per group of
comparisons, followed by a row per comparison with the result of each step."""

from __future__ import annotations

import os
import sys
from pathlib import Path

HERALD_URL = (
    "https://acts-herald.app.cern.ch/view/{repo}/runs/{run_id}/artifacts/physmon/{path}"
)

PASSED = "✅"
FAILED = "🔴"
INFO_ONLY = "🔵"
NOT_RUN = "⚪"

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
    if all(map(not_run, comps)):
        return NOT_RUN
    return INFO_ONLY if all(comp.info_only for comp in comps) else PASSED


def comparison_row(comp) -> list[tuple[str, str | None]]:
    """Cells as (text, link): the icon of each step links to its log."""
    row = [(icon([comp]), None), (comp.title, None)]
    failed_before = False
    for kind in STEPS:
        job = comp.steps[kind]
        if job is None:
            row.append(("&mdash;", None))
        elif job.not_run and not job.failed:
            row.append((NOT_RUN, None))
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
    return [
        CASCADE_NOTE,
        f"A {NOT_RUN} marks a step that did not run, for want of {', '.join(needed)}.",
    ]


MEMORY_NOTE = (
    "These jobs used more memory than they reserve. Raise `mem_mb` in "
    "CI/physmon/config.py, or PLOT_MEM_MB / HISTCMP_MEM_MB in "
    "CI/physmon/physmon_tests/common.py:"
)


def over_memory(jobs: list) -> list[str]:
    return [
        f"{job.name}: {job.max_rss_mb} of {job.mem_mb} MB"
        for job in jobs
        if job.max_rss_mb > job.mem_mb
    ]


def markdown(table: list[list], notes: list[str], over: list[str]) -> str:
    def link(text: str, path: str | None) -> str:
        if path and "GITHUB_ACTIONS" in os.environ:
            path = HERALD_URL.format(
                repo=os.environ["GITHUB_REPOSITORY"],
                run_id=os.environ["GITHUB_RUN_ID"],
                path=path,
            )
        return f"[{text}]({path})" if path else text

    def line(cells: list[str]) -> str:
        return "| " + " | ".join(cells) + " |"

    lines = ["# physmon summary", "", line(HEADER)]
    lines.append(line([":---:", ":---"] + [":---:"] * (len(HEADER) - 2)))
    lines += [line([link(*cell) for cell in row]) for row in table]
    lines += ["", *(f"*{note}*" for note in notes)]
    if over:
        lines += ["", "## Memory", "", MEMORY_NOTE, "", *(f"- {job}" for job in over)]
    return "\n".join(lines) + "\n"


def html(table: list[list], notes: list[str], over: list[str]) -> str:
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
        "</style></head><body><h1>physmon summary</h1><table>",
        line(HEADER, "th"),
        *(line([link(*cell) for cell in row]) for row in table),
        "</table>",
        *(f"<p><em>{unescape(note)}</em></p>" for note in notes),
    ]
    if over:
        memory_note = MEMORY_NOTE.replace("`mem_mb`", "<code>mem_mb</code>")
        lines += ["<h2>Memory</h2>", f"<p>{memory_note}</p>", "<ul>"]
        lines += [f"<li>{job}</li>" for job in over] + ["</ul>"]
    lines.append("</body></html>")
    return "\n".join(lines) + "\n"


def write_summary(comparisons: list, jobs: list, outdir: Path) -> bool:
    """Writes both files; True if a comparison failed."""
    table, run_notes, over = rows(comparisons), notes(comparisons), over_memory(jobs)
    (outdir / "summary.md").write_text(markdown(table, run_notes, over))
    (outdir / "summary.html").write_text(html(table, run_notes, over))
    for comp in filter(failed, comparisons):
        print(f"physmon: FAIL {comp.full_title}", file=sys.stderr)
    return any(map(failed, comparisons))
