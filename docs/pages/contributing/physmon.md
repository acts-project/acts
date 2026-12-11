@page physmon Physics Monitoring in CI
@brief Monitoring physics performance in the ACTS CI

The ACTS CI runs a suite of physics performance monitoring jobs dubbed
*physmon*. The purpose is to monitor and detect changes in the physics
performance, both intentional and accidental.

The associated job will run a number of workflow combinations. Currently, this
includes the truth tracking and OpenDataDetector *full chain* workflows. The
latter is further split into configurations with full seeding, truth smeared or
truth estimated seeds. These jobs produce performance output files.

These performance output files are then evaluated using the programs dubbed
[](analysis_apps). After this step, the job will then run comparisons of the
diagnostics histograms created by these programs. If the comparisons indicate
that the histogram contents changed meaningfully, the job will fail and report
this on a pull request.

## Histogram comparison configuration

Histcmp uses the TOML files in `CI/physmon/config`. `standard.toml` preserves
histcmp's default checks for comparisons without a workflow-specific config;
`default.toml` and the track-fitting configs specify the existing physmon
thresholds and exceptions. Use `disabled = true` to disable an inherited check.
`info_only.toml` defines no checks for the visual GX2F/KF comparison.

The `[report.tags]` tables group histograms in the HTML reports by physics
quantity or diagnostic, such as efficiency, fakes, residuals, pulls, resolution,
and bias. Patterns are case-sensitive shell globs matched against the full
histogram key, and a histogram can have multiple tags. For example,
`pullwidth_d0_vs_eta` belongs to Pulls, Resolution, and Kinematics. Update the
relevant tag tables when adding new histogram families.

The YAML files in the same directory configure `generic_plotter.py` binning
and derived histograms; they are separate from the histcmp configuration.

## How do I investigate a physmon failure?

The physmon CI job attaches its results as an artifact to the CI run (also for successful runs)
From your pull request, you need to click on the *Checks* tab at the top:

![Checks button on GitHub](physmon/physmon_checks.png)

From there, click on the *Builds* workflow on the left:

![Builds runs the physmon job](physmon/physmon_run.png)

On the workflow overview, scroll down to find the attached artifacts, and locate the *physmon* artifact. You can click to download it:

![physmon artifact](physmon/physmon_artifact.png) {width=100%}

> [!note]
> GitHub Actions artifacts are deleted after a fixed amount of time. If the CI
> completed a while ago, it is possible this report is no longer available.

After the download, you need to unzip the archive, whose contents will look similar to this:

```
summary.md / summary.html   the results table, as on the pull request
data/<type>/<sample>/...    performance output and histogram files
html/<type>/<sample>/...    one report per comparison, with its plots
logs/<kind>/...             one log per job: producer, plot or histcmp
reference-candidate.sha256  the manifest with every failed comparison accepted
results.json                every comparison: title, report, failed, reference
```

A test has a directory per sample, with one directory per parameter if a
parameter writes several files, for example
`data/trackfinding/1muon/GridTriplet/`, and otherwise one file per parameter,
for example
`data/truthtracking/1electron/gsfrefit_performance_trackfitting.root`. The
summary groups the comparisons by algorithm and sample. The row of a group shows
whether all of its comparisons passed and links to its track summary report.
Below it, there is one row per comparison and one column per step (upstream,
producer, plot, histcmp), each linking to its log, so it shows which step failed
first. Upstream is the job the producer reads, such as the GSF simulation.
Its *Memory* section lists every job that used more memory than it reserves. The
`.html` files are the reports with the detailed results, each with its plots in
the folder next to it. An example of an HTML report looks like this:

![Physmon report](physmon/physmon_report.png) {width=100%}

If you get a physmon job failure on your pull request, please investigate the
failing report(s), and try to understand if the change causing the
discrepancies is expected.

## How do I run physmon locally?

physmon is run by `CI/physmon/run_physmon.py`. From the repository root:

```console
$ CI/physmon/run_physmon.py
```

This is the command the CI runs. It runs one job per CPU (hardware thread) it
may use, and the jobs running at the same time reserve no more memory together
than the machine has, minus 4 GB for the rest of it; `--cpus` and `--mem-mb`
change both. The results are written
to `physmon/`, starting with `physmon/summary.md`.

The jobs that need a GPU run only with `--gpu`, and the jobs that need a plugin
only when its Python module can be imported. Otherwise their comparisons are
left out of the summary, which only notes how many, and the run does not fail.

The tests come in parts, one file each in `CI/physmon/parts/`, for example
`truthtracking`. `--part truthtracking` runs only that part (it can be given
more than once), so that a CI job can run only the parts a change touches;
`--list-parts` prints the parts. Within the parts that run, a target selects
the comparisons whose name contains it, for example `1electron/gsf` or `Gbts`.
`--list` prints the names with their part, jobs and commands. The summary
names the parts that ran.

When several CI jobs each run some parts, each job keeps its own output,
artifact and reference candidate, and gives its artifact name with
`--artifact`. `run_physmon.py --combine <outdir> ...` then writes one summary
of all of them from their `summary.json`, whose links on GitHub point into the
artifact of each job.

> [!note]
> A failed job does not stop the run: the jobs that wait for it are skipped, the
> other jobs still run, and the summary shows what failed. Every run starts from
> the beginning; it does not reuse the outputs of an earlier run.

## How do I add a test?

Most tests are an entry in a table of the workflow script that runs them, and
that entry is the only place to change: physmon reads the tables to know
which jobs to run and which of their files to compare.

- A new sample is an entry in `SAMPLES` of
  `CI/physmon/workflows/physmon_samples.py`: its name in the summary and the
  events it generates. The workflow scripts use the samples by name.
- A new seeding algorithm, ambiguity solver or vertexer is an entry in
  `TRACKFINDING` of `CI/physmon/workflows/physmon_trackfinding.py`, which holds
  what the track finding chain runs on each sample: a seeding algorithm in
  `seeding`, an ambiguity solver in `ambiguitySolvers`, a vertexer in
  `vertexing`. The settings only a seeding algorithm needs are in
  `seedingSettings()` of the same file. Each seeding algorithm of a sample is a
  job of its own that runs next to the others.
- A new truth tracking fit is an entry in `FITS` of
  `CI/physmon/workflows/physmon_trackfitting.py`: the truth tracking function,
  its arguments, sample and histcmp config.
- Every entry reserves memory for its job (`mem_mb`).

The files in `CI/physmon/parts/` turn the tables into jobs: a producer that
runs the script, an optional plot that histograms an ntuple, and a histcmp
that compares the result with its reference, created by `producer()`,
`plot()` and `compare()` of `CI/physmon/jobs.py`. A test that does not fit a
table, for example `physmon_trackfitting_gx2f_vs_kf.py`, calls these
functions directly in its part; a new file in `CI/physmon/parts/` is a new
part. A job that needs a GPU gets `gpu=True`, one that needs a plugin names
its Python module in `requires`, for example
`requires=["acts.examples.onnx"]`.

A new comparison has no reference yet: it is reported as failed until its
reference is published, see [below](#how-do-i-update-the-reference-files).

## How do I add physmon tests to a plugin?

A plugin brings its own part: `Plugins/<Plugin>/physmon/part.py` is found
without being listed anywhere and runs as the part `<plugin>` (lower case),
for example `run_physmon.py --part onnx`. It creates its jobs like the files
in `CI/physmon/parts/`, with the functions of `CI/physmon/jobs.py`.

- Its tests name the plugin's Python module in `requires`, so that a build
  without the plugin leaves them out instead of failing them.
- Workflow scripts of its own go to `Plugins/<Plugin>/physmon/workflows/`, and
  its jobs point there with
  `workflows=Path(__file__).parent / "workflows"`. They import
  `physmon_common` like the other scripts.
- histcmp and plotter configs of its own are given as absolute paths, for
  example `str(Path(__file__).parent / "my_checks.toml")`.
- Its outputs need paths no other test uses, and its references are published
  to the same manifest as all others.

## Where the reference files live

The reference histograms are **not** committed to the repository. They are
stored as content-addressed blobs in an OCI registry, and the repository records
only their hashes in `CI/physmon/reference.sha256`:

```
acf50e815ae89cb3053ffc04c6099ac877b78c7fe32cfd5ee8ae890abe56e28b  simulation/particles_fatras_hist.root
039fb280f421793ac92063ad96594c45d1900c91db91385728d8f5323aebc7fc  simulation/particles_geant4_hist.root
...
```

Committing the histograms themselves was costing the repository several MB of
permanent history per update, since ROOT files do not compress or delta against
each other. A reference update is now a one-line change per file, and reviewers
can see exactly which references a pull request touches instead of a list of
changed binaries.

`CI/physmon/run_physmon.py` populates `CI/physmon/reference/` from the manifest
before it starts the jobs, so local runs need no extra step. Downloaded blobs
are cached under `~/.cache/acts/physmon-references` (override with
`ACTS_PHYSMON_CACHE`), so switching between branches with different references
does not re-download everything.

To manage the directory by hand:

```console
$ uv run --no-project CI/physmon/reference.py pull     # populate CI/physmon/reference/
$ uv run --no-project CI/physmon/reference.py verify   # check it against the manifest
```

Set `ACTS_PHYSMON_NO_FETCH=1` to skip the fetch, if you want to point physmon at
files of your own: the references then must already be on disk. The manifest is
in `sha256sum` format, so `sha256sum -c ../reference.sha256` works from inside
the reference directory too.

## How do I update the reference files?

Reference updates are published by a maintainer; you do not need registry
credentials to propose one.

1. Confirm the physmon differences on your pull request are expected, and say so
   on the pull request so a maintainer can act on it.
2. A maintainer runs the **Upload physmon references** workflow from the `main`
   branch, passing your pull request number or URL. The workflow finds the
   *Builds* run holding the physmon outputs of the pull request's head commit,
   uploads the new histograms, and reports the manifest to commit. A *Builds*
   run id works too, if a specific run is wanted.
3. Commit that manifest as `CI/physmon/reference.sha256` and **push it** to your
   branch.

The manifest is also attached to every physmon run as
`reference-candidate.sha256` inside the `physmon` artifact, so you can see in
advance exactly which entries an update would change.

The same resolution is available locally, for a maintainer with write access to
the registry:

```console
$ uv run --no-project CI/physmon/reference.py update 5736      # or the pull request URL
```

> [!note]
> The references are taken from the pull request's **head commit**. If the
> branch is pushed to after a physmon run, that run no longer describes the pull
> request, and the upload waits for the new run rather than publishing stale
> histograms.

> [!note]
> Step 3 must be a push, not a *Re-run jobs* on the existing run. Re-running
> replays the same commit, which still references the old hashes. Pushing the
> manifest commit is what makes CI resolve the new blobs.

> [!note]
> The blobs have to exist before the manifest naming them is committed, so the
> upload in step 2 has to happen before step 3. If the order slips, the physmon
> job fails while fetching rather than doing anything silently wrong.

Only the comparisons that actually failed are updated. ROOT files embed a
creation timestamp, so every physmon run produces a different hash for *every*
file even when the physics is identical; the changed set therefore comes from the
histcmp results rather than from comparing hashes. This is what keeps an update
to one workflow from rewriting all forty entries.
