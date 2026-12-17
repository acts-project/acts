"""Track finding: one job per sample and seeding algorithm. What runs is the
TRACKFINDING table of CI/physmon/workflows/physmon_trackfinding.py, so that a
new seeding algorithm, ambiguity solver or vertexer is added there only."""

from jobs import compare, plot, producer, workflow

samples = workflow("samples")
trackfinding = workflow("trackfinding")

for sample, chain in trackfinding.TRACKFINDING.items():
    for seeding in chain.seeding:
        job = producer(
            script="trackfinding",
            path=f"trackfinding/{sample}/{seeding.name}",
            mem_mb=chain.mem_mb,
            sample=sample,
            seeding=seeding.name,
        )
        group = f"{seeding.name} seeding"
        title = samples.SAMPLES[sample].title
        if trackfinding.hasSeeds(seeding):
            compare(
                group=group,
                title="Seeding performance",
                producer=job,
                file=trackfinding.SEEDING_PERFORMANCE,
                sample=title,
                config="default.toml",
            )
        for step, file in trackfinding.CKF_PERFORMANCE.items():
            compare(
                group=group,
                title=f"CKF {step} performance",
                producer=job,
                file=file,
                sample=title,
                config="default.toml",
            )
        compare(
            group=group,
            title="CKF track summary",
            producer=job,
            plot=plot(
                job=job,
                ntuple=trackfinding.TRACK_SUMMARY,
                tree="tracksummary",
                config="tracksummary_ckf.yml",
            ),
            sample=title,
            group_report=True,
        )
        for name, solver in chain.ambiguitySolvers.items():
            compare(
                group=group,
                title=f"{solver.title} finding performance",
                producer=job,
                file=trackfinding.ambiguityPerformance(name, "finding"),
                sample=title,
            )
        for name, vertexer in chain.vertexing.items():
            compare(
                group=group,
                title=vertexer.title,
                producer=job,
                plot=plot(
                    job=job,
                    ntuple=trackfinding.vertexingPerformance(name),
                    tree="vertexing",
                    config=f"vertexing_{sample}.yml",
                ),
                sample=title,
            )
