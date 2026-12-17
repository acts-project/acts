"""Truth tracking: one job per fit. What runs is the FITS table of
CI/physmon/workflows/physmon_trackfitting.py, so that a new fit is added there
only; the comparison of two fits by one script follows."""

from jobs import compare, producer, workflow

samples = workflow("samples")
trackfitting = workflow("trackfitting")

for name, fit in trackfitting.FITS.items():
    simulation = None
    if fit.simulation is not None:
        simulation = producer(
            script=fit.simulation.script,
            path=f"simulation/{fit.sample}",
            mem_mb=fit.simulation.mem_mb,
            sample=fit.sample,
        )
    compare(
        group="Truth tracking",
        title=fit.title,
        producer=producer(
            script="trackfitting",
            path=f"truthtracking/{fit.sample}",
            mem_mb=fit.mem_mb,
            fit=name,
            input=simulation,
        ),
        file=f"{name}_performance_trackfitting",
        sample=samples.SAMPLES[fit.sample].title,
        config=fit.checks,
    )

# GX2F and KF fit the same tracks and are compared with each other, which never
# fails; each writes <prefix>_performance_trackfitting_<fitter>.root.
compare(
    group="Truth tracking",
    title="GX2F vs KF",
    producer=producer(
        script="trackfitting_gx2f_vs_kf",
        path="truthtracking/1muon",
        mem_mb=1000,
        prefix="gx2fvskf",
    ),
    file="gx2fvskf_performance_trackfitting_gx2f",
    sample=samples.SAMPLES["1muon"].title,
    config="info_only.toml",
    reference_file="gx2fvskf_performance_trackfitting_kf",
    labels=("KF", "GX2F"),
    info_only=True,
)
