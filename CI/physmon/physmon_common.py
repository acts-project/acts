import collections
import argparse
import shutil
from pathlib import Path

import acts
from acts.examples.odd import getOpenDataDetector, getOpenDataDetectorDirectory

SRC_DIR = Path(__file__).resolve().parent.parent.parent


PhysmonSetup = collections.namedtuple(
    "Setup",
    [
        "detector",
        "trackingGeometry",
        "decorators",
        "field",
        "bFieldInZ",
        "digiConfig",
        "geoSel",
        "outdir",
        "input",
        "prefix",
        "threads",
        "variant",
        "sample",
    ],
)


def makeSetup(variants=None, samples=None) -> PhysmonSetup:
    """Parse the command line and set up the detector.

    `variants` are the `SeedingAlgorithm` members a trackfinding script
    supports; they enable `--variant`, see seedingVariants(). `samples` are
    the names of the samples a script can run; they enable `--sample`.
    """
    odd_dir = getOpenDataDetectorDirectory()

    parser = argparse.ArgumentParser()
    parser.add_argument("outdir")
    parser.add_argument("--input", type=Path, help="Output directory of the input")
    parser.add_argument("--prefix", default="", help="Prefix of the output files")
    parser.add_argument(
        "--threads",
        type=int,
        default=-1,
        help="Number of threads the job can use, -1 for all",
    )
    if variants is not None:
        parser.add_argument(
            "--variant",
            choices=[variant.name for variant in variants],
            default=None,
            help="Run only this seeding variant and write its files directly to outdir.",
        )
    if samples is not None:
        parser.add_argument(
            "--sample", choices=samples, required=True, help="The sample to run"
        )

    args = parser.parse_args()

    matDeco = acts.IMaterialDecorator.fromFile(
        odd_dir / "data/odd-material-maps.root", level=acts.logging.INFO
    )

    detector = getOpenDataDetector(matDeco)
    trackingGeometry = detector.trackingGeometry()
    decorators = detector.contextDecorators()
    field = detector.field
    fieldCache = field.makeCache(acts.MagneticFieldContext())
    bFieldInZ = field.getField(acts.Vector3(0, 0, 0), fieldCache)[2]
    setup = PhysmonSetup(
        detector=detector,
        trackingGeometry=trackingGeometry,
        decorators=decorators,
        digiConfig=SRC_DIR / "Examples/Configs/odd-digi-smearing-config.json",
        geoSel=SRC_DIR / "Examples/Configs/odd-seeding-config.json",
        field=field,
        bFieldInZ=bFieldInZ,
        outdir=Path(args.outdir),
        input=args.input,
        prefix=args.prefix,
        threads=args.threads,
        variant=getattr(args, "variant", None),
        sample=getattr(args, "sample", None),
    )

    setup.outdir.mkdir(parents=True, exist_ok=True)

    return setup


def seedingVariants(setup: PhysmonSetup, variants):
    """The (SeedingAlgorithm, output directory) pairs a trackfinding script runs.

    With `--variant` only that one runs, with its files directly in outdir:
    physmon runs one job per variant, each with its own outdir. Without it
    every variant runs, one after the other, into outdir/<variant>/, which is
    what a manual invocation wants.
    """
    if setup.variant is not None:
        return [(v, setup.outdir) for v in variants if v.name == setup.variant]
    return [(v, setup.outdir / v.name) for v in variants]


def copyOutputs(outputs, source: Path, outdir: Path):
    """Copy the files a chain wrote to `source` into outdir, under the same
    paths; `outputs` are the files, relative to `source`."""
    for output in outputs:
        assert (source / output).exists(), f"Output not found: {source / output}"
        (outdir / output).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(source / output, outdir / output)
