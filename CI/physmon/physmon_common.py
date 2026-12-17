import collections
import argparse
import shutil
import sys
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
        "seeding",
        "sample",
        "fit",
    ],
)


def makeSetup(seedings=None, samples=None, fits=None) -> PhysmonSetup:
    """Parse the command line and set up the detector.

    `seedings` are the `SeedingAlgorithm` members a trackfinding script
    supports; they enable `--seeding`, see selectedSeedings(). `samples` are
    the names of the samples a script can run; they enable `--sample`. `fits`
    are the names of the fits a trackfitting script can run; they enable
    `--fit`.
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
    if seedings is not None:
        parser.add_argument(
            "--seeding",
            choices=[seeding.name for seeding in seedings],
            default=None,
            help="Run only this seeding algorithm and write its files directly to outdir.",
        )
    if samples is not None:
        parser.add_argument(
            "--sample", choices=samples, required=True, help="The sample to run"
        )
    if fits is not None:
        parser.add_argument("--fit", choices=fits, required=True, help="The fit to run")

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
        seeding=getattr(args, "seeding", None),
        sample=getattr(args, "sample", None),
        fit=getattr(args, "fit", None),
    )

    setup.outdir.mkdir(parents=True, exist_ok=True)

    return setup


def selectedSeedings(setup: PhysmonSetup, seedings):
    """The (SeedingAlgorithm, output directory) pairs a trackfinding script runs.

    With `--seeding` only that one runs, with its files directly in outdir:
    physmon runs one job per seeding algorithm, each with its own outdir.
    Without it every seeding algorithm runs, one after the other, into
    outdir/<seeding>/, which is what a manual invocation wants.
    """
    if setup.seeding is not None:
        selected = [
            (seeding, setup.outdir)
            for seeding in seedings
            if seeding.name == setup.seeding
        ]
        if not selected:
            sys.exit(
                f"--seeding {setup.seeding} does not run on this sample, it runs "
                f"{', '.join(seeding.name for seeding in seedings)}"
            )
        return selected
    return [(seeding, setup.outdir / seeding.name) for seeding in seedings]


def copyOutputs(outputs, source: Path, outdir: Path):
    """Copy the files a chain wrote to `source` into outdir, under the same
    paths; `outputs` are the files, relative to `source`."""
    for output in outputs:
        assert (source / output).exists(), f"Output not found: {source / output}"
        (outdir / output).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(source / output, outdir / output)
