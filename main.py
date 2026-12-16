"""Run the whole pipeline for one plate, in the right order.

    python main.py --plate-id P001                 # workbook + .RAW -> report
    python main.py --plate-id P001 --plot A1,D5    # and draw those wells
    python main.py --simulate                      # synthetic data, no LC-MS yet

The steps are the same scripts you can still run by hand; this only
chains them and stops at the first failure. Order matters: the expected
product masses have to exist before the importer can search the spectra
for them, which is exactly the mistake this file exists to prevent.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable  # the venv's interpreter, whichever one started us


def run(step: str, script: str, *args: str) -> None:
    """Run one pipeline step, streaming its output, and stop if it fails."""
    cmd = [PY, str(ROOT / "scripts" / script), *map(str, args)]
    print(f"\n=== {step}")
    print("    " + " ".join(Path(c).name if c == PY else c for c in cmd))
    started = time.time()
    result = subprocess.run(cmd, cwd=ROOT)
    if result.returncode != 0:
        print(f"\n! {step} failed (exit {result.returncode}). Nothing further ran.")
        raise SystemExit(result.returncode)
    print(f"    [{time.time() - started:.0f}s]")


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--plate-id", default=None,
                    help="plate to analyse; taken from the workbook if omitted")
    ap.add_argument("--layout", type=Path, default=None,
                    help="design workbook (default: 01_prepare.py's own default)")
    ap.add_argument("--master", type=Path, default=None,
                    help="master reagent inventory")

    src = ap.add_mutually_exclusive_group()
    src.add_argument("--raw", type=Path, default=ROOT / "data/lcms",
                    help="folder of Waters .RAW directories (default data/lcms)")
    src.add_argument("--peaks", type=Path, default=None,
                    help="skip the import and analyse this peak CSV")
    src.add_argument("--simulate", action="store_true",
                    help="skip the import and analyse synthetic peaks")

    ap.add_argument("--wavelength", type=float, default=None)
    ap.add_argument("--min-rel", type=float, default=None,
                    help="expected-mass threshold, fraction of the base peak")
    ap.add_argument("--plot", default=None,
                    help="wells to draw: 'all' (the importer's default), "
                         "'none', or a comma-separated list such as A1,D5")
    ap.add_argument("--value", default=None,
                    choices=["area_pct", "product_area", "dr"],
                    help="quantity the report is built on")
    ap.add_argument("--skip-inventory", action="store_true",
                    help="do not check reagent IDs across the workbooks first")
    args = ap.parse_args()

    started = time.time()

    # 1. Are the reagent IDs still consistent across every workbook? This
    #    is cheap and catches the one error that corrupts pooled plates
    #    silently, so it runs before anything is computed from them.
    if not args.skip_inventory:
        run("Checking the reagent inventory", "check_inventory.py")

    # 2. Workbook -> tables, expected products, stoichiometry.
    #    With a plate id and no explicit path, find that plate's workbook
    #    in data/raw rather than falling back to 01_prepare.py's default,
    #    which would silently analyse a DIFFERENT plate's design.
    layout_path, master_path = args.layout, args.master
    if args.plate_id:
        if layout_path is None:
            layout_path = _find_workbook(args.plate_id, "layout", ap)
        if master_path is None:
            master_path = _find_workbook(args.plate_id, "master", ap, required=False)
        print(f"Layout:    {layout_path or '(01_prepare.py default)'}")
        print(f"Inventory: {master_path or '(none: SMILES must be in the layout)'}")

    prepare = []
    if layout_path:
        prepare += ["--layout", layout_path]
    if master_path:
        prepare += ["--master", master_path]
    run("Reading the design workbook", "01_prepare.py", *prepare)

    # The workbook's own spelling wins over the typed one: 01_prepare.py has
    # just written it, the importer will adopt it, and every file named after
    # the plate has to agree or the join downstream finds nothing.
    plate_id = _plate_from_processed() or args.plate_id

    # 3. Instrument data -> the canonical peak CSV.
    peaks = args.peaks
    if args.simulate:
        print("\n! Simulated peaks: good for exercising the pipeline, "
              "not for conclusions.")
    elif peaks is None:
        if not plate_id:
            ap.error("--plate-id is required to import LC-MS data")
        if not args.raw.exists():
            ap.error(f"{args.raw} does not exist. Put the .RAW folders there, "
                     f"or pass --peaks / --simulate.")
        raws = [p for p in args.raw.iterdir()
                if p.is_dir() and p.suffix.upper() == ".RAW"]
        if not raws:
            ap.error(f"No .RAW folders in {args.raw}. Pass --peaks <csv> if your "
                     f"LC-MS data is already a peak list, or --simulate.")
        import_args = [args.raw, "--plate-id", plate_id]
        if args.wavelength is not None:
            import_args += ["--wavelength", args.wavelength]
        if args.min_rel is not None:
            import_args += ["--min-rel", args.min_rel]
        if args.plot:
            import_args += ["--plot", args.plot]
        run(f"Importing {len(raws)} .RAW run(s)", "04_import_waters.py", *import_args)
        peaks = ROOT / "data/lcms" / f"{plate_id}_peaks.csv"

    # 4. Assignment, model, QC, figures, report.
    analyse = ["--simulate"] if args.simulate else ["--peaks", peaks]
    if args.value:
        analyse += ["--value", args.value]
    run("Analysing and writing the report", "02_analyze.py", *analyse)

    report = ROOT / "reports/report.html"
    print(f"\nDone in {time.time() - started:.0f}s.  {report}")
    if not args.simulate:
        figs = sorted((ROOT / "reports/figures/chromatograms").glob("*.png"))
        print(f"Before trusting absolute areas, compare a few wells against "
              f"MassLynx:\n  reports/figures/chromatograms/  "
              f"({len(figs)} chromatogram(s); use --plot none to skip drawing them)")


def _find_workbook(plate_id: str, kind: str, ap, required: bool = True) -> Path | None:
    """The plate's layout or master inventory in data/raw, by filename.

    Matching is on the plate id appearing in the name, so
    `layout_P001.xlsx` and `P001.xlsx` both work. Ambiguity is an error
    rather than a guess: picking the wrong workbook does not fail, it
    quietly analyses the wrong plate.
    """
    sys.path.insert(0, str(ROOT / "src"))
    from d2b import plates

    raw = ROOT / "data/raw"
    if not raw.exists():
        return None

    def is_master(p: Path) -> bool:
        n = p.name.lower()
        return "master" in n or "inventory" in n

    candidates = [
        p for p in sorted(raw.glob("*.xlsx"))
        if not p.name.startswith("~$")                 # Excel lock file
        and "template" not in p.name.lower()
        # P1, P01 and P001 are one plate: leading zeros are not meaning.
        and plates.name_matches_plate(p.name, plate_id)
        and (is_master(p) if kind == "master" else not is_master(p))
    ]

    if len(candidates) == 1:
        return candidates[0]
    if not candidates:
        if required:
            have = [p.name for p in raw.glob("*.xlsx") if not p.name.startswith("~$")]
            ap.error(
                f"No {kind} workbook for plate {plate_id} in data/raw.\n"
                f"  Name it so the plate id is in it, e.g. "
                f"{'reagents_master_' if kind == 'master' else 'layout_'}{plate_id}.xlsx,\n"
                f"  or pass --{'master' if kind == 'master' else 'layout'} <path>.\n"
                f"  data/raw holds: {', '.join(have) or '(nothing)'}"
            )
        return None
    ap.error(
        f"More than one {kind} workbook matches plate {plate_id}: "
        f"{', '.join(p.name for p in candidates)}.\n"
        f"  Pass --{'master' if kind == 'master' else 'layout'} <path> to say which."
    )


def _plate_from_processed() -> str | None:
    """Plate id as 01_prepare.py just resolved it, so the two cannot disagree."""
    path = ROOT / "data/processed/reactions.csv"
    if not path.exists():
        return None
    import pandas as pd

    ids = pd.read_csv(path, usecols=["plate_id"])["plate_id"].astype(str).unique()
    if len(ids) != 1:
        return None
    return ids[0]


if __name__ == "__main__":
    main()
