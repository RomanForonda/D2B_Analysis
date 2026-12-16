"""Step 1b (alternative): Waters .RAW folders -> the canonical peak CSV.

Use this when you have the instrument's raw data rather than a MassLynx
peak-list export. It reads every .RAW folder in a directory, integrates
the PDA trace at one wavelength and attaches the m/z at each peak apex.

    # look before you leap: integrate three wells and draw them
    python scripts/04_import_waters.py data/lcms --plate-id P001 --inspect --plot A1,D5,H12

    # write the peak CSV that 02_analyze.py consumes
    python scripts/04_import_waters.py data/lcms --plate-id P001

THE INTEGRATION IS OURS, NOT MASSLYNX'S. Check the figures in
reports/figures/chromatograms/ against the same wells in MassLynx before
trusting the absolute areas; ratios within a well are the robust part.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from d2b import lcms, plates, waters  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("folder", type=Path, help="directory holding the .RAW folders")
    ap.add_argument("--plate-id", default=None,
                    help="plate these runs belong to (required unless --inspect)")
    ap.add_argument("--wavelength", type=float, default=254.0,
                    help="PDA wavelength to integrate (default 254 nm)")
    ap.add_argument("--polarity", default="+", choices=["+", "-"],
                    help="MS polarity used to read m/z at each peak (default +)")
    ap.add_argument("--format", type=int, default=96, help="plate format (default 96)")
    ap.add_argument("--min-snr", type=float, default=8.0,
                    help="peak detection threshold, in noise units (default 8)")
    ap.add_argument("--min-width-s", type=float, default=0.6,
                    help="ignore peaks narrower than this (default 0.6 s)")
    ap.add_argument("--rt-min", type=float, default=None,
                    help="ignore peaks before this time, e.g. to skip the solvent front")
    ap.add_argument("--rt-max", type=float, default=None)
    ap.add_argument("--ms-offset-s", type=float, default=0.0,
                    help="delay between the PDA and the MS cell (default 0)")
    ap.add_argument("--reactions", type=Path,
                    default=ROOT / "data/processed/reactions.csv",
                    help="expected products from 01_prepare.py; each spectrum is "
                         "then searched for those masses instead of keeping only "
                         "its base peak. Pass --no-targets to disable.")
    ap.add_argument("--no-targets", action="store_true",
                    help="keep each peak's base peak m/z and look for nothing")
    ap.add_argument("--min-rel", type=float, default=0.10,
                    help="an expected mass must reach this fraction of the base "
                         "peak to count (default 0.10). Lower it to catch weak "
                         "products, at the cost of matching noise.")
    ap.add_argument("--inspect", action="store_true",
                    help="report what was found and write nothing")
    ap.add_argument("--plot", default=None,
                    help="comma-separated wells to draw, or 'all'")
    ap.add_argument("--figdir", type=Path, default=ROOT / "reports/figures/chromatograms")
    ap.add_argument("--out", type=Path, default=None,
                    help="output CSV (default data/lcms/<plate>_peaks.csv)")
    args = ap.parse_args()

    integration = {"min_snr": args.min_snr, "min_width_s": args.min_width_s}
    if args.rt_min is not None or args.rt_max is not None:
        integration["rt_window"] = (args.rt_min or 0.0, args.rt_max or 1e9)

    plate_id = args.plate_id or "PLATE"

    reactions = None
    if not args.no_targets and args.reactions.exists():
        reactions = pd.read_csv(args.reactions)
        if args.plate_id and "plate_id" in reactions:
            # P1, P01 and P001 are one plate, so match on the key rather
            # than the spelling.
            want = plates.plate_key(args.plate_id)
            keys = reactions["plate_id"].astype(str).map(plates.plate_key)
            if want not in set(keys):
                # Silently using another plate's masses would assign peaks to
                # products this plate never contained.
                ap.error(
                    f"{args.reactions} holds plate(s) "
                    f"{sorted(set(reactions['plate_id'].astype(str)))}, "
                    f"not {args.plate_id}. Run 01_prepare.py for this plate first, "
                    f"or pass --no-targets."
                )
            reactions = reactions[keys == want]
            # Adopt the workbook's spelling for everything written from here
            # on. Writing the typed one instead would leave the peak CSV
            # saying P1 while reactions.csv says P001, and the two would
            # never join: every well would come out unassigned.
            workbook_id = str(reactions["plate_id"].iloc[0])
            if workbook_id != plate_id:
                print(f"Plate id: using {workbook_id!r} from the workbook "
                      f"(you typed {plate_id!r})")
                plate_id = workbook_id
        print(f"Expected masses from {args.reactions} ({len(reactions)} wells)")
    elif not args.no_targets:
        print(f"No {args.reactions} yet: keeping each peak's base-peak m/z.")
        print("  Run 01_prepare.py first to search for the expected product masses.")

    def progress(i, n, name):
        print(f"  [{i:>3}/{n}] {name}", end="\r", flush=True)

    peaks, summary = waters.import_plate(
        args.folder, plate_id, wavelength=args.wavelength, polarity=args.polarity,
        fmt=args.format, ms_offset_s=args.ms_offset_s, reactions=reactions,
        min_rel=args.min_rel, progress=progress, **integration,
    )
    print(" " * 70, end="\r")

    print(f"{args.folder}: {len(summary)} run(s), {len(peaks)} peak(s)")

    failed = summary[summary["error"].astype(bool)]
    if not failed.empty:
        print(f"  ! {len(failed)} run(s) could not be read:")
        for rec in failed.head(10).to_dict("records"):
            print(f"      {rec['file']}: {rec['error']}")

    unmapped = summary[summary["well"].isna()]
    if not unmapped.empty:
        print(f"  ! {len(unmapped)} run(s) whose name carries no well id:")
        for rec in unmapped.head(10).to_dict("records"):
            print(f"      {rec['file']}")
        print("    Rename them, or tell me the convention and I will extend")
        print("    well_from_name() in d2b/waters.py.")

    good = summary[summary["well"].notna() & ~summary["error"].astype(bool)]
    if not good.empty:
        print(f"  wells resolved: {good['well'].nunique()}")
        print(f"  peaks per well: median {good['n_peaks'].median():.0f}"
              f"  (min {good['n_peaks'].min()}, max {good['n_peaks'].max()})")
        empty = good[good["n_peaks"] == 0]
        if not empty.empty:
            print(f"  ! {len(empty)} well(s) with no peak above the threshold: "
                  + ", ".join(empty["well"].head(12)))

    if len(peaks):
        n_sat = int(peaks["saturated"].sum())
        if n_sat:
            sat_wells = peaks.loc[peaks["saturated"], "well"].nunique()
            print(f"  ! {n_sat} peak(s) in {sat_wells} well(s) reach the detector "
                  f"ceiling (~{waters.SATURATION_COUNTS:.0e} counts).")
            print("    Their areas are underestimates: dilute and rerun, or use a "
                  "wavelength\n    where they absorb less, before reading those wells "
                  "quantitatively.")
        no_mz = int(peaks["mz_observed"].isna().sum())
        if no_mz:
            print(f"  {no_mz} peak(s) carry no m/z (nothing above the MS threshold "
                  f"in {args.polarity} mode)")
        if reactions is not None:
            hit = peaks[peaks["mz_match"] != ""]
            print(f"  peaks carrying an expected mass: {len(hit)}"
                  f" in {hit['well'].nunique()} well(s)")
            if len(hit):
                print("    " + ", ".join(f"{k}={v}" for k, v in
                                         hit["mz_match"].value_counts().items()))
                weak = hit[hit["mz_rel_intensity"] < 0.10]
                if len(weak):
                    print(f"    of these, {len(weak)} sit below 10% of their base "
                          f"peak: treat as tentative.")

    if args.plot:
        wanted = (list(good["well"]) if args.plot == "all"
                  else [w.strip().upper() for w in args.plot.split(",")])
        by_well = dict(zip(summary["well"], summary["file"]))
        print(f"\nDrawing {len(wanted)} chromatogram(s) in {args.figdir}")
        for w in wanted:
            if w not in by_well:
                print(f"  ! no run for well {w}")
                continue
            out = waters.plot_well(
                args.folder / by_well[w], args.figdir / f"{plate_id}_{w}.png",
                wavelength=args.wavelength, polarity=args.polarity,
                ms_offset_s=args.ms_offset_s, **integration,
            )
            print(f"  {out}")

    if args.inspect:
        print("\n--- per-well summary (first 15) ---")
        with pd.option_context("display.width", 200, "display.max_columns", 20):
            print(summary.head(15).to_string(index=False))
        print("\nNothing written (--inspect).")
        return

    if not args.plate_id:
        ap.error("--plate-id is required when writing (or use --inspect first)")

    out = args.out or ROOT / "data/lcms" / f"{plate_id}_peaks.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    peaks = peaks[peaks["well"].notna()]
    peaks.to_csv(out, index=False)

    diag = out.with_name(f"{out.stem}_wells.csv")
    summary.to_csv(diag, index=False)

    print(f"\nWritten: {out}  ({len(peaks)} peaks, {peaks['well'].nunique()} wells)")
    print(f"         {diag}  (per-well diagnostics)")
    missing = set(lcms.PEAK_COLUMNS) - set(peaks.columns)
    if missing:
        print(f"  ! canonical column(s) missing: {sorted(missing)}")
    print(f"\nCheck a few wells against MassLynx first:")
    print(f"  scripts/04_import_waters.py {args.folder} --plate-id {args.plate_id} "
          f"--inspect --plot A1,D5,H12")
    print(f"Then: scripts/02_analyze.py --peaks {out}")


if __name__ == "__main__":
    main()
