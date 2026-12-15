"""Step 1b: MassLynx export -> the canonical peak CSV.

    # look before you leap: what did the reader actually find?
    python scripts/03_import_masslynx.py data/lcms/P002_export.txt --inspect

    # write the peak CSV that 02_analyze.py consumes
    python scripts/03_import_masslynx.py data/lcms/P002_export.txt --plate-id P002

    # when sample names carry no well, map them through the sample list
    python scripts/03_import_masslynx.py data/lcms/P002_export.txt --plate-id P002 \
        --sample-list data/lcms/P002_samples.csv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from d2b import masslynx  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("export", type=Path, help="MassLynx text/CSV peak export")
    ap.add_argument("--plate-id", default=None,
                    help="plate this export belongs to (required unless --inspect)")
    ap.add_argument("--sample-list", type=Path, default=None,
                    help="MassLynx sample list, to map sample names to wells")
    ap.add_argument("--format", type=int, default=96, help="plate format (default 96)")
    ap.add_argument("--inspect", action="store_true",
                    help="report what was recognised and stop, writing nothing")
    ap.add_argument("--out", type=Path, default=None,
                    help="output CSV (default data/lcms/<plate>_peaks.csv)")
    args = ap.parse_args()

    raw = masslynx.read_export(args.export)
    print(f"{args.export.name}: {len(raw)} peak row(s)")
    print(f"  columns recognised: {sorted(c for c in raw.columns)}")

    unknown_needed = {"area_uv"} - set(raw.columns)
    if unknown_needed:
        print(f"  ! missing essential column(s): {sorted(unknown_needed)}")

    sample_list = masslynx.read_sample_list(args.sample_list) if args.sample_list else None
    peaks, unresolved = masslynx.resolve_wells(raw, args.format, sample_list)

    resolved = peaks["well"].notna().sum()
    print(f"  wells resolved: {resolved}/{len(peaks)}")
    if resolved:
        print("  resolved via: "
              + ", ".join(f"{k}={v}" for k, v in
                          peaks.loc[peaks["well"].notna(), "well_source"]
                          .value_counts().items()))
        print(f"  distinct wells: {peaks['well'].nunique()}")

    if not unresolved.empty:
        print(f"  ! {len(unresolved)} sample(s) could not be mapped to a well:")
        for rec in unresolved.head(10).to_dict("records"):
            print("      " + "  ".join(f"{k}={v!r}" for k, v in rec.items()))
        print("    Supply --sample-list, or tell me the naming convention and I will")
        print("    extend the mapping in d2b/masslynx.py.")

    if args.inspect:
        print("\n--- first rows as read ---")
        with pd.option_context("display.width", 200, "display.max_columns", 50):
            print(peaks.head(12).to_string(index=False))
        print("\nNothing written (--inspect).")
        return

    if not args.plate_id:
        ap.error("--plate-id is required when writing (or use --inspect first)")

    canonical = masslynx.to_canonical(peaks, args.plate_id)
    out = args.out or ROOT / "data/lcms" / f"{args.plate_id}_peaks.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    canonical.to_csv(out, index=False)

    print(f"\nWritten: {out}  ({len(canonical)} peaks, "
          f"{canonical['well'].nunique()} wells)")
    if canonical["mz_observed"].isna().all():
        print("Note: no m/z column found, so peaks cannot be assigned to species by")
        print("mass. 02_analyze.py will still run, but assignment will be empty.")
    print(f"Next: scripts/02_analyze.py --peaks {out}")


if __name__ == "__main__":
    main()
