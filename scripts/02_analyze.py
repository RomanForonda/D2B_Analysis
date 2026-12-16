"""Step 2: LC-MS peaks -> results, QC, figures and HTML report.

    python scripts/02_analyze.py --simulate          # synthetic test data
    python scripts/02_analyze.py --peaks data/lcms/P001_peaks.csv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from d2b import analysis, interactive, lcms, plots, report, stoich  # noqa: E402


def _load_conditions(path: Path) -> dict:
    if not path.exists():
        return {}
    try:
        df = pd.read_csv(path)
    except pd.errors.EmptyDataError:
        # A workbook with no Conditions block writes a headerless file.
        return {}
    if df.empty or "parameter" not in df.columns:
        return {}
    return dict(zip(df["parameter"], df["value"]))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--processed", default=ROOT / "data/processed", type=Path)
    ap.add_argument("--peaks", type=Path, help="peak CSV in the canonical schema")
    ap.add_argument("--simulate", action="store_true",
                    help="generate synthetic peaks to exercise the whole pipeline")
    ap.add_argument("--value", default="area_pct", choices=["area_pct", "product_area", "dr"])
    ap.add_argument("--z-threshold", type=float, default=2.0)
    ap.add_argument("--mz-tol", type=float, default=0.4)
    ap.add_argument("--outdir", default=ROOT / "reports", type=Path)
    ap.add_argument("--traces", type=Path,
                    default=ROOT / "data/processed/chromatograms.json",
                    help="UV/MS traces written by 04_import_waters.py")
    args = ap.parse_args()

    reagents = pd.read_csv(args.processed / "reagents.csv")
    reactions = pd.read_csv(args.processed / "reactions.csv")
    wells = pd.read_csv(args.processed / "wells.csv")
    conditions = _load_conditions(args.processed / "conditions.csv")
    st_path = args.processed / "stoichiometry.csv"
    st = pd.read_csv(st_path) if st_path.exists() else None
    fmt = int(wells["plate_format"].iloc[0])

    if args.simulate:
        peaks = lcms.simulate_peaks(reactions, reagents, wells)
        source = "SIMULATED DATA"
        print("! Using SIMULATED peaks: good for validating the pipeline, not for conclusions.")
    elif args.peaks:
        peaks = lcms.read_peaks(args.peaks)
        source = args.peaks.name
    else:
        ap.error("Pass --peaks <csv> or --simulate")

    assigned = lcms.assign_peaks(peaks, reactions, mz_tol=args.mz_tol)
    print(f"Peaks: {len(assigned)}  assigned to a species: "
          f"{(assigned['species'] != 'unassigned').sum()}")

    results = analysis.build_results(assigned, reactions, wells, reagents, st)
    results = analysis.add_residuals(results, value=args.value)
    results = analysis.call_hits(results, value=args.value, z_threshold=args.z_threshold)

    qc = analysis.plate_qc(results, value=args.value)
    amine_summary = analysis.reagent_summary(results, "amine", args.value)
    boron_summary = analysis.reagent_summary(results, "boron", args.value)
    corr = pd.concat(
        [analysis.descriptor_correlations(results, reagents, f, args.value)
         for f in ("amine", "boron")],
        ignore_index=True,
    )

    solvent_cols = stoich.solvent_columns(results)
    solvent_var = stoich.solvent_variation(results) if solvent_cols else None
    confounding = (
        pd.concat([stoich.confounded_with(results, f) for f in ("amine", "boron")],
                  ignore_index=True)
        if solvent_cols else None
    )

    args.processed.mkdir(parents=True, exist_ok=True)
    assigned.to_csv(args.processed / "peaks_assigned.csv", index=False)
    results.to_csv(args.processed / "results_long.csv", index=False)
    qc.to_csv(args.processed / "qc.csv", index=False)

    dr_table = analysis.diastereomers(assigned, results)
    if not dr_table.empty:
        dr_table.to_csv(args.processed / "diastereomers.csv", index=False)
    traces = interactive.load_traces(args.traces)
    if traces is None:
        print(f"No {args.traces}: the report will have no chromatograms.")
        print("  Re-run 04_import_waters.py to write them.")

    figdir = args.outdir / "figures"
    figures = {
        # The plate map and the per-reagent bars are interactive widgets now
        # (interactive.py), so their static PNGs are no longer rendered.
        "residuals": plots.residual_heatmap(results, figdir, fmt=fmt),
        "dr": plots.dr_heatmap(results, figdir, fmt=fmt),
        "qc": plots.qc_panels(results, figdir, value=args.value),
        "solvent": (plots.solvent_panels(results, figdir, solvent_cols, args.value)
                    if solvent_cols else None),
        "descriptors": plots.descriptor_bars(corr, figdir),
        "struct_amine": plots.structure_grid(reagents, figdir, "amine"),
        "struct_boron": plots.structure_grid(reagents, figdir, "boron"),
    }

    out = report.build_report(
        results=results, qc=qc, amine_summary=amine_summary,
        boron_summary=boron_summary, corr=corr, figures=figures,
        reagents=reagents, out_path=args.outdir / "report.html",
        plate_id=str(results["plate_id"].iloc[0]), value=args.value,
        data_source=source, conditions=conditions,
        solvent_variation=solvent_var, confounding=confounding,
        peaks=assigned, traces=traces, dr_table=dr_table,
    )

    print(f"\nFigures: {figdir}")
    print(f"Report:  {out}")
    flagged = qc[qc["flag"]]
    if not flagged.empty:
        print("\nQC warnings:")
        for rec in flagged.to_dict("records"):
            print(f"  - {rec['check']} = {rec['value']:.3g}: {rec['note']}")


if __name__ == "__main__":
    main()
