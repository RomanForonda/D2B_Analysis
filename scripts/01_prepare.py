"""Step 1: design workbook -> tidy tables + expected products + LC-MS template.

    python scripts/01_prepare.py
    python scripts/01_prepare.py --layout data/raw/P384_layout.xlsx
"""

from __future__ import annotations

import argparse
import datetime as dt
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from d2b import chem, layout, lcms, stoich  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--layout", default=ROOT / "data/raw/P96_layout_1.xlsx", type=Path)
    ap.add_argument("--sheet", default=None)
    ap.add_argument("--master", type=Path, default=None,
                    help="master reagent inventory; the plate workbook then only "
                         "needs reagent IDs and volumes")
    ap.add_argument("--outdir", default=ROOT / "data/processed", type=Path)
    ap.add_argument("--template-dir", default=ROOT / "data/lcms", type=Path)
    args = ap.parse_args()

    print(f"Reading {args.layout}")
    lay = layout.read_layout(args.layout, sheet=args.sheet, master=args.master)
    print(f"  plate format detected: {lay.plate_format} wells")
    print(f"  reagents: {len(lay.reagents)}  wells: {len(lay.wells)}"
          f"  components: {len(lay.plate_map)}")

    if lay.conditions:
        print("  reaction conditions found:")
        for k, v in lay.conditions.items():
            print(f"    {k} = {v}")
    else:
        print("  no Conditions block found (in-well concentrations will be blank)")

    if lay.reagents["volume_ul"].isna().all():
        print("  no dispensed volumes found (add a 'V (uL)' column per reagent block)")

    reagents = chem.annotate_reagents(lay.reagents)
    reactions = chem.enumerate_reactions(lay.plate_map, lay.reagents)

    ok = reactions["enumeration_ok"].sum()
    print(f"  products enumerated: {ok}/{len(reactions)}")
    for rec in reactions[~reactions["enumeration_ok"]].to_dict("records"):
        print(f"    ! {rec['well']}: {rec['enumeration_note']}")

    # MW comes from the SMILES. If the workbook also declares one, it is
    # treated purely as a cross-check: a mismatch means the SMILES and the
    # name/CAS in that row disagree, which is worth knowing before anything
    # downstream trusts either.
    if "mw" in reagents.columns and reagents["mw"].notna().any():
        delta = (reagents["mw"] - reagents["calc_mw"]).abs()
        mismatched = reagents[delta > 1.0]
        if not mismatched.empty:
            print("  warning: declared MW disagrees with the SMILES-derived MW:")
            for rec in mismatched.to_dict("records"):
                print(f"    - {rec['reagent_id']} {rec['name']}: "
                      f"sheet {rec['mw']:.2f} vs SMILES {rec['calc_mw']:.2f}")
        reagents = reagents.rename(columns={"mw": "mw_declared"})
    reagents["mw"] = reagents["calc_mw"]

    if "amine_ambiguous_sites" in reagents:
        amb = reagents.query("amine_ambiguous_sites > 1")
        if not amb.empty:
            print("  warning: amines with more than one candidate N-H (first one used):")
            for rec in amb.to_dict("records"):
                print(f"    - {rec['reagent_id']} {rec['name']}")

    st = stoich.well_stoichiometry(lay.plate_map, lay.reagents, lay.conditions, reactions)
    if "theoretical_product_umol" in st and st["theoretical_product_umol"].notna().any():
        print(f"  theoretical product: "
              f"{st['theoretical_product_umol'].median():.2f} umol median per well")
        var = stoich.solvent_variation(st)
        if not var.empty:
            print("  solvent make-up across the plate:")
            for rec in var.to_dict("records"):
                print(f"    {rec['solvent']}: {rec['min_pct']:.0f}-{rec['max_pct']:.0f}%"
                      f" ({rec['n_distinct']} distinct values)")

    args.outdir.mkdir(parents=True, exist_ok=True)
    lay.save(args.outdir)
    reagents.to_csv(args.outdir / "reagents.csv", index=False)
    reactions.to_csv(args.outdir / "reactions.csv", index=False)
    st.to_csv(args.outdir / "stoichiometry.csv", index=False)

    # The master inventory is a LIVING file: correcting a SMILES there would
    # retroactively change what an old plate claims to have contained. So
    # every run also drops an immutable snapshot of the reagents exactly as
    # they were resolved for this plate. The master is the current truth;
    # the snapshot is the historical record of this analysis.
    plate_id = str(reactions["plate_id"].iloc[0])
    snapdir = args.outdir / "snapshots"
    snapdir.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    reagents.to_csv(snapdir / f"{plate_id}_{stamp}_reagents.csv", index=False)
    pd.DataFrame([{
        "plate_id": plate_id,
        "analysed_at": dt.datetime.now().isoformat(timespec="seconds"),
        "layout_file": str(args.layout),
        "master_file": str(args.master) if args.master else "",
        "n_reagents": len(reagents),
        "n_wells": len(lay.wells),
        "plate_format": lay.plate_format,
    }]).to_csv(snapdir / f"{plate_id}_{stamp}_provenance.csv", index=False)

    tmpl = lcms.write_template(reactions, args.template_dir / "TEMPLATE_peaks.csv")
    print(f"\nWritten to {args.outdir}: reagents.csv, plate_map_long.csv, wells.csv, "
          f"conditions.csv, reactions.csv, stoichiometry.csv")
    print(f"LC-MS peak template: {tmpl}")
    print(f"Immutable snapshot:  {snapdir / f'{plate_id}_{stamp}_reagents.csv'}")


if __name__ == "__main__":
    main()
