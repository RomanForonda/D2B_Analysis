"""Step 1: design workbook -> tidy tables + expected products + LC-MS template.

    python scripts/01_prepare.py
    python scripts/01_prepare.py --layout data/raw/P384_layout.xlsx
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from d2b import chem, layout, lcms, stoich  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--layout", default=ROOT / "data/raw/P96_layout_1.xlsx", type=Path)
    ap.add_argument("--sheet", default=None)
    ap.add_argument("--outdir", default=ROOT / "data/processed", type=Path)
    ap.add_argument("--template-dir", default=ROOT / "data/lcms", type=Path)
    args = ap.parse_args()

    print(f"Reading {args.layout}")
    lay = layout.read_layout(args.layout, sheet=args.sheet)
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

    # Declared MW vs MW computed from the SMILES: the cheapest way to catch
    # a SMILES that does not match the reagent it is labelled with.
    if {"mw", "calc_mw"} <= set(reagents.columns):
        delta = (reagents["mw"] - reagents["calc_mw"]).abs()
        # boron reagents are weighed as the acid but often tabulated otherwise,
        # so allow a little slack before complaining
        mismatched = reagents[delta > 1.0].assign(delta=delta)
        if not mismatched.empty:
            print("  warning: declared MW differs from the SMILES-derived MW:")
            for rec in mismatched.to_dict("records"):
                print(f"    - {rec['reagent_id']} {rec['name']}: "
                      f"sheet {rec['mw']:.2f} vs SMILES {rec['calc_mw']:.2f}")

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

    tmpl = lcms.write_template(reactions, args.template_dir / "TEMPLATE_peaks.csv")
    print(f"\nWritten to {args.outdir}: reagents.csv, plate_map_long.csv, wells.csv, "
          f"conditions.csv, reactions.csv, stoichiometry.csv")
    print(f"LC-MS peak template: {tmpl}")


if __name__ == "__main__":
    main()
