"""Check reagent IDs stay consistent across every design workbook.

The failure this guards against: reusing an ID for a different compound on
a later plate. Nothing errors at the time, and months later two plates get
pooled and `B05` silently means two different boronic acids. Run this
whenever you add a plate.

    python scripts/check_inventory.py
    python scripts/check_inventory.py --dir data/raw --write-master
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from d2b import layout  # noqa: E402

RDLogger.DisableLog("rdApp.*")


def canonical(smiles: str | None) -> str | None:
    """Canonical SMILES, so two spellings of one structure compare equal."""
    if not smiles or pd.isna(smiles):
        return None
    m = Chem.MolFromSmiles(str(smiles))
    return Chem.MolToSmiles(m) if m is not None else None


def collect(paths: list[Path]) -> pd.DataFrame:
    frames = []
    for path in paths:
        # A file is either a plate workbook or a master inventory; the
        # latter has reagents but no layout, so fall back to read_master.
        try:
            lay = layout.read_layout(path)
            df = lay.reagents.copy()
            df["plate_id"] = str(lay.plate_map["plate_id"].iloc[0])
        except Exception:
            try:
                df = layout.read_master(path)
                df["plate_id"] = "(master)"
            except Exception as exc:
                print(f"  ! {path.name}: neither a plate nor an inventory ({exc})")
                continue
        df["source"] = path.name
        frames.append(df)
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True)
    out["canonical_smiles"] = out["smiles"].map(canonical)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", type=Path, default=ROOT / "data/raw")
    ap.add_argument("--write-master", action="store_true",
                    help="write data/processed/reagent_master.csv with the union")
    args = ap.parse_args()

    paths = sorted(p for p in args.dir.glob("*.xlsx") if not p.name.startswith("~$"))
    if not paths:
        print(f"No workbooks found in {args.dir}")
        return

    print(f"Scanning {len(paths)} workbook(s) in {args.dir}")
    inv = collect(paths)
    if inv.empty:
        print("Nothing readable.")
        return

    problems = 0

    bad = inv[inv["smiles"].notna() & inv["canonical_smiles"].isna()]
    if not bad.empty:
        problems += len(bad)
        print("\nInvalid SMILES (RDKit cannot parse these):")
        for rec in bad.to_dict("records"):
            print(f"  {rec['source']}  {rec['reagent_id']}  {rec['name']}  {rec['smiles']!r}")

    # One ID, several structures: the dangerous one.
    clash = (
        inv.dropna(subset=["canonical_smiles"])
        .groupby("reagent_id")["canonical_smiles"]
        .nunique()
    )
    for rid in clash[clash > 1].index:
        problems += 1
        print(f"\nID '{rid}' refers to more than one structure:")
        sub = inv[inv["reagent_id"] == rid].drop_duplicates("canonical_smiles")
        for rec in sub.to_dict("records"):
            print(f"  {rec['source']:<28} {rec['name']}  {rec['canonical_smiles']}")

    # One structure, several IDs: harmless but it splits the data.
    dupe = (
        inv.dropna(subset=["canonical_smiles"])
        .groupby("canonical_smiles")["reagent_id"]
        .nunique()
    )
    for smi in dupe[dupe > 1].index:
        ids = sorted(inv.loc[inv["canonical_smiles"] == smi, "reagent_id"].unique())
        name = inv.loc[inv["canonical_smiles"] == smi, "name"].iloc[0]
        print(f"\nNote: {name} appears under several IDs {ids} — results for it "
              f"will be split unless you unify them.")

    # Same ID, different stock concentration or solvent between plates.
    for col, label in (("stock_conc_M", "stock concentration"), ("solvent", "solvent")):
        if col not in inv:
            continue
        # Plate workbooks used with a master carry only IDs and volumes, so
        # their blank cells are absence of a statement, not a disagreement.
        stated = inv.dropna(subset=[col])
        varied = stated.groupby("reagent_id")[col].nunique()
        for rid in varied[varied > 1].index:
            sub = stated[stated["reagent_id"] == rid][["source", "plate_id", col]].drop_duplicates()
            print(f"\nNote: '{rid}' was used at more than one {label}:")
            for rec in sub.to_dict("records"):
                print(f"  {rec['plate_id']:<8} {rec['source']:<28} {rec[col]}")

    if args.write_master:
        master = (
            inv.dropna(subset=["canonical_smiles"])
            .sort_values(["role", "reagent_id"])
            .drop_duplicates(["reagent_id", "canonical_smiles"])
            [["role", "reagent_id", "name", "cas", "canonical_smiles", "source"]]
        )
        out = ROOT / "data/processed/reagent_master.csv"
        out.parent.mkdir(parents=True, exist_ok=True)
        master.to_csv(out, index=False)
        print(f"\nMaster inventory written: {out} ({len(master)} entries)")

    print(f"\n{len(inv)} reagent rows checked. "
          f"{'No ID conflicts found.' if problems == 0 else f'{problems} problem(s) above.'}")


if __name__ == "__main__":
    main()
