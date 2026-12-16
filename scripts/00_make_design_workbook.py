"""Step 0: write a plate workbook (long layout) and the master inventory.

Two files, with a clear division of labour:

  reagents_master.xlsx  what belongs to the SUBSTANCE — role, ID, name,
                        CAS, SMILES, stock concentration, solvent. One
                        entry per reagent, reused by every plate, so
                        "which structure is B05" is a single fact.

  <plate>.xlsx          what belongs to THIS PLATE — conditions, the
                        layout, and the volume of each stock dispensed.

    python scripts/00_make_design_workbook.py --from-existing
    python scripts/00_make_design_workbook.py --format 384 --plate-id P384-01 --randomize
"""

from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from d2b import layout as layout_mod  # noqa: E402
from d2b import plates  # noqa: E402

TITLE_FILL = PatternFill("solid", fgColor="DDEBF7")
HEADER_FILL = PatternFill("solid", fgColor="F2F2F2")
# The plate ID is the one value that must change on every new plate.
PLATE_ID_FILL = PatternFill("solid", fgColor="FFD966")
LEGEND_FILL = PatternFill("solid", fgColor="FFF7E6")
BOLD = Font(bold=True)
MUTED = Font(color="808080", italic=True)

# MW, formula and exact masses are derived from the SMILES by RDKit, so
# there is deliberately no MW column to get out of step with the structure.
MASTER_HEADERS = ["ID", "Name", "CAS", "SMILES", "M", "Solvent"]
MASTER_KEYS = ["reagent_id", "name", "cas", "smiles", "stock_conc", "solvent"]
PLATE_REAGENT_HEADERS = ["ID", "V (uL)"]

ROLE_TITLES = {
    "sugar": "Sugar",
    "amine": "Amine",
    "boron": "Boron",
    "catalyst": "Catalyst",
    "additive": "Additive",
}

DEFAULT_CONDITIONS = [
    ("Reaction volume", 100, "uL"),
    ("Make-up solvent", "H2O", ""),
    ("Temperature", 60, "C"),
    ("Time", 16, "h"),
    ("Atmosphere", "air", ""),
    ("Stirring", "600 rpm", ""),
    ("Seal", "adhesive film", ""),
    # Peak areas from different chromatographic methods are not
    # comparable, so the plate carries its method rather than anyone's memory.
    ("LC-MS method", "", ""),
    ("LC-MS column", "", ""),
    ("UV wavelength", 254, "nm"),
    ("Operator", "", ""),
    ("Date", "", ""),
]


def _write_conditions(ws, row: int, col: int = 1) -> int:
    ws.cell(row, col, "Conditions").font = BOLD
    ws.cell(row, col).fill = TITLE_FILL
    row += 1
    for i, label in enumerate(("Parameter", "Value", "Unit")):
        c = ws.cell(row, col + i, label)
        c.font = BOLD
        c.fill = HEADER_FILL
    row += 1
    for name, value, unit in DEFAULT_CONDITIONS:
        ws.cell(row, col, name)
        ws.cell(row, col + 1, value)
        ws.cell(row, col + 2, unit)
        row += 1
    return row + 1  # blank row: blocks must be separated


def _write_observation_legend(ws, row: int, col: int) -> None:
    """Spell out the accepted Obs codes next to the table that uses them.

    Generated from layout.FLAG_MEANINGS so the sheet and the parser can
    never drift apart.
    """
    c = ws.cell(row, col, "Obs codes")
    c.font = BOLD
    c.fill = LEGEND_FILL
    r = row + 1
    for code, meaning in layout_mod.FLAG_MEANINGS.items():
        ws.cell(r, col, code).font = BOLD
        ws.cell(r, col + 1, meaning.replace("_", " "))
        r += 1
    ws.cell(r, col, "combine with commas, e.g.  SP, C").font = MUTED
    ws.cell(r + 1, col, "leave blank if there is nothing to report").font = MUTED
    ws.cell(r + 2, col, "record them all at the same time point").font = MUTED
    _write_reaction_legend(ws, r + 4, col)


# What the Reaction column means. Shown beside the Layout so nobody takes
# R1 for a reaction number across the plate.
REACTION_LEGEND = [
    "ID of the reaction WITHIN the well, not across the plate",
    "one reaction per well (the usual case): R1 everywhere",
    "two reactions in one well: repeat the well on a new row with R2",
    "if the column is missing or blank, R1 is assumed",
    "Plate + Well is what tells wells apart",
]


def _write_reaction_legend(ws, row: int, col: int) -> None:
    c = ws.cell(row, col, "Reaction column")
    c.font = BOLD
    c.fill = LEGEND_FILL
    for i, line in enumerate(REACTION_LEGEND, start=1):
        ws.cell(row + i, col, line).font = MUTED


def _write_long_layout(ws, row: int, assignments: list[dict], roles: list[str]) -> int:
    """Long-format Layout: one row per well (or per reaction within a well)."""
    headers = (["Plate", "Well", "Reaction"]
               + [ROLE_TITLES.get(r, r.capitalize()) for r in roles]
               + ["Obs", "Note"])
    for i, h in enumerate(headers):
        c = ws.cell(row, 1 + i, h)
        c.font = BOLD
        c.fill = HEADER_FILL

    # Legend two columns clear of the table, so the header band that the
    # parser walks does not absorb it.
    _write_observation_legend(ws, row, len(headers) + 2)

    for r, rec in enumerate(assignments, start=row + 1):
        ws.cell(r, 1, rec["plate_id"]).fill = PLATE_ID_FILL
        ws.cell(r, 2, rec["well"]).alignment = Alignment(horizontal="center")
        ws.cell(r, 3, rec.get("reaction_id", "R1"))
        for i, role in enumerate(roles):
            ws.cell(r, 4 + i, rec["components"].get(role))
    return row + 1 + len(assignments) + 1


def _write_plate_reagents(ws, row: int, title: str, records: list[dict]) -> int:
    """Per-plate reagent block: IDs and dispensed volumes only."""
    ws.cell(row, 1, title).font = BOLD
    ws.cell(row, 1).fill = TITLE_FILL
    for i, header in enumerate(PLATE_REAGENT_HEADERS):
        c = ws.cell(row + 1, 1 + i, header)
        c.font = BOLD
        c.fill = HEADER_FILL
    for r, rec in enumerate(records, start=row + 2):
        ws.cell(r, 1, rec["reagent_id"])
        ws.cell(r, 2, rec.get("volume_ul"))
    return row + 2 + len(records) + 1


def _write_master(blocks: list[tuple[str, list[dict]]], out: Path) -> Path:
    wb = Workbook()
    ws = wb.active
    ws.title = "Reagents"
    ws.cell(1, 1, "Master reagent inventory — the chemistry of each substance.").font = BOLD
    ws.cell(2, 1, "SMILES is the source of truth: MW, formula, exact mass and the "
                  "expected product are all derived from it.").font = MUTED
    ws.cell(3, 1, "Volumes belong to a plate, not to a substance, so they live in "
                  "the plate workbook.").font = MUTED

    row = 5
    for title, records in blocks:
        ws.cell(row, 1, title).font = BOLD
        ws.cell(row, 1).fill = TITLE_FILL
        for i, header in enumerate(MASTER_HEADERS):
            c = ws.cell(row + 1, 1 + i, header)
            c.font = BOLD
            c.fill = HEADER_FILL
        for r, rec in enumerate(records, start=row + 2):
            for i, key in enumerate(MASTER_KEYS):
                ws.cell(r, 1 + i, rec.get(key))
        row = row + 2 + len(records) + 1

    for letter, width in {"A": 16, "B": 36, "C": 14, "D": 44, "E": 10, "F": 11}.items():
        ws.column_dimensions[letter].width = width
    out.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--from-existing", type=Path, nargs="?",
                    const=ROOT / "data/raw/P96_layout_1.xlsx",
                    help="take the reagents and the combinations from an existing workbook")
    ap.add_argument("--format", type=int, default=96, choices=sorted(plates.FORMATS))
    ap.add_argument("--plate-id", default="P002")
    ap.add_argument("--randomize", action="store_true",
                    help="scatter the combinations across the plate, so a positional "
                         "artefact can be told apart from a reagent effect")
    ap.add_argument("--seed", type=int, default=0, help="randomisation seed, for the record")
    ap.add_argument("--master", type=Path, default=ROOT / "data/raw/reagents_master.xlsx")
    ap.add_argument("--no-master", action="store_true",
                    help="do not rewrite the master inventory (it already exists)")
    ap.add_argument("--out", type=Path, default=ROOT / "data/raw/PLATE_TEMPLATE.xlsx")
    args = ap.parse_args()

    blocks: list[tuple[str, list[dict]]] = []
    amine_ids: list[str] = []
    boron_ids: list[str] = []
    plate_id = args.plate_id

    if args.from_existing:
        lay = layout_mod.read_layout(args.from_existing)
        nrows, ncols = plates.shape(lay.plate_format)
        for role in ("sugar", "amine", "boron"):
            sub = lay.reagents[lay.reagents["role"] == role]
            if not sub.empty:
                blocks.append((ROLE_TITLES[role], sub.to_dict("records")))
        wide = lay.plate_map.pivot_table(
            index="well", columns="role", values="reagent_id", aggfunc="first"
        )
        amine_ids = list(dict.fromkeys(wide["amine"]))
        boron_ids = list(dict.fromkeys(wide["boron"]))
    else:
        nrows, ncols = plates.shape(args.format)
        amine_ids = [f"AM{i + 1:02d}" for i in range(nrows)]
        boron_ids = [f"B{j + 1:02d}" for j in range(ncols)]
        blocks = [
            ("Sugar", [{"reagent_id": "S01", "stock_conc": "1 M", "solvent": "H2O"}]),
            ("Amine", [{"reagent_id": i, "stock_conc": "1 M", "solvent": "H2O"}
                       for i in amine_ids]),
            ("Boron", [{"reagent_id": i, "stock_conc": "1 M", "solvent": "EtOH"}
                       for i in boron_ids]),
        ]

    sugar_id = next(
        (recs[0]["reagent_id"] for title, recs in blocks if title == "Sugar" and recs), None
    )

    pairs = [(a, b) for a in amine_ids for b in boron_ids]
    wells = [plates.well_id(i, j) for i in range(nrows) for j in range(ncols)]
    if args.randomize:
        random.Random(args.seed).shuffle(pairs)

    assignments = []
    for well, (amine, boron) in zip(wells, pairs):
        components = {"amine": amine, "boron": boron}
        if sugar_id:
            components["sugar"] = sugar_id
        assignments.append(
            {"plate_id": plate_id, "well": well, "reaction_id": "R1",
             "components": components}
        )
    roles = (["sugar"] if sugar_id else []) + ["amine", "boron"]

    wb = Workbook()
    ws = wb.active
    ws.title = "Plate"

    row = _write_conditions(ws, 1)
    row = _write_long_layout(ws, row, assignments, roles)
    for title, records in blocks:
        slim = [{"reagent_id": r["reagent_id"], "volume_ul": r.get("volume_ul")}
                for r in records]
        row = _write_plate_reagents(ws, row, title, slim)

    for letter, width in {"A": 12, "B": 10, "C": 11, "D": 10, "E": 10, "F": 10,
                          "G": 10, "H": 26}.items():
        ws.column_dimensions[letter].width = width
    for letter in "IJKLMN":
        ws.column_dimensions[letter].width = 20

    args.out.parent.mkdir(parents=True, exist_ok=True)
    wb.save(args.out)

    print(f"Plate workbook written: {args.out}")
    print(f"  plate {plate_id}, {nrows * ncols} wells, long layout"
          + (f", randomised (seed {args.seed})" if args.randomize else ", crossed"))

    if args.no_master:
        print(f"Master inventory left untouched: {args.master}")
    else:
        print(f"Master inventory written: {_write_master(blocks, args.master)}")

    print("\nFill in: the 'V (uL)' column of each reagent block, the Conditions "
          "values,\nand the SMILES in the master inventory. Then:")
    print(f"  scripts/01_prepare.py --layout {args.out} --master {args.master}")


if __name__ == "__main__":
    main()
