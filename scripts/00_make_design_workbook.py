"""Step 0 (optional): write a design workbook in the format the parser expects.

Useful for two things: seeing exactly where the Conditions block and the
`V (uL)` columns go, and starting a new plate (including 384) from scratch.

    python scripts/00_make_design_workbook.py --from-existing   # mirror the current plate
    python scripts/00_make_design_workbook.py --format 384 --amines 16 --borons 24
"""

from __future__ import annotations

import argparse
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
BOLD = Font(bold=True)

REAGENT_HEADERS = ["ID", "Name", "CAS", "SMILES", "M", "Solvent", "V (uL)", "MW"]

DEFAULT_CONDITIONS = [
    ("Reaction volume", 100, "uL"),
    ("Make-up solvent", "H2O", ""),
    ("Temperature", 60, "C"),
    ("Time", 16, "h"),
    ("Atmosphere", "air", ""),
    ("Stirring", "600 rpm", ""),
    ("Seal", "adhesive film", ""),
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
    return row + 1


def _write_reagent_block(ws, row: int, col: int, title: str, records: list[dict]) -> None:
    ws.cell(row, col, title).font = BOLD
    ws.cell(row, col).fill = TITLE_FILL
    for i, header in enumerate(REAGENT_HEADERS):
        c = ws.cell(row + 1, col + i, header)
        c.font = BOLD
        c.fill = HEADER_FILL
    for r, rec in enumerate(records, start=row + 2):
        for i, key in enumerate(
            ["reagent_id", "name", "cas", "smiles", "stock_conc", "solvent", "volume_ul", "mw"]
        ):
            ws.cell(r, col + i, rec.get(key))


def _write_grid(ws, row: int, plate_id: str, row_ids: list[str], col_ids: list[str]) -> None:
    ws.cell(row, 1, plate_id).font = BOLD
    for j, cid in enumerate(col_ids):
        c = ws.cell(row, 2 + j, cid)
        c.font = BOLD
        c.fill = HEADER_FILL
    for i, rid in enumerate(row_ids):
        c = ws.cell(row + 1 + i, 1, rid)
        c.font = BOLD
        c.fill = HEADER_FILL
        for j in range(len(col_ids)):
            cell = ws.cell(row + 1 + i, 2 + j, plates.well_id(i, j))
            cell.alignment = Alignment(horizontal="center")
    legend_col = 2 + len(col_ids) + 1
    for k, text in enumerate(
        ["P = precipitate", "SP = small precipitate", "(leave the well ID alone;",
         " append observations after a comma, e.g. 'A4, P')"]
    ):
        ws.cell(row + 1 + k, legend_col, text)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--from-existing", type=Path, nargs="?",
                    const=ROOT / "data/raw/P96_layout_1.xlsx",
                    help="copy reagents and grid from an existing workbook")
    ap.add_argument("--format", type=int, default=96, choices=sorted(plates.FORMATS))
    ap.add_argument("--plate-id", default="P002")
    ap.add_argument("--out", type=Path, default=ROOT / "data/raw/DESIGN_TEMPLATE.xlsx")
    args = ap.parse_args()

    wb = Workbook()
    ws = wb.active
    ws.title = "Design"

    blocks: list[tuple[str, list[dict]]] = []
    row_ids: list[str] = []
    col_ids: list[str] = []
    plate_id = args.plate_id

    if args.from_existing:
        lay = layout_mod.read_layout(args.from_existing)
        plate_id = str(lay.plate_map["plate_id"].iloc[0])
        titles = {"sugar": "Sugar", "boron": "Boronic acid/Pinacolate", "amine": "Amine"}
        for role in ("sugar", "boron", "amine"):
            sub = lay.reagents[lay.reagents["role"] == role]
            if not sub.empty:
                blocks.append((titles[role], sub.to_dict("records")))
        nrows, ncols = plates.shape(lay.plate_format)
        grid = lay.plate_map.pivot_table(
            index="well", columns="role", values="reagent_id", aggfunc="first"
        )
        row_ids = [grid.loc[plates.well_id(i, 0), "amine"] for i in range(nrows)]
        col_ids = [grid.loc[plates.well_id(0, j), "boron"] for j in range(ncols)]
    else:
        nrows, ncols = plates.shape(args.format)
        blocks = [
            ("Sugar", [{"reagent_id": "S01", "stock_conc": "1 M", "solvent": "H2O"}]),
            ("Boronic acid/Pinacolate",
             [{"reagent_id": f"B{j + 1:02d}", "stock_conc": "1 M", "solvent": "EtOH"}
              for j in range(ncols)]),
            ("Amine",
             [{"reagent_id": f"AM{i + 1:02d}", "stock_conc": "1 M", "solvent": "H2O"}
              for i in range(nrows)]),
        ]
        row_ids = [f"AM{i + 1:02d}" for i in range(nrows)]
        col_ids = [f"B{j + 1:02d}" for j in range(ncols)]

    row = _write_conditions(ws, 1)
    grid_row = row
    _write_grid(ws, grid_row, plate_id, row_ids, col_ids)

    block_row = grid_row + len(row_ids) + 3
    col = 2
    for title, records in blocks:
        _write_reagent_block(ws, block_row, col, title, records)
        col += len(REAGENT_HEADERS) + 2

    ws.column_dimensions["A"].width = 18
    for letter in "BCDEFGHIJKLMNOPQRSTUVWXYZ":
        ws.column_dimensions[letter].width = 14

    args.out.parent.mkdir(parents=True, exist_ok=True)
    wb.save(args.out)
    print(f"Design workbook written: {args.out}")
    print("Fill in the 'V (uL)' column of each reagent block and the Conditions values.")


if __name__ == "__main__":
    main()
