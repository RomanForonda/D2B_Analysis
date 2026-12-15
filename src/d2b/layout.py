"""Lectura del Excel de diseno de placa -> tablas tidy.

El Excel contiene dos cosas distintas que aqui se separan:

  1. Bloques de reactivos (Sugar / Boronic / Amine) con ID, nombre, CAS,
     SMILES, concentracion, disolvente y MW.
  2. Una rejilla de placa: cabecera de columnas = ID de borónico,
     primera columna = ID de amina, y en cada celda el pocillo mas
     anotaciones de observacion ("A4, P" = pocillo A4, precipitado).

Salidas:
  reagents.csv       un reactivo por fila
  plate_map_long.csv un COMPONENTE por fila (plate, well, reaction, role, reagent)
  wells.csv          un pocillo por fila, con observaciones visuales

El formato largo de plate_map_long es deliberado: admite N componentes
por pocillo y varias reacciones por pocillo sin cambiar el esquema.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

from . import plates

# Titulo del bloque en el Excel -> rol canonico. La comparacion es por
# subcadena en minusculas, para tolerar erratas ("Bornic") y variantes.
ROLE_PATTERNS: list[tuple[str, str]] = [
    ("sugar", "sugar"),
    ("carbohydrate", "sugar"),
    ("aldehyde", "sugar"),
    ("bornic", "boron"),
    ("boronic", "boron"),
    ("borono", "boron"),
    ("amine", "amine"),
    ("catalyst", "catalyst"),
    ("additive", "additive"),
    ("solvent", "solvent_component"),
]

HEADER_ALIASES = {
    "id": "reagent_id",
    "name": "name",
    "cas": "cas",
    "smiles": "smiles",
    "m": "conc",
    "conc": "conc",
    "concentration": "conc",
    "solvent": "solvent",
    "mw": "mw",
    "structure": "_structure",
}

# Anotaciones de observacion dentro de la celda del pocillo.
FLAG_MEANINGS = {
    "P": "precipitate",
    "SP": "small_precipitate",
    "C": "colour_change",
    "G": "gel",
}

_WELL_IN_CELL = re.compile(r"^\s*([A-Za-z]{1,2}0*\d{1,2})\s*(?:,\s*(.*))?$")


@dataclass
class Layout:
    reagents: pd.DataFrame
    plate_map: pd.DataFrame
    wells: pd.DataFrame
    plate_format: int

    def save(self, outdir: str | Path) -> None:
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        self.reagents.to_csv(outdir / "reagents.csv", index=False)
        self.plate_map.to_csv(outdir / "plate_map_long.csv", index=False)
        self.wells.to_csv(outdir / "wells.csv", index=False)


def _role_for(title: str) -> str | None:
    t = str(title).lower()
    for pattern, role in ROLE_PATTERNS:
        if pattern in t:
            return role
    return None


def _cells(ws) -> dict[tuple[int, int], str]:
    out = {}
    for row in ws.iter_rows():
        for c in row:
            if c.value is not None and str(c.value).strip():
                out[(c.row, c.column)] = str(c.value).strip()
    return out


def _read_reagent_blocks(cells: dict[tuple[int, int], str]) -> pd.DataFrame:
    """Localiza los bloques por su titulo y lee la tabla que cuelga debajo."""
    blocks = []
    for (r, c), val in cells.items():
        role = _role_for(val)
        if role and cells.get((r + 1, c), "").lower() == "id":
            blocks.append((role, r + 1, c))

    frames = []
    for role, header_row, first_col in sorted(blocks, key=lambda b: b[2]):
        # Columnas del bloque: contiguas a la derecha mientras haya cabecera.
        colmap: dict[int, str] = {}
        col = first_col
        while (header_row, col) in cells:
            key = cells[(header_row, col)].strip().lower().rstrip(".")
            colmap[col] = HEADER_ALIASES.get(key, key)
            col += 1

        rows = []
        r = header_row + 1
        blanks = 0
        while blanks < 3:
            if (r, first_col) in cells:
                blanks = 0
                rec = {
                    name: cells.get((r, cc))
                    for cc, name in colmap.items()
                    if not name.startswith("_")
                }
                rows.append(rec)
            else:
                blanks += 1
            r += 1

        if rows:
            df = pd.DataFrame(rows)
            df.insert(0, "role", role)
            frames.append(df)

    if not frames:
        raise ValueError("No se encontro ningun bloque de reactivos en la hoja.")

    out = pd.concat(frames, ignore_index=True)
    out["mw"] = pd.to_numeric(out.get("mw"), errors="coerce")
    for col in ("name", "cas", "smiles", "conc", "solvent"):
        if col not in out:
            out[col] = None
    return out[["role", "reagent_id", "name", "cas", "smiles", "conc", "solvent", "mw"]]


def _read_grid(
    cells: dict[tuple[int, int], str], valid_ids: set[str]
) -> tuple[str, pd.DataFrame]:
    """Encuentra la rejilla de placa y devuelve (plate_id, tabla larga).

    Se identifica la cabecera como una fila con >=2 IDs de reactivo
    conocidos en celdas contiguas; la esquina superior izquierda es el
    identificador de la placa.
    """
    best = None
    for (r, c), val in cells.items():
        ids_right = []
        cc = c + 1
        while cells.get((r, cc)) in valid_ids:
            ids_right.append((cc, cells[(r, cc)]))
            cc += 1
        if len(ids_right) >= 2 and (best is None or len(ids_right) > len(best[2])):
            best = (r, c, ids_right, val)

    if best is None:
        raise ValueError("No se encontro la rejilla de la placa.")

    header_row, id_col, col_ids, plate_id = best

    records = []
    r = header_row + 1
    blanks = 0
    while blanks < 3:
        row_reagent = cells.get((r, id_col))
        if row_reagent in valid_ids:
            blanks = 0
            for cc, col_reagent in col_ids:
                raw = cells.get((r, cc))
                if not raw:
                    continue
                m = _WELL_IN_CELL.match(raw)
                if not m:
                    continue
                well = plates.normalize_well(m.group(1))
                flags = [f.strip().upper() for f in (m.group(2) or "").split(",") if f.strip()]
                records.append(
                    {
                        "plate_id": plate_id,
                        "well": well,
                        "row_reagent": row_reagent,
                        "col_reagent": col_reagent,
                        "flags": flags,
                    }
                )
        elif row_reagent is not None:
            blanks = 0
        else:
            blanks += 1
        r += 1

    return plate_id, pd.DataFrame(records)


def read_layout(path: str | Path, sheet: str | None = None) -> Layout:
    wb = load_workbook(path, data_only=True)
    ws = wb[sheet] if sheet else wb.worksheets[0]
    cells = _cells(ws)

    reagents = _read_reagent_blocks(cells)
    role_of = dict(zip(reagents["reagent_id"], reagents["role"]))
    plate_id, grid = _read_grid(cells, set(role_of))

    if grid.empty:
        raise ValueError("La rejilla se localizo pero no contiene pocillos legibles.")

    fmt = plates.detect_format(grid["well"])

    # Roles presentes en los ejes de la rejilla; el resto de reactivos con
    # una sola entrada se consideran constantes en toda la placa (el azucar).
    axis_roles = {role_of[r] for r in grid["row_reagent"]} | {
        role_of[r] for r in grid["col_reagent"]
    }
    constants = reagents[~reagents["role"].isin(axis_roles)]

    components = []
    for rec in grid.to_dict("records"):
        base = {
            "plate_id": rec["plate_id"],
            "well": rec["well"],
            "reaction_id": "R1",  # un pocillo puede albergar varias en el futuro
        }
        for reagent in (rec["row_reagent"], rec["col_reagent"]):
            components.append({**base, "role": role_of[reagent], "reagent_id": reagent})
        for const in constants.to_dict("records"):
            components.append(
                {**base, "role": const["role"], "reagent_id": const["reagent_id"]}
            )

    plate_map = pd.DataFrame(components)

    wells = grid[["plate_id", "well", "flags"]].copy()
    wells["plate_format"] = fmt
    for flag, meaning in FLAG_MEANINGS.items():
        wells[meaning] = wells["flags"].apply(lambda fl, f=flag: f in fl)
    wells["is_edge"] = wells["well"].apply(lambda w: plates.is_edge(w, fmt))
    wells["quadrant"] = wells["well"].apply(lambda w: plates.quadrant(w, fmt))
    wells["flags"] = wells["flags"].apply(lambda fl: ";".join(fl))

    return Layout(reagents=reagents, plate_map=plate_map, wells=wells, plate_format=fmt)
