"""Read the plate-design workbook into tidy tables.

The workbook holds three separate things, which this module pulls apart:

  1. Reagent blocks (Sugar / Boron / Amine), each with ID, name, CAS,
     SMILES, stock concentration, solvent, MW and — once you add it — the
     stock volume dispensed per well.
  2. A plate grid: column headers are boron-reagent IDs, the first column
     holds amine IDs, and each cell carries the well plus any visual
     observation ("A4, P" = well A4, precipitate).
  3. An optional Conditions block: free key/value pairs describing how the
     reaction was run (total volume, temperature, time, ...).

Outputs:
  reagents.csv       one reagent per row
  plate_map_long.csv one COMPONENT per row (plate, well, reaction, role, reagent)
  wells.csv          one well per row, with visual observations
  conditions.csv     one reaction parameter per row

plate_map_long is deliberately long rather than a matrix: it holds N
components per well and several reactions per well with no schema change.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

from . import plates

# Block title in the workbook -> canonical role. Matching is by lowercase
# substring, so typos ("Bornic") and variants still resolve.
ROLE_PATTERNS: list[tuple[str, str]] = [
    ("sugar", "sugar"),
    ("carbohydrate", "sugar"),
    ("aldehyde", "sugar"),
    ("bornic", "boron"),
    ("boronic", "boron"),
    ("borono", "boron"),
    # plain "Boron" as a column header: note that matching is substring, so
    # "boronic" does NOT match a header that just says "Boron"
    ("boron", "boron"),
    ("amine", "amine"),
    ("catalyst", "catalyst"),
    ("additive", "additive"),
]

HEADER_ALIASES = {
    "id": "reagent_id",
    "name": "name",
    "cas": "cas",
    "smiles": "smiles",
    "m": "stock_conc",
    "conc": "stock_conc",
    "concentration": "stock_conc",
    "stock": "stock_conc",
    "stock conc": "stock_conc",
    "solvent": "solvent",
    "mw": "mw",
    "structure": "_structure",
    # volume of stock dispensed per well
    "v": "volume_ul",
    "v (ul)": "volume_ul",
    "v (µl)": "volume_ul",
    "vol": "volume_ul",
    "volume": "volume_ul",
    "volume (ul)": "volume_ul",
    "equiv": "equiv_nominal",
    "eq": "equiv_nominal",
}

# Conditions block: free-text key -> canonical key.
CONDITION_ALIASES = {
    "reaction volume": "total_volume_ul",
    "total volume": "total_volume_ul",
    "well volume": "total_volume_ul",
    "volume": "total_volume_ul",
    "makeup solvent": "makeup_solvent",
    "make-up solvent": "makeup_solvent",
    "diluent": "makeup_solvent",
    "temperature": "temperature_c",
    "temp": "temperature_c",
    "time": "time_h",
    "reaction time": "time_h",
    "atmosphere": "atmosphere",
    "stirring": "stirring",
    "shaking": "stirring",
    "agitation": "stirring",
    "seal": "seal",
    "lc-ms method": "lcms_method",
    "lcms method": "lcms_method",
    "lc-ms column": "lcms_column",
    "lcms column": "lcms_column",
    "uv wavelength": "uv_wavelength_nm",
    "wavelength": "uv_wavelength_nm",
    "operator": "operator",
    "date": "date",
    "notes": "notes",
}

ROLES = {role for _, role in ROLE_PATTERNS}

# Headers of a long-format Layout sheet. Role columns (Sugar, Amine, ...)
# are recognised separately, through ROLE_PATTERNS.
LONG_HEADER_ALIASES = {
    "well": "well",
    "wells": "well",
    "position": "well",
    "plate": "plate_id",
    "plate id": "plate_id",
    "plate_id": "plate_id",
    "reaction": "reaction_id",
    "reaction id": "reaction_id",
    "reaction_id": "reaction_id",
    "rxn": "reaction_id",
    "obs": "flags",
    "observation": "flags",
    "observations": "flags",
    "flags": "flags",
    "note": "note",
    "notes": "note",
    "comment": "note",
    "comments": "note",
}

_LONG_META = {"well", "plate_id", "reaction_id", "flags", "note"}

CONDITION_TITLES = ("condition", "reaction setup", "parameters", "protocol")
_HEADER_WORDS = {"parameter", "key", "condition", "setting", "item"}

# Observation annotations inside a well cell.
FLAG_MEANINGS = {
    "P": "precipitate",
    "SP": "small_precipitate",
    "C": "colour_change",
    "G": "gel",
}

_WELL_IN_CELL = re.compile(r"^\s*([A-Za-z]{1,2}0*\d{1,2})\s*(?:,\s*(.*))?$")
_NUMBER = re.compile(r"-?\d+(?:[.,]\d+)?")

# Concentration units -> factor to molar.
_CONC_UNITS = {"m": 1.0, "mm": 1e-3, "um": 1e-6, "µm": 1e-6, "nm": 1e-9}
# Volume units -> factor to microlitres.
_VOL_UNITS = {"ul": 1.0, "µl": 1.0, "ml": 1e3, "l": 1e6}


def _number(value) -> float | None:
    """First number in a cell, or None for blanks, NaN and plain text."""
    if value is None:
        return None
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return None if pd.isna(value) else float(value)
    m = _NUMBER.search(str(value))
    return float(m.group().replace(",", ".")) if m else None


def parse_concentration(value) -> float | None:
    """'1 M', '100 mM', 0.5 -> concentration in mol/L."""
    n = _number(value)
    if n is None:
        return None
    m = _NUMBER.search(str(value))
    unit = str(value).lower().replace(m.group(), "", 1).strip() if m else ""
    unit = unit.split()[0] if unit else "m"
    return n * _CONC_UNITS.get(unit, 1.0)


def parse_volume(value, unit_hint: str | None = None) -> float | None:
    """'50 uL', '0.1 mL', 50 -> volume in microlitres."""
    n = _number(value)
    if n is None:
        return None
    text = f"{value} {unit_hint or ''}".lower()
    for unit, factor in sorted(_VOL_UNITS.items(), key=lambda kv: -len(kv[0])):
        if re.search(rf"\b{re.escape(unit)}\b", text):
            return n * factor
    return n  # assume microlitres


@dataclass
class Layout:
    reagents: pd.DataFrame
    plate_map: pd.DataFrame
    wells: pd.DataFrame
    plate_format: int
    conditions: dict = field(default_factory=dict)

    def save(self, outdir: str | Path) -> None:
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        self.reagents.to_csv(outdir / "reagents.csv", index=False)
        self.plate_map.to_csv(outdir / "plate_map_long.csv", index=False)
        self.wells.to_csv(outdir / "wells.csv", index=False)
        pd.DataFrame(
            [{"parameter": k, "value": v} for k, v in self.conditions.items()]
        ).to_csv(outdir / "conditions.csv", index=False)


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
    """Find each block by its title and read the table hanging below it."""
    blocks = []
    for (r, c), val in cells.items():
        role = _role_for(val)
        if role and cells.get((r + 1, c), "").lower() == "id":
            blocks.append((role, r + 1, c))

    frames = []
    for role, header_row, first_col in sorted(blocks, key=lambda b: b[2]):
        # Block columns run right from the title while headers keep appearing.
        colmap: dict[int, str] = {}
        col = first_col
        while (header_row, col) in cells:
            key = cells[(header_row, col)].strip().lower().rstrip(".")
            colmap[col] = HEADER_ALIASES.get(key, key)
            col += 1

        # A block ends at the first blank row in its ID column. That lets
        # blocks sit stacked one under another, separated by a single blank
        # row, so keep every block contiguous: no blank rows inside one.
        rows = []
        r = header_row + 1
        while (r, first_col) in cells:
            rows.append(
                {
                    name: cells.get((r, cc))
                    for cc, name in colmap.items()
                    if not name.startswith("_")
                }
            )
            r += 1

        if rows:
            df = pd.DataFrame(rows)
            df.insert(0, "role", role)
            frames.append(df)

    if not frames:
        raise ValueError("No reagent block found in the sheet.")

    out = pd.concat(frames, ignore_index=True)
    for col in ("name", "cas", "smiles", "stock_conc", "solvent", "volume_ul",
                "equiv_nominal", "mw"):
        if col not in out:
            out[col] = None

    out["mw"] = pd.to_numeric(out["mw"], errors="coerce")
    out["stock_conc_M"] = out["stock_conc"].map(parse_concentration)
    out["volume_ul"] = out["volume_ul"].map(parse_volume)
    out["equiv_nominal"] = pd.to_numeric(out["equiv_nominal"], errors="coerce")

    cols = ["role", "reagent_id", "name", "cas", "smiles", "stock_conc",
            "stock_conc_M", "solvent", "volume_ul", "equiv_nominal", "mw"]
    return out[cols]


def _read_conditions(cells: dict[tuple[int, int], str]) -> dict:
    """Read the optional Conditions block: key / value / optional unit."""
    title = None
    for (r, c), val in cells.items():
        low = val.lower()
        if any(t in low for t in CONDITION_TITLES) and _role_for(val) is None:
            # Must have something below it to be a block rather than a note.
            if (r + 1, c) in cells:
                title = (r, c)
                break
    if title is None:
        return {}

    r0, c0 = title
    start = r0 + 1
    if cells.get((start, c0), "").lower() in _HEADER_WORDS:
        start += 1

    # The block ends at the first blank row: anything below it (typically
    # the plate grid) must not be swallowed as a condition. So keep the
    # Conditions block contiguous, with no blank rows inside it.
    raw: dict[str, str] = {}
    r = start
    while (key := cells.get((r, c0))):
        value = cells.get((r, c0 + 1))
        unit = cells.get((r, c0 + 2))
        if value is not None:
            raw[key] = f"{value} {unit}".strip() if unit else value
        r += 1

    out: dict = {}
    for key, value in raw.items():
        canon = CONDITION_ALIASES.get(key.strip().lower(), key.strip().lower().replace(" ", "_"))
        out[canon] = value

    if "total_volume_ul" in out:
        out["total_volume_ul"] = parse_volume(out["total_volume_ul"])
    if "makeup_volume_ul" in out:
        out["makeup_volume_ul"] = parse_volume(out["makeup_volume_ul"])
    # Numeric conditions: strip the unit so the report does not print it twice
    for key in ("temperature_c", "time_h", "uv_wavelength_nm"):
        if key in out:
            out[key] = _number(out[key])
    return out


def _read_long_layout(
    cells: dict[tuple[int, int], str], role_of: dict[str, str]
) -> tuple[str | None, pd.DataFrame] | None:
    """Read a long-format Layout table: one row per well (or per reaction).

    Expected headers, in any order and any position:

        Plate | Well | Reaction | Sugar | Amine | Boron | Obs | Note

    Only `Well` plus at least one role column are required. This format,
    unlike the grid, can express a randomised layout, several reactions in
    one well, and any number of factors — so it is what to use beyond a
    fully crossed two-factor plate.

    Returns None when no such table is present, so the caller can fall
    back to the grid.
    """
    header = None
    for (r, c), val in cells.items():
        if LONG_HEADER_ALIASES.get(val.strip().lower()) != "well":
            continue
        # Collect the contiguous header band around this cell.
        colmap: dict[int, str] = {}
        cc = c
        while (r, cc - 1) in cells:  # walk left to the start of the band
            cc -= 1
        while (r, cc) in cells:
            raw = cells[(r, cc)].strip()
            key = LONG_HEADER_ALIASES.get(raw.lower()) or (
                _role_for(raw) if _role_for(raw) else None
            )
            if key:
                colmap[cc] = key
            cc += 1
        roles = {v for v in colmap.values() if v in ROLES}
        if "well" in colmap.values() and roles:
            header = (r, colmap)
            break

    if header is None:
        return None

    header_row, colmap = header
    well_col = next(c for c, k in colmap.items() if k == "well")
    role_cols = {c: k for c, k in colmap.items() if k not in _LONG_META}

    records = []
    r = header_row + 1
    while (r, well_col) in cells:
        rec: dict = {"flags": [], "note": None}
        for c, key in colmap.items():
            value = cells.get((r, c))
            if value is None:
                continue
            if key == "well":
                rec["well"] = plates.normalize_well(value)
            elif key == "plate_id":
                rec["plate_id"] = value
            elif key == "reaction_id":
                rec["reaction_id"] = value
            elif key == "flags":
                rec["flags"] = [f.strip().upper() for f in str(value).split(",") if f.strip()]
            elif key == "note":
                rec["note"] = value
        rec["components"] = {
            colmap[c]: cells[(r, c)] for c in role_cols if (r, c) in cells
        }
        unknown = [v for v in rec["components"].values() if v not in role_of]
        if unknown:
            raise ValueError(
                f"Layout row {r} references unknown reagent ID(s) {unknown}. "
                "Add them to the reagent block or the master inventory."
            )
        records.append(rec)
        r += 1

    if not records:
        return None

    plate_ids = {rec.get("plate_id") for rec in records if rec.get("plate_id")}
    plate_id = plate_ids.pop() if len(plate_ids) == 1 else None
    return plate_id, pd.DataFrame(records)


def _read_grid(
    cells: dict[tuple[int, int], str], valid_ids: set[str]
) -> tuple[str, pd.DataFrame]:
    """Locate the plate grid and return (plate_id, long table).

    The header is the row holding >=2 known reagent IDs in adjacent cells;
    the top-left corner cell is the plate identifier.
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
        raise ValueError("Plate grid not found.")

    header_row, id_col, col_ids, plate_id = best

    records = []
    r = header_row + 1
    blanks = 0
    while blanks < 3:
        row_reagent = cells.get((r, id_col))
        if row_reagent in valid_ids:
            blanks = 0
            found_here = 0
            for cc, col_reagent in col_ids:
                raw = cells.get((r, cc))
                if not raw:
                    continue
                m = _WELL_IN_CELL.match(raw)
                if not m:
                    continue
                found_here += 1
                flags = [f.strip().upper() for f in (m.group(2) or "").split(",") if f.strip()]
                records.append(
                    {
                        "plate_id": plate_id,
                        "well": plates.normalize_well(m.group(1)),
                        "row_reagent": row_reagent,
                        "col_reagent": col_reagent,
                        "flags": flags,
                    }
                )
            # A row carrying a known reagent ID but no wells means the grid
            # is over and we have walked into a reagent table below it.
            if found_here == 0 and records:
                break
        elif row_reagent is not None:
            blanks = 0
        else:
            blanks += 1
        r += 1

    return plate_id, pd.DataFrame(records)


def read_master(path: str | Path) -> pd.DataFrame:
    """Read a master reagent inventory (workbook of reagent blocks, or CSV).

    The master holds what belongs to the SUBSTANCE — role, ID, name, CAS,
    SMILES, stock concentration, solvent. Volumes belong to a plate, not
    to a substance, so they stay in the plate workbook.
    """
    path = Path(path)
    if path.suffix.lower() == ".csv":
        df = pd.read_csv(path)
        rename = {c: HEADER_ALIASES.get(c.strip().lower(), c) for c in df.columns}
        df = df.rename(columns=rename)
        if "stock_conc" in df:
            df["stock_conc_M"] = df["stock_conc"].map(parse_concentration)
        return df

    wb = load_workbook(path, data_only=True)
    frames = []
    for ws in wb.worksheets:
        try:
            frames.append(_read_reagent_blocks(_cells(ws)))
        except ValueError:
            continue
    if not frames:
        raise ValueError(f"No reagent block found in the master inventory {path}")
    return pd.concat(frames, ignore_index=True).drop_duplicates("reagent_id")


def _merge_with_master(plate: pd.DataFrame, master: pd.DataFrame | None) -> pd.DataFrame:
    """Plate rows win over the master, cell by cell.

    So a plate workbook may list nothing but an ID and a volume, and still
    end up with full chemistry; and it may override the stock
    concentration or solvent for one plate without touching the master.
    """
    if master is None or master.empty:
        return plate
    if plate.empty:
        return master.copy()

    merged = master.set_index("reagent_id").combine_first(
        plate.set_index("reagent_id")
    )
    # combine_first prefers the caller, so re-apply the plate's own values
    overrides = plate.set_index("reagent_id")
    for col in overrides.columns:
        if col not in merged:
            merged[col] = overrides[col]
        else:
            merged[col] = overrides[col].combine_first(merged[col])
    merged = merged.reset_index()

    # Keep only reagents this plate actually declares, when it declares any.
    used = set(plate["reagent_id"])
    return merged[merged["reagent_id"].isin(used)].reset_index(drop=True)


def read_layout(
    path: str | Path, sheet: str | None = None, master: str | Path | None = None
) -> Layout:
    """Read a plate workbook. Long-format Layout wins over a grid if both exist."""
    wb = load_workbook(path, data_only=True)
    sheets = [wb[sheet]] if sheet else list(wb.worksheets)

    all_cells: list[dict] = []
    conditions: dict = {}
    for ws in sheets:
        sheet_cells = _cells(ws)
        all_cells.append(sheet_cells)
        conditions = {**_read_conditions(sheet_cells), **conditions}

    master_df = read_master(master) if master else None

    plate_reagents = pd.DataFrame()
    for sheet_cells in all_cells:
        try:
            plate_reagents = _read_reagent_blocks(sheet_cells)
            break
        except ValueError:
            continue

    reagents = _merge_with_master(plate_reagents, master_df)
    if reagents.empty:
        raise ValueError(
            f"No reagents found for {path}: the workbook has no reagent block "
            "and no master inventory was supplied."
        )
    role_of = dict(zip(reagents["reagent_id"], reagents["role"]))

    # 1) long-format Layout, 2) grid
    records: list[dict] = []
    plate_id = None
    for sheet_cells in all_cells:
        found = _read_long_layout(sheet_cells, role_of)
        if found:
            plate_id, long_df = found
            records = long_df.to_dict("records")
            break

    if not records:
        for sheet_cells in all_cells:
            try:
                plate_id, grid = _read_grid(sheet_cells, set(role_of))
            except ValueError:
                continue
            if grid.empty:
                continue
            # The grid names two roles; any role not on an axis is taken to
            # be constant across the plate (here, the sugar).
            axis_roles = {role_of[r] for r in grid["row_reagent"]} | {
                role_of[r] for r in grid["col_reagent"]
            }
            constants = reagents[~reagents["role"].isin(axis_roles)]
            for rec in grid.to_dict("records"):
                components = {
                    role_of[rec["row_reagent"]]: rec["row_reagent"],
                    role_of[rec["col_reagent"]]: rec["col_reagent"],
                }
                for const in constants.to_dict("records"):
                    components[const["role"]] = const["reagent_id"]
                records.append(
                    {
                        "plate_id": rec["plate_id"],
                        "well": rec["well"],
                        "flags": rec["flags"],
                        "note": None,
                        "components": components,
                    }
                )
            break

    if not records:
        raise ValueError(
            f"No layout found in {path}: expected either a long-format Layout "
            "table (Well + role columns) or a plate grid."
        )

    plate_id = plate_id or next(
        (r["plate_id"] for r in records if r.get("plate_id")), "P001"
    )
    fmt = plates.detect_format(r["well"] for r in records)

    components = []
    well_rows = {}
    for rec in records:
        pid = rec.get("plate_id") or plate_id
        rxn = rec.get("reaction_id") or "R1"
        for role, reagent_id in rec["components"].items():
            components.append(
                {
                    "plate_id": pid,
                    "well": rec["well"],
                    "reaction_id": rxn,
                    "role": role,
                    "reagent_id": reagent_id,
                }
            )
        # observations are per WELL, so several reactions in one well share them
        key = (pid, rec["well"])
        prev = well_rows.get(key, {"flags": [], "note": None})
        well_rows[key] = {
            "flags": sorted(set(prev["flags"]) | set(rec.get("flags") or [])),
            "note": rec.get("note") or prev["note"],
        }

    plate_map = pd.DataFrame(components)

    wells = pd.DataFrame(
        [
            {"plate_id": pid, "well": well, "flags": v["flags"], "note": v["note"]}
            for (pid, well), v in well_rows.items()
        ]
    )
    wells["plate_format"] = fmt
    for flag, meaning in FLAG_MEANINGS.items():
        wells[meaning] = wells["flags"].apply(lambda fl, f=flag: f in fl)
    wells["is_edge"] = wells["well"].apply(lambda w: plates.is_edge(w, fmt))
    wells["quadrant"] = wells["well"].apply(lambda w: plates.quadrant(w, fmt))
    wells["flags"] = wells["flags"].apply(lambda fl: ";".join(fl))

    return Layout(
        reagents=reagents,
        plate_map=plate_map,
        wells=wells,
        plate_format=fmt,
        conditions=conditions,
    )
