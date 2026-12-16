"""Plate geometry, independent of plate format.

Supports 6, 24, 48, 96, 384 and 1536-well plates. All row/column logic in
the project goes through this module, so moving from 96 to 384 wells
requires no changes to the analysis or plotting code.
"""

from __future__ import annotations

import re

# format -> (n_rows, n_columns)
FORMATS: dict[int, tuple[int, int]] = {
    6: (2, 3),
    24: (4, 6),
    48: (6, 8),
    96: (8, 12),
    384: (16, 24),
    1536: (32, 48),
}

_WELL_RE = re.compile(r"^\s*([A-Za-z]{1,2})\s*0*(\d{1,2})\s*$")


def row_label(row_idx: int) -> str:
    """0 -> 'A', 25 -> 'Z', 26 -> 'AA' (the 1536-well convention)."""
    if row_idx < 26:
        return chr(ord("A") + row_idx)
    return "A" + chr(ord("A") + row_idx - 26)


def row_index(label: str) -> int:
    label = label.strip().upper()
    if len(label) == 1:
        return ord(label) - ord("A")
    return 26 + (ord(label[1]) - ord("A"))


def well_id(row_idx: int, col_idx: int, pad: bool = False) -> str:
    """0-based indices -> 'A1'. With pad=True -> 'A01' (sorts correctly)."""
    col = col_idx + 1
    return f"{row_label(row_idx)}{col:02d}" if pad else f"{row_label(row_idx)}{col}"


def parse_well(well: str) -> tuple[int, int]:
    """'A1', 'a01', 'H12' -> (row_idx, col_idx), 0-based."""
    m = _WELL_RE.match(str(well))
    if not m:
        raise ValueError(f"Unrecognised well identifier: {well!r}")
    return row_index(m.group(1)), int(m.group(2)) - 1


def normalize_well(well: str, pad: bool = False) -> str:
    """Normalise any spelling ('a1', 'A01') to one canonical form."""
    r, c = parse_well(well)
    return well_id(r, c, pad=pad)


# ------------------------------------------------------------- plate ids


def plate_key(plate_id) -> str:
    """Canonical form of a plate id, for comparison only.

    'P001', 'P01' and 'P1' all give 'p1', so the same plate written three
    ways is one plate. Leading zeros carry no meaning here, and a run
    folder, a workbook name and a typed --plate-id rarely agree on them.

    Comparison only: the plate id STORED in the tables stays as the
    workbook spelled it, so the report says what the chemist wrote.
    """
    return re.sub(r"\d+", lambda m: str(int(m.group())), str(plate_id).strip().lower())


def same_plate(a, b) -> bool:
    """Do two plate ids name the same plate, zeros aside?"""
    return plate_key(a) == plate_key(b)


def name_matches_plate(name: str, plate_id) -> bool:
    """Does a file or folder name refer to this plate?

    The name is split on separators and each piece compared by key, so
    `layout_P001.xlsx` matches plate `P1` while `P96_layout_1.xlsx` does
    not match it -- a substring test would have said it did.
    """
    stem = str(name).rsplit(".", 1)[0]
    key = plate_key(plate_id)
    pieces = re.split(r"[_\s]+", stem)
    return any(plate_key(p) == key for p in [stem, *pieces])


def detect_format(wells) -> int:
    """Smallest known format that contains every given well."""
    max_r = max_c = -1
    for w in wells:
        r, c = parse_well(w)
        max_r, max_c = max(max_r, r), max(max_c, c)
    for fmt in sorted(FORMATS):
        nr, nc = FORMATS[fmt]
        if max_r < nr and max_c < nc:
            return fmt
    raise ValueError(f"No known format holds row {max_r + 1}, column {max_c + 1}")


def shape(fmt: int) -> tuple[int, int]:
    return FORMATS[fmt]


def all_wells(fmt: int, pad: bool = False) -> list[str]:
    nr, nc = FORMATS[fmt]
    return [well_id(r, c, pad=pad) for r in range(nr) for c in range(nc)]


def is_edge(well: str, fmt: int) -> bool:
    """True if the well sits on the perimeter (edge / evaporation effects)."""
    nr, nc = FORMATS[fmt]
    r, c = parse_well(well)
    return r in (0, nr - 1) or c in (0, nc - 1)


def quadrant(well: str, fmt: int) -> str:
    """Plate quadrant, useful for spotting dispensing bias."""
    nr, nc = FORMATS[fmt]
    r, c = parse_well(well)
    return ("T" if r < nr / 2 else "B") + ("L" if c < nc / 2 else "R")


def sort_by_well(df, col: str = "well"):
    """Order rows down the plate: A1..A12, B1..B12, not A1, A10, A11, A2.

    Well ids sort wrongly as text, which silently reorders every table
    that shows them, so sort on (row, column) instead.
    """
    if col not in getattr(df, "columns", []):
        return df
    key = df[col].map(lambda w: parse_well(w) if _WELL_RE.match(str(w)) else (99, 99))
    return df.assign(**{"_wk": key}).sort_values("_wk").drop(columns="_wk")
