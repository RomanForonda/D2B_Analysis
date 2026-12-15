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
