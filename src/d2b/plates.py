"""Geometria de placas, independiente del formato.

Soporta 6, 24, 48, 96, 384 y 1536 pocillos. Toda la logica de
fila/columna del resto del proyecto pasa por aqui, de modo que
cambiar de 96 a 384 no requiere tocar analisis ni graficas.
"""

from __future__ import annotations

import re

# formato -> (n_filas, n_columnas)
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
    """0 -> 'A', 25 -> 'Z', 26 -> 'AA' (convencion de placas de 1536)."""
    if row_idx < 26:
        return chr(ord("A") + row_idx)
    return "A" + chr(ord("A") + row_idx - 26)


def row_index(label: str) -> int:
    label = label.strip().upper()
    if len(label) == 1:
        return ord(label) - ord("A")
    return 26 + (ord(label[1]) - ord("A"))


def well_id(row_idx: int, col_idx: int, pad: bool = False) -> str:
    """Indices 0-based -> 'A1'. Con pad=True -> 'A01' (util para ordenar)."""
    col = col_idx + 1
    return f"{row_label(row_idx)}{col:02d}" if pad else f"{row_label(row_idx)}{col}"


def parse_well(well: str) -> tuple[int, int]:
    """'A1', 'a01', 'H12' -> (row_idx, col_idx) 0-based."""
    m = _WELL_RE.match(str(well))
    if not m:
        raise ValueError(f"Identificador de pocillo no reconocido: {well!r}")
    return row_index(m.group(1)), int(m.group(2)) - 1


def normalize_well(well: str, pad: bool = False) -> str:
    """Normaliza cualquier variante ('a1', 'A01') a una forma canonica."""
    r, c = parse_well(well)
    return well_id(r, c, pad=pad)


def detect_format(wells) -> int:
    """Deduce el formato mas pequeno que contiene todos los pocillos dados."""
    max_r = max_c = -1
    for w in wells:
        r, c = parse_well(w)
        max_r, max_c = max(max_r, r), max(max_c, c)
    for fmt in sorted(FORMATS):
        nr, nc = FORMATS[fmt]
        if max_r < nr and max_c < nc:
            return fmt
    raise ValueError(f"Ningun formato conocido admite fila {max_r + 1}, columna {max_c + 1}")


def shape(fmt: int) -> tuple[int, int]:
    return FORMATS[fmt]


def all_wells(fmt: int, pad: bool = False) -> list[str]:
    nr, nc = FORMATS[fmt]
    return [well_id(r, c, pad=pad) for r in range(nr) for c in range(nc)]


def is_edge(well: str, fmt: int) -> bool:
    """True si el pocillo esta en el perimetro (efecto borde / evaporacion)."""
    nr, nc = FORMATS[fmt]
    r, c = parse_well(well)
    return r in (0, nr - 1) or c in (0, nc - 1)


def quadrant(well: str, fmt: int) -> str:
    """Cuadrante del pocillo; util para detectar sesgos de pipeteo."""
    nr, nc = FORMATS[fmt]
    r, c = parse_well(well)
    return ("T" if r < nr / 2 else "B") + ("L" if c < nc / 2 else "R")
