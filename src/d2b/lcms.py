"""Ingesta de picos de LC-MS y asignacion de especies.

ESQUEMA CANONICO (data/lcms/*.csv). Es lo unico que hay que producir
desde el software del equipo; todo lo de aguas abajo parte de aqui:

    plate_id, well, peak_id, rt_min, area_uv, wavelength_nm, mz_observed

  - reaction_id es opcional (por defecto R1): al meter varias reacciones
    por pocillo, basta con rellenarlo.
  - mz_observed es opcional: sin el, la asignacion cae a ventana de tR.
  - una fila por PICO, no por pocillo. Los dos diastereomeros son dos
    filas con la misma especie asignada.

Cuando tengas el export real del equipo, lo unico que hay que escribir es
una funcion que lo traduzca a estas columnas; `read_peaks` ya valida.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import plates

PEAK_COLUMNS = [
    "plate_id",
    "well",
    "reaction_id",
    "peak_id",
    "rt_min",
    "area_uv",
    "wavelength_nm",
    "mz_observed",
]

# Especies que se buscan en cada pocillo, en orden de prioridad de
# asignacion. La clave es la columna de masa esperada en reactions.csv.
SPECIES_MASSES = {
    "product": "mz_M+H",
    "product_-H2O": "mz_M+H_-H2O",
    "product_-2H2O": "mz_M+H_-2H2O",
    "product_Na": "mz_M+Na",
}


def write_template(reactions: pd.DataFrame, path: str | Path, peaks_per_well: int = 2) -> Path:
    """CSV vacio con una fila por pocillo y pico para rellenar a mano."""
    rows = []
    for rec in reactions.to_dict("records"):
        for i in range(peaks_per_well):
            rows.append(
                {
                    "plate_id": rec["plate_id"],
                    "well": rec["well"],
                    "reaction_id": rec.get("reaction_id", "R1"),
                    "peak_id": f"p{i + 1}",
                    "rt_min": "",
                    "area_uv": "",
                    "wavelength_nm": "",
                    "mz_observed": "",
                }
            )
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows, columns=PEAK_COLUMNS)
    df = df.sort_values(
        ["plate_id", "well", "peak_id"],
        key=lambda s: s.map(lambda v: plates.normalize_well(v, pad=True))
        if s.name == "well"
        else s,
    )
    df.to_csv(path, index=False)
    return path


def read_peaks(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    missing = {"plate_id", "well", "area_uv"} - set(df.columns)
    if missing:
        raise ValueError(f"Faltan columnas obligatorias en {path}: {sorted(missing)}")
    if "reaction_id" not in df:
        df["reaction_id"] = "R1"
    df["reaction_id"] = df["reaction_id"].fillna("R1")
    df["well"] = df["well"].map(plates.normalize_well)
    for col in ("rt_min", "area_uv", "mz_observed", "wavelength_nm"):
        if col in df:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df.dropna(subset=["area_uv"])


def assign_peaks(
    peaks: pd.DataFrame, reactions: pd.DataFrame, mz_tol: float = 0.4
) -> pd.DataFrame:
    """Asigna cada pico a una especie por masa y etiqueta los diastereomeros.

    Dos picos asignados a la misma especie en el mismo pocillo se
    etiquetan d1/d2 por orden de tiempo de retencion, que es justo el par
    de diastereomeros que genera esta reaccion.
    """
    keys = ["plate_id", "well", "reaction_id"]
    expected = reactions.set_index(keys)
    df = peaks.copy()

    species, delta = [], []
    for rec in df.to_dict("records"):
        key = tuple(rec[k] for k in keys)
        mz = rec.get("mz_observed")
        if key not in expected.index or mz is None or pd.isna(mz):
            species.append("unassigned")
            delta.append(np.nan)
            continue
        row = expected.loc[key]
        best, best_d = "unassigned", np.inf
        for name, col in SPECIES_MASSES.items():
            target = row.get(col)
            if target is None or pd.isna(target):
                continue
            d = abs(float(mz) - float(target))
            if d < best_d:
                best, best_d = name, d
        if best_d <= mz_tol:
            species.append(best)
            delta.append(best_d)
        else:
            species.append("unassigned")
            delta.append(np.nan)

    df["species"] = species
    df["mz_delta"] = delta

    df = df.sort_values(keys + ["rt_min"])
    df["diastereomer"] = (
        df.groupby(keys + ["species"]).cumcount().add(1).map(lambda i: f"d{i}")
    )
    df.loc[df["species"] == "unassigned", "diastereomer"] = ""
    return df


# ------------------------------------------------------------------ simulacion


def simulate_peaks(
    reactions: pd.DataFrame,
    reagents: pd.DataFrame,
    wells: pd.DataFrame | None = None,
    seed: int = 7,
) -> pd.DataFrame:
    """Genera un set de picos sintetico pero quimicamente plausible.

    Sirve para validar TODO el pipeline (normalizacion, QC, graficas,
    informe) antes de tener datos reales. Incorpora a proposito un
    gradiente de columna y un efecto borde, para comprobar que el modulo
    de QC los detecta.
    """
    rng = np.random.default_rng(seed)
    info = reagents.set_index("reagent_id")
    well_info = wells.set_index("well") if wells is not None else None

    rows = []
    for rec in reactions.to_dict("records"):
        if not rec.get("enumeration_ok", True):
            continue
        amine, boron = info.loc[rec["amine"]], info.loc[rec["boron"]]

        score = 0.45
        score += {"secondary": 0.25, "primary": 0.05, "azole_NH": -0.30}.get(
            amine.get("amine_class"), 0.0
        )
        if amine.get("aniline_like"):
            score -= 0.20
        score += {"aryl": 0.15, "heteroaryl": -0.20, "alkenyl": 0.05, "alkyl": -0.1}.get(
            boron.get("migrating_class"), 0.0
        )
        if boron.get("ortho_substituted"):
            score -= 0.12
        if boron.get("boron_type") == "ester":
            score -= 0.10
        score += 0.04 * float(boron.get("edg_count") or 0)
        score -= 0.03 * float(boron.get("ewg_count") or 0)

        r, c = plates.parse_well(rec["well"])
        score -= 0.010 * c  # gradiente de columna artificial (lo detecta el QC)
        if well_info is not None and rec["well"] in well_info.index:
            w = well_info.loc[rec["well"]]
            if w.get("is_edge"):
                score -= 0.05
            if w.get("precipitate"):
                score -= 0.25
            elif w.get("small_precipitate"):
                score -= 0.10

        conv = float(np.clip(score + rng.normal(0, 0.07), 0.0, 0.97))
        total = 1_000_000 * rng.uniform(0.85, 1.15)
        prod_area = total * conv
        dr = float(np.clip(rng.normal(2.2, 0.9), 1.0, 9.0))
        a1 = prod_area * dr / (1 + dr)
        a2 = prod_area / (1 + dr)
        rt = 3.0 + 2.5 * rng.random()

        base = {
            "plate_id": rec["plate_id"],
            "well": rec["well"],
            "reaction_id": rec["reaction_id"],
            "wavelength_nm": 254,
        }
        rows += [
            {**base, "peak_id": "p1", "rt_min": round(rt, 3), "area_uv": round(a1),
             "mz_observed": round(rec["mz_M+H"] + rng.normal(0, 0.05), 4)},
            {**base, "peak_id": "p2", "rt_min": round(rt + 0.35, 3), "area_uv": round(a2),
             "mz_observed": round(rec["mz_M+H"] + rng.normal(0, 0.05), 4)},
            # boronico residual: mismo cromoforo, sirve de referencia interna
            {**base, "peak_id": "p0", "rt_min": round(rt - 1.2, 3),
             "area_uv": round(total * (1 - conv)), "mz_observed": np.nan},
        ]
    return pd.DataFrame(rows, columns=PEAK_COLUMNS)
