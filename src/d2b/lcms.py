"""LC-MS peak ingestion and species assignment.

CANONICAL SCHEMA (data/lcms/*.csv). This is the only thing you have to
produce from the instrument software; everything downstream starts here:

    plate_id, well, reaction_id, peak_id, rt_min, area_uv, wavelength_nm, mz_observed

  - reaction_id is optional (defaults to R1): when you start running
    several reactions per well, just fill it in.
  - mz_observed is optional; without it, assignment falls back to an
    retention-time window.
  - One row per PEAK, not per well. The two diastereomers are two rows
    assigned to the same species.

When you have the real instrument export, the only code to write is a
function translating it into these columns; `read_peaks` already validates.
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

# Species searched for in each well, in assignment priority order. The
# value is the expected-mass column in reactions.csv.
SPECIES_MASSES = {
    "product": "mz_M+H",
    "product_-H2O": "mz_M+H_-H2O",
    "product_-2H2O": "mz_M+H_-2H2O",
    "product_Na": "mz_M+Na",
}


def write_template(reactions: pd.DataFrame, path: str | Path, peaks_per_well: int = 2) -> Path:
    """Empty CSV with one row per well and peak, ready to fill in by hand."""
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
        raise ValueError(f"Required columns missing from {path}: {sorted(missing)}")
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
    """Assign each peak to a species by mass and label the diastereomers.

    Two peaks assigned to the same species in the same well are labelled
    d1/d2 by retention time, which is exactly the diastereomer pair this
    reaction produces.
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
    df["diastereomer"] = df.groupby(keys + ["species"]).cumcount().add(1).map(lambda i: f"d{i}")
    df.loc[df["species"] == "unassigned", "diastereomer"] = ""
    return df


# ------------------------------------------------------------------ simulation


def simulate_peaks(
    reactions: pd.DataFrame,
    reagents: pd.DataFrame,
    wells: pd.DataFrame | None = None,
    seed: int = 7,
) -> pd.DataFrame:
    """Generate a synthetic but chemically plausible peak set.

    Used to exercise the WHOLE pipeline (normalisation, QC, figures,
    report) before real data exists. It deliberately bakes in a column
    gradient and an edge effect, so the QC module can be seen catching them.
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

        _, c = plates.parse_well(rec["well"])
        score -= 0.010 * c  # artificial column gradient (QC should catch it)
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
        rt = 3.0 + 2.5 * rng.random()

        base = {
            "plate_id": rec["plate_id"],
            "well": rec["well"],
            "reaction_id": rec["reaction_id"],
            "wavelength_nm": 254,
        }
        rows += [
            {**base, "peak_id": "p1", "rt_min": round(rt, 3),
             "area_uv": round(prod_area * dr / (1 + dr)),
             "mz_observed": round(rec["mz_M+H"] + rng.normal(0, 0.05), 4)},
            {**base, "peak_id": "p2", "rt_min": round(rt + 0.35, 3),
             "area_uv": round(prod_area / (1 + dr)),
             "mz_observed": round(rec["mz_M+H"] + rng.normal(0, 0.05), 4)},
            # residual boron reagent: same chromophore, an internal reference
            {**base, "peak_id": "p0", "rt_min": round(rt - 1.2, 3),
             "area_uv": round(total * (1 - conv)), "mz_observed": np.nan},
        ]
    return pd.DataFrame(rows, columns=PEAK_COLUMNS)
