"""Normalizacion, relacion diastereomerica, modelo aditivo y QC de placa."""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import plates

KEYS = ["plate_id", "well", "reaction_id"]

PRODUCT_SPECIES = ("product", "product_-H2O", "product_-2H2O", "product_Na")


def build_results(
    peaks: pd.DataFrame,
    reactions: pd.DataFrame,
    wells: pd.DataFrame | None = None,
    reagents: pd.DataFrame | None = None,
    product_species: tuple[str, ...] = ("product",),
) -> pd.DataFrame:
    """Una fila por reaccion: area de producto, %area UV, dr y metadatos.

    OJO con la interpretacion de %area UV en este screening: el azucar no
    es UV-activo, asi que el area total del cromatograma no representa el
    balance de materia. El %area es una medida RELATIVA fiable para
    comparar pocillos que comparten el mismo boronico (misma columna),
    y hay que tomarla con cautela al comparar boronicos distintos entre
    si, porque cambia el coeficiente de extincion. La columna
    `uv_comparable` marca los casos en que el cromoforo cambia al
    reaccionar (alquenil/alquinil-boronicos) y la comparacion es peor.
    """
    is_product = peaks["species"].isin(product_species)

    prod = (
        peaks[is_product]
        .groupby(KEYS)
        .agg(
            product_area=("area_uv", "sum"),
            n_product_peaks=("area_uv", "size"),
            rt_major=("rt_min", "first"),
        )
    )
    tot = peaks.groupby(KEYS).agg(
        total_area=("area_uv", "sum"), n_peaks=("area_uv", "size")
    )

    # dr: dos mayores picos de producto, mayor/menor
    dr = (
        peaks[is_product]
        .sort_values("area_uv", ascending=False)
        .groupby(KEYS)["area_uv"]
        .apply(lambda s: (s.iloc[0] / s.iloc[1]) if len(s) > 1 and s.iloc[1] > 0 else np.nan)
        .rename("dr")
    )

    res = reactions.set_index(KEYS).join([prod, tot, dr]).reset_index()
    res["product_area"] = res["product_area"].fillna(0.0)
    res["n_product_peaks"] = res["n_product_peaks"].fillna(0).astype(int)
    res["area_pct"] = 100 * res["product_area"] / res["total_area"].replace(0, np.nan)

    if wells is not None:
        res = res.merge(
            wells.drop(columns=["plate_format"], errors="ignore"),
            on=["plate_id", "well"],
            how="left",
        )

    res["row"] = res["well"].map(lambda w: plates.parse_well(w)[0])
    res["col"] = res["well"].map(lambda w: plates.parse_well(w)[1])
    res["row_label"] = res["row"].map(plates.row_label)

    if reagents is not None and "migrating_class" in reagents.columns:
        chromo = reagents.set_index("reagent_id")["migrating_class"].to_dict()
        res["uv_comparable"] = res["boron"].map(
            lambda b: chromo.get(b) in ("aryl", "heteroaryl")
        )
    return res


def median_polish(
    results: pd.DataFrame,
    value: str = "area_pct",
    row_factor: str = "amine",
    col_factor: str = "boron",
    n_iter: int = 20,
) -> pd.DataFrame:
    """Modelo aditivo robusto: valor ~ global + efecto(amina) + efecto(boronico).

    El residuo es lo interesante del screening: un pocillo alto solo
    porque su amina y su boronico son buenos por separado NO es un
    hallazgo. Un residuo grande y positivo si lo es: indica sinergia
    especifica de esa combinacion concreta.
    """
    mat = results.pivot_table(index=row_factor, columns=col_factor, values=value)
    resid = mat.to_numpy(dtype=float).copy()
    r_eff = np.zeros(resid.shape[0])
    c_eff = np.zeros(resid.shape[1])
    grand = 0.0

    for _ in range(n_iter):
        rm = np.nanmedian(resid, axis=1)
        resid -= rm[:, None]
        r_eff += rm
        delta = np.nanmedian(c_eff)
        c_eff -= delta
        grand += delta

        cm = np.nanmedian(resid, axis=0)
        resid -= cm[None, :]
        c_eff += cm
        delta = np.nanmedian(r_eff)
        r_eff -= delta
        grand += delta

    long = (
        pd.DataFrame(resid, index=mat.index, columns=mat.columns)
        .stack(future_stack=True)
        .rename("residual")
        .reset_index()
    )
    long["fitted"] = (
        grand
        + long[row_factor].map(dict(zip(mat.index, r_eff)))
        + long[col_factor].map(dict(zip(mat.columns, c_eff)))
    )
    long.attrs["grand"] = grand
    long.attrs["row_effects"] = pd.Series(r_eff, index=mat.index)
    long.attrs["col_effects"] = pd.Series(c_eff, index=mat.columns)
    return long


def add_residuals(results: pd.DataFrame, value: str = "area_pct", **kw) -> pd.DataFrame:
    mp = median_polish(results, value=value, **kw)
    row_f = kw.get("row_factor", "amine")
    col_f = kw.get("col_factor", "boron")
    out = results.merge(mp[[row_f, col_f, "residual", "fitted"]], on=[row_f, col_f], how="left")
    out.attrs.update(mp.attrs)
    return out


def robust_z(series: pd.Series) -> pd.Series:
    """z robusto (mediana / MAD). Sin controles en placa, es la referencia."""
    med = series.median()
    mad = (series - med).abs().median()
    scale = 1.4826 * mad
    if not scale or np.isnan(scale):
        scale = series.std(ddof=1) or 1.0
    return (series - med) / scale


def call_hits(results: pd.DataFrame, value: str = "area_pct", z_threshold: float = 2.0) -> pd.DataFrame:
    out = results.copy()
    out["z_robust"] = robust_z(out[value])
    if "residual" in out:
        out["z_residual"] = robust_z(out["residual"])
        out["synergy_hit"] = out["z_residual"] >= z_threshold
    out["hit"] = out["z_robust"] >= z_threshold
    return out


def plate_qc(results: pd.DataFrame, value: str = "area_pct") -> pd.DataFrame:
    """Chequeos de artefactos de placa. Sin controles, son los que hay."""
    checks = []
    v = results[value]

    def add(name, stat, note, flag):
        checks.append({"check": name, "value": stat, "note": note, "flag": flag})

    add("n_wells", len(results), "pocillos con resultado", False)
    add("n_missing_value", int(v.isna().sum()), f"sin {value} calculable", bool(v.isna().any()))
    add("median", float(v.median()), f"{value} mediana de placa", False)
    add(
        "robust_cv_pct",
        float(100 * 1.4826 * (v - v.median()).abs().median() / (v.median() or np.nan)),
        "dispersion robusta de la placa",
        False,
    )

    # gradientes sistematicos: correlacion del valor con indice de fila/columna
    for axis in ("row", "col"):
        sub = results[[axis, value]].dropna()
        r = sub[axis].corr(sub[value], method="spearman") if len(sub) > 2 else np.nan
        add(
            f"{axis}_gradient_rho",
            float(r),
            f"Spearman {value} vs {axis}; |rho|>0.3 sugiere deriva sistematica",
            bool(abs(r) > 0.3) if pd.notna(r) else False,
        )

    if "is_edge" in results:
        edge = results.loc[results["is_edge"], value].median()
        inner = results.loc[~results["is_edge"], value].median()
        add(
            "edge_minus_inner",
            float(edge - inner),
            "mediana borde - mediana interior (evaporacion)",
            bool(abs(edge - inner) > 0.2 * (inner or 1)),
        )

    for col, label in (("precipitate", "precipitado"), ("small_precipitate", "precipitado leve")):
        if col in results and results[col].any():
            with_p = results.loc[results[col], value].median()
            without = results.loc[~results[col], value].median()
            add(
                f"{col}_effect",
                float(with_p - without),
                f"mediana con {label} - sin el",
                bool(abs(with_p - without) > 0.2 * (without or 1)),
            )

    if "n_product_peaks" in results:
        add(
            "wells_without_product",
            int((results["n_product_peaks"] == 0).sum()),
            "pocillos sin pico asignado al producto",
            False,
        )
    return pd.DataFrame(checks)


def reagent_summary(
    results: pd.DataFrame, factor: str, value: str = "area_pct"
) -> pd.DataFrame:
    """Rendimiento marginal por reactivo: que amina/boronico funciona en general."""
    g = results.groupby(factor)
    out = g.agg(
        n=(value, "size"),
        median=(value, "median"),
        mean=(value, "mean"),
        iqr=(value, lambda s: s.quantile(0.75) - s.quantile(0.25)),
        best=(value, "max"),
        n_hits=("hit", "sum") if "hit" in results else (value, "size"),
    )
    if "dr" in results:
        out["median_dr"] = g["dr"].median()
    return out.sort_values("median", ascending=False).reset_index()


def descriptor_correlations(
    results: pd.DataFrame,
    reagents: pd.DataFrame,
    factor: str,
    value: str = "area_pct",
    descriptors: tuple[str, ...] = (
        "clogp", "tpsa", "hbd", "hba", "aromatic_rings",
        "rotatable_bonds", "calc_mw", "fraction_csp3", "ewg_count", "edg_count",
    ),
) -> pd.DataFrame:
    """Correlacion de Spearman entre descriptores del reactivo y rendimiento.

    Con 8 u 12 niveles esto es exploratorio: sugiere tendencias
    ("los boronicos electron-ricos van mejor"), no las demuestra.
    """
    merged = results.merge(
        reagents.add_prefix("rg_"), left_on=factor, right_on="rg_reagent_id", how="left"
    )
    rows = []
    for d in descriptors:
        col = f"rg_{d}"
        if col not in merged:
            continue
        sub = merged[[col, value]].apply(pd.to_numeric, errors="coerce").dropna()
        if sub[col].nunique() < 3:
            continue
        rows.append(
            {
                "factor": factor,
                "descriptor": d,
                "spearman_rho": float(sub[col].corr(sub[value], method="spearman")),
                "n": len(sub),
            }
        )
    return (
        pd.DataFrame(rows)
        .sort_values("spearman_rho", key=lambda s: s.abs(), ascending=False)
        .reset_index(drop=True)
    )
