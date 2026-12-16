"""Normalisation, diastereomeric ratio, additive model and plate QC."""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import plates

KEYS = ["plate_id", "well", "reaction_id"]

PRODUCT_SPECIES = ("product", "product_-H2O", "product_-2H2O", "product_Na")

# Two product peaks further apart than this are not a diastereomer pair.
# On a 5-minute gradient diastereomers elute close together; the same mass
# minutes away is a different compound, so no ratio is reported for it.
MAX_DR_DELTA_RT = 1.0


def dr_of_group(g: pd.DataFrame, max_delta_rt: float = MAX_DR_DELTA_RT) -> dict:
    """The one definition of dr in this package.

    `g` holds one well's product peaks with `area_uv` and `rt_min`. Both
    `build_results` and `diastereomers` go through here, so the plate map,
    the product table and the diastereoselectivity section can never
    report a dr the other two would have rejected.

    Returns dr (NaN when none can honestly be given), the two retention
    times, their separation, and the class the result falls into:
    resolved, rt_implausible, single_peak or none.
    """
    out = {"dr": np.nan, "rt_major": np.nan, "rt_minor": np.nan,
           "delta_rt_min": np.nan, "dr_class": "none",
           "n_diastereomer_peaks": int(len(g))}
    if not len(g):
        return out
    g = g.sort_values("area_uv", ascending=False)
    out["rt_major"] = float(g["rt_min"].iloc[0])
    if len(g) < 2 or not g["area_uv"].iloc[1] > 0:
        out["dr_class"] = "single_peak"
        return out
    out["rt_minor"] = float(g["rt_min"].iloc[1])
    out["delta_rt_min"] = abs(out["rt_major"] - out["rt_minor"])
    if out["delta_rt_min"] <= max_delta_rt:
        out["dr"] = float(g["area_uv"].iloc[0] / g["area_uv"].iloc[1])
        out["dr_class"] = "resolved"
    else:
        out["dr_class"] = "rt_implausible"
    return out


def build_results(
    peaks: pd.DataFrame,
    reactions: pd.DataFrame,
    wells: pd.DataFrame | None = None,
    reagents: pd.DataFrame | None = None,
    stoich: pd.DataFrame | None = None,
    product_species: tuple[str, ...] = ("product",),
    dr_species: tuple[str, ...] = PRODUCT_SPECIES,
    max_delta_rt: float = MAX_DR_DELTA_RT,
) -> pd.DataFrame:
    """One row per reaction: product area, UV area %, dr and metadata.

    Read UV area % carefully in this screen: the sugar is not UV active,
    so total chromatogram area is not a mass balance. UV area % is a
    reliable RELATIVE measure between wells sharing the same boron reagent
    (same column), and should be treated with care when comparing
    different boron reagents, whose extinction coefficients differ. The
    `uv_comparable` column flags cases where the chromophore itself
    changes on reaction, where the comparison is weakest.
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
    tot = peaks.groupby(KEYS).agg(total_area=("area_uv", "sum"), n_peaks=("area_uv", "size"))

    # dr: two largest product peaks, major/minor, through the shared rule and
    # over the same peak set `diastereomers` uses, so a ratio this column
    # reports is one that section would also report.
    #
    # `dr_species` is wider than `product_species` on purpose. Diastereomers
    # share a molecular formula, so a UV peak carrying the product mass as
    # [M+H]+, as a sodium adduct or minus water is still that product; for
    # counting them, all four belong together. `product_area` stays on the
    # intact [M+H]+ alone, because summing adducts would double-count area.
    dr = (
        peaks[peaks["species"].isin(dr_species)]
        .groupby(KEYS)[["area_uv", "rt_min"]]
        .apply(lambda g: dr_of_group(g, max_delta_rt)["dr"])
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

    if stoich is not None and not stoich.empty:
        drop = [c for c in stoich.columns if c in res.columns and c not in KEYS]
        res = res.merge(stoich.drop(columns=drop), on=KEYS, how="left")
        if "theoretical_product_umol" in res:
            # Explicitly a proxy: it scales the theoretical amount by UV
            # area %, which is NOT a conversion unless every species in the
            # chromatogram shares the product's extinction coefficient.
            res["est_product_umol_proxy"] = (
                res["theoretical_product_umol"] * res["area_pct"] / 100.0
            )

    res["row"] = res["well"].map(lambda w: plates.parse_well(w)[0])
    res["col"] = res["well"].map(lambda w: plates.parse_well(w)[1])
    res["row_label"] = res["row"].map(plates.row_label)

    if reagents is not None and "migrating_class" in reagents.columns:
        chromo = reagents.set_index("reagent_id")["migrating_class"].to_dict()
        res["uv_comparable"] = res["boron"].map(lambda b: chromo.get(b) in ("aryl", "heteroaryl"))
    return res


def median_polish(
    results: pd.DataFrame,
    value: str = "area_pct",
    row_factor: str = "amine",
    col_factor: str = "boron",
    n_iter: int = 20,
) -> pd.DataFrame:
    """Robust additive model: value ~ grand + effect(amine) + effect(boron).

    The residual is the interesting part of a screen: a well that is high
    only because its amine and its boron reagent are each good on their
    own is NOT a finding. A large positive residual is: it points to
    synergy specific to that particular combination.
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
    """Robust z (median / MAD). With no plate controls, this is the reference."""
    med = series.median()
    mad = (series - med).abs().median()
    scale = 1.4826 * mad
    if not scale or np.isnan(scale):
        scale = series.std(ddof=1) or 1.0
    return (series - med) / scale


def call_hits(
    results: pd.DataFrame, value: str = "area_pct", z_threshold: float = 2.0
) -> pd.DataFrame:
    out = results.copy()
    out["z_robust"] = robust_z(out[value])
    if "residual" in out:
        out["z_residual"] = robust_z(out["residual"])
        out["synergy_hit"] = out["z_residual"] >= z_threshold
    out["hit"] = out["z_robust"] >= z_threshold
    return out


def plate_qc(results: pd.DataFrame, value: str = "area_pct") -> pd.DataFrame:
    """Plate-artefact checks. With no controls on the plate, these are what exist."""
    checks = []
    v = results[value]

    def add(name, stat, note, flag):
        checks.append({"check": name, "value": stat, "note": note, "flag": flag})

    add("n_wells", len(results), "wells with a result", False)
    add("n_missing_value", int(v.isna().sum()), f"no {value} computable", bool(v.isna().any()))
    add("median", float(v.median()), f"plate median {value}", False)
    add(
        "robust_cv_pct",
        float(100 * 1.4826 * (v - v.median()).abs().median() / (v.median() or np.nan)),
        "robust spread across the plate",
        False,
    )

    # systematic gradients: value correlated with row/column index
    for axis in ("row", "col"):
        sub = results[[axis, value]].dropna()
        # Spearman is undefined on constant input, which happens on a
        # partially imported plate; report it as unknown rather than warn.
        ok = len(sub) > 2 and sub[axis].nunique() > 1 and sub[value].nunique() > 1
        r = sub[axis].corr(sub[value], method="spearman") if ok else np.nan
        add(
            f"{axis}_gradient_rho",
            float(r),
            f"Spearman {value} vs {axis}; |rho|>0.3 suggests systematic drift",
            bool(abs(r) > 0.3) if pd.notna(r) else False,
        )

    if "is_edge" in results:
        edge = results.loc[results["is_edge"], value].median()
        inner = results.loc[~results["is_edge"], value].median()
        add(
            "edge_minus_inner",
            float(edge - inner),
            "edge median - interior median (evaporation)",
            bool(abs(edge - inner) > 0.2 * (inner or 1)),
        )

    for col, label in (("precipitate", "precipitate"), ("small_precipitate", "light precipitate")):
        if col in results and results[col].any():
            with_p = results.loc[results[col], value].median()
            without = results.loc[~results[col], value].median()
            add(
                f"{col}_effect",
                float(with_p - without),
                f"median with {label} - median without",
                bool(abs(with_p - without) > 0.2 * (without or 1)),
            )

    if "n_product_peaks" in results:
        add(
            "wells_without_product",
            int((results["n_product_peaks"] == 0).sum()),
            "wells with no peak assigned to the product",
            False,
        )
    return pd.DataFrame(checks)


def diastereomers(peaks: pd.DataFrame, results: pd.DataFrame,
                  max_delta_rt: float = MAX_DR_DELTA_RT) -> pd.DataFrame:
    """Per well: how many product peaks, their ratio and their separation.

    The Petasis borono-Mannich sets a new stereocentre on an already
    chiral sugar, so two diastereomers are expected and the reaction is
    not inherently selective: a well showing ONE product peak is the
    result worth looking at, not the default. That case has two very
    different causes, and they are reported apart rather than averaged:

      resolved        two peaks within `max_delta_rt` of each other: dr
                      is a real molar ratio, because the diastereomers
                      share a chromophore;
      single_peak     one peak above threshold: either genuinely
                      selective or a pair the column did not separate --
                      `delta_rt` is blank, so nothing distinguishes them;
      rt_implausible  two peaks, but too far apart to be diastereomers.
                      Same mass minutes apart means two different
                      compounds (an isobaric by-product, a regioisomer,
                      a mass matched in noise), so NO dr is reported:
                      dividing their areas would invent a ratio;
      none            no product peak at all.

    dr is reported major:minor and never inverted, so 4.0 always means
    four parts of one diastereomer to one of the other.
    """
    prod = peaks[peaks["species"].isin(PRODUCT_SPECIES)]
    rows = []
    for key, grp in prod.groupby(KEYS):
        rec = dict(zip(KEYS, key))
        rec.update(dr_of_group(grp, max_delta_rt))
        rows.append(rec)

    out = pd.DataFrame(rows)
    if out.empty:
        return out
    meta = [c for c in ["well", "amine", "boron", "area_pct"] if c in results.columns]
    return (results[KEYS + [c for c in meta if c not in KEYS]]
            .merge(out, on=KEYS, how="left"))


def reagent_summary(results: pd.DataFrame, factor: str, value: str = "area_pct") -> pd.DataFrame:
    """Marginal performance per reagent: which amine/boron reagent works overall."""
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
    """Spearman correlation between reagent descriptors and performance.

    With 8 or 12 levels this is exploratory: it suggests trends
    ("electron-rich boronic acids do better"), it does not establish them.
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
        if sub[col].nunique() < 3 or sub[value].nunique() < 2:
            continue
        rows.append(
            {
                "factor": factor,
                "descriptor": d,
                "spearman_rho": float(sub[col].corr(sub[value], method="spearman")),
                "n": len(sub),
            }
        )
    out = pd.DataFrame(rows, columns=["factor", "descriptor", "spearman_rho", "n"])
    if out.empty:  # nothing varied enough to correlate
        return out
    return out.sort_values(
        "spearman_rho", key=lambda s: s.abs(), ascending=False
    ).reset_index(drop=True)
