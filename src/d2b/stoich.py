"""Per-well stoichiometry: concentrations, equivalents and solvent mixture.

Everything here needs two extra pieces of information in the workbook:
a `V (uL)` column in each reagent block (stock volume dispensed per well)
and a Conditions block giving the total reaction volume. Without them the
module returns the same columns filled with NaN, so the rest of the
pipeline keeps working unchanged.

Unit convention: mol/L x microlitres = micromoles, so
    n [umol] = stock_conc [M] * volume [uL]
    c [mM]   = 1000 * n [umol] / total_volume [uL]

Why the solvent mixture matters here: the stocks are not all in the same
solvent, so the water/alcohol ratio in a well depends on WHICH reagents
that well received. If that ratio co-varies with a screening axis, part of
what looks like a reagent effect is a solvent effect.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

KEYS = ["plate_id", "well", "reaction_id"]

STOICH_COLUMNS = [
    "dispensed_volume_ul",
    "total_volume_ul",
    "makeup_volume_ul",
    "limiting_role",
    "limiting_reagent",
    "limiting_umol",
    "theoretical_product_umol",
    "theoretical_product_mM",
    "theoretical_product_mass_mg",
    "solvent_profile",
]


def well_stoichiometry(
    plate_map: pd.DataFrame,
    reagents: pd.DataFrame,
    conditions: dict | None = None,
    reactions: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """One row per reaction with amounts, concentrations and solvent make-up.

    `reactions` is only needed for the product MW, used to turn the
    theoretical yield into milligrams.
    """
    conditions = conditions or {}
    # drop_duplicates guards against an ID repeated in the workbook:
    # without it .loc returns a frame and everything downstream breaks
    info = reagents.drop_duplicates("reagent_id").set_index("reagent_id")
    declared_total = conditions.get("total_volume_ul")
    makeup_solvent = conditions.get("makeup_solvent")

    product_mw = {}
    if reactions is not None and "product_mw" in reactions.columns:
        product_mw = {
            tuple(rec[k] for k in KEYS): rec["product_mw"]
            for rec in reactions.to_dict("records")
        }

    rows = []
    for key, group in plate_map.groupby(KEYS, sort=False):
        rec = dict(zip(KEYS, key))
        amounts: dict[str, float] = {}
        solvents: dict[str, float] = {}
        dispensed = 0.0
        have_volumes = True

        for comp in group.to_dict("records"):
            role, rid = comp["role"], comp["reagent_id"]
            if rid not in info.index:
                continue
            reagent = info.loc[rid]
            vol = reagent.get("volume_ul")
            conc = reagent.get("stock_conc_M")

            rec[f"{role}_reagent"] = rid
            if pd.isna(vol) or vol is None:
                have_volumes = False
                continue

            vol = float(vol)
            dispensed += vol
            solvent = reagent.get("solvent") or "unspecified"
            solvents[solvent] = solvents.get(solvent, 0.0) + vol

            rec[f"volume_{role}_ul"] = vol
            if pd.notna(conc) and conc is not None:
                n = float(conc) * vol  # umol
                amounts[role] = amounts.get(role, 0.0) + n
                rec[f"umol_{role}"] = n

        if not have_volumes or not amounts:
            rows.append({**rec, **{c: np.nan for c in STOICH_COLUMNS}})
            continue

        total = float(declared_total) if declared_total else dispensed
        makeup = max(total - dispensed, 0.0)
        if makeup > 0:
            solvents[makeup_solvent or "makeup"] = (
                solvents.get(makeup_solvent or "makeup", 0.0) + makeup
            )

        limiting_role = min(amounts, key=amounts.get)
        limiting_umol = amounts[limiting_role]

        for role, n in amounts.items():
            rec[f"conc_{role}_mM"] = 1000.0 * n / total
            rec[f"equiv_{role}"] = n / limiting_umol

        rec["dispensed_volume_ul"] = dispensed
        rec["total_volume_ul"] = total
        rec["makeup_volume_ul"] = makeup
        rec["limiting_role"] = limiting_role
        rec["limiting_reagent"] = rec.get(f"{limiting_role}_reagent")
        rec["limiting_umol"] = limiting_umol
        # 1:1:1 three-component coupling, so the limiting reagent caps the product
        rec["theoretical_product_umol"] = limiting_umol
        rec["theoretical_product_mM"] = 1000.0 * limiting_umol / total

        mw = product_mw.get(tuple(rec[k] for k in KEYS))
        rec["theoretical_product_mass_mg"] = (
            limiting_umol * float(mw) / 1000.0 if mw and pd.notna(mw) else np.nan
        )

        for solvent, vol in solvents.items():
            rec[f"solvent_pct_{solvent}"] = 100.0 * vol / total
        rec["solvent_profile"] = " / ".join(
            f"{s} {100.0 * v / total:.0f}%"
            for s, v in sorted(solvents.items(), key=lambda kv: -kv[1])
        )
        rows.append(rec)

    return pd.DataFrame(rows)


def solvent_columns(df: pd.DataFrame) -> list[str]:
    return [c for c in df.columns if c.startswith("solvent_pct_")]


def solvent_variation(stoich: pd.DataFrame) -> pd.DataFrame:
    """How much the solvent mixture moves across the plate, per solvent."""
    rows = []
    for col in solvent_columns(stoich):
        s = stoich[col].dropna()
        if s.empty:
            continue
        rows.append(
            {
                "solvent": col.removeprefix("solvent_pct_"),
                "min_pct": float(s.min()),
                "median_pct": float(s.median()),
                "max_pct": float(s.max()),
                "spread_pct": float(s.max() - s.min()),
                "n_distinct": int(s.round(1).nunique()),
            }
        )
    return pd.DataFrame(rows).sort_values("spread_pct", ascending=False).reset_index(drop=True)


def confounded_with(
    stoich: pd.DataFrame, factor: str, threshold_pct: float = 1.0
) -> pd.DataFrame:
    """Check whether solvent make-up tracks a screening axis.

    If every level of `factor` sits at its own solvent percentage, a
    reagent effect and a solvent effect cannot be told apart.
    """
    if factor not in stoich.columns:
        return pd.DataFrame()
    rows = []
    for col in solvent_columns(stoich):
        g = stoich.groupby(factor)[col].median().dropna()
        if g.empty:
            continue
        spread = float(g.max() - g.min())
        rows.append(
            {
                "factor": factor,
                "solvent": col.removeprefix("solvent_pct_"),
                "between_level_spread_pct": spread,
                "confounded": spread >= threshold_pct,
            }
        )
    return pd.DataFrame(rows).sort_values(
        "between_level_spread_pct", ascending=False
    ).reset_index(drop=True)
