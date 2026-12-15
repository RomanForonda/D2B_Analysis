"""Screening figures. Each function returns the path of the PNG written."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import plates, theme

theme.apply_style()


def _save(fig, outdir: str | Path, name: str) -> Path:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / name
    fig.savefig(path)
    plt.close(fig)
    return path


def _grid(results: pd.DataFrame, value: str, fmt: int) -> np.ndarray:
    nr, nc = plates.shape(fmt)
    mat = np.full((nr, nc), np.nan)
    for rec in results.to_dict("records"):
        r, c = plates.parse_well(rec["well"])
        mat[r, c] = rec[value]
    return mat


def _axis_labels(results: pd.DataFrame, fmt: int) -> tuple[list[str], list[str], bool]:
    """Row/column labels, carrying a reagent ID only where one actually applies.

    On a crossed layout each row is one amine and each column one boron
    reagent, so naming them is useful. On a randomised layout it would be
    a lie, so the axis stays bare and the identity lives in the data.
    """
    nr, nc = plates.shape(fmt)
    rows = [plates.row_label(i) for i in range(nr)]
    cols = [str(i + 1) for i in range(nc)]
    if {"amine", "boron"} - set(results.columns):
        return rows, cols, False

    df = results.copy()
    df["_row"] = df["well"].map(lambda w: plates.parse_well(w)[0])
    df["_col"] = df["well"].map(lambda w: plates.parse_well(w)[1])

    crossed = True
    if (df.groupby("_row")["amine"].nunique() <= 1).all():
        for r, amine in df.groupby("_row")["amine"].first().items():
            rows[r] = f"{plates.row_label(r)}  {amine}"
    else:
        crossed = False

    if (df.groupby("_col")["boron"].nunique() <= 1).all():
        for c, boron in df.groupby("_col")["boron"].first().items():
            cols[c] = f"{c + 1}\n{boron}"
    else:
        crossed = False
    return rows, cols, crossed


def plate_heatmap(
    results: pd.DataFrame,
    outdir: str | Path,
    value: str = "area_pct",
    fmt: int = 96,
    title: str = "Relative conversion per well",
    subtitle: str = "% of UV area assigned to the product",
    cmap=None,
    name: str = "01_plate_heatmap.png",
    annotate: bool = True,
    mark_precipitate: bool = True,
) -> Path:
    """Plate map in true plate geometry: the headline figure."""
    mat = _grid(results, value, fmt)
    rows, cols, crossed = _axis_labels(results, fmt)
    nr, nc = mat.shape
    cmap = cmap or theme.cmap_magnitude

    fig, ax = plt.subplots(figsize=(0.78 * nc + 2.6, 0.72 * nr + 2.2))
    vmin, vmax = np.nanmin(mat), np.nanmax(mat)
    im = ax.imshow(mat, cmap=cmap, vmin=vmin, vmax=vmax, aspect="equal")

    ax.set_xticks(range(nc), cols)
    ax.set_yticks(range(nr), rows)
    ax.set_xticks(np.arange(-0.5, nc, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, nr, 1), minor=True)
    # 2px gap between cells, in the surface colour
    ax.grid(which="minor", color=theme.SURFACE, linewidth=2)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values():
        s.set_visible(False)

    if annotate:
        for r in range(nr):
            for c in range(nc):
                if np.isnan(mat[r, c]):
                    ax.text(c, r, "–", ha="center", va="center",
                            color=theme.TEXT_SECONDARY, fontsize=8)
                    continue
                ax.text(c, r, f"{mat[r, c]:.0f}", ha="center", va="center", fontsize=7.5,
                        color=theme.readable_on(mat[r, c], vmin, vmax))

    if mark_precipitate and "precipitate" in results:
        for rec in results.to_dict("records"):
            r, c = plates.parse_well(rec["well"])
            if rec.get("precipitate"):
                ax.plot(c + 0.33, r - 0.33, marker="o", ms=4.5,
                        color=theme.SURFACE, mec=theme.TEXT_PRIMARY, mew=1.1)
            elif rec.get("small_precipitate"):
                ax.plot(c + 0.33, r - 0.33, marker="o", ms=3.0,
                        color=theme.SURFACE, mec=theme.TEXT_SECONDARY, mew=0.9)

    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)
    cb.set_label(subtitle, color=theme.TEXT_SECONDARY)

    ax.set_title(title)
    note = ("row = amine · column = boron reagent" if crossed
            else "randomised layout: position carries no reagent identity")
    if mark_precipitate and "precipitate" in results and results["precipitate"].any():
        note += " · ○ precipitate (heavy / light)"
    fig.text(0.0, 1.0, note, color=theme.TEXT_SECONDARY, fontsize=8,
             ha="left", va="bottom", transform=ax.transAxes)
    return _save(fig, outdir, name)


def residual_heatmap(
    results: pd.DataFrame,
    outdir: str | Path,
    fmt: int = 96,
    name: str = "03_residual_heatmap.png",
) -> Path:
    """Residuals of the additive model: where reagents genuinely synergise."""
    mat = _grid(results, "residual", fmt)
    rows, cols, crossed = _axis_labels(results, fmt)
    nr, nc = mat.shape
    lim = float(np.nanmax(np.abs(mat))) or 1.0

    fig, ax = plt.subplots(figsize=(0.78 * nc + 2.6, 0.72 * nr + 2.2))
    im = ax.imshow(mat, cmap=theme.cmap_diverging, vmin=-lim, vmax=lim, aspect="equal")
    ax.set_xticks(range(nc), cols)
    ax.set_yticks(range(nr), rows)
    ax.set_xticks(np.arange(-0.5, nc, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, nr, 1), minor=True)
    ax.grid(which="minor", color=theme.SURFACE, linewidth=2)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values():
        s.set_visible(False)

    for r in range(nr):
        for c in range(nc):
            if not np.isnan(mat[r, c]):
                strong = abs(mat[r, c]) > 0.72 * lim
                ax.text(c, r, f"{mat[r, c]:+.0f}", ha="center", va="center", fontsize=7,
                        color="#ffffff" if strong else theme.TEXT_PRIMARY)

    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)
    cb.set_label("residual (UV area % points)", color=theme.TEXT_SECONDARY)

    ax.set_title("Amine x boron-reagent specific synergy")
    fig.text(0.0, 1.0,
             "observed - (amine effect + boron effect). Red = better than expected",
             color=theme.TEXT_SECONDARY, fontsize=8, ha="left", va="bottom",
             transform=ax.transAxes)
    return _save(fig, outdir, name)


def marginal_bars(
    results: pd.DataFrame,
    outdir: str | Path,
    value: str = "area_pct",
    name: str = "02_marginal_effects.png",
) -> Path:
    """Performance per amine and per boron reagent, wells shown behind."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2))
    specs = [("amine", "Amines", theme.CATEGORICAL[0]),
             ("boron", "Boronic acids / pinacol esters", theme.CATEGORICAL[1])]

    for ax, (factor, label, colour) in zip(axes, specs):
        order = results.groupby(factor)[value].median().sort_values()
        ypos = {k: i for i, k in enumerate(order.index)}
        ax.barh(list(ypos.values()), order.to_numpy(), height=0.62, color=colour, zorder=2)
        jitter = np.random.default_rng(3).normal(0, 0.09, len(results))
        ax.scatter(results[value], results[factor].map(ypos) + jitter,
                   s=11, color=theme.TEXT_PRIMARY, alpha=0.35, zorder=3,
                   linewidths=0.5, edgecolors=theme.SURFACE)
        ax.set_yticks(list(ypos.values()), list(ypos.keys()))
        ax.set_xlabel("product UV area %")
        ax.set_title(label)
        ax.grid(axis="x", zorder=0)
        ax.set_axisbelow(True)

    fig.suptitle("Marginal effects per reagent", x=0.005, y=0.985, ha="left",
                 va="top", fontweight="bold", fontsize=12)
    fig.text(0.005, 0.925, "bar = reagent median · dots = the individual wells",
             color=theme.TEXT_SECONDARY, fontsize=8.5, ha="left", va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    return _save(fig, outdir, name)


def dr_heatmap(results: pd.DataFrame, outdir: str | Path, fmt: int = 96,
               name: str = "04_dr_heatmap.png") -> Path:
    return plate_heatmap(
        results, outdir, value="dr", fmt=fmt,
        title="Diastereomeric ratio (major:minor)",
        subtitle="dr by UV area",
        cmap=theme.cmap_magnitude_alt, name=name, mark_precipitate=False,
    )


def qc_panels(results: pd.DataFrame, outdir: str | Path, value: str = "area_pct",
              name: str = "05_qc.png") -> Path:
    """Plate artefacts: column and row drift, edge, precipitate."""
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.9))
    blue, orange = theme.CATEGORICAL[0], theme.CATEGORICAL[1]

    for ax, axis, label, colour in (
        (axes[0], "col", "Plate column", blue),
        (axes[1], "row", "Plate row", orange),
    ):
        g = results.groupby(axis)[value]
        xs = sorted(results[axis].unique())
        ax.scatter(results[axis], results[value], s=12, alpha=0.35,
                   color=theme.TEXT_PRIMARY, linewidths=0)
        ax.plot(xs, [g.median()[x] for x in xs], color=colour, lw=2, zorder=3)
        ax.set_xlabel(label)
        ax.set_ylabel("UV area %")
        ax.set_title(f"Drift across {'columns' if axis == 'col' else 'rows'}")
        ax.grid(axis="y")
        ax.set_axisbelow(True)
        ax.set_xticks(xs, [str(x + 1) if axis == "col" else plates.row_label(x) for x in xs])

    ax = axes[2]
    groups, labels = [], []
    if "precipitate" in results:
        for mask, lab in (
            (~(results["precipitate"] | results["small_precipitate"]), "clear"),
            (results["small_precipitate"], "light\nprecip."),
            (results["precipitate"], "precip."),
        ):
            if mask.any():
                groups.append(results.loc[mask, value].dropna())
                labels.append(lab)
    if "is_edge" in results:
        groups += [results.loc[~results["is_edge"], value].dropna(),
                   results.loc[results["is_edge"], value].dropna()]
        labels += ["interior", "edge"]
    if groups:
        bp = ax.boxplot(groups, tick_labels=labels, widths=0.55, patch_artist=True,
                        medianprops=dict(color=theme.TEXT_PRIMARY, lw=1.6),
                        flierprops=dict(marker="o", ms=3, mfc=theme.TEXT_SECONDARY, mec="none"))
        for patch in bp["boxes"]:
            patch.set_facecolor("#cce3fd")
            patch.set_edgecolor(theme.TEXT_SECONDARY)
        for part in ("whiskers", "caps"):
            for art in bp[part]:
                art.set_color(theme.TEXT_SECONDARY)
    ax.set_ylabel("UV area %")
    ax.set_title("Visual observation and position")
    ax.grid(axis="y")
    ax.set_axisbelow(True)

    fig.suptitle("Plate quality control", x=0.005, y=0.985, ha="left",
                 va="top", fontweight="bold", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return _save(fig, outdir, name)


def solvent_panels(results: pd.DataFrame, outdir: str | Path, solvent_cols: list[str],
                   value: str = "area_pct", name: str = "06_solvent.png") -> Path | None:
    """Solvent make-up across the plate and against performance.

    Stocks are not all in the same solvent, so the mixture in a well
    depends on which reagents it received. If that tracks a screening
    axis, reagent and solvent effects are entangled.
    """
    cols = [c for c in solvent_cols if results[c].notna().any()]
    if not cols:
        return None

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))

    ax = axes[0]
    for i, col in enumerate(cols):
        label = col.removeprefix("solvent_pct_")
        by_amine = results.groupby("amine")[col].median().sort_index()
        ax.plot(range(len(by_amine)), by_amine.to_numpy(), marker="o", ms=6,
                lw=2, color=theme.CATEGORICAL[i % len(theme.CATEGORICAL)], label=label)
        ax.annotate(label, (len(by_amine) - 1, by_amine.iloc[-1]),
                    textcoords="offset points", xytext=(8, 0), va="center",
                    fontsize=9, color=theme.TEXT_PRIMARY)
    ax.set_xticks(range(len(by_amine)), list(by_amine.index), rotation=45, ha="right")
    ax.set_ylabel("% of well volume")
    ax.set_xlabel("Amine")
    ax.set_title("Solvent make-up across the screening axis")
    ax.grid(axis="y")
    ax.set_axisbelow(True)
    ax.margins(x=0.12)

    ax = axes[1]
    main = max(cols, key=lambda c: results[c].std(skipna=True) or 0)
    ax.scatter(results[main], results[value], s=18, alpha=0.5,
               color=theme.CATEGORICAL[0], linewidths=0.5, edgecolors=theme.SURFACE)
    ax.set_xlabel(f"{main.removeprefix('solvent_pct_')} (% of well volume)")
    ax.set_ylabel("product UV area %")
    ax.set_title("Performance vs solvent fraction")
    ax.grid(axis="y")
    ax.set_axisbelow(True)

    fig.suptitle("Solvent composition", x=0.005, y=0.985, ha="left", va="top",
                 fontweight="bold", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.91))
    return _save(fig, outdir, name)


def descriptor_bars(corr: pd.DataFrame, outdir: str | Path,
                    name: str = "07_descriptors.png") -> Path | None:
    """Descriptor-performance correlation. Exploratory: few levels."""
    if corr.empty:
        return None
    fig, ax = plt.subplots(figsize=(7.6, 0.34 * len(corr) + 2.0))
    corr = corr.sort_values("spearman_rho")
    labels = [f"{r.descriptor}  ({r.factor})" for r in corr.itertuples()]
    colours = [theme.CATEGORICAL[7] if v < 0 else theme.CATEGORICAL[0]
               for v in corr["spearman_rho"]]
    ax.barh(range(len(corr)), corr["spearman_rho"], color=colours, height=0.65)
    ax.set_yticks(range(len(corr)), labels)
    ax.axvline(0, color=theme.TEXT_SECONDARY, lw=0.9)
    ax.set_xlabel("Spearman rho vs product UV area %")
    ax.set_xlim(-1, 1)
    ax.set_title("Structure-reactivity trends")
    ax.grid(axis="x")
    ax.set_axisbelow(True)
    fig.text(0.0, 1.0, "exploratory: 8 amines and 12 boron reagents are few levels",
             color=theme.TEXT_SECONDARY, fontsize=8, ha="left", va="bottom",
             transform=ax.transAxes)
    return _save(fig, outdir, name)


def structure_grid(reagents: pd.DataFrame, outdir: str | Path, role: str,
                   name: str | None = None) -> Path | None:
    """Structure grid for the given role, ordered by ID."""
    from rdkit import Chem
    from rdkit.Chem import Draw

    sub = reagents[reagents["role"] == role].sort_values("reagent_id")
    mols, legends = [], []
    for rec in sub.to_dict("records"):
        m = Chem.MolFromSmiles(rec["smiles"])
        if m is not None:
            mols.append(m)
            legends.append(f"{rec['reagent_id']}  {rec['name']}")
    if not mols:
        return None
    img = Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(300, 230),
                               legends=legends, returnPNG=False)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / (name or f"08_structures_{role}.png")
    img.save(path)
    return path
