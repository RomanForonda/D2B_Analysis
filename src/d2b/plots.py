"""Figuras del screening. Todas devuelven la ruta del PNG escrito."""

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


def _axis_labels(results: pd.DataFrame, fmt: int) -> tuple[list[str], list[str]]:
    """Etiquetas de fila/columna con el ID del reactivo de cada eje."""
    nr, nc = plates.shape(fmt)
    rows = [plates.row_label(i) for i in range(nr)]
    cols = [str(i + 1) for i in range(nc)]
    if "amine" in results:
        for rec in results.to_dict("records"):
            r, c = plates.parse_well(rec["well"])
            rows[r] = f"{plates.row_label(r)}  {rec['amine']}"
            cols[c] = f"{c + 1}\n{rec['boron']}"
    return rows, cols


def plate_heatmap(
    results: pd.DataFrame,
    outdir: str | Path,
    value: str = "area_pct",
    fmt: int = 96,
    title: str = "Conversion relativa por pocillo",
    subtitle: str = "% de area UV asignada al producto",
    cmap=None,
    name: str = "01_heatmap_placa.png",
    annotate: bool = True,
    mark_precipitate: bool = True,
) -> Path:
    """Mapa de la placa con la geometria real: la figura principal."""
    mat = _grid(results, value, fmt)
    rows, cols = _axis_labels(results, fmt)
    nr, nc = mat.shape
    cmap = cmap or theme.cmap_magnitude

    fig, ax = plt.subplots(figsize=(0.78 * nc + 2.6, 0.72 * nr + 2.2))
    vmin, vmax = np.nanmin(mat), np.nanmax(mat)
    im = ax.imshow(mat, cmap=cmap, vmin=vmin, vmax=vmax, aspect="equal")

    ax.set_xticks(range(nc), cols)
    ax.set_yticks(range(nr), rows)
    ax.set_xticks(np.arange(-0.5, nc, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, nr, 1), minor=True)
    # separacion de 2 px entre celdas, en el color de la superficie
    ax.grid(which="minor", color=theme.SURFACE, linewidth=2)
    ax.tick_params(which="minor", length=0)
    ax.tick_params(which="major", length=0)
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
    note = "fila = amina · columna = acido boronico"
    if mark_precipitate and "precipitate" in results:
        note += " · ○ precipitado (grande/pequeno)"
    fig.text(0.0, 1.0, note, color=theme.TEXT_SECONDARY, fontsize=8,
             ha="left", va="bottom", transform=ax.transAxes)
    return _save(fig, outdir, name)


def residual_heatmap(
    results: pd.DataFrame,
    outdir: str | Path,
    fmt: int = 96,
    name: str = "03_heatmap_residuos.png",
) -> Path:
    """Residuos del modelo aditivo: donde hay sinergia real entre reactivos."""
    mat = _grid(results, "residual", fmt)
    rows, cols = _axis_labels(results, fmt)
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
    cb.set_label("residuo (puntos de %area)", color=theme.TEXT_SECONDARY)

    ax.set_title("Sinergia especifica amina x boronico")
    fig.text(0.0, 1.0,
             "observado - (efecto amina + efecto boronico). Rojo = mejor de lo esperado",
             color=theme.TEXT_SECONDARY, fontsize=8, ha="left", va="bottom",
             transform=ax.transAxes)
    return _save(fig, outdir, name)


def marginal_bars(
    results: pd.DataFrame,
    outdir: str | Path,
    value: str = "area_pct",
    name: str = "02_efectos_marginales.png",
) -> Path:
    """Rendimiento por amina y por boronico, con la nube de pocillos detras."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2))
    specs = [("amine", "Aminas", theme.CATEGORICAL[0]),
             ("boron", "Acidos boronicos / pinacolatos", theme.CATEGORICAL[1])]

    for ax, (factor, label, colour) in zip(axes, specs):
        order = results.groupby(factor)[value].median().sort_values()
        ypos = {k: i for i, k in enumerate(order.index)}
        ax.barh(list(ypos.values()), order.to_numpy(), height=0.62,
                color=colour, zorder=2)
        jitter = np.random.default_rng(3).normal(0, 0.09, len(results))
        ax.scatter(results[value], results[factor].map(ypos) + jitter,
                   s=11, color=theme.TEXT_PRIMARY, alpha=0.35, zorder=3,
                   linewidths=0.5, edgecolors=theme.SURFACE)
        ax.set_yticks(list(ypos.values()), list(ypos.keys()))
        ax.set_xlabel("% area UV del producto")
        ax.set_title(label)
        ax.grid(axis="x", zorder=0)
        ax.set_axisbelow(True)

    fig.suptitle("Efectos marginales por reactivo", x=0.005, y=0.985, ha="left",
                 va="top", fontweight="bold", fontsize=12)
    fig.text(0.005, 0.925,
             "barra = mediana del reactivo · puntos = los pocillos individuales",
             color=theme.TEXT_SECONDARY, fontsize=8.5, ha="left", va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    return _save(fig, outdir, name)


def dr_heatmap(results: pd.DataFrame, outdir: str | Path, fmt: int = 96,
               name: str = "04_heatmap_dr.png") -> Path:
    return plate_heatmap(
        results, outdir, value="dr", fmt=fmt,
        title="Relacion diastereomerica (mayor:menor)",
        subtitle="dr por area UV",
        cmap=theme.cmap_magnitude_alt, name=name, mark_precipitate=False,
    )


def qc_panels(results: pd.DataFrame, outdir: str | Path, value: str = "area_pct",
              name: str = "05_qc.png") -> Path:
    """Artefactos de placa: deriva por columna y por fila, borde, precipitado."""
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.9))
    blue, orange = theme.CATEGORICAL[0], theme.CATEGORICAL[1]

    for ax, axis, label, colour in (
        (axes[0], "col", "Columna de la placa", blue),
        (axes[1], "row", "Fila de la placa", orange),
    ):
        g = results.groupby(axis)[value]
        xs = sorted(results[axis].unique())
        ax.scatter(results[axis], results[value], s=12, alpha=0.35,
                   color=theme.TEXT_PRIMARY, linewidths=0)
        ax.plot(xs, [g.median()[x] for x in xs], color=colour, lw=2, zorder=3)
        ax.set_xlabel(label)
        ax.set_ylabel("% area UV")
        ax.set_title(f"Deriva por {('columna' if axis == 'col' else 'fila')}")
        ax.grid(axis="y")
        ax.set_axisbelow(True)
        if axis == "col":
            ax.set_xticks(xs, [str(x + 1) for x in xs])
        else:
            ax.set_xticks(xs, [plates.row_label(x) for x in xs])

    ax = axes[2]
    groups, labels = [], []
    if "precipitate" in results:
        for mask, lab in (
            (~(results["precipitate"] | results["small_precipitate"]), "limpio"),
            (results["small_precipitate"], "precip.\nleve"),
            (results["precipitate"], "precip."),
        ):
            if mask.any():
                groups.append(results.loc[mask, value].dropna())
                labels.append(lab)
    if "is_edge" in results:
        groups += [results.loc[~results["is_edge"], value].dropna(),
                   results.loc[results["is_edge"], value].dropna()]
        labels += ["interior", "borde"]
    if groups:
        bp = ax.boxplot(groups, tick_labels=labels, widths=0.55, patch_artist=True,
                        medianprops=dict(color=theme.TEXT_PRIMARY, lw=1.6),
                        flierprops=dict(marker="o", ms=3, mfc=theme.TEXT_SECONDARY,
                                        mec="none"))
        for patch in bp["boxes"]:
            patch.set_facecolor("#cce3fd")
            patch.set_edgecolor(theme.TEXT_SECONDARY)
        for part in ("whiskers", "caps"):
            for art in bp[part]:
                art.set_color(theme.TEXT_SECONDARY)
    ax.set_ylabel("% area UV")
    ax.set_title("Observacion visual y posicion")
    ax.grid(axis="y")
    ax.set_axisbelow(True)

    fig.suptitle("Control de calidad de la placa", x=0.005, y=0.985, ha="left",
                 va="top", fontweight="bold", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return _save(fig, outdir, name)


def descriptor_bars(corr: pd.DataFrame, outdir: str | Path,
                    name: str = "06_descriptores.png") -> Path:
    """Correlacion descriptor-rendimiento. Exploratorio: pocos niveles."""
    if corr.empty:
        return Path(outdir) / name
    fig, ax = plt.subplots(figsize=(7.6, 0.34 * len(corr) + 2.0))
    corr = corr.sort_values("spearman_rho")
    labels = [f"{r.descriptor}  ({r.factor})" for r in corr.itertuples()]
    colours = [theme.CATEGORICAL[7] if v < 0 else theme.CATEGORICAL[0]
               for v in corr["spearman_rho"]]
    ax.barh(range(len(corr)), corr["spearman_rho"], color=colours, height=0.65)
    ax.set_yticks(range(len(corr)), labels)
    ax.axvline(0, color=theme.TEXT_SECONDARY, lw=0.9)
    ax.set_xlabel("Spearman rho frente a % area UV")
    ax.set_xlim(-1, 1)
    ax.set_title("Tendencias estructura-reactividad")
    ax.grid(axis="x")
    ax.set_axisbelow(True)
    fig.text(0.0, 1.0,
             "exploratorio: 8 aminas y 12 boronicos son pocos niveles para concluir",
             color=theme.TEXT_SECONDARY, fontsize=8, ha="left", va="bottom",
             transform=ax.transAxes)
    return _save(fig, outdir, name)


def structure_grid(reagents: pd.DataFrame, outdir: str | Path, role: str,
                   name: str | None = None) -> Path | None:
    """Rejilla de estructuras del rol indicado, ordenada por ID."""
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
    path = outdir / (name or f"07_estructuras_{role}.png")
    img.save(path)
    return path
