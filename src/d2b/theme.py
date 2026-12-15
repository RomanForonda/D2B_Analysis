"""Paleta y estilo comun a todas las figuras.

Los valores vienen de una paleta validada para daltonismo y contraste.
Las figuras del informe son estaticas (PNG), modo claro.

  - magnitud  (%area, dr)  -> rampa secuencial de UN tono, claro->oscuro
  - polaridad (residuos)   -> divergente azul<->rojo con gris neutro en 0
  - identidad (categorias) -> slots categoricos en orden fijo, nunca ciclado
"""

from __future__ import annotations

from matplotlib.colors import LinearSegmentedColormap

SURFACE = "#ffffff"
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#e8e8e8"

CATEGORICAL = [
    "#257de0", "#f47230", "#00b894", "#f2a600",
    "#ee7fac", "#008a17", "#6a4ce2", "#ec4647",
]

SEQUENTIAL_BLUE = [
    "#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced",
    "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e",
]

SEQUENTIAL_ORANGE = [
    "#fde3cc", "#fbd0ab", "#f9bc89", "#f7a767", "#f59147", "#f47230",
    "#e2651f", "#c95819", "#ad4a14", "#8f3c10",
]

DIVERGING = ["#0e3d7e", "#257de0", "#84b9f3", "#efefef", "#f0a0a0", "#ec4647", "#a81f20"]

cmap_magnitude = LinearSegmentedColormap.from_list("d2b_blue", SEQUENTIAL_BLUE)
cmap_magnitude_alt = LinearSegmentedColormap.from_list("d2b_orange", SEQUENTIAL_ORANGE)
cmap_diverging = LinearSegmentedColormap.from_list("d2b_div", DIVERGING)


def apply_style() -> None:
    import matplotlib as mpl

    mpl.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
            "font.size": 9,
            "text.color": TEXT_PRIMARY,
            "axes.labelcolor": TEXT_PRIMARY,
            "axes.titlecolor": TEXT_PRIMARY,
            "axes.titlesize": 11,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 10,
            "axes.edgecolor": GRID,
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.color": TEXT_SECONDARY,
            "ytick.color": TEXT_SECONDARY,
            "xtick.labelcolor": TEXT_PRIMARY,
            "ytick.labelcolor": TEXT_PRIMARY,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "grid.color": GRID,
            "grid.linewidth": 0.8,
            "legend.frameon": False,
        }
    )


def readable_on(value: float, vmin: float, vmax: float, threshold: float = 0.62) -> str:
    """Tinta legible sobre una celda de la rampa secuencial."""
    if vmax == vmin:
        return TEXT_PRIMARY
    frac = (value - vmin) / (vmax - vmin)
    return "#ffffff" if frac > threshold else TEXT_PRIMARY
