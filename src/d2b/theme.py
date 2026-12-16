"""Palette and styling shared by every figure.

Values come from a palette validated for colour-vision deficiency and
contrast. Report figures are static PNGs, light mode.

  - magnitude (area %, dr) -> sequential ONE-hue ramp, light->dark
  - polarity  (residuals)  -> diverging blue<->red, neutral grey at zero
  - identity  (categories) -> categorical slots in fixed order, never cycled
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

# Conversion ramp: pale yellow (nothing) -> deep blue (full conversion).
# Two hues, so a low well and a high one differ in hue as well as in
# lightness: the lightness alone still orders them if the hues are lost
# to colour-vision deficiency or to a greyscale print.
# ColorBrewer YlGnBu, the yellow-to-navy ramp the D2B screening papers use.
# Lightness falls monotonically from end to end, so the ordering survives
# greyscale printing and the common colour-vision deficiencies.
SEQUENTIAL_YELLOW_BLUE = [
    "#ffffd9", "#edf8b1", "#c7e9b4", "#7fcdbb", "#41b6c4",
    "#1d91c0", "#225ea8", "#253494", "#081d58",
]

cmap_magnitude = LinearSegmentedColormap.from_list("d2b_blue", SEQUENTIAL_BLUE)
cmap_conversion = LinearSegmentedColormap.from_list("d2b_ylbu", SEQUENTIAL_YELLOW_BLUE)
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
    """Readable ink on top of a cell of the sequential ramp."""
    if vmax == vmin:
        return TEXT_PRIMARY
    frac = (value - vmin) / (vmax - vmin)
    return "#ffffff" if frac > threshold else TEXT_PRIMARY
