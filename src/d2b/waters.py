"""Read Waters .RAW folders straight into the canonical peak schema.

This is the alternative to exporting a peak list from MassLynx: point it
at a folder of .RAW directories, one per well, and it produces the same
`plate_id, well, reaction_id, peak_id, rt_min, area_uv, wavelength_nm,
mz_observed` table that `masslynx.py` produces from a text export.

Three things happen per well:

  1. the PDA channel is sliced at one wavelength, baselined and integrated;
  2. each UV peak is given the m/z that dominates the mass spectrum at its
     apex, background-subtracted so the solvent front does not win;
  3. the well is taken from the folder name.

INTEGRATION IS OURS, NOT THE INSTRUMENT'S. MassLynx would draw slightly
different baselines and boundaries, so areas are not interchangeable with
an OpenLynx report. They are internally consistent, which is what the
analysis needs -- but check a few wells against MassLynx before trusting
the absolute numbers, with `plot_well` or `03_import_waters.py --plot`.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks, savgol_filter

from . import plates

# A peak closer than this to the well's own ceiling is flagged: on this
# instrument the PDA compresses near ~2.4e6 counts, and a clipped peak's
# area is an underestimate of an unknown size.
SATURATION_COUNTS = 2_300_000

# Waters names a run after the sample, and the well is usually the tail:
# MHC_RFS_KK_I_P01_A1.RAW -> A1. Accepts a zero-padded column (A01).
_WELL_TAIL = re.compile(r"_([A-Pa-p])\s*0*(\d{1,2})$")


@dataclass
class Trace:
    """One well, as read from disk."""

    name: str
    well: str | None
    uv_time: np.ndarray          # minutes, one per PDA scan
    uv: np.ndarray               # absorbance at the chosen wavelength
    wavelength_nm: float
    ms_time: dict[str, np.ndarray]   # polarity -> minutes
    ms_mz: dict[str, np.ndarray]     # polarity -> m/z axis
    ms: dict[str, np.ndarray]        # polarity -> (scan, m/z) intensities


def well_from_name(name: str, fmt: int = 96) -> str | None:
    """Well from a .RAW folder name, or None if the tail is not a well."""
    m = _WELL_TAIL.search(Path(name).stem)
    if not m:
        return None
    well = f"{m.group(1).upper()}{int(m.group(2))}"
    try:
        plates.parse_well(well)
    except Exception:
        return None
    return well


def read_raw(path: str | Path, wavelength: float = 254.0, fmt: int = 96) -> Trace:
    """Read one .RAW folder: the PDA at `wavelength`, plus every MS function."""
    import rainbow as rb  # imported lazily: only this path needs it

    path = Path(path)
    data = rb.read(str(path))

    uv_files = [f for f in data.datafiles if f.detector == "UV"]
    if not uv_files:
        raise ValueError(f"{path.name}: no UV/PDA channel found")
    uvf = uv_files[0]
    wl_axis = np.asarray(uvf.ylabels, dtype=float)
    k = int(np.argmin(np.abs(wl_axis - wavelength)))

    ms_time, ms_mz, ms = {}, {}, {}
    for f in data.datafiles:
        if f.detector != "MS":
            continue
        pol = (f.metadata or {}).get("polarity", "+")
        # Several MS functions can share a polarity; keep the first.
        ms_time.setdefault(pol, np.asarray(f.xlabels, dtype=float))
        ms_mz.setdefault(pol, np.asarray(f.ylabels, dtype=float))
        ms.setdefault(pol, np.asarray(f.data, dtype=float))

    return Trace(
        name=path.stem,
        well=well_from_name(path.name, fmt),
        uv_time=np.asarray(uvf.xlabels, dtype=float),
        uv=np.asarray(uvf.data, dtype=float)[:, k],
        wavelength_nm=float(wl_axis[k]),
        ms_time=ms_time,
        ms_mz=ms_mz,
        ms=ms,
    )


# ----------------------------------------------------------------- baseline


def _baseline(y: np.ndarray, window: int) -> np.ndarray:
    """Slowly varying baseline: a running minimum, then a running mean.

    Deliberately crude and local. A polynomial fit over a chromatogram
    with one dominant peak bends toward that peak and eats the small ones
    beside it, which are exactly the wells we need to tell apart from
    no reaction at all.
    """
    n = len(y)
    window = max(3, min(window | 1, n if n % 2 else n - 1))
    pad = window // 2
    padded = np.pad(y, pad, mode="edge")
    strided = np.lib.stride_tricks.sliding_window_view(padded, window)
    floor = strided.min(axis=1)
    smooth = np.convolve(np.pad(floor, pad, mode="edge"),
                         np.ones(window) / window, mode="valid")
    return smooth[:n]


def _noise(y: np.ndarray) -> float:
    """Robust point-to-point noise (MAD of the first difference).

    Floored against the trace's own scale. A flat or near-noiseless trace
    drives the MAD to zero, which makes min_snr meaningless: the
    prominence threshold collapses and find_peaks starts returning
    numerical dust off the tail of a real peak as though it were a peak.
    """
    d = np.diff(y)
    if d.size == 0:
        return 1.0
    mad = float(np.median(np.abs(d - np.median(d)))) * 1.4826
    span = float(np.nanmax(y) - np.nanmin(y)) if y.size else 0.0
    return max(mad, 1e-6 * span, 1e-12)


# ---------------------------------------------------------------- integration


def integrate_uv(
    time: np.ndarray,
    signal: np.ndarray,
    *,
    min_snr: float = 8.0,
    min_width_s: float = 0.6,
    rt_window: tuple[float, float] | None = None,
    baseline_window_s: float = 20.0,
    max_peaks: int = 30,
) -> pd.DataFrame:
    """Find and integrate peaks in one chromatogram.

    Boundaries run from the apex out to where the corrected signal falls
    below 2% of the peak height, or to the valley between this peak and
    its neighbour -- whichever comes first, so fused peaks are split at
    the valley rather than sharing area.
    """
    t = np.asarray(time, dtype=float)
    y = np.asarray(signal, dtype=float)
    if t.size < 10:
        return pd.DataFrame(columns=["rt_min", "area_uv", "height", "rt_start",
                                     "rt_end", "snr", "saturated"])

    dt = float(np.median(np.diff(t)))                 # minutes per point
    pts_per_s = 1.0 / (dt * 60.0)
    smooth_win = max(5, int(round(pts_per_s * 0.3)) | 1)
    ys = savgol_filter(y, min(smooth_win, len(y) - (len(y) + 1) % 2), 2)

    base = _baseline(ys, int(round(pts_per_s * baseline_window_s)))
    corrected = ys - base
    noise = _noise(y - _baseline(y, int(round(pts_per_s * baseline_window_s))))

    lo, hi = rt_window or (t[0], t[-1])
    keep = (t >= lo) & (t <= hi)

    idx, props = find_peaks(
        np.where(keep, corrected, 0.0),
        prominence=min_snr * noise,
        width=max(1.0, pts_per_s * min_width_s),
    )
    if idx.size == 0:
        return pd.DataFrame(columns=["rt_min", "area_uv", "height", "rt_start",
                                     "rt_end", "snr", "saturated"])

    # Keep the tallest peaks when a noisy trace offers too many.
    if idx.size > max_peaks:
        order = np.argsort(props["prominences"])[::-1][:max_peaks]
        idx, props = idx[np.sort(order)], {k: v[np.sort(order)] for k, v in props.items()}

    rows = []
    # find_peaks already walked out to each peak's prominence base; start
    # from there and come back in. Walking out from the apex by hand stops
    # at the first flicker, which on a tall peak clips away most of its area.
    left_bases = props["left_bases"].astype(int)
    right_bases = props["right_bases"].astype(int)

    for n, apex in enumerate(idx):
        height = float(corrected[apex])
        cutoff = 0.02 * height

        left = int(left_bases[n])
        while left < apex and corrected[left] < cutoff:
            left += 1
        right = int(right_bases[n])
        while right > apex and corrected[right] < cutoff:
            right -= 1

        # Do not cross into a neighbouring peak: stop at the valley.
        if n > 0:
            left = max(left, int(idx[n - 1] + np.argmin(corrected[idx[n - 1]:apex + 1])))
        if n + 1 < len(idx):
            right = min(right, int(apex + np.argmin(corrected[apex:idx[n + 1] + 1])))
        if right <= left:
            continue

        seg = np.clip(corrected[left:right + 1], 0, None)
        # Area in absorbance-minutes, as MassLynx reports it.
        area = float(np.trapezoid(seg, t[left:right + 1]))
        if area <= 0:
            continue
        rows.append({
            "rt_min": round(float(t[apex]), 4),
            "area_uv": area,
            "height": height,
            "rt_start": round(float(t[left]), 4),
            "rt_end": round(float(t[right]), 4),
            "snr": height / noise,
            # An absolute ceiling, not this well's own maximum: every well
            # has a tallest peak, and calling that one saturated would flag
            # the whole plate.
            "saturated": bool(y[left:right + 1].max() >= SATURATION_COUNTS),
        })

    out = pd.DataFrame(rows)
    if out.empty:
        return pd.DataFrame(columns=["rt_min", "area_uv", "height", "rt_start",
                                     "rt_end", "snr", "saturated"])
    # Drop vanishing areas. A peak a millionth of the largest is the
    # numerical tail of its neighbour, not a compound, and letting it
    # through adds a phantom row to every area % on the plate.
    out = out[out["area_uv"] >= 1e-6 * out["area_uv"].max()]
    return out.sort_values("rt_min").reset_index(drop=True)


# ------------------------------------------------------------------ MS at RT


def spectrum_at(
    trace: Trace,
    rt: float,
    polarity: str = "+",
    *,
    half_width_s: float = 3.0,
    background_s: float = 20.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Background-subtracted mass spectrum at `rt`: (m/z axis, intensity).

    The background is the median spectrum just outside the peak. Without
    it the column bleed and the solvent cluster outrank the analyte in
    every weak well.
    """
    if polarity not in trace.ms:
        return np.array([]), np.array([])
    t = trace.ms_time[polarity]
    mz = trace.ms_mz[polarity]
    m = trace.ms[polarity]
    if t.size == 0:
        return np.array([]), np.array([])

    hw = half_width_s / 60.0
    bw = background_s / 60.0
    inside = np.abs(t - rt) <= hw
    if not inside.any():
        inside = np.zeros_like(t, dtype=bool)
        inside[int(np.argmin(np.abs(t - rt)))] = True
    outside = (np.abs(t - rt) > hw) & (np.abs(t - rt) <= bw)

    spec = m[inside].mean(axis=0)
    if outside.any():
        spec = spec - np.median(m[outside], axis=0)
    return mz, spec


def mz_at(
    trace: Trace,
    rt: float,
    polarity: str = "+",
    *,
    min_intensity: float = 500.0,
    **kwargs,
) -> tuple[float | None, float]:
    """Base-peak m/z of the spectrum at `rt`."""
    mz, spec = spectrum_at(trace, rt, polarity, **kwargs)
    if mz.size == 0:
        return None, 0.0
    k = int(np.argmax(spec))
    if spec[k] < min_intensity:
        return None, float(spec[k])
    return float(mz[k]), float(spec[k])


def mz_targeted(
    trace: Trace,
    rt: float,
    targets: dict[str, float],
    polarity: str = "+",
    *,
    tol: float = 0.6,
    min_rel: float = 0.10,
    min_intensity: float = 500.0,
    **kwargs,
) -> dict:
    """Look for specific expected masses in the spectrum at `rt`.

    The base peak is often a fragment or a co-eluting contaminant, so
    taking it alone loses products that are plainly present: in one well
    here the expected [M+H]+ stood at 64% of the base peak and was
    discarded. This searches the spectrum for the masses the chemistry
    predicts instead.

    THIS IS TARGETED EXTRACTION, AND IT CUTS BOTH WAYS. Looking for a
    mass you expect will sometimes find it in the noise. `min_rel` is
    the guard -- a candidate must reach that fraction of the base peak --
    and `mz_rel_intensity` is reported for every hit so a threshold can
    be applied afterwards rather than taken on trust here.
    """
    mz, spec = spectrum_at(trace, rt, polarity, **kwargs)
    out = {"mz_observed": None, "mz_base_peak": None, "mz_match": "",
           "mz_rel_intensity": np.nan, "ms_intensity": 0.0}
    if mz.size == 0 or spec.max() <= 0:
        return out

    base = int(np.argmax(spec))
    top = float(spec[base])
    out["mz_base_peak"] = float(mz[base])
    out["ms_intensity"] = top

    best = None
    for name, target in targets.items():
        if target is None or not np.isfinite(target):
            continue
        k = int(np.argmin(np.abs(mz - target)))
        if abs(mz[k] - target) > tol:
            continue
        rel = float(spec[k]) / top
        if rel < min_rel or spec[k] < min_intensity:
            continue
        if best is None or rel > best[1]:
            best = (name, rel, float(mz[k]))

    if best is not None:
        out["mz_match"], out["mz_rel_intensity"], out["mz_observed"] = (
            best[0], best[1], best[2]
        )
    elif top >= min_intensity:
        # Nothing expected is here: keep the base peak, so the row still
        # says what DID elute rather than going blank.
        out["mz_observed"] = float(mz[base])
        out["mz_rel_intensity"] = 1.0
    return out


# -------------------------------------------------------------- plate import


def expected_masses(reactions: pd.DataFrame) -> dict[str, dict[str, float]]:
    """well -> {species: m/z}, read from 01_prepare.py's reactions.csv.

    Keyed by the same species names `lcms.SPECIES_MASSES` uses, so a hit
    here and the assignment downstream cannot mean different things.
    """
    from .lcms import SPECIES_MASSES

    out: dict[str, dict[str, float]] = {}
    for rec in reactions.to_dict("records"):
        targets = {name: rec.get(col) for name, col in SPECIES_MASSES.items()
                   if rec.get(col) is not None and pd.notna(rec.get(col))}
        if targets:
            out[rec["well"]] = targets
    return out


def import_well(
    path: str | Path,
    plate_id: str,
    *,
    wavelength: float = 254.0,
    polarity: str = "+",
    reaction_id: str = "R1",
    fmt: int = 96,
    ms_offset_s: float = 0.0,
    targets: dict[str, float] | None = None,
    min_rel: float = 0.02,
    trace: Trace | None = None,
    **integration,
) -> pd.DataFrame:
    """One .RAW folder -> canonical peak rows (plus diagnostic columns).

    With `targets` (expected masses for this well) each peak is searched
    for those masses; without it, each peak carries its base peak.

    Pass `trace` when the caller has already read the folder, so a plate
    that also exports its chromatograms is not read from disk twice.
    """
    tr = trace if trace is not None else read_raw(path, wavelength=wavelength, fmt=fmt)
    peaks = integrate_uv(tr.uv_time, tr.uv, **integration)

    found = []
    for rt in peaks["rt_min"]:
        t = float(rt) + ms_offset_s / 60.0
        if targets:
            found.append(mz_targeted(tr, t, targets, polarity, min_rel=min_rel))
        else:
            mz, inten = mz_at(tr, t, polarity)
            found.append({"mz_observed": mz, "mz_base_peak": mz, "mz_match": "",
                          "mz_rel_intensity": 1.0 if mz else np.nan,
                          "ms_intensity": inten})

    peaks.insert(0, "plate_id", plate_id)
    peaks.insert(1, "well", tr.well)
    peaks.insert(2, "reaction_id", reaction_id)
    peaks.insert(3, "peak_id", [f"p{i + 1}" for i in range(len(peaks))])
    peaks["wavelength_nm"] = tr.wavelength_nm
    for col in ("mz_observed", "mz_base_peak", "mz_match", "mz_rel_intensity",
                "ms_intensity"):
        peaks[col] = [f[col] for f in found] if found else []
    peaks["source_file"] = Path(path).name
    return peaks


def import_plate(
    folder: str | Path,
    plate_id: str,
    *,
    wavelength: float = 254.0,
    polarity: str = "+",
    fmt: int = 96,
    ms_offset_s: float = 0.0,
    reactions: pd.DataFrame | None = None,
    min_rel: float = 0.02,
    traces_out: str | Path | None = None,
    n_trace_points: int = 900,
    progress=None,
    **integration,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Every .RAW folder in `folder` -> (peaks, per-well summary).

    Pass `reactions` (from 01_prepare.py) to search each spectrum for the
    masses that well's chemistry predicts, instead of keeping only the
    base peak.

    Wells whose name carries no well id are kept in the summary with
    well=None rather than dropped: a sample that silently vanishes is
    indistinguishable from one that produced nothing.
    """
    folder = Path(folder)
    paths = sorted(p for p in folder.iterdir()
                   if p.is_dir() and p.suffix.upper() == ".RAW")
    if not paths:
        raise ValueError(f"No .RAW folders in {folder}")

    expected = expected_masses(reactions) if reactions is not None else {}

    grid = None
    traces: dict[str, dict] = {}

    frames, summary = [], []
    for i, p in enumerate(paths, 1):
        if progress:
            progress(i, len(paths), p.name)
        try:
            tr = read_raw(p, wavelength=wavelength, fmt=fmt)
            if traces_out and tr.well:
                if grid is None:
                    grid = np.linspace(float(tr.uv_time[0]), float(tr.uv_time[-1]),
                                       n_trace_points)
                entry = {"uv": [int(round(v)) for v in _resample(tr.uv_time, tr.uv, grid)]}
                if polarity in tr.ms:
                    tic = tr.ms[polarity].sum(axis=1)
                    entry["ms"] = [int(round(v)) for v in
                                   _resample(tr.ms_time[polarity], tic, grid)]
                traces[tr.well] = entry
            df = import_well(p, plate_id, wavelength=wavelength, polarity=polarity,
                             fmt=fmt, ms_offset_s=ms_offset_s, min_rel=min_rel,
                             targets=expected.get(well_from_name(p.name, fmt)),
                             trace=tr, **integration)
        except Exception as exc:                      # keep going; report at the end
            summary.append({"file": p.name, "well": well_from_name(p.name, fmt),
                            "n_peaks": 0, "error": str(exc)})
            continue
        summary.append({
            "file": p.name,
            "well": df["well"].iloc[0] if len(df) else well_from_name(p.name, fmt),
            "n_peaks": len(df),
            "total_area": float(df["area_uv"].sum()) if len(df) else 0.0,
            "max_height": float(df["height"].max()) if len(df) else 0.0,
            "n_saturated": int(df["saturated"].sum()) if len(df) else 0,
            "n_with_mz": int(df["mz_observed"].notna().sum()) if len(df) else 0,
            "n_expected_mass": int((df["mz_match"] != "").sum()) if len(df) else 0,
            "error": "",
        })
        if len(df):
            frames.append(df)

    if traces_out:
        import json

        out = Path(traces_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps({
            "time": [round(float(t), 4) for t in (grid if grid is not None else [])],
            "wavelength_nm": wavelength,
            "ms_polarity": polarity,
            "wells": traces,
        }, separators=(",", ":")), encoding="utf-8")

    peaks = (pd.concat(frames, ignore_index=True) if frames
             else pd.DataFrame(columns=["plate_id", "well", "reaction_id", "peak_id",
                                        "rt_min", "area_uv", "wavelength_nm",
                                        "mz_observed"]))
    return peaks, pd.DataFrame(summary)


# ------------------------------------------------------------------- traces


def _resample(x: np.ndarray, y: np.ndarray, grid: np.ndarray) -> np.ndarray:
    """Peak-preserving downsample: the MAXIMUM in each output bin.

    Averaging or plain interpolation shrinks a sharp peak toward the
    baseline, which would make the drawn chromatogram disagree with the
    integrated areas beside it.
    """
    n = len(grid)
    idx = np.clip(np.searchsorted(grid, x, side="right") - 1, 0, n - 1)
    # Seed with -inf, never NaN: np.maximum(nan, v) is nan, so a NaN seed
    # would propagate and leave every bin empty.
    out = np.full(n, -np.inf)
    np.maximum.at(out, idx, np.asarray(y, dtype=float))
    seen = np.isfinite(out)
    if not seen.any():
        return np.zeros(n)
    # Bins with no sample at all: carry the previous value rather than a gap.
    src = np.maximum.accumulate(np.where(seen, np.arange(n), 0))
    out = out[src]
    first = int(np.argmax(seen))
    out[:first] = out[first]
    return out


def export_traces(
    folder: str | Path,
    out: str | Path,
    *,
    wavelength: float = 254.0,
    polarity: str = "+",
    fmt: int = 96,
    n_points: int = 900,
    progress=None,
) -> Path:
    """Every well's UV trace and total-ion MS trace -> one compact JSON.

    This is what lets the report draw the real chromatograms instead of
    only the numbers derived from them. Traces are downsampled onto one
    shared time grid: the grid is stored once and each well carries only
    its intensities, as integers, which keeps a 96-well plate near 1 MB.
    """
    import json

    folder = Path(folder)
    paths = sorted(p for p in folder.iterdir()
                   if p.is_dir() and p.suffix.upper() == ".RAW")

    grid = None
    wells: dict[str, dict] = {}
    for i, p in enumerate(paths, 1):
        if progress:
            progress(i, len(paths), p.name)
        well = well_from_name(p.name, fmt)
        if not well:
            continue
        try:
            tr = read_raw(p, wavelength=wavelength, fmt=fmt)
        except Exception:
            continue
        if grid is None:
            grid = np.linspace(float(tr.uv_time[0]), float(tr.uv_time[-1]), n_points)

        uv = _resample(tr.uv_time, tr.uv, grid)
        entry = {"uv": [int(round(v)) for v in uv]}
        if polarity in tr.ms:
            tic = tr.ms[polarity].sum(axis=1)
            entry["ms"] = [int(round(v)) for v in _resample(tr.ms_time[polarity], tic, grid)]
        wells[well] = entry

    payload = {
        "time": [round(float(t), 4) for t in (grid if grid is not None else [])],
        "wavelength_nm": wavelength,
        "ms_polarity": polarity,
        "wells": wells,
    }
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
    return out


# -------------------------------------------------------------------- figure


def plot_well(path: str | Path, out: str | Path, *, wavelength: float = 254.0,
              polarity: str = "+", ms_offset_s: float = 0.0, **integration) -> Path:
    """Chromatogram with the integrated peaks shaded -- the way to check us.

    Compare this against the same well in MassLynx before trusting any
    absolute area.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    tr = read_raw(path, wavelength=wavelength)
    peaks = integrate_uv(tr.uv_time, tr.uv, **integration)

    fig, ax = plt.subplots(figsize=(10, 4))
    ax.plot(tr.uv_time, tr.uv, lw=0.7, color="#333333")
    for rec in peaks.to_dict("records"):
        m = (tr.uv_time >= rec["rt_start"]) & (tr.uv_time <= rec["rt_end"])
        ax.fill_between(tr.uv_time[m], tr.uv[m], alpha=0.3,
                        color="#c0392b" if rec["saturated"] else "#2980b9")
        mz, _ = mz_at(tr, rec["rt_min"] + ms_offset_s / 60.0, polarity)
        label = f"{rec['rt_min']:.2f}\n{mz:.0f}" if mz else f"{rec['rt_min']:.2f}"
        ax.annotate(label, (rec["rt_min"], rec["height"]), fontsize=7,
                    ha="center", va="bottom")
    ax.set_xlabel("retention time (min)")
    ax.set_ylabel(f"absorbance at {tr.wavelength_nm:.0f} nm")
    ax.set_title(f"{tr.name}   well {tr.well}   {len(peaks)} peaks"
                 + ("   [red = saturated]" if peaks.get("saturated", pd.Series(dtype=bool)).any()
                    else ""))
    fig.tight_layout()
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    plt.close(fig)
    return out
