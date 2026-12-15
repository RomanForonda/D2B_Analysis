"""Import MassLynx peak-list exports into the canonical peak schema.

MassLynx text exports come in two broad shapes and this reader handles
both with the same pass, because which one you get depends on the method
template rather than on anything you chose:

  FLAT    one header row, one row per peak, a sample column on each row.

  BLOCKS  per-sample metadata as `Key: value` lines, then a header row,
          then that sample's peaks; repeated down the file.

          Sample: P002_A1
          Channel: UV 254 nm
          Peak   RT     Area     Height
          1      3.21   124500   4560
          2      3.56   58200    2110

The reader walks the file line by line keeping a "current context" from
the `Key: value` lines, so a block file resolves exactly like a flat one.

Mapping peaks back to wells is the part that usually breaks, so it is
tried three ways, in order: an explicit location column, a well embedded
in the sample name, then a separate sample list.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import pandas as pd

from . import plates

# MassLynx column headings -> canonical names. Compared lowercase with
# punctuation collapsed, so "Ret. Time" and "RET_TIME" both land.
COLUMN_ALIASES = {
    "sample": "sample_name",
    "sample name": "sample_name",
    "sample id": "sample_name",
    "name": "sample_name",
    "file name": "sample_name",
    "filename": "sample_name",
    "data file": "sample_name",
    "sample text": "sample_text",
    "file text": "sample_text",
    "description": "sample_text",
    "sample location": "location",
    "location": "location",
    "vial": "location",
    "position": "location",
    "well": "location",
    "bottle number": "location",
    "rt": "rt_min",
    "ret time": "rt_min",
    "retention time": "rt_min",
    "time": "rt_min",
    "area": "area_uv",
    "peak area": "area_uv",
    "uv area": "area_uv",
    "height": "height",
    "peak height": "height",
    "area": "area_uv",
    "area%": "area_pct_reported",
    "% area": "area_pct_reported",
    "pct area": "area_pct_reported",
    "mass": "mz_observed",
    "m/z": "mz_observed",
    "mz": "mz_observed",
    "found mass": "mz_observed",
    "observed mass": "mz_observed",
    "expected mass": "mz_expected",
    "wavelength": "wavelength_nm",
    "channel": "channel",
    "peak": "peak_id",
    "peak number": "peak_id",
    "index": "peak_id",
    "#": "peak_id",
    "no": "peak_id",
}

# Context lines worth keeping when they appear as `Key: value`.
CONTEXT_KEYS = {"sample_name", "sample_text", "location", "channel", "wavelength_nm"}

NUMERIC_COLUMNS = ("rt_min", "area_uv", "height", "mz_observed", "mz_expected",
                   "wavelength_nm", "area_pct_reported")

_KEYVALUE = re.compile(r"^\s*([A-Za-z][\w .#/%-]{0,40}?)\s*[:=]\s*(.+?)\s*$")
_NUMBER = re.compile(r"^-?\d+(?:[.,]\d+)?$")

# Well embedded in a sample name: P002_A1, 20261215-A01, run3 H12.
# Lookaround rather than consuming, so overlapping candidates all surface
# ("P002_A1" otherwise yields only the bogus "P2" from the prefix).
_WELL_IN_NAME = re.compile(r"(?<![A-Za-z0-9])([A-Pa-p])\s*0*(\d{1,2})(?![0-9])")
# MassLynx vial/location strings: "1:A,1", "2:A,12", "A,1", "1,A,1"
_LOCATION = re.compile(r"(?:(\d+)\s*[:,]\s*)?([A-Pa-p])\s*[,\s]\s*0*(\d{1,2})\s*$")


def _norm(header: str) -> str:
    """Normalise a column heading for alias lookup."""
    h = str(header).strip().lower()
    h = h.replace("_", " ").replace(".", " ")
    h = re.sub(r"\s+", " ", h).strip()
    return h


def _canonical(header: str) -> str | None:
    return COLUMN_ALIASES.get(_norm(header))


def _sniff_delimiter(text: str) -> str:
    sample = "\n".join(text.splitlines()[:50])
    for delim in ("\t", ",", ";", "|"):
        if sample.count(delim) >= 3:
            return delim
    return r"\s{2,}"  # aligned columns, split on runs of spaces


def _split(line: str, delim: str) -> list[str]:
    if delim == r"\s{2,}":
        return [f.strip() for f in re.split(r"\s{2,}", line.strip()) if f.strip() != ""]
    return [f.strip().strip('"') for f in next(csv.reader([line], delimiter=delim))]


def parse_location(value, fmt: int = 96) -> str | None:
    """MassLynx vial string -> well id. '1:A,1' -> 'A1'; 'A,12' -> 'A12'."""
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    s = str(value).strip()
    m = _LOCATION.search(s)
    if m:
        row, col = m.group(2), int(m.group(3))
        try:
            return plates.normalize_well(f"{row}{col}")
        except ValueError:
            return None
    try:  # already a plain well id
        return plates.normalize_well(s)
    except ValueError:
        return None


def well_from_sample_name(name, fmt: int = 96) -> str | None:
    """Pull a well out of a sample name like 'P002_A1' or '20261215-H12'."""
    if name is None or (isinstance(name, float) and pd.isna(name)):
        return None
    nr, nc = plates.shape(fmt)
    best = None
    for m in _WELL_IN_NAME.finditer(str(name)):
        row, col = m.group(1).upper(), int(m.group(2))
        if plates.row_index(row) < nr and 1 <= col <= nc:
            best = f"{row}{col}"  # last match wins: the well is usually a suffix
    return plates.normalize_well(best) if best else None


def read_export(path: str | Path, encoding: str = "utf-8-sig") -> pd.DataFrame:
    """Read a MassLynx text export (flat or per-sample blocks) into rows."""
    text = Path(path).read_text(encoding=encoding, errors="replace")
    delim = _sniff_delimiter(text)

    context: dict[str, str] = {}
    header: list[str | None] | None = None
    rows: list[dict] = []

    for raw in text.splitlines():
        if not raw.strip():
            header = None  # a blank line ends a block's table
            continue

        fields = _split(raw, delim)

        # A header row is one where several headings are recognisable.
        mapped = [_canonical(f) for f in fields]
        known = [m for m in mapped if m]
        if len(fields) >= 2 and len(known) >= 2 and not any(
            _NUMBER.match(f) for f in fields
        ):
            header = mapped
            continue

        # `Key: value` metadata, when it is not a data row.
        if header is None or len(fields) < 2:
            m = _KEYVALUE.match(raw)
            if m:
                key = _canonical(m.group(1))
                if key in CONTEXT_KEYS:
                    context[key] = m.group(2)
                continue

        if header is None:
            continue

        # A data row: same width as the header, with at least one number.
        if not any(_NUMBER.match(f) for f in fields):
            continue
        rec = dict(context)
        for name, value in zip(header, fields):
            if name and value != "":
                rec[name] = value
        if any(k in rec for k in ("area_uv", "rt_min")):
            rows.append(rec)

    if not rows:
        raise ValueError(
            f"No peak rows recognised in {path}. Run with --inspect to see what "
            "headings were found, then extend COLUMN_ALIASES in d2b/masslynx.py."
        )

    df = pd.DataFrame(rows)
    for col in NUMERIC_COLUMNS:
        if col in df:
            df[col] = pd.to_numeric(
                df[col].astype(str).str.replace(",", ".", regex=False).str.replace(
                    r"[^\d.eE+-]", "", regex=True
                ),
                errors="coerce",
            )
    if "wavelength_nm" not in df and "channel" in df:
        df["wavelength_nm"] = pd.to_numeric(
            df["channel"].astype(str).str.extract(r"(\d{3})\s*nm", expand=False),
            errors="coerce",
        )
    return df


def read_sample_list(path: str | Path) -> pd.DataFrame:
    """Read a MassLynx sample list, used to map sample names to wells."""
    path = Path(path)
    if path.suffix.lower() in (".xlsx", ".xls"):
        df = pd.read_excel(path)
    else:
        text = path.read_text(encoding="utf-8-sig", errors="replace")
        df = pd.read_csv(path, sep=_sniff_delimiter(text), engine="python")
    df.columns = [_canonical(c) or _norm(c) for c in df.columns]
    return df


def resolve_wells(
    peaks: pd.DataFrame,
    fmt: int = 96,
    sample_list: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Attach a `well` to every peak. Returns (peaks, unresolved samples).

    Tried in order: an explicit location column, a well inside the sample
    name, then the sample list. Whatever stays unresolved is returned
    rather than silently dropped — a peak with no well is a peak that
    would quietly vanish from the plate map.
    """
    df = peaks.copy()
    lookup = {}
    if sample_list is not None and {"sample_name", "location"} <= set(sample_list.columns):
        lookup = {
            str(r["sample_name"]): parse_location(r["location"], fmt)
            for _, r in sample_list.iterrows()
        }

    wells, how = [], []
    for rec in df.to_dict("records"):
        w = parse_location(rec.get("location"), fmt)
        source = "location"
        if w is None:
            w = well_from_sample_name(rec.get("sample_name"), fmt)
            source = "sample_name"
        if w is None and lookup:
            w = lookup.get(str(rec.get("sample_name")))
            source = "sample_list"
        wells.append(w)
        how.append(source if w else "")

    df["well"] = wells
    df["well_source"] = how
    # Only report the identifying columns the export actually carried.
    id_cols = [c for c in ("sample_name", "sample_text", "location") if c in df.columns]
    unresolved = (
        df.loc[df["well"].isna(), id_cols].drop_duplicates()
        if id_cols
        else df.loc[df["well"].isna()].head(0)
    )
    return df, unresolved


def to_canonical(
    peaks: pd.DataFrame, plate_id: str, reaction_id: str = "R1"
) -> pd.DataFrame:
    """Reduce to the schema the rest of the pipeline consumes."""
    df = peaks[peaks["well"].notna()].copy()
    df["plate_id"] = plate_id
    df["reaction_id"] = df.get("reaction_id", reaction_id)
    if "peak_id" not in df:
        df["peak_id"] = ""
    df["peak_id"] = (
        df.groupby(["plate_id", "well", "reaction_id"]).cumcount().add(1).map("p{}".format)
    )
    for col in ("rt_min", "area_uv", "wavelength_nm", "mz_observed"):
        if col not in df:
            df[col] = pd.NA
    out = df[["plate_id", "well", "reaction_id", "peak_id", "rt_min", "area_uv",
              "wavelength_nm", "mz_observed"]]
    return out.sort_values(
        ["well", "rt_min"],
        key=lambda s: s.map(lambda v: plates.normalize_well(v, pad=True))
        if s.name == "well" else s,
    ).reset_index(drop=True)
