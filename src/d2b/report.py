"""Self-contained HTML report (figures embedded as base64)."""

from __future__ import annotations

import base64
import datetime as dt
from pathlib import Path

import pandas as pd

from . import interactive, plates

CSS = """
:root { color-scheme: light; }
* { box-sizing: border-box; }
body { margin:0; padding:40px 28px 72px; background:#fff; color:#191919;
  font:15px/1.6 ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif; }
main { max-width:1100px; margin:0 auto; }
h1 { font-size:27px; margin:0 0 4px; letter-spacing:-.015em; }
h2 { font-size:19px; margin:48px 0 6px; letter-spacing:-.01em;
  padding-top:18px; border-top:1px solid #e8e8e8; }
h3 { font-size:15px; margin:26px 0 6px; }
p  { margin:6px 0 14px; max-width:78ch; }
.sub { color:#666; font-size:13.5px; margin:0 0 28px; }
.note { color:#666; font-size:13px; max-width:78ch; }
.callout { border-left:3px solid #257de0; background:#f6faff; padding:12px 16px;
  margin:18px 0; border-radius:0 6px 6px 0; }
.callout.warn { border-left-color:#f2a600; background:#fffaf0; }
.callout ul { margin:8px 0 0 18px; padding:0; }
figure { margin:18px 0 8px; }
figure img { max-width:100%; height:auto; display:block; border-radius:6px; }
figcaption { color:#666; font-size:12.5px; margin-top:8px; }
table { border-collapse:collapse; width:100%; font-size:13px; margin:12px 0 18px; }
th,td { text-align:left; padding:7px 10px; border-bottom:1px solid #ededed;
  white-space:nowrap; }
th { color:#666; font-weight:600; border-bottom:1px solid #d8d8d8; }
td.num,th.num { text-align:right; font-variant-numeric:tabular-nums; }
tbody tr:hover { background:#fafafa; }
.tablewrap { overflow-x:auto; }
/* Long tables scroll in place instead of dropping rows; header stays put. */
.tablewrap.tall { max-height:460px; overflow-y:auto;
  border:1px solid #ececec; border-radius:8px; }
.tablewrap.tall thead th { position:sticky; top:0; background:#fff; z-index:2;
  box-shadow:0 1px 0 #e8e8e8; }
.pill { display:inline-block; padding:1px 8px; border-radius:999px; font-size:12px;
  font-weight:600; }
.ok   { background:#e6f6ea; color:#0b6b22; }
.flag { background:#fff2d9; color:#8a5a00; }
.cards { display:flex; flex-wrap:wrap; gap:10px; margin:14px 0 20px; }
.card { border:1px solid #e8e8e8; border-radius:8px; padding:10px 14px; min-width:140px; }
.card .k { color:#666; font-size:12px; }
.card .v { font-size:19px; font-variant-numeric:tabular-nums; margin-top:2px; }
footer { color:#666; font-size:12.5px; margin-top:56px; padding-top:16px;
  border-top:1px solid #e8e8e8; }
code { background:#f4f4f4; padding:1px 5px; border-radius:4px; font-size:12.5px; }
"""

CSS += interactive.CSS

CONDITION_LABELS = {
    "total_volume_ul": ("Reaction volume", "µL"),
    "makeup_solvent": ("Make-up solvent", ""),
    "temperature_c": ("Temperature", "°C"),
    "time_h": ("Time", "h"),
    "atmosphere": ("Atmosphere", ""),
    "stirring": ("Stirring", ""),
    "seal": ("Plate seal", ""),
    "lcms_method": ("LC-MS method", ""),
    "lcms_column": ("LC-MS column", ""),
    "uv_wavelength_nm": ("UV wavelength", "nm"),
    "operator": ("Operator", ""),
    "date": ("Date", ""),
}


def _img(path: str | Path | None, caption: str = "") -> str:
    if path is None:
        return ""
    path = Path(path)
    if not path.exists():
        return ""
    b64 = base64.b64encode(path.read_bytes()).decode()
    cap = f"<figcaption>{caption}</figcaption>" if caption else ""
    return f'<figure><img alt="{caption}" src="data:image/png;base64,{b64}">{cap}</figure>'


def _table(df: pd.DataFrame | None, float_fmt: str = "{:.2f}",
           max_rows: int | None = None, scroll_after: int | None = 14) -> str:
    """Render a table. Long ones scroll in place rather than lose rows.

    `max_rows` really does drop rows, so it is only for tables that are a
    ranked top-N by design. Everything else keeps every row: a table that
    silently stops at row 12 is worse than a long one, because nothing on
    the page says the rest exists.
    """
    if df is None or df.empty:
        return "<p class='note'>No data.</p>"
    d = df.head(max_rows) if max_rows else df
    tall = scroll_after is not None and len(d) > scroll_after
    cls = "tablewrap tall" if tall else "tablewrap"
    note = (f"<p class='note'>{len(d)} rows, scroll inside the table.</p>"
            if tall else "")
    num = {c for c in d.columns if pd.api.types.is_numeric_dtype(d[c])
           and not pd.api.types.is_bool_dtype(d[c])}
    head = "".join(f"<th class='num'>{c}</th>" if c in num else f"<th>{c}</th>" for c in d.columns)
    body = []
    for rec in d.to_dict("records"):
        cells = []
        for c in d.columns:
            v = rec[c]
            if isinstance(v, bool):
                cells.append(f"<td>{'yes' if v else '–'}</td>")
            elif c in num and pd.notna(v):
                cells.append(f"<td class='num'>{float_fmt.format(v)}</td>"
                             if isinstance(v, float) else f"<td class='num'>{v}</td>")
            else:
                cells.append(f"<td>{'' if pd.isna(v) else v}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    return (f"<div class='{cls}'><table><thead><tr>{head}</tr></thead>"
            f"<tbody>{''.join(body)}</tbody></table></div>{note}")


def _qc_table(qc: pd.DataFrame) -> str:
    rows = []
    for rec in qc.to_dict("records"):
        v = rec["value"]
        v = f"{v:.2f}" if isinstance(v, float) else v
        pill = ("<span class='pill flag'>review</span>" if rec["flag"]
                else "<span class='pill ok'>ok</span>")
        rows.append(f"<tr><td>{rec['check']}</td><td class='num'>{v}</td>"
                    f"<td>{pill}</td><td class='note'>{rec['note']}</td></tr>")
    return ("<div class='tablewrap'><table><thead><tr><th>Check</th>"
            "<th class='num'>Value</th><th>Status</th><th>Interpretation</th></tr>"
            f"</thead><tbody>{''.join(rows)}</tbody></table></div>")


def _condition_cards(conditions: dict) -> str:
    if not conditions:
        return ("<div class='callout warn'><b>No reaction conditions in the workbook.</b> "
                "Add a <code>Conditions</code> block (total volume, temperature, time, "
                "make-up solvent) and a <code>V (uL)</code> column to each reagent block, "
                "and this section will fill in with in-well concentrations, equivalents "
                "and theoretical yields.</div>")
    cards = []
    for key, value in conditions.items():
        label, unit = CONDITION_LABELS.get(key, (key.replace("_", " ").capitalize(), ""))
        shown = f"{value:g}" if isinstance(value, float) else value
        cards.append(f"<div class='card'><div class='k'>{label}</div>"
                     f"<div class='v'>{shown} {unit}</div></div>")
    return f"<div class='cards'>{''.join(cards)}</div>"


def build_report(
    *,
    results: pd.DataFrame,
    qc: pd.DataFrame,
    amine_summary: pd.DataFrame,
    boron_summary: pd.DataFrame,
    corr: pd.DataFrame,
    figures: dict[str, Path | None],
    reagents: pd.DataFrame,
    out_path: str | Path,
    plate_id: str,
    value: str = "area_pct",
    data_source: str = "",
    conditions: dict | None = None,
    solvent_variation: pd.DataFrame | None = None,
    confounding: pd.DataFrame | None = None,
    peaks: pd.DataFrame | None = None,
    traces: dict | None = None,
    dr_table: pd.DataFrame | None = None,
) -> Path:
    conditions = conditions or {}
    n = len(results)
    hits = results[results.get("hit", False) == True] if "hit" in results else pd.DataFrame()
    syn = (results[results.get("synergy_hit", False) == True]
           if "synergy_hit" in results else pd.DataFrame())

    hit_cols = [c for c in ["well", "amine", "boron", value, "dr", "z_robust", "residual",
                            "product_formula", "product_mw", "theoretical_product_umol"]
                if c in results.columns]
    top = results.sort_values(value, ascending=False)[hit_cols]
    syn_top = (syn.sort_values("residual", ascending=False)[hit_cols]
               if not syn.empty else pd.DataFrame())

    stoich_cols = [c for c in ["well", "amine", "boron", "total_volume_ul", "limiting_reagent",
                               "limiting_umol", "theoretical_product_umol",
                               "theoretical_product_mM", "theoretical_product_mass_mg",
                               "solvent_profile"] if c in results.columns]
    # Down the plate, not alphabetically: A1, A2, ... A12, B1, not A1, A10.
    stoich_table = (plates.sort_by_well(results[stoich_cols])
                    if len(stoich_cols) > 3 else pd.DataFrame())

    flagged = qc[qc["flag"]]
    flag_html = ""
    if not flagged.empty:
        items = "".join(f"<li><b>{r['check']}</b>: {r['note']}</li>"
                        for r in flagged.to_dict("records"))
        flag_html = (f"<div class='callout warn'><b>Plate quality warnings</b>"
                     f"<ul>{items}</ul></div>")

    uv_note = ""
    if "uv_comparable" in results and (~results["uv_comparable"]).any():
        bad = sorted(results.loc[~results["uv_comparable"], "boron"].unique())
        uv_note = (
            "<div class='callout warn'><b>Care when comparing across boron reagents.</b> "
            "The sugar is not UV active, so UV area % rests on the chromophore contributed "
            f"by the boron reagent. In <code>{', '.join(bad)}</code> that chromophore "
            "changes on reaction (alkenyl conjugated to boron in the reagent, isolated "
            "alkyl/alkenyl in the product), so their UV area % is not directly comparable "
            "with the aryl boronic acids. Within a single column the comparison holds.</div>"
        )

    solvent_note = ""
    if confounding is not None and not confounding.empty and confounding["confounded"].any():
        worst = confounding[confounding["confounded"]].iloc[0]
        solvent_note = (
            "<div class='callout warn'><b>Solvent make-up tracks the screening axis.</b> "
            f"The {worst['solvent']} fraction varies by "
            f"{worst['between_level_spread_pct']:.0f} percentage points between levels of "
            f"<code>{worst['factor']}</code>, because the stock solutions are not all in the "
            "same solvent. Part of what reads as a reagent effect may be a solvent effect. "
            "Fixing it is a bench change, not an analysis one: bring the stocks to a common "
            "solvent, or hold the final mixture constant with a make-up solvent.</div>"
        )

    fmt = int(results["plate_format"].iloc[0]) if "plate_format" in results else 96
    plate_html = interactive.plate_map(
        results, reagents, value=value, fmt=fmt, peaks=peaks, traces=traces,
    )

    dr_html = ""
    if dr_table is not None and not dr_table.empty:
        cls = dr_table["dr_class"].value_counts()
        resolved = dr_table[dr_table["dr_class"] == "resolved"]
        bits = [f"<b>{int(cls.get('resolved', 0))}</b> wells resolve two product peaks"]
        if int(cls.get("single_peak", 0)):
            bits.append(f"<b>{int(cls.get('single_peak', 0))}</b> show a single peak")
        if int(cls.get("rt_implausible", 0)):
            bits.append(f"<b>{int(cls.get('rt_implausible', 0))}</b> carry two peaks "
                        f"too far apart to be a diastereomer pair, so no dr is "
                        f"reported for them")
        if int(cls.get("none", 0)):
            bits.append(f"<b>{int(cls.get('none', 0))}</b> show none")
        summary_line = ", ".join(bits) + "."
        if not resolved.empty:
            med = resolved["dr"].median()
            lo, hi = resolved["dr"].min(), resolved["dr"].max()
            drt = resolved["delta_rt_min"].median()
            summary_line += (f" Among the resolved wells dr runs {lo:.1f}–{hi:.1f} "
                             f"(median <b>{med:.1f}</b>), with the pair separated by "
                             f"{drt * 60:.0f} s of retention time on this method.")
        caveat = ""
        if int(cls.get("single_peak", 0)):
            caveat = ("<div class='callout warn'>A single peak is not evidence of a "
                      "single diastereomer: on a 5-minute gradient a pair separated by "
                      "less than the peak width coelutes and integrates as one. Treat "
                      "those wells as <em>dr not determined</em> until a longer method "
                      "separates them.</div>")
        dr_html = f"<p>{summary_line}</p>{caveat}"

    html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Screening {plate_id} — Petasis borono-Mannich</title>
<style>{CSS}</style></head><body><main>

<h1>Screening {plate_id} — Petasis borono-Mannich</h1>
<p class="sub">{n} reactions · constant sugar · 8 amines x 12 boron reagents ·
generated {dt.date.today().isoformat()}{' · ' + data_source if data_source else ''}</p>

{flag_html}
{uv_note}
{solvent_note}

<h2>1. Reaction conditions</h2>
{_condition_cards(conditions)}
{"<p>Per-well amounts derived from the stock concentrations and dispensed volumes. "
 "The three-component coupling is 1:1:1, so the limiting reagent caps the product.</p>"
 + _table(stoich_table) if not stoich_table.empty else ""}

<h2>2. Plate map</h2>
<p>Relative conversion well by well, in true plate geometry: pale yellow is the
lowest well on the plate, deep blue the highest. <b>Hover a well</b> for its two
reagents and the product they were meant to give; <b>click it</b> for the
chromatogram those numbers came from.</p>
{plate_html}

<h2>3. Which reagent works overall</h2>
<p>Marginal effects: each reagent's median across all its partners. This answers
"which amine should I pick", not "which combination is best". Hover a bar for the
structure.</p>
<h3>Amines</h3>
{interactive.reagent_chart(amine_summary, reagents, role='amine', value=value)}
<h3>Boron reagents</h3>
{interactive.reagent_chart(boron_summary, reagents, role='boron', value=value)}

<h2>4. Specific synergies</h2>
<p>A well that is high because its amine and its boron reagent are each good on
their own is not a finding. A robust additive model (median polish)
<code>value ~ grand + effect(amine) + effect(boron)</code> is fitted and the residual
inspected: what that particular combination adds beyond expectation.</p>
{_img(figures.get('residuals'), 'Additive-model residuals. Red: better than predicted; blue: worse.')}
{"<h3>Combinations with positive synergy</h3>" + _table(syn_top, max_rows=15) if not syn_top.empty else ""}

<h2>5. Diastereoselectivity</h2>
<p>The reaction sets a new stereocentre on an already chiral sugar, and the
borono-Mannich is not inherently diastereoselective: two diastereomers are the
expectation, and conditions shift their ratio rather than removing one. dr is the
ratio of UV areas of the two product peaks, and because diastereomers share a
chromophore and an extinction coefficient it is a <em>real molar ratio</em> — the
most trustworthy quantity in this analysis, and the one place where the UV caveat
below does not apply.</p>
{dr_html}
{_img(figures.get('dr'), 'Major:minor diastereomeric ratio per well.')}

<h2>6. Expected products</h2>
<p>Enumerated with RDKit from the reagent SMILES, ranked by measured performance.
MW and the candidate m/z are derived from the structure, never typed in. The SMILES
column is there to be copied straight into a lab notebook or a drawing program.
These are new compounds, so they carry no CAS number; the CAS of the
<em>reagents</em> is in the final table.</p>
{interactive.product_table(results, reagents, max_rows=None)}

<h2>7. Solvent composition</h2>
<p>Stock solutions are not all in the same solvent, so the mixture in a well depends
on which reagents it received.</p>
{_table(solvent_variation) if solvent_variation is not None and not solvent_variation.empty else "<p class='note'>Needs dispensed volumes in the workbook.</p>"}
{_img(figures.get('solvent'), 'Solvent make-up across the screening axis, and against performance.')}

<h2>8. Quality control</h2>
<p>This plate carries no controls, so everything below is internal diagnostics:
it looks for systematic artefacts that would make the map misleading.</p>
<div class="callout warn"><b>A design limitation, not an analysis one.</b> On this
plate each row <em>is</em> an amine and each column <em>is</em> a boron reagent. A
positional drift (thermal gradient, edge evaporation, column-wise dispensing drift)
is therefore mathematically indistinguishable from a real reagent effect: the
gradient statistic below detects that a trend exists, but cannot attribute it. The
two ways to break that confound on future plates are to <b>randomise</b> where
combinations sit on the plate, or to repeat a few combinations at different
positions as <b>internal replicates</b>; at 384 wells there is room for the latter
without giving up screening space.</div>
{_qc_table(qc)}
{_img(figures.get('qc'), 'Row and column drift, edge effect and the effect of precipitate.')}

<h2>9. Structure-reactivity trends</h2>
<p>Correlation of RDKit-computed descriptors against performance. With 8 and 12
levels this generates hypotheses; it does not confirm them.</p>
{_img(figures.get('descriptors'), 'Spearman rho between reagent descriptor and UV area %.')}
{_table(corr, max_rows=14)}

<h2>10. Full ranking</h2>
<p>{len(hits)} wells clear the hit threshold (robust z &ge; 2).</p>
{_table(top)}

<h2>11. Reagents</h2>
{_table(reagents[[c for c in ['role','reagent_id','name','cas','smiles','stock_conc','solvent','volume_ul','mw'] if c in reagents.columns]])}
{_img(figures.get('struct_amine'), 'Amines used in the screen.')}
{_img(figures.get('struct_boron'), 'Boron reagents used in the screen.')}

<footer>
Generated by the <code>D2B_Analysis</code> pipeline. Expected products, formulae and
candidate m/z ([M+H]+, [M+Na]+, and the -H2O / -2H2O cyclisation variants) are
enumerated with RDKit from the SMILES in the design workbook. Underlying data for
every figure is in <code>data/processed/results_long.csv</code>.
</footer>
</main></body></html>"""

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    return out_path
