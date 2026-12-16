"""Interactive, self-contained report widgets: plate map and chromatograms.

Everything here renders to plain HTML, SVG and a little JavaScript with
no runtime dependency and no network access, so the report keeps working
from a USB stick or an email attachment years from now. A plotting
library would be less code today and a broken page later.

Structures are drawn once by RDKit, inlined as SVG, and shown on hover:
`AM07` means nothing while reading a plate map, and the whole point of
hovering is to see what the well actually contains.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import plates, theme

# Structures are drawn at these sizes and scaled by CSS, so one cached
# SVG serves the tooltip and the table.
TOOLTIP_MOL = (190, 150)


def mol_svg(smiles: str | None, size: tuple[int, int] = TOOLTIP_MOL) -> str:
    """One molecule as inline SVG, or an empty string if it cannot be drawn."""
    if not smiles or not isinstance(smiles, str):
        return ""
    try:
        from rdkit import Chem
        from rdkit.Chem.Draw import rdMolDraw2D
    except ImportError:
        return ""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    d = rdMolDraw2D.MolDraw2DSVG(*size)
    opts = d.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 1.4
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    svg = d.GetDrawingText()
    # Strip the XML prolog: this goes inside an HTML document, not a file.
    return svg[svg.index("<svg"):].replace("\n", "")


def _svg_cache(reagents: pd.DataFrame, results: pd.DataFrame) -> dict[str, str]:
    """id -> SVG, for every reagent and every distinct expected product."""
    cache: dict[str, str] = {}
    for rec in reagents.to_dict("records"):
        cache[str(rec["reagent_id"])] = mol_svg(rec.get("smiles"))
    if "product_smiles" in results:
        for rec in results.to_dict("records"):
            key = f"prod:{rec['well']}"
            cache[key] = mol_svg(rec.get("product_smiles"))
    return cache


def _hex(cmap, t: float) -> str:
    r, g, b, _ = cmap(float(np.clip(t, 0, 1)))
    return f"#{int(r*255):02x}{int(g*255):02x}{int(b*255):02x}"


def _ink(cmap, t: float) -> str:
    """Readable text on this cell: the ramp runs pale yellow -> deep blue."""
    r, g, b, _ = cmap(float(np.clip(t, 0, 1)))
    return "#111111" if (0.299 * r + 0.587 * g + 0.114 * b) > 0.55 else "#ffffff"


# ----------------------------------------------------------------- plate map


def plate_map(
    results: pd.DataFrame,
    reagents: pd.DataFrame,
    *,
    value: str = "area_pct",
    fmt: int = 96,
    peaks: pd.DataFrame | None = None,
    traces: dict | None = None,
) -> str:
    """The headline figure: hover a well for its chemistry, click for its trace."""
    nrows, ncols = plates.shape(fmt)
    cmap = theme.cmap_conversion
    svgs = _svg_cache(reagents, results)

    vals = pd.to_numeric(results[value], errors="coerce")
    vmin = float(np.nanmin(vals)) if vals.notna().any() else 0.0
    vmax = float(np.nanmax(vals)) if vals.notna().any() else 1.0
    span = (vmax - vmin) or 1.0

    by_well = {rec["well"]: rec for rec in results.to_dict("records")}
    names = reagents.set_index("reagent_id")["name"].to_dict() if "name" in reagents else {}

    cells = []
    for r in range(nrows):
        cells.append(f"<div class='rowlab'>{plates.row_label(r)}</div>")
        for c in range(ncols):
            well = plates.well_id(r, c)
            rec = by_well.get(well)
            if rec is None:
                cells.append("<div class='cell empty'></div>")
                continue
            v = rec.get(value)
            if v is None or pd.isna(v):
                cells.append(f"<div class='cell empty' data-well='{well}'>–</div>")
                continue
            t = (float(v) - vmin) / span
            amine, boron = rec.get("amine", ""), rec.get("boron", "")
            dr = rec.get("dr")
            dr_txt = f"{dr:.2f}" if dr is not None and pd.notna(dr) else "–"
            flags = []
            if rec.get("precipitate"):
                flags.append("precipitate")
            elif rec.get("small_precipitate"):
                flags.append("light precipitate")
            tip = (
                f"<div class='tip-head'>{well} · {value.replace('_', ' ')} "
                f"<b>{float(v):.1f}</b> · dr {dr_txt}</div>"
                f"<div class='tip-mols'>"
                f"<figure>{svgs.get(amine, '')}"
                f"<figcaption>{amine} {names.get(amine, '')}</figcaption></figure>"
                f"<figure>{svgs.get(boron, '')}"
                f"<figcaption>{boron} {names.get(boron, '')}</figcaption></figure>"
                f"<figure class='prod'>{svgs.get(f'prod:{well}', '')}"
                f"<figcaption>expected product · {rec.get('product_formula', '')} · "
                f"MW {float(rec['product_mw']):.1f}</figcaption></figure>"
                f"</div>"
                + (f"<div class='tip-flag'>{', '.join(flags)}</div>" if flags else "")
            )
            cells.append(
                f"<div class='cell' style='background:{_hex(cmap, t)};color:{_ink(cmap, t)}' "
                f"data-well='{well}' tabindex='0'>"
                f"<span>{float(v):.0f}</span>"
                + ("<i class='ppt'></i>" if flags else "")
                + f"<div class='tip'>{tip}</div></div>"
            )

    head = "<div class='rowlab'></div>" + "".join(
        f"<div class='collab'>{c + 1}</div>" for c in range(ncols)
    )

    # Top of the bar is the high end, so the legend reads the way the eye
    # scans it: best at the top.
    swatches = "".join(
        f"<span style='background:{_hex(cmap, 1 - i / 10)}'></span>" for i in range(11)
    )

    chrom = _chromatogram_panel(peaks, traces, results) if traces else ""

    return f"""
<div class="plate" style="--ncols:{ncols}">
  <div class="plate-row">
    <div class="grid">{head}{''.join(cells)}</div>
    <div class="legend">
      <div class="legend-lab">{value.replace('_', ' ')}</div>
      <div class="legend-bar">
        <div class="legend-swatches">{swatches}</div>
        <div class="legend-ticks"><b>{vmax:.0f}</b><b>{vmin:.0f}</b></div>
      </div>
    </div>
  </div>
</div>
{chrom}
"""


# -------------------------------------------------------------- chromatogram


def _chromatogram_panel(peaks: pd.DataFrame | None, traces: dict,
                        results: pd.DataFrame) -> str:
    """Click a well, see the chromatogram the numbers came from."""
    time = traces.get("time", [])
    if not time:
        return ""

    marks: dict[str, list] = {}
    if peaks is not None and len(peaks):
        for rec in peaks.to_dict("records"):
            w = rec.get("well")
            if not w:
                continue
            marks.setdefault(str(w), []).append({
                "rt": round(float(rec.get("rt_min") or 0), 3),
                "mz": (None if pd.isna(rec.get("mz_observed"))
                       else round(float(rec["mz_observed"]), 1)),
                "sp": (rec.get("species") or ""),
                "a": round(float(rec.get("area_uv") or 0)),
            })

    expected = {}
    for rec in results.to_dict("records"):
        if pd.notna(rec.get("mz_M+H")):
            expected[rec["well"]] = round(float(rec["mz_M+H"]), 1)

    # Open on the best well: the one a chemist would check first anyway.
    start = None
    if "area_pct" in results.columns:
        ranked = results.dropna(subset=["area_pct"]).sort_values(
            "area_pct", ascending=False)
        if len(ranked):
            start = str(ranked["well"].iloc[0])
    if start not in traces.get("wells", {}):
        start = None

    payload = {"time": time, "wells": traces.get("wells", {}), "marks": marks,
               "expected": expected, "wl": traces.get("wavelength_nm", 254),
               "pol": traces.get("ms_polarity", "+"), "start": start}

    return f"""
<div class="chrom" id="chrom">
  <div class="chrom-head">
    <b id="chrom-title">Click a well to see its chromatogram</b>
    <label><input type="checkbox" id="chrom-ms"> show MS total-ion trace</label>
  </div>
  <svg id="chrom-svg" viewBox="0 0 900 260" preserveAspectRatio="none"></svg>
  <div class="chrom-note">UV at <span id="chrom-wl"></span> nm. Triangles mark the
  integrated peaks; filled ones carry a mass this well's chemistry predicts.</div>
</div>
<script id="chrom-data" type="application/json">{json.dumps(payload, separators=(',', ':'))}</script>
<script>{_CHROM_JS}</script>
"""


_CHROM_JS = r"""
(function () {
  var el = document.getElementById('chrom-data');
  if (!el) return;
  var D = JSON.parse(el.textContent);
  var svg = document.getElementById('chrom-svg');
  var title = document.getElementById('chrom-title');
  var msBox = document.getElementById('chrom-ms');
  document.getElementById('chrom-wl').textContent = D.wl;
  var W = 900, H = 260, L = 52, R = 14, T = 14, B = 34, current = null;
  var t0 = D.time[0], t1 = D.time[D.time.length - 1];

  function x(t) { return L + (t - t0) / (t1 - t0) * (W - L - R); }
  function path(arr, lo, hi) {
    var d = '', n = arr.length, span = (hi - lo) || 1;
    for (var i = 0; i < n; i++) {
      var px = L + i / (n - 1) * (W - L - R);
      var py = H - B - ((arr[i] - lo) / span) * (H - T - B);
      d += (i ? 'L' : 'M') + px.toFixed(1) + ' ' + py.toFixed(1);
    }
    return d;
  }
  function esc(s) { return String(s).replace(/[&<>]/g, function (c) {
    return {'&':'&amp;','<':'&lt;','>':'&gt;'}[c]; }); }

  function draw(well) {
    var w = D.wells[well];
    if (!w) { svg.innerHTML = ''; title.textContent = 'No trace for ' + well; return; }
    current = well;
    // Baseline drift can take the detector below zero; floor the axis there
    // rather than clip the trace off the bottom of the panel.
    var uv = w.uv, ymax = Math.max.apply(null, uv) || 1;
    var ymin = Math.min(0, Math.min.apply(null, uv));
    var parts = [];
    // axes
    parts.push('<line class="ax" x1="' + L + '" y1="' + (H - B) + '" x2="' + (W - R) +
               '" y2="' + (H - B) + '"/>');
    parts.push('<line class="ax" x1="' + L + '" y1="' + T + '" x2="' + L +
               '" y2="' + (H - B) + '"/>');
    for (var k = 0; k <= 5; k++) {
      var tv = t0 + (t1 - t0) * k / 5, px = x(tv);
      parts.push('<line class="tick" x1="' + px + '" y1="' + (H - B) + '" x2="' + px +
                 '" y2="' + (H - B + 4) + '"/>');
      parts.push('<text class="lab" x="' + px + '" y="' + (H - B + 16) +
                 '" text-anchor="middle">' + tv.toFixed(1) + '</text>');
    }
    parts.push('<text class="lab" x="' + L + '" y="' + (H - 6) +
               '" text-anchor="start">retention time (min)</text>');
    parts.push('<text class="lab" x="6" y="' + (T + 8) + '">' +
               (ymax / 1000).toFixed(0) + 'k</text>');
    if (msBox.checked && w.ms) {
      var mmax = Math.max.apply(null, w.ms) || 1;
      parts.push('<path class="ms" d="' + path(w.ms, 0, mmax) + '"/>');
    }
    parts.push('<path class="uv" d="' + path(uv, ymin, ymax) + '"/>');

    var ms = D.marks[well] || [], exp = D.expected[well];
    ms.forEach(function (m) {
      var px = x(m.rt);
      if (px < L || px > W - R) return;
      var hit = m.sp && m.sp !== 'unassigned';
      parts.push('<polygon class="pk' + (hit ? ' hit' : '') + '" points="' +
        (px - 4) + ',' + (T - 2) + ' ' + (px + 4) + ',' + (T - 2) + ' ' + px + ',' +
        (T + 6) + '"><title>' + esc('rt ' + m.rt + ' min · area ' + m.a +
        (m.mz ? ' · m/z ' + m.mz : '') + (hit ? ' · ' + m.sp : '')) +
        '</title></polygon>');
      if (hit) {
        parts.push('<line class="pkline" x1="' + px + '" y1="' + (T + 6) + '" x2="' +
                   px + '" y2="' + (H - B) + '"/>');
      }
    });
    svg.innerHTML = parts.join('');
    title.textContent = well + ' — UV ' + D.wl + ' nm' +
      (exp ? '  ·  expected [M+H]+ ' + exp : '');
  }

  document.querySelectorAll('.cell[data-well]').forEach(function (c) {
    c.addEventListener('click', function () {
      document.querySelectorAll('.cell.sel').forEach(function (s) {
        s.classList.remove('sel'); });
      c.classList.add('sel');
      draw(c.getAttribute('data-well'));
      document.getElementById('chrom').scrollIntoView({behavior: 'smooth', block: 'nearest'});
    });
  });
  msBox.addEventListener('change', function () { if (current) draw(current); });

  // Draw something straight away: an empty panel looks broken.
  var first = D.start || Object.keys(D.wells)[0];
  if (first) {
    var cell = document.querySelector('.cell[data-well="' + first + '"]');
    if (cell) cell.classList.add('sel');
    draw(first);
  }
})();
"""


# ----------------------------------------------------------- reagent ranking


def reagent_chart(
    summary: pd.DataFrame,
    reagents: pd.DataFrame,
    *,
    role: str,
    value: str = "area_pct",
) -> str:
    """Median per reagent as bars; hover a bar for the structure."""
    if summary is None or summary.empty:
        return ""
    col = "median" if "median" in summary.columns else summary.columns[1]
    idcol = summary.columns[0]
    info = reagents.set_index("reagent_id")
    vmax = float(pd.to_numeric(summary[col], errors="coerce").max()) or 1.0

    rows = []
    for rec in summary.to_dict("records"):
        rid = str(rec[idcol])
        v = float(rec[col]) if pd.notna(rec[col]) else 0.0
        smiles = info["smiles"].get(rid) if "smiles" in info else None
        name = info["name"].get(rid, "") if "name" in info else ""
        n = rec.get("n", "")
        rows.append(
            f"<div class='bar-row'>"
            f"<div class='bar-id'>{rid}</div>"
            f"<div class='bar-track'><div class='bar-fill' style='width:{100 * v / vmax:.1f}%'></div></div>"
            f"<div class='bar-val'>{v:.1f}</div>"
            f"<div class='tip'><div class='tip-head'>{rid} {name} · median "
            f"<b>{v:.1f}</b>{f' · n={n}' if n != '' else ''}</div>"
            f"<div class='tip-mols'><figure>{mol_svg(smiles)}</figure></div></div>"
            f"</div>"
        )
    return (f"<div class='bars' data-role='{role}'>"
            f"<div class='bars-lab'>median {value.replace('_', ' ')} across partners</div>"
            + "".join(rows) + "</div>")


# ------------------------------------------------------------ product table


def product_table(results: pd.DataFrame, reagents: pd.DataFrame,
                  max_rows: int | None = None) -> str:
    """Every expected product: structure, SMILES, formula, MW, candidate m/z.

    Ranked by measured performance, so the best wells come first, but no
    row is dropped: the product of every well on the plate is here, because
    a well that gave nothing is still a compound you tried to make.
    `max_rows` is for callers that want a short preview.
    """
    cols = ["well", "amine", "boron", "product_smiles", "product_formula",
            "product_mw", "mz_M+H", "area_pct", "dr"]
    have = [c for c in cols if c in results.columns]
    df = results[have].copy()
    if "area_pct" in df:
        df = df.sort_values("area_pct", ascending=False)
    if max_rows:
        df = df.head(max_rows)

    body = []
    for rec in df.to_dict("records"):
        dr = rec.get("dr")
        body.append(
            "<tr>"
            f"<td class='mol'>{mol_svg(rec.get('product_smiles'), (200, 130))}</td>"
            f"<td><b>{rec.get('well','')}</b><br><span class='dim'>"
            f"{rec.get('amine','')} + {rec.get('boron','')}</span></td>"
            f"<td>{rec.get('product_formula','')}</td>"
            f"<td>{float(rec['product_mw']):.2f}</td>"
            f"<td>{float(rec['mz_M+H']):.2f}</td>"
            f"<td>{float(rec['area_pct']):.1f}</td>"
            f"<td>{f'{dr:.2f}' if dr is not None and pd.notna(dr) else '–'}</td>"
            f"<td class='smi'>{_smiles_cell(rec.get('product_smiles'))}</td>"
            "</tr>"
        )
    return (
        "<div class='prodwrap'><table class='prodtab'><thead><tr>"
        "<th>structure</th><th>well</th><th>formula</th><th>MW</th>"
        "<th>[M+H]<sup>+</sup></th><th>area %</th><th>dr</th><th>SMILES</th>"
        "</tr></thead><tbody>" + "".join(body) + "</tbody></table></div>"
        + f"<p class='note'>{len(df)} products, one per well, best first. "
          f"Scroll inside the table.</p>"
        + f"<script>{_COPY_JS}</script>"
    )


def _smiles_cell(smiles: str | None) -> str:
    """The SMILES itself, plus a one-click copy for a lab notebook."""
    if not smiles or pd.isna(smiles):
        return "<span class='dim'>–</span>"
    s = str(smiles)
    esc = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return (f"<code class='smi-txt'>{esc}</code>"
            f"<button class='copy' type='button' data-smiles=\"{esc}\" "
            f"title='Copy this SMILES'>copy</button>")


_COPY_JS = r"""
(function () {
  // Written once; re-running it on a second table would double the handlers.
  if (window.__d2bCopy) return;
  window.__d2bCopy = true;
  document.addEventListener('click', function (ev) {
    var b = ev.target.closest && ev.target.closest('button.copy');
    if (!b) return;
    var text = b.getAttribute('data-smiles'), done = function () {
      var old = b.textContent;
      b.textContent = 'copied';
      b.classList.add('ok');
      setTimeout(function () { b.textContent = old; b.classList.remove('ok'); }, 1200);
    };
    // The report is usually opened from disk, where the async clipboard API is
    // not always allowed, so fall back to the old selection trick.
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(done, legacy);
    } else { legacy(); }
    function legacy() {
      var ta = document.createElement('textarea');
      ta.value = text;
      ta.style.position = 'fixed';
      ta.style.opacity = '0';
      document.body.appendChild(ta);
      ta.select();
      try { document.execCommand('copy'); done(); } catch (e) { ta.focus(); }
      document.body.removeChild(ta);
    }
  });
})();
"""


CSS = """
.plate{margin:18px 0 8px}
.plate .grid{display:grid;grid-template-columns:28px repeat(var(--ncols),1fr);gap:3px}
.collab,.rowlab{font-size:11px;color:#666;display:flex;align-items:center;
  justify-content:center;font-variant-numeric:tabular-nums}
.cell{position:relative;aspect-ratio:1/1;border-radius:3px;display:flex;
  align-items:center;justify-content:center;font-size:11px;cursor:pointer;
  font-variant-numeric:tabular-nums;outline:none}
.cell.empty{background:#f4f4f4;color:#aaa;cursor:default}
.cell.sel{box-shadow:0 0 0 2px #191919}
.cell:focus{box-shadow:0 0 0 2px #257de0}
.cell .ppt{position:absolute;top:3px;right:3px;width:5px;height:5px;border-radius:50%;
  background:#fff;border:1px solid #191919}
.tip{display:none;position:absolute;z-index:40;bottom:calc(100% + 8px);left:50%;
  transform:translateX(-50%);background:#fff;border:1px solid #e0e0e0;border-radius:8px;
  box-shadow:0 8px 28px rgba(0,0,0,.16);padding:10px;width:max-content;max-width:620px;
  color:#191919;text-align:left;pointer-events:none}
.cell:hover .tip,.cell:focus .tip,.bar-row:hover .tip{display:block}
.tip-head{font-size:12px;margin-bottom:6px;white-space:nowrap}
.tip-mols{display:flex;gap:10px}
.tip-mols figure{margin:0;text-align:center}
.tip-mols figcaption{font-size:10px;color:#666;max-width:190px;margin-top:2px}
.tip-mols .prod{border-left:1px solid #eee;padding-left:10px}
.tip-flag{margin-top:6px;font-size:11px;color:#a8500a}
/* Plate grid and its legend side by side; the grid takes the space left over. */
.plate-row{display:flex;align-items:stretch;gap:16px}
.plate-row .grid{flex:1 1 auto;min-width:0}
.legend{flex:0 0 auto;display:flex;flex-direction:column;justify-content:center;
  gap:6px;font-size:11px;color:#666}
.legend-lab{max-width:72px;line-height:1.3}
.legend-bar{display:flex;align-items:stretch;gap:5px;height:150px}
.legend-swatches{display:flex;flex-direction:column;width:13px;
  border:1px solid #e4e4e4;border-radius:2px;overflow:hidden}
.legend-swatches span{flex:1 1 0;display:block}
.legend-ticks{display:flex;flex-direction:column;justify-content:space-between}
.legend-ticks b{font-weight:500;font-variant-numeric:tabular-nums}

.chrom{margin:14px 0 6px;border:1px solid #ececec;border-radius:10px;padding:12px}
.chrom-head{display:flex;justify-content:space-between;align-items:center;
  font-size:13px;margin-bottom:6px}
.chrom-head label{font-size:11px;color:#666;font-weight:400}
.chrom svg{width:100%;height:260px}
.chrom .uv{fill:none;stroke:#257de0;stroke-width:1.2}
.chrom .ms{fill:none;stroke:#f2a600;stroke-width:1;opacity:.8}
.chrom .ax{stroke:#d0d0d0;stroke-width:1}
.chrom .tick{stroke:#d0d0d0;stroke-width:1}
.chrom .lab{font-size:10px;fill:#666}
.chrom .pk{fill:#c9c9c9}
.chrom .pk.hit{fill:#ec4647}
.chrom .pkline{stroke:#ec4647;stroke-width:.7;stroke-dasharray:2 3;opacity:.55}
.chrom-note{font-size:11px;color:#666;margin-top:4px}

.bars{margin:12px 0}
.bars-lab{font-size:11px;color:#666;margin-bottom:6px}
.bar-row{position:relative;display:grid;grid-template-columns:54px 1fr 44px;
  gap:8px;align-items:center;padding:2px 0}
.bar-id{font-size:11px;color:#444;font-variant-numeric:tabular-nums}
.bar-track{background:#f1f1f1;border-radius:3px;height:14px}
.bar-fill{background:#257de0;height:14px;border-radius:3px}
.bar-val{font-size:11px;color:#444;text-align:right;font-variant-numeric:tabular-nums}
.bar-row .tip{bottom:calc(100% + 4px);left:120px}

/* 96 products is a long table: scroll it in place, header pinned. */
.prodwrap{max-height:620px;overflow:auto;border:1px solid #ececec;border-radius:8px;
  margin:10px 0}
.prodwrap thead th{position:sticky;top:0;background:#fff;z-index:2;
  box-shadow:0 1px 0 #e8e8e8}
table.prodtab{width:100%;border-collapse:collapse;font-size:12px}
table.prodtab th{text-align:left;font-weight:500;color:#666;border-bottom:1px solid #e8e8e8;
  padding:6px 8px;font-size:11px}
table.prodtab td{border-bottom:1px solid #f2f2f2;padding:6px 8px;vertical-align:middle;
  font-variant-numeric:tabular-nums}
table.prodtab td.mol{width:210px;padding:2px}
table.prodtab td.mol svg{display:block}
table.prodtab .dim{color:#888;font-size:11px}
table.prodtab td.smi{max-width:260px}
.smi-txt{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:11px;
  line-height:1.35;color:#333;word-break:break-all;display:block;
  -webkit-user-select:all;user-select:all}
button.copy{margin-top:4px;font:inherit;font-size:11px;padding:2px 7px;cursor:pointer;
  border:1px solid #d8d8d8;border-radius:4px;background:#fafafa;color:#444}
button.copy:hover{background:#f0f0f0}
button.copy.ok{border-color:#1b64ae;color:#1b64ae}
"""


def load_traces(path: str | Path) -> dict | None:
    """The chromatograms written by 04_import_waters.py, if they exist."""
    path = Path(path)
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        return None
