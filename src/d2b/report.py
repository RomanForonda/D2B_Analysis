"""Informe HTML autocontenido (las figuras van embebidas en base64)."""

from __future__ import annotations

import base64
import datetime as dt
from pathlib import Path

import pandas as pd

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
.pill { display:inline-block; padding:1px 8px; border-radius:999px; font-size:12px;
  font-weight:600; }
.ok   { background:#e6f6ea; color:#0b6b22; }
.flag { background:#fff2d9; color:#8a5a00; }
footer { color:#666; font-size:12.5px; margin-top:56px; padding-top:16px;
  border-top:1px solid #e8e8e8; }
code { background:#f4f4f4; padding:1px 5px; border-radius:4px; font-size:12.5px; }
"""


def _img(path: str | Path, caption: str = "") -> str:
    path = Path(path)
    if not path.exists():
        return ""
    b64 = base64.b64encode(path.read_bytes()).decode()
    cap = f"<figcaption>{caption}</figcaption>" if caption else ""
    return f'<figure><img alt="{caption}" src="data:image/png;base64,{b64}">{cap}</figure>'


def _table(df: pd.DataFrame, float_fmt: str = "{:.2f}", max_rows: int | None = None) -> str:
    if df is None or df.empty:
        return "<p class='note'>Sin datos.</p>"
    d = df.head(max_rows) if max_rows else df
    num = {c for c in d.columns if pd.api.types.is_numeric_dtype(d[c])
           and not pd.api.types.is_bool_dtype(d[c])}
    head = "".join(
        f"<th class='num'>{c}</th>" if c in num else f"<th>{c}</th>" for c in d.columns
    )
    body = []
    for rec in d.to_dict("records"):
        cells = []
        for c in d.columns:
            v = rec[c]
            if c in num and pd.notna(v):
                cells.append(f"<td class='num'>{float_fmt.format(v)}</td>"
                             if isinstance(v, float) else f"<td class='num'>{v}</td>")
            elif isinstance(v, bool):
                cells.append(f"<td>{'si' if v else '-'}</td>")
            else:
                cells.append(f"<td>{'' if pd.isna(v) else v}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    return (f"<div class='tablewrap'><table><thead><tr>{head}</tr></thead>"
            f"<tbody>{''.join(body)}</tbody></table></div>")


def _qc_table(qc: pd.DataFrame) -> str:
    rows = []
    for rec in qc.to_dict("records"):
        v = rec["value"]
        v = f"{v:.2f}" if isinstance(v, float) else v
        pill = ("<span class='pill flag'>revisar</span>" if rec["flag"]
                else "<span class='pill ok'>ok</span>")
        rows.append(f"<tr><td>{rec['check']}</td><td class='num'>{v}</td>"
                    f"<td>{pill}</td><td class='note'>{rec['note']}</td></tr>")
    return ("<div class='tablewrap'><table><thead><tr><th>Chequeo</th>"
            "<th class='num'>Valor</th><th>Estado</th><th>Interpretacion</th></tr>"
            f"</thead><tbody>{''.join(rows)}</tbody></table></div>")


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
) -> Path:
    n = len(results)
    hits = results[results.get("hit", False) == True] if "hit" in results else pd.DataFrame()
    syn = (results[results.get("synergy_hit", False) == True]
           if "synergy_hit" in results else pd.DataFrame())

    hit_cols = [c for c in ["well", "amine", "boron", value, "dr", "z_robust",
                            "residual", "product_formula", "product_mw"]
                if c in results.columns]
    top = results.sort_values(value, ascending=False)[hit_cols]
    syn_top = (syn.sort_values("residual", ascending=False)[hit_cols]
               if not syn.empty else pd.DataFrame())

    flagged = qc[qc["flag"]]
    flag_html = ""
    if not flagged.empty:
        items = "".join(f"<li><b>{r['check']}</b>: {r['note']}</li>"
                        for r in flagged.to_dict("records"))
        flag_html = (f"<div class='callout warn'><b>Avisos de calidad de placa</b>"
                     f"<ul>{items}</ul></div>")

    uv_note = ""
    if "uv_comparable" in results and (~results["uv_comparable"]).any():
        bad = sorted(results.loc[~results["uv_comparable"], "boron"].unique())
        uv_note = (
            "<div class='callout warn'><b>Cuidado al comparar entre boronicos.</b> "
            "El azucar no es UV-activo, asi que el %area UV descansa en el cromoforo "
            "que aporta el reactivo de boro. En "
            f"<code>{', '.join(bad)}</code> ese cromoforo cambia al reaccionar "
            "(alquenilo conjugado con boro frente a alquilo/alquenilo aislado en el "
            "producto), de modo que su %area no es directamente comparable con el de "
            "los boronicos arilicos. Dentro de una misma columna la comparacion si "
            "es valida.</div>"
        )

    html = f"""<!DOCTYPE html>
<html lang="es"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Screening {plate_id} — Petasis borono-Mannich</title>
<style>{CSS}</style></head><body><main>

<h1>Screening {plate_id} — Petasis borono-Mannich</h1>
<p class="sub">{n} reacciones · azucar constante · 8 aminas x 12 reactivos de boro ·
generado el {dt.date.today().isoformat()}{' · ' + data_source if data_source else ''}</p>

{flag_html}
{uv_note}

<h2>1. Mapa de la placa</h2>
<p>Conversion relativa pocillo a pocillo, con la geometria fisica de la placa.
Cada fila es una amina y cada columna un reactivo de boro.</p>
{_img(figures.get('heatmap'), 'Porcentaje de area UV asignada al producto de Petasis.')}

<h2>2. Que reactivo funciona en general</h2>
<p>Efectos marginales: la mediana de cada reactivo sobre todas sus parejas.
Responde "que amina elegir", no "que combinacion es la mejor".</p>
{_img(figures.get('marginals'), 'Mediana por reactivo con los pocillos individuales superpuestos.')}
<h3>Aminas</h3>
{_table(amine_summary)}
<h3>Reactivos de boro</h3>
{_table(boron_summary)}

<h2>3. Sinergias especificas</h2>
<p>Un pocillo alto porque su amina y su boronico son buenos por separado no es un
hallazgo. Se ajusta un modelo aditivo robusto (median polish)
<code>valor ~ global + efecto(amina) + efecto(boronico)</code> y se mira el residuo:
lo que la combinacion concreta aporta por encima de lo esperado.</p>
{_img(figures.get('residuals'), 'Residuos del modelo aditivo. Rojo: mejor de lo previsto; azul: peor.')}
{"<h3>Combinaciones con sinergia positiva</h3>" + _table(syn_top, max_rows=15) if not syn_top.empty else ""}

<h2>4. Diastereoselectividad</h2>
<p>La reaccion crea un centro estereogenico nuevo sobre un sustrato ya quiral, de
modo que cada pocillo da dos diastereomeros. La dr se calcula como el cociente de
areas UV de los dos picos asignados al producto: al compartir cromoforo y
coeficiente de extincion, es la magnitud <em>mas</em> fiable de todo el analisis.</p>
{_img(figures.get('dr'), 'Relacion diastereomerica mayor:menor por pocillo.')}

<h2>5. Control de calidad</h2>
<p>Esta placa no lleva controles, asi que todo lo de abajo es diagnostico interno:
busca artefactos sistematicos que harian malinterpretar el mapa.</p>
<div class="callout warn"><b>Limitacion de diseno, no del analisis.</b> En esta placa
cada fila <em>es</em> una amina y cada columna <em>es</em> un boronico. Por tanto una
deriva posicional (gradiente termico, evaporacion de borde, deriva del pipeteo por
columnas) es matematicamente indistinguible de un efecto real del reactivo: el
estadistico de gradiente de abajo detecta que existe la tendencia, pero no puede
atribuirla. Las dos formas de romper esa confusion en placas futuras son
<b>aleatorizar</b> la posicion de las combinaciones en la placa, o repetir unas pocas
combinaciones en posiciones distintas como <b>replicas internas</b>; con 384 pocillos
sobra sitio para lo segundo sin perder espacio de cribado.</div>
{_qc_table(qc)}
{_img(figures.get('qc'), 'Deriva por fila y columna, efecto borde y efecto del precipitado.')}

<h2>6. Tendencias estructura-reactividad</h2>
<p>Correlacion de los descriptores calculados con RDKit frente al rendimiento.
Con 8 y 12 niveles esto genera hipotesis; no las confirma.</p>
{_img(figures.get('descriptors'), 'Spearman rho entre descriptor del reactivo y % area UV.')}
{_table(corr, max_rows=14)}

<h2>7. Ranking completo</h2>
<p>{len(hits)} pocillos superan el umbral de hit (z robusto &ge; 2).</p>
{_table(top, max_rows=30)}

<h2>8. Reactivos</h2>
{_table(reagents[[c for c in ['role','reagent_id','name','cas','smiles','mw'] if c in reagents.columns]])}
{_img(figures.get('struct_amine'), 'Aminas del screening.')}
{_img(figures.get('struct_boron'), 'Reactivos de boro del screening.')}

<footer>
Generado por el pipeline de <code>D2B_Analysis</code>. El producto esperado, su
formula y sus m/z candidatos ([M+H]+, [M+Na]+, y las variantes -H2O / -2H2O por
ciclacion) se enumeran con RDKit a partir de los SMILES del Excel de diseno.
Los datos crudos de cada figura estan en <code>data/processed/results_long.csv</code>.
</footer>
</main></body></html>"""

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    return out_path
