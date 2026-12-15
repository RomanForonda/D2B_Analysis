"""Paso 1: Excel de diseno -> tablas tidy + productos esperados + plantilla LC-MS.

    python scripts/01_prepare.py
    python scripts/01_prepare.py --layout data/raw/P384_layout.xlsx
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from d2b import chem, layout, lcms  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--layout", default=ROOT / "data/raw/P96_layout_1.xlsx", type=Path)
    ap.add_argument("--sheet", default=None)
    ap.add_argument("--outdir", default=ROOT / "data/processed", type=Path)
    ap.add_argument("--template-dir", default=ROOT / "data/lcms", type=Path)
    args = ap.parse_args()

    print(f"Leyendo {args.layout}")
    lay = layout.read_layout(args.layout, sheet=args.sheet)
    print(f"  formato detectado: {lay.plate_format} pocillos")
    print(f"  reactivos: {len(lay.reagents)}  pocillos: {len(lay.wells)}"
          f"  componentes: {len(lay.plate_map)}")

    reagents = chem.annotate_reagents(lay.reagents)
    reactions = chem.enumerate_reactions(lay.plate_map, lay.reagents)

    ok = reactions["enumeration_ok"].sum()
    print(f"  productos enumerados: {ok}/{len(reactions)}")
    for rec in reactions[~reactions["enumeration_ok"]].to_dict("records"):
        print(f"    ! {rec['well']}: {rec['enumeration_note']}")

    amb = reagents.query("amine_ambiguous_sites > 1") if "amine_ambiguous_sites" in reagents else None
    if amb is not None and not amb.empty:
        print("  aviso: aminas con mas de un N-H posible (se eligio el primero):")
        for rec in amb.to_dict("records"):
            print(f"    - {rec['reagent_id']} {rec['name']}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    lay.save(args.outdir)
    reagents.to_csv(args.outdir / "reagents.csv", index=False)
    reactions.to_csv(args.outdir / "reactions.csv", index=False)

    tmpl = lcms.write_template(reactions, args.template_dir / "TEMPLATE_peaks.csv")
    print(f"\nEscrito en {args.outdir}: reagents.csv, plate_map_long.csv, "
          f"wells.csv, reactions.csv")
    print(f"Plantilla para los picos de LC-MS: {tmpl}")


if __name__ == "__main__":
    main()
