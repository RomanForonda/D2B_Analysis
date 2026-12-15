"""Diagnose a MassLynx report PDF before writing a parser for it.

MassLynx reports are laid out by a template that varies between
instruments and methods, so the parser has to be fitted to YOUR report
rather than guessed. Run this first and send the output:

    python scripts/inspect_pdf.py data/lcms/P002_report.pdf
    python scripts/inspect_pdf.py data/lcms/P002_report.pdf --page 3 --dump-words

It answers the three questions that decide whether this is easy or hard:

  1. Is the text extractable, or is the page an image? An image-only
     report needs OCR, which is a different and much worse project.
  2. Does each page carry the sample/well name? Without it the areas
     cannot be mapped back to the plate.
  3. Are the peak tables real tables (ruled lines) or just aligned text?
     The two need different extraction strategies.
"""

from __future__ import annotations

import argparse
import re
from collections import Counter
from pathlib import Path

import pdfplumber

# Things worth spotting automatically in a MassLynx report.
PATTERNS = {
    "sample_name": re.compile(r"(?i)\b(sample|sample\s*id|sample\s*name)\b\s*[:\t ]"),
    "well_like": re.compile(r"\b([A-H]|1[0-6]|[A-P])\s*,?\s*0?\d{1,2}\b"),
    "retention_time": re.compile(r"(?i)\b(rt|retention\s*time)\b"),
    "area": re.compile(r"(?i)\barea\b"),
    "height": re.compile(r"(?i)\bheight\b"),
    "mass_mz": re.compile(r"(?i)\b(m/z|mass|da)\b"),
    "wavelength": re.compile(r"(?i)\b\d{3}\s*nm\b"),
    "percent_area": re.compile(r"(?i)%\s*area|area\s*%"),
}


def describe_page(page, index: int, verbose: bool) -> dict:
    text = page.extract_text() or ""
    words = page.extract_words() or []
    tables = page.find_tables() or []
    info = {
        "page": index + 1,
        "chars": len(page.chars),
        "words": len(words),
        "images": len(page.images),
        "ruled_tables": len(tables),
        "text_chars": len(text),
    }
    info["hits"] = sorted(name for name, rx in PATTERNS.items() if rx.search(text))
    return info


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pdf", type=Path)
    ap.add_argument("--page", type=int, help="show this page in full (1-based)")
    ap.add_argument("--dump-words", action="store_true",
                    help="print every word with its coordinates, for column fitting")
    ap.add_argument("--max-pages", type=int, default=5,
                    help="how many pages to summarise (default 5)")
    args = ap.parse_args()

    if not args.pdf.exists():
        raise SystemExit(f"Not found: {args.pdf}")

    with pdfplumber.open(args.pdf) as pdf:
        n = len(pdf.pages)
        print(f"{args.pdf.name}: {n} page(s)\n")

        if args.page:
            page = pdf.pages[args.page - 1]
            text = page.extract_text() or ""
            print(f"=== page {args.page} text ===")
            print(text if text.strip() else "(no extractable text — this page is an image)")

            tables = page.extract_tables() or []
            for t, table in enumerate(tables, 1):
                print(f"\n=== page {args.page} ruled table {t} ===")
                for row in table[:25]:
                    print(" | ".join("" if c is None else str(c).strip() for c in row))

            if args.dump_words:
                print(f"\n=== page {args.page} words (x0, top, text) ===")
                for w in page.extract_words():
                    print(f"{w['x0']:7.1f} {w['top']:7.1f}  {w['text']}")
            return

        summaries = [describe_page(p, i, False) for i, p in enumerate(pdf.pages[: args.max_pages])]
        print(f"{'page':>5} {'chars':>7} {'words':>7} {'images':>7} {'tables':>7}  found")
        for s in summaries:
            print(f"{s['page']:>5} {s['chars']:>7} {s['words']:>7} {s['images']:>7} "
                  f"{s['ruled_tables']:>7}  {', '.join(s['hits']) or '-'}")

        text_pages = sum(1 for s in summaries if s["chars"] > 50)
        print()
        if text_pages == 0:
            print("VERDICT: no extractable text — the report is images. This needs OCR,")
            print("which is slow and error-prone on numbers. Strongly prefer getting a")
            print("peak-table export out of MassLynx instead.")
        else:
            print(f"VERDICT: text extractable on {text_pages}/{len(summaries)} pages. "
                  "A parser is feasible.")
            if not any("sample_name" in s["hits"] for s in summaries):
                print("WARNING: no obvious sample/well name found. Without one, areas")
                print("cannot be mapped to wells — check how samples are identified.")

        print(f"\nNext: python scripts/inspect_pdf.py {args.pdf} --page 1")
        print(f"      python scripts/inspect_pdf.py {args.pdf} --page 1 --dump-words")


if __name__ == "__main__":
    main()
