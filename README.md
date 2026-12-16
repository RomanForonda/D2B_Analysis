# D2B_Analysis

Analysis and reporting for **Petasis borono-Mannich** plate screens:
one constant sugar × N amines × N boron reagents.

The pipeline runs from the design workbook to an HTML report with no
manual steps in between.

## Quick start

```bash
py -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
# rainbow-api has an optional C extension; if that line fails on a machine
# without a compiler, install it on its own and it falls back to pure Python:
.venv/Scripts/python.exe -m pip install --no-build-isolation rainbow-api
```

`main.py` runs the whole thing in the right order — inventory check,
workbook, LC-MS import, analysis — and stops at the first failure:

```bash
.venv/Scripts/python.exe main.py --plate-id P001        # .RAW folders -> report
.venv/Scripts/python.exe main.py --simulate             # synthetic data, no LC-MS yet
.venv/Scripts/python.exe main.py --peaks data/lcms/P001_peaks.csv   # already have a peak list
```

Useful flags: `--plot A1,D5,H12` to draw those chromatograms,
`--layout`/`--master` to point at another workbook, `--min-rel` to loosen
or tighten the expected-mass threshold, `--skip-inventory` to save the
check on a rerun. The individual steps below still run on their own; this
only chains them, and makes sure the expected product masses exist before
the importer goes looking for them.

### Where files go, and what they must be called

```
data/raw/    layout_P001.xlsx            the plate's design
             reagents_master_P001.xlsx   its reagent inventory
data/lcms/   <anything>_A1.RAW/          one folder per well
```

**`--plate-id P001` finds those two workbooks by name**: any `.xlsx` in
`data/raw` whose filename names the plate, with `master` or `inventory`
in the name marking the inventory. Templates are skipped. Two files
matching the same plate is an error rather than a guess — picking the
wrong one would not fail, it would quietly analyse a different plate's
design.

**Leading zeros carry no meaning**: `P1`, `P01` and `P001` are one
plate, so `--plate-id P1` finds `layout_P001.xlsx`. The match is on whole
name pieces, not substrings, so `P96_layout_1.xlsx` is *not* taken for
plate `P1`. Whatever you type, the tables, the peak CSV and the report
all adopt **the workbook's own spelling** — write `P1` against a workbook
that says `P001` and you still get `P001_peaks.csv`. They have to agree:
a peak CSV saying `P1` would never join a `reactions.csv` saying `P001`,
and every well would come out unassigned.

**`.RAW` folders are matched on their tail only**, so the prefix is never
read and need not be consistent: `MHC_RFS_KK_I_P01_A1.RAW`,
`MHC_RFS_KK_PO1_A2.RAW` (that one is a letter O) and `A3.RAW` all
resolve, to `A1`, `A2` and `A3`. What matters is that the name **ends in
the well**. A run whose tail is not a well is reported, never silently
dropped.

Because the prefix is ignored, **every `.RAW` folder in the directory is
read as part of this plate**. Keep one plate per directory and point
`--raw data/lcms/P002` at the next one.

The report lands in `reports/report.html`, individual figures in
`reports/figures/`.

## What each step does

**`01_prepare.py`** reads the design workbook and produces:

| File | Contents |
|---|---|
| `data/processed/reagents.csv` | reagents + RDKit descriptors (clogP, TPSA, amine class, migrating-group class, ortho substitution, EWG/EDG counts, UV chromophore) |
| `data/processed/plate_map_long.csv` | one **component** per row: `plate, well, reaction, role, reagent` |
| `data/processed/wells.csv` | one well per row: precipitate, edge, quadrant |
| `data/processed/conditions.csv` | reaction parameters from the Conditions block |
| `data/processed/reactions.csv` | expected product per well: SMILES, formula, MW, candidate m/z |
| `data/processed/stoichiometry.csv` | per-well amounts, concentrations, equivalents, limiting reagent, theoretical yield, solvent make-up |
| `data/lcms/TEMPLATE_peaks.csv` | empty template for the LC-MS peaks |

The product is assembled with RDKit by joining fragments rather than by a
reaction SMARTS, so it works identically for boronic acids and for pinacol
esters, where boron sits inside a ring. Masses for the `-H2O` and `-2H2O`
variants are computed too, in case the adduct cyclises onto the sugar.

**`02_analyze.py`** assigns each peak to a species by mass, labels the two
diastereomers by retention time, normalises, fits the additive model, runs
QC and writes the figures and report.

**`00_make_design_workbook.py`** writes a workbook in exactly the format
the parser expects — to see where things go, or to start a new plate:

It writes **two files**: the plate workbook and the master inventory.

```bash
# start from the reagents and combinations of an existing plate
python scripts/00_make_design_workbook.py --from-existing --plate-id P002

# a fresh 384-well plate with the combinations scattered across it
python scripts/00_make_design_workbook.py --format 384 --plate-id P384-01 --randomize

# another plate against an inventory that already exists
python scripts/00_make_design_workbook.py --format 96 --plate-id P003 --no-master
```

Use `--randomize` whenever you can: it is what lets the QC tell a
positional artefact apart from a reagent effect. Record the `--seed`;
it is printed so the layout can be reproduced exactly.

**`check_inventory.py`** scans every workbook in `data/raw/` and reports
any reagent ID that maps to more than one structure, invalid SMILES, one
compound entered under two IDs, and reagents used at more than one stock
concentration or solvent.

## The design workbook

Three things live in the plate sheet, laid out top to bottom:
**Conditions**, then the **Layout** table, then the **reagent tables**
stacked one under another (sugar, amines, boron reagents) holding just
IDs and volumes. The parser finds each by its
title, so you can move them, but one rule is strict:

> **Every block must be contiguous, and blocks are separated by at least
> one blank row.** A block ends at the first blank row in its first
> column. Leave a gap inside a block and the rows below it are lost.

The plate ID cells are filled **yellow** — it is the one value that must
change on every new plate.

### 1. Reagent blocks

A title cell (`Sugar`, `Boronic acid/Pinacolate`, `Amine`, and also
`Catalyst` or `Additive` if you add them) with this header row directly
underneath:

| ID | Name | CAS | SMILES | M | Solvent | V (uL) |
|----|------|-----|--------|---|---------|--------|
| B02 | Benzeneboronic acid | 98-80-6 | `OB(O)C1=CC=CC=C1` | 1 M | EtOH | 25 |

**`SMILES` is the single source of truth.** There is deliberately no MW
column: molecular weight, formula, exact mass, the expected product and
its candidate m/z, the SMARTS-based classifications (amine class,
migrating-group class, ortho substitution, EWG/EDG counts, UV chromophore)
are all derived from it by RDKit. A hand-typed MW can only drift out of
step with the structure — if you keep one anyway, the pipeline treats it
purely as a cross-check and reports any disagreement.

`V (uL)` is the stock volume dispensed per well; it is what unlocks
in-well concentrations, equivalents and theoretical yields. `Name` and
`CAS` are for humans and traceability; neither feeds a calculation.

### 2. Conditions block

A cell reading `Conditions`, then rows of key / value / unit. **Keep it
contiguous — the block ends at the first blank row.**

| Conditions | | |
|---|---|---|
| Parameter | Value | Unit |
| Reaction volume | 100 | uL |
| Make-up solvent | H2O | |
| Temperature | 60 | C |
| Time | 16 | h |
| Atmosphere | air | |
| Stirring | 600 | rpm |
| Seal | adhesive film | |
| LC-MS method | | |
| LC-MS column | | |
| UV wavelength | 254 | nm |
| Operator | | |
| Date | | |

The LC-MS rows are worth filling in: peak areas from different
chromatographic methods are not comparable, so the plate should carry its
method rather than anyone's memory of it.

Unrecognised keys are kept verbatim and shown in the report, so extra
rows are free.

### 3. The layout — a long table

One row per well, in any position on the sheet:

| Plate | Well | Reaction | Sugar | Amine | Boron | Obs | Note |
|-------|------|----------|-------|-------|-------|-----|------|
| P002 | A1 | R1 | S01 | AM08 | B01 | | |
| P002 | A4 | R1 | S01 | AM03 | B07 | P | heavy ppt at 2 h |
| P002 | A4 | R2 | S01 | AM05 | B02 | | second rxn, same well |

Only `Well` plus one role column are required. A long table expresses
things a plate-shaped grid cannot:

- **a randomised layout**, which is the only way to tell a positional
  artefact apart from a reagent effect;
- **several reactions in one well** — extra rows with a different
  `Reaction`;
- **more factors** — add a `Catalyst` or `Additive` column;
- **384 and 1536 wells**, which are simply more rows.

**Obs codes** — the generated sheet carries this legend beside the table,
and the parser reads the same list, so the two cannot drift apart:

| Code | Meaning |
|------|---------|
| `P` | precipitate |
| `SP` | small precipitate |
| `C` | colour change |
| `G` | gel |

Combine them with commas (`SP, C`). Leave the cell blank when there is
nothing to report — blank means clean, not unknown. Record them all at
the same time point, or the report will correlate incomparable
observations against performance. Anything longer goes in `Note`, which
is free text and is never parsed.

> Older workbooks that put the layout in a **plate-shaped grid**, with
> observations packed into the well cell (`A4, P`), are still read — your
> existing `P96_layout_1.xlsx` parses unchanged. That format is simply no
> longer generated.

### 4. Master reagent inventory

`reagents_master.xlsx` holds what belongs to the **substance** — role, ID,
name, CAS, SMILES, stock concentration, solvent. Each plate workbook
carries only the IDs it used and their volumes:

```bash
.venv/Scripts/python.exe scripts/01_prepare.py \
    --layout data/raw/P002.xlsx --master data/raw/reagents_master.xlsx
```

The point is not saving typing. It makes "which structure is `B05`" a
**single fact**. While every workbook carries its own copy of the SMILES,
nothing stops them diverging, and pooling plates later merges two
different compounds in silence. With one inventory that divergence is not
merely detectable — it is impossible.

Plate values override the master cell by cell, so a plate can change one
reagent's stock concentration or solvent without touching the inventory.
Volumes stay in the plate workbook: a volume belongs to a plate, not to a
substance.

**The cost, and how it is handled.** The master is a living file, so
correcting a SMILES in it would retroactively change what an old plate
claims to have contained. Every run therefore writes an immutable
snapshot to `data/processed/snapshots/` — the reagents exactly as
resolved for that plate, plus a provenance row naming the layout file,
the master file and the timestamp. The master is the current truth; the
snapshot is the historical record of one analysis.

## Running a new plate

Generate a plate workbook with `00_make_design_workbook.py`, or copy an
existing one and rename it, then edit four things:

1. **Plate ID** in the `Plate` column (highlighted yellow). It must be
   unique — it is the key that keeps plates apart once several are
   analysed together.
2. **Reagent blocks**: the IDs used on this plate and the `V (uL)`
   dispensed. Everything else about those reagents lives in the master.
3. **Conditions**: volume, temperature, time, make-up solvent, LC-MS
   method, date, operator.
4. **Layout rows**: which reagents go in each well. Add rows for extra
   reactions in a well; add columns for extra factors.

Any reagent new to the group also gets a row in the master inventory,
with its SMILES. Then:

```bash
.venv/Scripts/python.exe scripts/check_inventory.py                    # IDs still consistent?
.venv/Scripts/python.exe scripts/01_prepare.py --layout data/raw/P002.xlsx --master data/raw/reagents_master.xlsx
.venv/Scripts/python.exe scripts/02_analyze.py --peaks data/lcms/P002_peaks.csv
```

**Keep reagent IDs stable across plates.** If `B05` is one boronic acid on
one plate and a different one on the next, nothing errors at the time and
the two silently merge later. `check_inventory.py` scans every workbook in
`data/raw/` and reports any ID that maps to more than one structure, any
invalid SMILES, and any reagent used at more than one stock concentration
or in more than one solvent.

## Importing Waters .RAW folders directly

When you have the instrument's raw data rather than a MassLynx export —
one `.RAW` folder per well, named with the well at the end
(`MHC_RFS_KK_P01_D5.RAW` → `D5`) — `04_import_waters.py` reads the whole
plate in one pass. It slices the PDA at one wavelength, integrates the
peaks, and attaches the m/z found at each apex.

```bash
# 1. expected products first: the importer searches the spectra for them
.venv/Scripts/python.exe scripts/01_prepare.py

# 2. look before you leap: integrate, draw three wells, write nothing
.venv/Scripts/python.exe scripts/04_import_waters.py data/lcms --plate-id P001 \
    --inspect --plot A1,D5,H12

# 3. write the peak CSV, then analyse as usual
.venv/Scripts/python.exe scripts/04_import_waters.py data/lcms --plate-id P001
.venv/Scripts/python.exe scripts/02_analyze.py --peaks data/lcms/P001_peaks.csv
```

**The integration is ours, not MassLynx's.** Baselines and peak
boundaries are drawn by `d2b/waters.py`, so areas are not interchangeable
with an OpenLynx report. They are internally consistent, which is what
the additive model needs, but **check the chromatograms in
`reports/figures/chromatograms/` against the same wells in MassLynx
before trusting any absolute area.**

**Masses are extracted in targeted mode.** The base peak at a given
retention time is often a fragment or a co-eluting contaminant: in well
A1 here the expected `[M+H]+` sat at 64% of the base peak and was
discarded when only the base peak was kept. So each spectrum is searched
for the masses `reactions.csv` predicts for that well. This cuts both
ways — look for a mass you expect and you will sometimes find it in the
noise — so a candidate must reach `--min-rel` (default **0.10**) of the
base peak, and `mz_rel_intensity` is written out for every hit. Dropping
it to 0.02 on this plate took the matches from 183 to 526, most of them
below 7% of their base peak and with impossible dr values: evidence of
noise being matched, not of products being found.

**Saturation is flagged, not fixed.** A peak reaching the PDA ceiling
(~2.3e6 counts) has an area that understates it by an unknown amount.
On this plate 64 peaks across 47 wells are affected. Dilute and rerun, or
integrate at a wavelength where they absorb less, before reading those
wells quantitatively.

The per-well diagnostics land in `data/lcms/<plate>_peaks_wells.csv`:
peak count, total area, saturation and how many expected masses were
found, one row per run — the place to look when a well seems empty.

## Importing from MassLynx

`03_import_masslynx.py` turns a MassLynx peak export into the canonical
peak CSV. Always look before you leap:

```bash
# what did the reader actually recognise? writes nothing
python scripts/03_import_masslynx.py data/lcms/P002_export.txt --inspect

# write the peak CSV
python scripts/03_import_masslynx.py data/lcms/P002_export.txt --plate-id P002
python scripts/02_analyze.py --peaks data/lcms/P002_peaks.csv
```

It reads both shapes MassLynx produces — a flat table with one header, and
per-sample `Key: value` blocks each followed by their own peak table — and
sniffs the delimiter (tab, comma, semicolon or aligned columns).

**Mapping peaks to wells** is the part that usually breaks. It is tried
three ways, in order:

1. a location column (`1:A,1`, `A,12`, `A1` all parse);
2. a well inside the sample name (`P002_A1`, `20261215-H12`);
3. a MassLynx sample list, via `--sample-list`.

Samples that match none of these — `Blank`, `QC_std_1`, a bare `RUN007` —
are **reported, not dropped**. A peak with no well would otherwise vanish
from the plate map without trace.

If your export uses headings the reader does not know, `--inspect` prints
what it found; extend `COLUMN_ALIASES` in `src/d2b/masslynx.py`.

> **Prefer an export to the printed report.** A report PDF rounds the
> areas, may print only peaks above a threshold — losing exactly the poor
> wells you want to distinguish from "no reaction" — and needs OCR if the
> pages are images. `scripts/inspect_pdf.py` will diagnose a PDF if a
> proper export is genuinely unavailable.

## The schema you need to fill in

The only thing to produce from the LC-MS software is a CSV with **one row
per peak**:

```
plate_id, well, reaction_id, peak_id, rt_min, area_uv, wavelength_nm, mz_observed
```

- `reaction_id` is optional (defaults to `R1`). When you run several
  reactions per well, just fill it in; nothing downstream changes.
- `mz_observed` is optional; without it there is no automatic assignment
  by mass.
- The two diastereomers are two rows assigned to the same species.

When you have the real instrument export, the only code to write is a
function translating it into these columns.

## Reading the UV results

The sugar is not UV active, so `area %` is **not a mass balance**: it rests
on the chromophore contributed by the boron reagent.

- Comparing wells in **the same column** (same boron reagent) is sound.
- Comparing **across** boron reagents carries each one's extinction
  coefficient with it.
- In the alkenyl boron reagents (`B01`, `B03`, `B10`) the chromophore
  *changes* on reaction, because B–C=C conjugation is lost. The report
  flags them.
- **dr is the most trustworthy quantity in the analysis**: the two
  diastereomers share a chromophore and an extinction coefficient, so
  their area ratio is a real molar ratio.

## Two confounds this plate design carries

Both are bench-side issues that the code surfaces rather than fixes.

**Position vs reagent.** Row = amine and column = boron reagent, with no
randomisation and no controls. A positional drift is therefore
indistinguishable from a real reagent effect. Fix by randomising
positions, or by repeating a few combinations at different positions as
internal replicates.

**Solvent vs reagent.** The stocks are not all in the same solvent, so the
water/ethanol ratio in a well depends on which reagents it received — on
the current plate the amines in EtOH give wells at 55% EtOH against 25%
for the rest. The report quantifies the spread and flags it when it tracks
a screening axis. Fix by bringing stocks to a common solvent, or by
holding the final mixture constant with a make-up solvent.

## Scaling to more wells and more reactions per well

Designed in from the start:

- `plates.py` knows 6, 24, 48, 96, 384 and 1536-well formats and infers
  the format from the well IDs. Nothing else hardcodes 8×12.
- `plate_map_long.csv` stores **one component per row**, not a matrix, so
  a well can hold 2 or 7 components and several reactions.
- `reaction_id` runs through the whole path — enumeration, peak
  assignment, results, figures.
- Roles come from the workbook block titles (`ROLE_PATTERNS` in
  `layout.py`): adding a `Catalyst` or `Additive` block needs no parser
  change.

## Tests

```
pytest -q
```

43 tests over the functions where a mistake is silent rather than loud:
the chromatogram downsample, peak integration, the diastereomeric ratio,
and plate and well identity. They use synthetic data whose answer is known
in closed form, so they check numbers, not shapes.

They exist because of two real bugs that shipped. The trace exporter seeded
its accumulator with `NaN`, and `np.maximum(nan, v)` is `nan`, so every one
of the 96 chromatograms in the report was silently all zeros while the file
still had the right length. And `dr` was computed in two places with two
different rules, so a tooltip showed a ratio the diastereoselectivity
section had already rejected. Neither raised anything.

## Reproducing a past result

`requirements.txt` holds loose ranges for setting up a fresh environment.
`requirements.lock` holds the exact versions a given report was generated
with — use it when a number has to be reproducible, since pandas and RDKit
can change results between versions without any error:

```
pip install -r requirements.lock
```
