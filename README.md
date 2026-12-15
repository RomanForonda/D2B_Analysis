# D2B_Analysis

Analysis and reporting for **Petasis borono-Mannich** plate screens:
one constant sugar × N amines × N boron reagents.

The pipeline runs from the design workbook to an HTML report with no
manual steps in between.

## Quick start

```bash
py -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt

.venv/Scripts/python.exe scripts/01_prepare.py            # workbook -> tables + expected products
.venv/Scripts/python.exe scripts/02_analyze.py --simulate # whole pipeline on synthetic data
.venv/Scripts/python.exe scripts/02_analyze.py --peaks data/lcms/P001_peaks.csv
```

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

**`00_make_design_workbook.py`** (optional) writes a workbook in exactly
the format the parser expects — useful to see where things go, or to start
a new plate, including 384.

## The design workbook

Three things live in the sheet; the parser finds each by its title, so
exact positions do not matter.

### 1. Reagent blocks

A title cell (`Sugar`, `Boronic acid/Pinacolate`, `Amine`, and also
`Catalyst` or `Additive` if you add them) with this header row directly
underneath:

| ID | Name | CAS | SMILES | M | Solvent | V (uL) | MW |
|----|------|-----|--------|---|---------|--------|----|
| B02 | Benzeneboronic acid | 98-80-6 | `OB(O)C1=CC=CC=C1` | 1 M | EtOH | 25 | 121.93 |

`SMILES` is the source of truth — structures are drawn from it. `V (uL)`
is the stock volume dispensed per well; it is what unlocks in-well
concentrations, equivalents and theoretical yields.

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
| Operator | | |
| Date | | |

Unrecognised keys are kept verbatim and shown in the report, so extra
rows are free.

### 3. Plate grid

Plate ID in the corner, boron IDs along the top, amine IDs down the side,
well IDs in the cells. Visual observations go after a comma: `A4, P`
(precipitate), `D9, SP` (small precipitate).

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
