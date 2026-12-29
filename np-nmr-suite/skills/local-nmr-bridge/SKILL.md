---
name: local-nmr-bridge
description: >-
  Unified local NMR bridge for natural-product isolation & structure elucidation
  supporting BOTH MestReNova 14 (.mnova via headless CLI) and raw/processed Bruker
  folders (pdata 1r/2rr and raw fid/ser + NUS-IST in pure Python), zero-Python-setup
  via `uv run`. Use whenever analyzing, zooming, verifying weak 2D cross-peaks
  (HSQC/HMBC/COSY/NOESY), probing signed SNR/t1-noise, running fast Mnova
  NMRPredictor checks, OR generating publication-clean SI 1D 1H/13C spectra
  (spec-guided or auto peak-picking & valley-split 1H integration, hidden title/1D
  Y-axis/impurity grey ticks, clean 1D _NMR.txt export, 300 dpi PNG, saved as new
  versioned .mnova without overwriting source files). Pairs seamlessly with sibling
  skill `nmr-pub-curator`.
---

# Local Dual-Engine NMR Bridge (`v1.2.0` — Zero-Python `uv run` Edition)

Let `<skill_dir>` denote the directory containing this `SKILL.md`.
- Entry script: `<skill_dir>/scripts/nmr_bridge.py` (PEP 0723 self-contained; run with **`uv run`** — no system Python or manual `pip install` needed!).
- Sibling curator CLI: `<skill_dir>/../nmr-pub-curator/scripts/nmr_pub_cli.py`
- Single-source JSON schema: `<skill_dir>/../nmr-pub-curator/references/schema_v1.json`

## Mandatory Token-Saving & Zero-Junk Workflow (3 Tiers)

Follow this strict escalation order to minimize token/quota usage and avoid cluttering project folders:

1. **Tier 1 — Compact Summary (`summary`, 0 project files, ~0.6–2 KB JSON)**:
   - Run `summary` WITHOUT `--out-dir` and WITHOUT `--full` first. It prints compact single-line JSON (~95% smaller than raw dump) with all 1H multiplets/J/H-counts, 13C peaks, solvent calibration offset, and 2D metadata/peaks.
   - Only pass `--full` if unrounded raw fields/UUIDs are genuinely required.
2. **Tier 2 — Batch Numerical Probe (`probe --targets "..."`, 0 project files, 0 image tokens)**:
   - **Batch 10–30 candidate correlations into ONE single CLI call** using `--targets "label1=f2:f1, label2=f2:f1, ..."` (F2:F1 = H:C for HSQC/HMBC, H2:H1 for COSY/NOESY).
   - Never loop single-point `probe` calls one by one.
   - All temp files and Bruker `.npz` caches stay inside the OS temp directory (`antigravity_nmr_cache`) and transient files auto-clean.
3. **Tier 3 — Selective Visual Zoom (`zoom`, writes ONLY the single PNG)**:
   - Render a zoomed 2D PNG and inspect with `read_file` **ONLY for genuinely overlapped, weak, or `t1_warn: true` ambiguous regions** (typically 1–2 targeted plots, never bulk-rendering clean obvious signals).
   - Omit `--out-dir` unless the user wants to keep the PNG in their project folder.

## Engine Routing Rules

1. **`.mnova` file (manually phased/referenced)** → `mnova_bridge.qs` via `MestReNova.exe -nogui`:
   - Auto-discovers MestReNova via `--mnova-exe`, `MNOVA_EXE`, `PATH`, Windows Registry `App Paths`, and common `C:/D:/E:` install paths.
   - Reads 2D real matrices directly (`spec.real(F1_pt, F2_pt)`) **even when `stored_peaks == 0`** (manual 2D peak picking in Mnova is NOT required).
   - Serialized by a local lockfile; **never kills a running Mnova GUI** (if `MNOVA_GUI_RUNNING` is returned, ask the user to close Mnova GUI or point to the raw Bruker folder instead).
2. **Bruker directory (with or without `1r`/`2rr`, including NUS `ser + nuslist`)** → pure-Python `bruker_engine.py`:
   - Prefers `pdata/1/1r` & `2rr`; transparently falls back to `GRPDLY`-corrected 1D FFT or 2D FFT / NUS-IST (QF COSY/HMBC, Echo-Antiecho HSQC, phase-sensitive States-TPPI NOESY).
   - **Works even without Mnova installed, or while Mnova GUI is open**.

## 6 Atomic Commands (Always Run via `uv run`)

### 0. Environment Health Check (`doctor`, 0 files written)
```powershell
uv run "<skill_dir>/scripts/nmr_bridge.py" doctor --pretty
```
Checks Python/uv, pure-Python Bruker engine packages, and MestReNova auto-discovery (`mnova+bruker` vs `bruker_only`).

### 1. Compact Summary (0 files written)
```powershell
uv run "<skill_dir>/scripts/nmr_bridge.py" summary "<source_mnova_or_bruker_dir>"
```

### 2. Single-Launch Batch Multi-Point SNR & `t1`-Noise Probe (0 files, 0 image tokens)
```powershell
uv run "<skill_dir>/scripts/nmr_bridge.py" probe "<source>" --type HMBC --targets "H16_C17=3.80:205.5, H14_C17=4.13:205.5, ctrl=7.35:115.0"
```
(For NOESY/COSY, use narrower windows e.g. `--f1-window 0.10 --f2-window 0.10`.)

### 3. Selective Zoomed 1D/2D PNG (writes ONLY the PNG; omit `--out-dir` to keep project folder clean)
```powershell
uv run "<skill_dir>/scripts/nmr_bridge.py" zoom "<source>" --type HMBC --h-range 6.0,7.5 --c-range 100,175 --threshold-scale 0.6
```
(Add `--out-dir "<dir>"` only when persisting a figure in a project folder; add `--dim 1 --type 1H --h-range 3.0,5.0` for 1D zoom.)

### 4. Fast Empirical Shift Pre-Screening (0 files written; requires Mnova NMRPredict license)
```powershell
uv run "<skill_dir>/scripts/nmr_bridge.py" predict --smiles "<SMILES>"
```

### 5. Publication-Clean SI 1D ¹H/¹³C + Clean 2D Bundle (`analyze-1d`)
Generates SI-ready 1D+2D spectra (**raw top-left titles hidden on 1D & 2D**, **1D right-side Y-axis hidden while keeping 2D F1 ppm axis**, ¹H 2 dp / ¹³C 1 dp, **all 3 multiplet J-box/curve/label flags OFF**, **grey `Impurity`/`CS_Ref`/`Artifact` ticks removed by default**, compact symmetric 1D zoom + **2D F2/F1 axes auto-matched to the compound's 1D ¹H/¹³C ranges without any 2D peak/integral clutter**, ¹³C compound peaks scaled to ~3/4 plot height excluding solvent), exports clean 3-line 1D **`*_NMR.txt`** (or `<id>_NMR_v1.txt` when `--file-tag NMR`) + **300 dpi whitespace-trimmed PNGs for ALL 1D & 2D pages** (via vector PDF + PyMuPDF), and saves a **brand-new versioned `.mnova` copy** (combining 1D + 2D even from Bruker folders!) — **never overwrites source `.mnova`**. Automatically invoked by `nmr-pub-curator run-all` into `<OUT_DIR>/NMR/` when `nmr_source_path` and Mnova are present.

```powershell
# RECOMMENDED (Post-elucidation spec-guided SI 1D+2D): auto-reads nmr_source_path from <id>_spec.json,
# splits adjacent CH3/CH2/CH at real 1D valleys, frames 2D pages to match 1D ranges (0 2D peak clutter),
# and outputs *_NMR_v1.mnova + clean 1D *_NMR_v1.txt + 300 dpi 1D/2D PNGs:
uv run "<skill_dir>/scripts/nmr_bridge.py" analyze-1d --spec "<id>_spec.json" --out-dir "<project>/发文级数据整理/<id>/NMR" --file-tag NMR --png --dpi 300

# Standalone raw Bruker sample folder or .mnova (without spec.json):
uv run "<skill_dir>/scripts/nmr_bridge.py" analyze-1d "<bruker_dir_or_mnova>" --out-dir "<project>/发文级数据整理/<id>/NMR" --ref-ppm 5.99 --ref-h 1 --png --dpi 300
```

Key options & guardrails for `analyze-1d` (`bridge v1.8.0`):
- **Spec-guided mode (`--spec <id>_spec.json` or `series_spec.json --compound-id <id>`)**: ALWAYS prefer this mode once preliminary elucidation is done!
  - **¹H**: rigid first-order multiplet cores (`d`/`t`/`q`/`dd` never sliced in half), broad exchangeable `OH`/`NH` (`br s`) anti-bridging, aliphatic grease (`1.255`/`0.880`) & water-side tight guards, auto-skip of giant water-buried brackets (`skipped_water_buried`), downfield `9–15 ppm` NH/OH/CHO anti-clipping (essential for DMSO-d₆), optional exact `integral_overrides_1h` in `spec.json`, Style-1 peak filtering (keeps only real split multiplet lines strictly inside active compound brackets, capping dense complex `m` labels at `≤4` apices and excluding TMS from poisoning intensity cutoffs), and automatic dilute-sample vertical zoom (`~70%` height with `-14%` bottom breathing room so integral labels never touch the baseline).
  - **¹³C**: automatic `Metabonomics` auto-phasing on raw Bruker `fid` imports; multiplet-aware `±3.0 ppm` solvent center detection (immune to isolated protic impurities like MeOH `48.44 ppm`) with exact 3-arg `Ref.Shift(old, new)` + post-process verification; empty-`BC.algorithm` guard + post-process `Whittaker` baseline verification (prevents U-shaped baseline bowls when re-processing `.mnova` stacks); adaptive dilute-sample GSD rescue + strict `≥4.0σ` real-matrix apex rescue (captures real carbons dwarfed by 100× lipids without ever fabricating `<4σ` noise); `¹³C–¹⁹F`/`¹³C–³¹P` resolved doublet-arm claiming (`≥0.06 ppm`), zero-wipeout fallback guard, spec-informed horizontal framing (never clips downfield carbonyls/HMBC F1), and single center solvent peak label (`77.2 CDCl3` / `39.5 DMSO` / `49.0 MeOD`).
  - **Smart deduplication, 2D sync & cleanup**: auto-removes DEPT-only/redundant stacked `13C+DEPT` pages (`--include-dept` to keep) AND deduplicates redundant copies of identical `1H`/`13C`/`2D` pages (`--keep-duplicates` to keep); skips re-referencing if solvent or TMS is already calibrated (unless `--spec` proves unreferenced shift); synchronizes unreferenced 2D `F1`/`F2` axes with the exact 1D referencing shift so 2D cross-peaks align 100% with linked external 1D traces; applies `Whittaker` baseline only to phase-sensitive 2D (`HSQC`/`NOESY`/`ROESY`/`TOCSY`), normalizes fat/crushed 2D contours, and frames HSQC F1 tightly to protonated carbons (`docRanges.c_hsqc`).
- **Standalone normalization (no `--spec`)**: pass `--ref-ppm <δ> --ref-h <N>` (anchoring an isolated 1H signal) or `--total-h <N>` from molecular formula.
- **Preservation by default**: on `.mnova` inputs with existing manual peaks/integrals, `analyze-1d` preserves them unless `--force` is passed (or when `--spec` detects incomplete ad-hoc 1H peaks `<50%` of spec protons, in which case full SI 1H peaks are picked on the NEW copy only; 2D pages receive clean SI title-hiding & 1D-matched framing only, with zero 2D peak picking or integration).
- **Optional flags**: `--pdf` (keep multi-page vector PDF alongside 300 dpi PNGs), `--dpi 300` (240/300/600), `--no-2d` (1D only), `--file-tag NMR`, `--no-txt`, `--min-rel-peak 0.015`, `--keep-impurities`, `--include-dept`, `--show-title`, `--show-yaxis`, `--range-1h`, `--range-13c`, `--no-save-mnova`.
- **Default SI delivery folder**: save under `<active_project>/发文级数据整理/` (or user-specified SI folder), visually spot-check the 300 dpi PNG(s) with `read_file`, and verify source `.mnova` size/mtime are unchanged.

## Scientific & Integrity Guardrails
- For raw Bruker `fid`/`ser` reconstructions, shifts are referenced to spectrometer `SFO1`/`O1` (~0.03–0.05 ppm off from `CDCl3` 7.26 / 77.16); always cross-check the residual solvent peak before reporting publication shifts.
- Do not assign complex polycyclic diastereomers using empirical `predict` alone; use phase-sensitive NOESY + RDKit 3D/Karplus + DFT GIAO/DP4+.

## Default Auto-Export & Validation on Complete 2D Elucidation
Whenever a 2D NMR structure elucidation reaches a **complete, confirmed structure and 1D/2D assignment** (do **NOT** auto-export for unresolved mixtures, 1D-only quick checks, or undetermined topologies — never fabricate assignments):
1. **Automatically (without waiting for the user to ask)** save ONE clean single-source `<id>_spec.json` in the compound's working/output directory (never inside raw Bruker folders), conforming to `<skill_dir>/../nmr-pub-curator/references/schema_v1.json`:
   - Always include `"nmr_source_path"` pointing to the source `.mnova` or Bruker directory.
   - If a `.cif` or verified MMFF94/DFT 3D `.sdf`/`.xyz` conformer was used, record it in `"structure_3d_path"`.
   - Include 2–4 publication-ready English `"elucidation_paragraphs"` (planar topology + key HMBC/COSY + relative stereochemistry NOESY/J-coupling).
   - **Preserve ALL clean observed HMBC correlations in `rows[*].hmbc_all`** (do **NOT** pre-prune upstream to 12–18 arrows!): `nmr-pub-curator v1.1.0` runs Bidirectional LSD-CEGAR + Joint MILP over the full `rows[*].hmbc_all` pool to mathematically guarantee 100% structural/anti-isomer pinning while minimizing crossings. Put core diagnostic HMBCs in `"fig1a_hmbc"` only as reference/fallback for `fixed_manual` mode.
2. **Immediately run deterministic self-validation AND emit a clean UNNUMBERED 2D Structure (`.cdxml` + `.png`)**:
   ```powershell
   uv run "<skill_dir>/../nmr-pub-curator/scripts/nmr_pub_cli.py" validate --spec "<id>_spec.json" --out-dir "$env:TEMP\antigravity_nmr_cache\validate"
   uv run "<skill_dir>/../nmr-pub-curator/scripts/nmr_pub_cli.py" draft-2d --spec "<id>_spec.json" --out-dir "<working_dir>"
   ```
   Fix any formula/IHD/ring/quaternary-HMBC issue flagged by `validate`, then deliver `<id>_spec.json`, `<id>_2D_Draft.png`, and the **clean unnumbered** `<id>_2D_Draft.cdxml` (the user can freely `Clean Up`, redraw, or replace the drawing, then choose either Option A auto-numbering or Option B strict manual-numbering check via `lock-numbering` before publication curation & ECD/DP4+ calculation!).
3. **Mandatory Next-Step Handoff Card**: Always copy the `[NEXT-STEP HANDOFF]` block printed by `draft-2d` (with exact `<id>_2D_Draft.cdxml` & `<id>_spec.json` paths and the 2-option ready-to-copy prompts for Option A auto-numbering vs Option B manual numbering) verbatim at the end of your reply so the user can proceed with one copy-paste!
4. **Known compounds (“这是已知化合物，整理发文数据”)**:
   - Place outputs by default in `<active_project>/发文级数据整理/<id>_已知化合物整理_v<N>_<YYYY-MM-DD>/`.
   - Stay lean: use `summary` (and minimal targeted `probe` only for ambiguous shifts — do NOT run full 2D *de novo* elucidation or 3D NOESY), save a lightweight `series_spec.json`, run `nmr_pub_cli.py build-series-tables` (Word `.docx` + Excel `.xlsx`), and generate an editable ACS Document 1996 `.cdxml` (via `chemdraw` skill if installed, or pure-Python `nmr_pub_cli.py build-structure` fallback).
