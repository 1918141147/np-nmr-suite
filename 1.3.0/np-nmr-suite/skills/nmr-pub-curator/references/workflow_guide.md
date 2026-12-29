# `nmr-pub-curator` Detailed Reference & Edge-Case Guide (v1.0.0)

Read this file **only when needed** (e.g., when building a `compound_spec.json` from scratch, tuning `layout_overrides.json`, handling `Structure-Diff`, or using individual subcommands). For standard `*_spec.json` handoff, `SKILL.md` alone is sufficient.

## 1. Full Single-Version Delivery Layout
All machine intermediates are tucked inside `_build/`:
- `<id>_Structure.cdxml` + `<id>_Structure.png`: Clean ACS 1996 full-stereo plain 2D structure (no COSY/HMBC arrows) for schemes/TOC/SI.
- `<id>_NMR_Table.xlsx`: Sheet 1 journal 3-line Table 1 + Sheet 2 10-column 2D audit sheet.
- `<id>_Fig1A_COSY_HMBC.cdxml`: Strict ACS Document 1996 (`14.4 pt` bonds) editable ChemDraw file produced by the **Joint MILP Engine (`scripts/hmbc_layout_engine/`)** — mathematically guarantees 100% structural & anti-isomer pinning while jointly optimizing HMBC selection, Bezier routing, SAT arrowhead clearance, `5.8 pt` carbon numbering, and explicit-H takeoff (`NH₂` subscripts supported).
- `<id>_Fig1_Combined.pdf` + `<id>_Fig1_Combined.png`: Dual-panel 600-dpi figure with Kabsch 2D↔3D aligned PyMOL 3D NOESY (synced to `--user-cdxml` when supplied; automatic pure-Python fallback if PyMOL wheel unavailable), `6.5 pt` PyMOL-alpha-mask skeleton-avoiding `H-` labels, and `ETKDGv3 + MMFF94` conformers (`<= 4` threads).
- `<id>_Fig1_Editable.pptx`: Native layered editable PowerPoint/WPS deck (Slide 1 combined + Slide 2 zoomed Panel B; synced font/line weights).
- `<id>_3D_NOESY_Studio.html`: Offline interactive 3D NOESY Studio (toggle H, add/edit/bend/delete α/β/Interdomain arrows, drag labels, switch `JACS风 ↔ JNP风`, 1-click PNG/SVG/PPTX export or `layout_overrides.json` PyMOL round-trip). Standalone app: `standalone/3D_NOESY_Studio_Standalone.html`.
- `<id>_Structure_Elucidation.docx`: Journal-ready Word manuscript with rich-text chemical typography, synced Figure 1, standardized `#F2F2F2`-header three-line Table 1 (auto 7-col split for `>16` rows or 3-col for `<=16` rows, `9.0 pt` Times New Roman, non-splitting `CH2` `a/b` guard, footnotes directly below), Experimental placeholders, and internal review appendix.

## 2. All CLI Subcommands (`scripts/nmr_pub_cli.py`, run via `uv run`)
1. `doctor [--check-pymol] [--json]`: Fast environment health check (Python, SciPy HiGHS, RDKit, fonts, `uv`, PyMOL status).
2. `draft-2d --spec SPEC.json --out-dir DIR`: Editable ACS 1996 `<id>_2D_Draft.cdxml` + `.png` for Stage-2 ChemDraw perspective review before locked `run-all --user-cdxml`.
3. `validate --spec SPEC.json --out-dir DIR`
4. `build-excel --spec SPEC.json --out-dir DIR [--style JACS风|JNP风]`
5. `build-fig1a --spec SPEC.json --out-dir DIR [--style JACS风|JNP风] [--user-cdxml FILE] [--preserve-user-style] [--hmbc-mode auto_aesthetic|auto_compact|fixed_manual] [--overrides JSON]`
6. `render-3d --spec SPEC.json --out-dir DIR [--style JACS风|JNP风] [--user-cdxml FILE] [--no-pymol] [--fast-3d] [--overrides JSON]`
7. `build-combined --spec SPEC.json --out-dir DIR [--style JACS风|JNP风] [--overrides JSON]`
8. `build-word --spec SPEC.json --out-dir DIR [--style JACS风|JNP风] [--track-blue] [--table-layout auto|double|single] [--word-out PATH]`
9. `run-all --spec SPEC.json --out-dir DIR [--style JACS风|JNP风] [--user-cdxml FILE] [--preserve-user-style] [--hmbc-mode ...] [--no-pymol] [--fast-3d] [--overrides JSON] [--track-blue] [--table-layout auto|double|single] [--word-out PATH]`
10. `build-series-tables (--series-spec SERIES.json | --specs A.json B.json ...) --out-dir DIR [--which both|13c|1h] [--table-num-1h 1] [--table-num-13c 2] [--series-id NAME] [--track-blue]`
11. `build-structure --smiles SMILES --compound-id ID --out-dir DIR`: Pure-Python ACS 1996 plain editable `.cdxml` + `.png` fallback (no ChemDraw required).

## 3. Style Presets, MILP Modes & Locked `.cdxml`
- **`JACS风`** (default): `0.68 pt` bonds, `#009E73` `1.85 pt` COSY, `#D62728` `0.43 pt` HMBC (`HeadSize 295`), `5.8 pt` `#444444` carbon numbers, slim PyMOL (`stick 0.115 / sphere 0.185`), `0.84 pt` NOESY (solid brick-red β, dashed blue α, optional orange Interdomain), `6.5 pt` H-labels.
- **`JNP风`**: `0.68 pt` bonds, `#000000` `1.85 pt` COSY, `#0047E0` `0.45 pt` HMBC (`HeadSize 315`), `0.84 pt` purple solid/dashed NOESY (optional magenta Interdomain).
- **MILP Modes**: `auto_aesthetic` (default Sol 2, `N_min + 4` budget, minimal crossings), `auto_compact` (Sol 1, strict `N_min`), `fixed_manual` (routes exact `fig1a_hmbc`); fine control via `hmbc_must_include` / `hmbc_must_exclude`.
- **Locked `.cdxml` & `Structure-Diff`**: `--user-cdxml <file>` locks coordinates (`0.000 pt` drift), syncs Kabsch 3D view, and halts with a structured `Structure-Diff` report if chemical connectivity was edited. Add `--preserve-user-style` for native XML overlay.

## 4. Building `compound_spec.json` from Non-Standard Notes / Ugly Drafts
- Read `references/schema_v1.json` and `references/journal_checklist.md`.
- NEVER patch an ugly bitmap or inherit distorted 2D coordinates; normalize into a validated `<id>_spec.json` first.
- **Preserve ALL clean observed HMBC correlations in `rows[*].hmbc_all`** (do NOT pre-prune to 12–18 arrows — let the v1.0.0 MILP solver pick the globally optimal minimal-crossing pinning set!). Populate `fig1a_hmbc` as fallback/reference for `fixed_manual`.
- Include 2–4 concise JACS/JNP-style `elucidation_paragraphs` whenever elucidation evidence is available.

## 5. Cross-Platform Performance & Compatibility
- **Zero system Python needed**: PEP 0723 headers pin tested compatible version ranges (`numpy>=1.26,<2.3`, `scipy>=1.13,<1.17`, `networkx>=3.2,<4`, `rdkit>=2024.3,<2026.9`); `uv run` auto-provisions an isolated Python 3.12 runtime.
- **Low-spec PC friendly**: BLAS/OpenMP capped at `<= 2` threads; SciPy HiGHS runs single-threaded (`~1.1` cores) with lossless AABB/scalar geometry pruning and coarse-to-fine exact lazy cutting planes (~3.3× faster, zero quality loss). Pass `--fast-3d` on older laptops for fast 300-dpi 3D preview.
- **Cross-OS fallbacks**: Sans fonts automatically fall back `Arial → Helvetica → Liberation Sans → DejaVu Sans`; if `pymol-open-source-whl` is unavailable on an architecture (e.g. ARM), PyMOL status is cached and `fallback_python_3d_render` runs instantly.
- **Layer B Targeted Spot-Check**: When `*_spec.json` came from disk in a fresh session and `nmr_source_path` is accessible, optionally run 1–2 batch `probe --targets "..."` calls via `uv run "<plugin_dir>/skills/local-nmr-bridge/scripts/nmr_bridge.py"`.
