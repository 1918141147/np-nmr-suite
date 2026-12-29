# Changelog

All notable public releases of **NP NMR Suite** are documented here. Each release is preserved as an immutable versioned snapshot folder (e.g., `1.0/`, `1.1/`, `1.1.1/`, `1.1.2/`, `1.1.4/`, `1.3.0/`) and tagged on GitHub Releases.

## [v1.3.0] — 2026-12-29 (Clean 3-Stage Structure & Numbering Gate, Bidirectional `spec_v2` QC Integration, 5-Branch Stereochemistry Advisor & Dual-Audit Hardening)

### New Features & Enhancements
- **Clean 3-Stage Structure & Numbering Gate (`draft-2d` → `lock-numbering` → `run-all`)**:
  - `draft-2d` now defaults to a **clean UNNUMBERED** `<id>_2D_Draft.cdxml/.png` (zero loose textboxes), eliminating floating labels after ChemDraw `Clean Up Structure` or partial redraws.
  - Added mandatory `lock-numbering` gate (reused identically by `run-all --user-cdxml`): **Mode A** locks unnumbered user coordinates (`0.000 pt` drift) and stamps outward-bisector carbon numbers onto `<id>_2D_Numbered.cdxml/.png`; **Mode B** enforces 5 hard rules (single structure, skeletal `Structure-Diff`, zero floating labels, zero duplicates/overcrowded carbons, 100% carbon coverage) + `[Stereo-Diff]` wedge-flip verification before atomically cascading renames across all string/list NMR correlation fields, slash positions, `ring_labels`, and `qc_results` descriptors into a validated versioned `*_spec_v2.json`.
- **Backward-Compatible Bidirectional `spec_v2` Quantum-Chemistry Contract (`schema_v1.json`, `references/spec_qc_contract.md`)**:
  - Adds optional `spec_schema_version: "2.0"`, `lifecycle`, and `qc_results` (`dp4`, `ecd`, `dft_3d_conformer`) while remaining 100% backward-compatible with legacy `v1.0` `spec.json` files.
  - `build_3d_mol` automatically discovers `qc_results.dft_3d_conformer.mol_path` (strictly preserving crystallographic `.cif` priority), keeps formal molecular charge, selects chirality-aware/NOESY-optimal automorphisms, and upgrades PyMOL 3D NOESY overlays from MMFF94s to DFT-optimized lowest-energy conformers.
  - `cmd_build_word` generates pure-black (`#000000`) DP4+ and ECD manuscript prose plus a dedicated `Supporting Information — Quantum-Chemical Calculations` section with native Word `SEQ TableS`/`FigureS` auto-numbering (`w:updateFields=true`), OOXML-ordered 3-line tables (`tblBorders`/`tblGrid`), mirror-enantiomer cosine labeling (`"0.923 (mirror)"`), and tall portrait figure height clamping (`≤ 4.6 in`).
- **5-Branch Smart Stereochemistry Pathway Advisor (`_recommend_qc_pathway`)**:
  - `run-all` lifecycle handoff cards now inspect stereocenter count, ring rigidity, NOESY spatial-connectivity coverage, UV-active chromophores (excluding UV-transparent `-C#N`/`S=O`/`P=O`), and X-ray availability to route cleanly between: (1) X-ray available, (2) achiral, (3) mandatory DP4+ (`≥2` centers with any unassigned center), (4) rigid NOESY-locked direct ECD (skipping unnecessary DP4+) or chromophore-free Mosher/VCD advice, and (5) flexible macrocycle / uncovered center A/B choice.
- **Layer-6 Stereochemical & Strain Verifier Parity + CPU Concurrency Hard-Clamp**:
  - Fixed Wiseman–Bredt anti-Bredt evaluation inside macrocycle-fused cages (`bredt_min_s`) and unified J-coupling parser across JNP/JMC styles (handling composite multiplets, `overlapped`, locant notes, `3J`/`4J`, and suppressing `2H` integration false positives).
  - Hard-clamped `OMP`/`OPENBLAS`/`MKL`/`NUMEXPR_NUM_THREADS <= 4` in both `nmr_pub_cli.py` and `nmr_bridge.py` to protect laptops from full-core thermal/power spikes even if parent shells export higher values.

### Bug Fixes (Dual-Audit Closure)
- Fixed a latent RDKit bug in `sync_spec_labels_from_cdxml` where calling `AssignStereochemistry` before clearing `AtomMapNum` perturbed CIP priority on symmetric ring centers (now clears map numbers first and uses IUPAC-2013 `FindMolChiralCenters(..., useLegacyImplementation=False)`).
- Hardened `_validate_spec_v2_contract` against `None`/out-of-range values and non-100% probability sums in `all_isomers_prob_pct`, added strict null-safe dict handling (`or {}`), fixed `[xx.xx]` placeholder highlighting and future-tense ECD prose deduplication, and aligned `_append_si_spectra_to_word` `safe_id` & `w:instrText` SEQ counting.

## [v1.1.4] — 2026-12-28 (Native ChemDraw COM 1200-dpi Export, `sync-labels` Numbering Writeback, Classic Black/Crimson JACS Preset & Handoff Cards)

### New Features & Enhancements
- **Classic Journal `JACS风` Default Styling (`style_presets.json`)**:
  - Updated default `JACS风` palette to bold black COSY bonds (`#000000`) + crimson-red HMBC arrows (`#CC1E25`) and crimson-red β-face NOESY arrows (`#CC1E25`).
- **Native ChemDraw COM 1200-dpi PNG Rendering & Pure-Python Fallback Fixes (`nmr_pub_cli.py`)**:
  - On Windows with ChemDraw installed, Panel A and plain structure previews now render silently via ChemDraw COM at **1200 dpi** with full anti-aliasing using isolated ASCII temp copies (non-disruptive to open ChemDraw windows, automatically stripping duplicate captions/legends and restoring user preferences) before embedding into combined figures, PPTX, HTML Studio, and Word.
  - Hardened pure-Python fallback renderer (for macOS/Linux or systems without ChemDraw) with proportional `pt_scale` scaling and uniform macrocycle COSY double-bond rendering.
- **Stage-2 Carbon-Number Annotation + `sync-labels` Topology Isomorphism Writeback (`nmr_pub_cli.py`, `SKILL.md`)**:
  - `local-nmr-bridge` now automatically emits `<id>_2D_Draft.cdxml` + `<id>_2D_Draft.png` with pre-annotated editable carbon numbers right after complete 2D elucidation.
  - Added `sync-labels` isomorphism writeback: editing carbon numbers directly inside `<id>_2D_Draft.cdxml` in ChemDraw and running `run-all --user-cdxml` automatically syncs renamed numbers into a new versioned `*_spec_v2.json` (never overwriting the source spec) while guarding against duplicate or colliding labels.
- **Pure-Black Word Output + Yellow-Highlighted Missing Placeholders + Verbatim `[NEXT-STEP HANDOFF]` Cards**:
  - All confirmed Word text, tables, and SI HR-ESI-MS captions now render strictly in pure black (`#000000`); missing experimental placeholders (`[...]`) are highlighted with black text on yellow background (`WD_COLOR_INDEX.YELLOW`) so collaborators can fill them cleanly (`--track-blue` reserved strictly for revision tracking).
  - `draft-2d` and `run-all` now emit verbatim `[NEXT-STEP HANDOFF]` cards containing exact file paths and copy-paste prompts for seamless handoff to economical/fast models in new chats.

## [v1.1.3] — 2026-12-24 (`[ChemEnv]` Validator Exemptions)

### Bug Fixes
- Downgraded `[ChemEnv]` from a blocking `WARNING` to a non-blocking `ADVISORY` for `1,3`-dicarbonyl `sp³` carbons (`72.0 ≤ δC < 82.0 ppm`) and strained epoxide `C–O` carbons (`38.0–42.0 ppm`).

## [v1.1.2] — 2026-12-23 (Large-Offset ¹³C Referencing, Baseline Bowl Guard, ¹³C–¹⁹F/³¹P Doublets, 2D F1 Sync & Page Deduplication)

### Bug Fixes & Hardening
- **Wide-Offset Multiplet-Aware ¹³C Solvent Referencing (`local-nmr-bridge v1.8.0`)**:
  - Widened `detectSolventOffset` for ¹³C from `±1.1 ppm` to `±3.0 ppm` and replaced raw peak-max lookup with an arithmetic-progression deuterated solvent multiplet detector (`J_CD = 14–38 Hz`), accurately centering triplets (`CDCl3`/`C6D6`/pyridine) and septets (`MeOD`/`DMSO`/acetone/`CD3CN`) even when unreferenced by `>1.4 ppm` and ignoring isolated protic solvent singlet impurities.
  - Replaced built-in `Ref.ReferenceBySolvent` (which silently fails on `>1 ppm` offsets) with exact 3-argument `Ref.Shift(observed, expected)` + `Ref.Apply = true`, followed by post-process offset verification and `spec.reference(1, ...)` fallback.
- **Empty `BC.algorithm` Baseline Bowl Fix & Dilute-Sample ¹H Bottom Margin (`local-nmr-bridge v1.8.0`)**:
  - Fixed a bug where `.mnova` spectra saved with `BC.Apply = true` and `BC.algorithm = ""` reverted to severe U-shaped baseline curvature upon re-processing (`spec.process(pr)`): now explicitly sets `Whittaker (Filter=0)` for ¹³C (`Bernstein` for ¹H) whenever `BC.algorithm` is empty and re-verifies post-process ¹³C baseline drift.
  - Adjusted dilute-sample ¹H vertical zoom bottom margin (`-5% → -14%`) so integral labels stay cleanly separated below the baseline.
- **¹³C Spec-Guided Claiming: ¹³C–¹⁹F/³¹P Doublets, Horizon Guard, Dilute `≥4.0σ` Apex Rescue & Zero-Wipeout Guard (`local-nmr-bridge v1.8.0`)**:
  - Added automatic parsing of `J_CF` / `J_CP` splitting from spec rows/footnotes and dual-arm claiming for resolvable heteronuclear doublets (`split ≥ 0.06 ppm`), plus symmetric doublet fallback for F/P-containing formulas.
  - Fixed ¹³C horizontal display framing (`maxCompShift`) to include `specCarbons` maxima so downfield carbonyl signals and 2D HMBC F1 cross-peaks are never clipped out of view.
  - Added a strict `≥4.0σ` real-matrix local-apex rescue for dilute/impurity-heavy ¹³C spectra where MestReNova GSD skips genuine `4.0–5.5σ` carbons dwarfed by large solvent/impurity peaks (never fabricates `<4.0σ` noise), plus a zero-wipeout fallback guard when spec-to-¹³C match is anomalously low.
- **Redundant Page Deduplication & 2D F1/F2 Referencing Sync (`local-nmr-bridge v1.8.0`)**:
  - Automatically deduplicates redundant copies of identical same-nucleus 1D (`¹H`/`¹³C`) or 2D pages inside `.mnova` files (keeping the highest-metadata page; opt out with `--keep-duplicates`), eliminating duplicate PNG exports and doubled `_NMR.txt` lines.
  - Synchronizes unreferenced 2D `F1`/`F2` axes with the exact 1D referencing shift via `sp2.reference(dim, old, new)` so 2D cross-peaks remain 100% aligned with linked external 1D traces.
- **Live ¹³C Coverage Audit Reporting (`nmr-pub-curator v1.1.2`)**:
  - `run-all` now reports `dedup`, `13C_ref`, and `13C=matched/expected` directly in the console summary and emits an explicit `[WARN]` whenever ¹³C spec coverage is low (`<60%`) or a fallback warning occurs.

## [v1.1.1] — 2026-12-23 (Dilute-Sample SI 1D/2D Hardening + Diastereotopic CH₂ 3D NOESY Bijection)

### Bug Fixes & Hardening
- **Dilute-Sample 1D ¹³C/¹H Peak Recovery & Scaling (`local-nmr-bridge v1.7.7`)**:
  - Added pre-backup and adaptive GSD sensitivity rescue (`PP.Sensitivity=1`, `PP.NoiseFactor=3.0` for ¹³C / `3.5` for ¹H) triggered whenever forced re-analysis drops below expected compound count or spec coverage (`<75%` ¹H / `<70%` ¹³C), eliminating blank/flattened ¹³C spectra when saved `.mnova` files carry coarse `NoiseFactor=10` thresholds on trace samples (`CD3OD`/solvent >100× analyte).
  - Rescues genuine ¹³C and ¹H compound peaks falsely auto-tagged as `Impurity`/`Artifact` by MestReNova when matching `spec` assignments (`±0.15 ppm` ¹³C / `±0.05 ppm` ¹H).
  - Excludes unassigned `0.00 ppm` TMS from poisoning global ¹H `maxCompInt`, skips global intensity cutoffs in spec-guided ¹H mode (delegating per-bracket filtering to Style-1 with a `≤4`-apex cap for dense complex multiplets), adds direct `spec.real()` vertical-zoom fallback for ¹³C, and automatically scales dilute ¹H spectra to `~72%` compound height when giant HOD/solvent exceeds `2.2×` compound height.
- **2D SI Contour & External 1D Trace Normalization (`local-nmr-bridge v1.7.7`)**:
  - Automatically normalizes anomalously thick/crushed 2D contours (`contours.lineWidth > 1.0 → 0.65`, `contours.scaling < 1.15 → 1.38`), replaces noisy internal 2D projections with cleaned external 1D ¹H/¹³C traces (`setTrace(2, clean1HSpec)` / `setTrace(1, clean13CSpec/clean1HSpec)` + `updateTraces()`), and frames HSQC F1 tightly to protonated carbons (`docRanges.c_hsqc`).
- **Diastereotopic CH₂ 3D NOESY 1-to-1 Bijection & Deduplication (`nmr-pub-curator v1.1.1`)**:
  - Fixed `resolve_noesy_3d_atoms` so any diastereotopic CH₂ group carrying two distinct proton labels (e.g., `H-10a`/`H-10b`, `H-5a`/`H-5b`) without explicit `h1_face`/`h2_face` is globally resolved to a 1-to-1 bijection minimizing total 3D distance across all referenced NOESY entries, plus undirected atom-pair deduplication (`seen_pairs`) — preventing duplicate stacked NOESY arrows on the same 3D hydrogen atom.

## [v1.1.0] — 2026-12-22 (Bidirectional LSD-CEGAR + Full SI 1D/2D NMR Auto-Export)

### Highlights
- **Bidirectional LSD-CEGAR Global CASE Certification (`nmr-pub-curator v1.1.0`)**:
  - Integrated `lsd_bridge.py` (dynamic cross-platform discovery via `LSD_BIN_DIR` + Windows registry fallback, `PATH`, or `<skill>/tools/lsd/`) and `cegar_solver.py` into `hmbc_layout_engine/` (`--cegar auto|on|off`, `--no-cegar`).
  - Automatically certifies exact constitutional-isomer equivalence between the compact drawn HMBC subset and the full experimental table when user-installed **LSD 3.5.3** is detected, and gracefully falls back to Local Joint MILP with zero errors when LSD is absent (pure MIT repo; no GPL binaries bundled).
  - Appends a **CASE / LSD-CEGAR Global Evidence Audit** and **Proton-Deficient Blind-Zone Bond Checklist** to the Word manuscript draft review appendix; `doctor` reports live `LSD-CEGAR` status.
  - Synchronized core geometry/ChemDraw fixes from `nmr-cegar`: formal charges (`[O+]`/`[N+]`), reversed stereobonds (`WedgeEnd`/`WedgedHashEnd`), and ChemDraw Desktop right-alignment anti-double-flip.
- **Automatic Publication-Clean SI 1D + 2D NMR Bundle (`local-nmr-bridge v1.7.6`)**:
  - `run-all` now automatically exports a complete SI 1D + 2D bundle into `<OUT_DIR>/NMR/` (`*_NMR_v1.mnova`, clean 1D `*_NMR_v1.txt`, and 300-dpi cropped PNGs for every 1D/2D page; gracefully skipped if MestReNova is absent or busy, `--no-nmr-export` to opt out).
  - **¹H Engine**: rigid first-order multiplet cores (`d`/`t`/`q`/`dd` never sliced in half), broad exchangeable `OH`/`NH` (`br s`) anti-bridging, aliphatic grease (`1.255`/`0.880`) & water-side tight guards, automatic skipping of giant water-buried brackets, downfield `9–15 ppm` NH/OH/CHO anti-clipping (verified on DMSO-d₆), Style-1 multiplet peak filtering strictly inside active compound brackets, and optional `integral_overrides_1h` in `spec.json`.
  - **¹³C Engine**: automatic `Metabonomics` auto-phasing on raw Bruker `fid` imports (fixing inverted Bruker `Imported` PH1 on wide-sweep DMSO/CDCl₃ ¹³C), flat `Whittaker` baseline keeping authentic native trace texture & classic `68%` height, spec-guided 1-to-1 carbon claiming (auto-collapsing symmetric equivalent carbons while preserving `0.02 ppm` resolved non-equivalent doublets, zero extra impurity labels), and single center solvent peak labeling (`77.2 CDCl3` / `39.5 DMSO` / `49.0 MeOD`).
  - **Smart Referencing, DEPT Removal & 2D Cleanup**: removes DEPT-only and redundant stacked `13C+DEPT` comparison pages by default (`--include-dept` to keep); preserves user manual solvent/TMS calibration (unless `--spec` proves unreferenced Bruker shift) without duplicating manual solvent labels; applies `Whittaker` baseline exclusively to phase-sensitive 2D (`HSQC`/`NOESY`/`ROESY`/`TOCSY`, never magnitude `COSY`/`HMBC`) and `Regions2D` auto-phase on raw Bruker HSQC.
- **Upgrade-Safe Cross-Platform Installers**:
  - `install_windows.ps1` and `install_macos_linux.sh` now preserve any user-installed `tools/lsd/` directory across plugin upgrades; README adds a complete Windows/macOS/Linux LSD 3.5.3 download & setup guide.

## [v1.0.0] — 2026-12-20 (Initial Public Release)

### Highlights
- **Dual-Engine 1D/2D NMR Bridge (`local-nmr-bridge`)**:
  - Reads both **MestReNova (`.mnova`, headless CLI)** — penetrating zero-stored-peak 2D matrices directly via real-data extraction with signed phase preservation — and **raw/processed Bruker folders** (`pdata/1/1r`, `2rr`, and pure-Python `fid`/`ser` FFT + NUS-IST reconstruction + phase-sensitive States-TPPI NOESY, zero Mnova required).
  - Token-efficient 3-tier elucidation workflow: compact JSON `summary` → single-launch batch multi-point `probe` (0 files, 0 image tokens) → selective `zoom` PNGs only for ambiguous regions.
  - Publication-clean **SI 1D (`analyze-1d`)**: spec-guided valley-split ¹H integration avoiding solvent/H₂O/grease, hidden raw title & right Y-axis, hidden impurity grey ticks, clean 3-line 1D `_NMR.txt`, 300-dpi vector-cropped PNGs, and versioned non-destructive `*_SI1D_v1.mnova` saving.
- **Joint MILP Minimal-Crossing Publication Curation Engine (`nmr-pub-curator`)**:
  - **Lossless Joint MILP HMBC Layout (`hmbc_layout_engine/`)**: Takes the full observed `rows[*].hmbc_all` pool and jointly optimizes HMBC edge selection (100% structural bond coverage + local anti-isomer falsification), curved Bezier routing, SAT arrowhead clearance, carbon-number placement, and explicit-H takeoff (`NH₂` subscripts supported) with scalar/AABB pruning and two-phase exact lazy cutting planes (`~1.1` CPU core footprint).
  - **Human-in-the-Loop Stage-2 Structure Lock**: `draft-2d` → optional ChemDraw tweak → `--user-cdxml` zero-drift coordinate lock (`0.000 pt`) with chirality-aware matching, `Structure-Diff` safety halt, and optional `--preserve-user-style` native XML overlay.
  - **One-Command Publication Deliverables**: Full-stereo plain ACS Document 1996 `.cdxml`/`.png`, minimal-crossing COSY/HMBC `.cdxml`, Kabsch 2D↔3D aligned **PyMOL 600-dpi 3D NOESY** (with Layer-0 direct cached-venv launcher + pure-Python 3D fallback + `--fast-3d` laptop mode), native editable `.pptx`, offline interactive browser `3D_NOESY_Studio.html`, 100%-synced Excel NMR tables, and journal-ready Word `.docx` drafts in selectable **`JACS`** or **`JNP`** presets — plus lean **Known-Compound / Series Table Mode** (`build-series-tables`).
- **Legacy No-JSON Handoff & Anti-Hallucination Integrity Gate**:
  - **`inspect-smiles`** (`--smiles`, `--cdxml`, `--mol`) extracts exact chiral `Mapped SMILES` (`:1..:N`), IUPAC CIP stereocenters, and a readable heavy-atom chemical-environment/neighbor table so models never count SMILES indices by eye.
  - **5-Layer Deterministic RDKit `validate` Gate** (strictly enforced in `validate` and `run-all`): audits formula/Euler ring count, carbon row mapping & `ctype` vs RDKit H-count, `δC ≥ 72 ppm` heteroatom/carbonyl chemical environment, COSY covalent connectivity, HMBC `2J/3J` vs `≥4J/5J` topological distances, and NOESY `alpha`/`beta` face-vs-category consistency.
- **Zero-Python Cross-Platform Distribution**:
  - Version-pinned PEP 0723 scripts via `uv run` (zero system Python/Conda/PyMOL/ChemDraw required), built-in `doctor` health checks, cross-OS sans-serif font fallback (`Arial → Helvetica → Liberation Sans → DejaVu Sans`), and one-click Windows (`install_windows.ps1` + `一键安装插件.bat`, UTF-8 BOM) & macOS/Linux (`install_macos_linux.sh`, LF) installers with PyMOL pre-warming.
  - Works across **Antigravity**, **DSH Next**, **Claude Code**, **Codex**, and **Cursor**.
