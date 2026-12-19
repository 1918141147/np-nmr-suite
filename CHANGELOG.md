# Changelog

All notable public releases of **NP NMR Suite** are documented here. Each release is preserved as an immutable versioned snapshot folder (e.g., `1.0/`) and tagged on GitHub Releases.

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
