# NP NMR Suite (`v1.0.0`)

<p align="center">
  <strong>End-to-End Natural Product 1D/2D NMR Elucidation, Spec-Guided SI 1D Processing & Joint-MILP Publication Figure/Table Curation Suite</strong>
</p>

<p align="center">
  <a href="README_CN.md"><strong>中文文档 (Chinese README)</strong></a> ·
  <a href="CHANGELOG.md">Changelog</a> ·
  <a href="LICENSE">MIT License</a> ·
  <a href="CITATION.cff">Cite</a>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/release-v1.0.0-blue" alt="Release v1.0.0" />
  <img src="https://img.shields.io/badge/license-MIT-green" alt="MIT License" />
  <img src="https://img.shields.io/badge/python-zero--setup%20via%20uv-orange" alt="Zero-setup Python via uv" />
  <img src="https://img.shields.io/badge/platform-Windows%20%7C%20macOS%20%7C%20Linux-lightgrey" alt="Cross-platform" />
</p>

---

## Visual Showcase (100% Public Natural Products)

Generated directly by **NP NMR Suite `v1.0.0`** via the **Joint MILP Minimal-Crossing HMBC Engine** + **Kabsch 2D↔3D PyMOL 600-dpi NOESY Renderer** in selectable journal presets:

### 1. (+)-Artemisinin (`C₁₅H₂₂O₅`) — JACS Style vs. JNP Style
> Joint MILP automatically selects `6` mathematically sufficient HMBC arrows from `61` observed correlations (`10/10` skeletal bonds & `5/5` local anti-isomers pinned, `0` crossings, `0` clashes, solved in `0.5 s`).

**JACS Style** (teal-green COSY, red HMBC, brick-red β-face / sapphire-blue α-face NOESY):
![Artemisinin JACS Style](docs/images/showcase_artemisinin_JACS.png)

**JNP Style** (classic bold black COSY, electric-blue HMBC, violet/magenta NOESY):
![Artemisinin JNP Style](docs/images/showcase_artemisinin_JNP.png)

### 2. (-)-Menthol (`C₁₀H₂₀O`) — Pure SMILES Auto-2D + Auto-3D (No 2D Template Required)
![Menthol Pure SMILES Showcase](docs/images/showcase_menthol_JACS.png)

---

## Why NP NMR Suite?

Most AI-assisted NMR workflows fail in three places: burning massive image tokens on raw spectra, producing tangled/wrongly-numbered HMBC figures, or breaking across different laptops and Python environments. **NP NMR Suite** solves the entire pipeline from raw FID/Mnova to editable journal deliverables:

1. **Dual-Engine 1D/2D NMR Reader (`local-nmr-bridge`)**:
   - **MestReNova (`.mnova`, optional)**: Headless CLI reads 2D real matrices directly **even when `0` 2D peaks are stored**, preserving signed NOESY phase while keeping source `.mnova` strictly read-only.
   - **Bruker Raw/Processed Folders (pure Python, zero Mnova needed)**: Supports `pdata/1/1r`, `2rr`, and raw `fid`/`ser` FFT + **NUS-IST** 2D reconstruction & phase-sensitive States-TPPI NOESY.
   - **Publication-Clean SI 1D (`analyze-1d`)**: Spec-guided valley-split ¹H integration (automatically skipping residual solvent, H₂O, and grease), hidden raw titles/Y-axis/impurity ticks, clean 1D `_NMR.txt`, 300-dpi cropped PNGs, and versioned `*_SI1D_v1.mnova` output.
2. **Joint MILP Minimal-Crossing HMBC Layout Engine (`nmr-pub-curator`)**:
   - Feeds **all observed HMBC correlations** (`rows[*].hmbc_all`) into a single Mixed-Integer Linear Program (`SciPy HiGHS`, `~1.1` CPU cores) that **jointly optimizes** edge selection (100% bond coverage + local anti-isomer falsification), curved Bezier routing, SAT arrowhead clearance, carbon-number placement, and explicit-H takeoff (`NH₂` subscripts supported).
   - **Stage-2 Human-in-the-Loop Lock (`draft-2d` → `--user-cdxml`)**: Export a 2D draft to refine in ChemDraw, then lock your hand-drawn coordinates with **`0.000 pt` drift** (optionally `--preserve-user-style` for native XML overlay) and automatically Kabsch-align the 3D PyMOL camera to match your 2D orientation!
3. **One-Command 8-Deliverable Publication Package**:
   - Full-stereochemistry plain ACS Document 1996 **`.cdxml` + 600-dpi `.png`**
   - Editable minimal-crossing **COSY/HMBC `.cdxml`** (strict ACS Document 1996 `14.4 pt` bonds)
   - Combined 600-dpi **Fig 1A + PyMOL 3D NOESY `.png` & `.pdf`** (with pure-Python 3D fallback & `--fast-3d` mode)
   - Native editable **`.pptx`** & offline interactive browser **`3D_NOESY_Studio.html`**
   - 100%-synced **Excel `.xlsx`** (journal table + complete 2D audit) & **Word `.docx`** manuscript draft
   - Plus **Known-Compound / Multi-Compound Series Lean Mode** (`build-series-tables`) for JNP gray-header comparison tables!
4. **Built-In Anti-Hallucination & Legacy No-JSON Bridge**:
   - **`inspect-smiles`** (`--smiles` / `--cdxml` / `--mol`) outputs exact chiral `Mapped SMILES` (`:1..:N`) and a readable heavy-atom topology table so LLMs never miscount SMILES indices.
   - **5-Layer Deterministic RDKit `validate` Gate** strictly halts `run-all` on any atom-map scramble, multiplicity mismatch, non-oxygenated downfield `sp³` carbon (`≥ 72 ppm`), disconnected COSY pair, impossible `≥5J` HMBC distance, or `alpha`/`beta` NOESY face conflict — **0 LLM tokens, works with every model (Gemini, Claude, DeepSeek, GPT, Qwen)**.
5. **Zero-Python Setup Across Any Laptop**:
   - Powered by version-pinned PEP 0723 headers via [`uv`](https://docs.astral.sh/uv/) — **no pre-installed Python, Conda, PyMOL, ChemDraw, or Office required**. Built-in `doctor` checks environment health in one command.

---

## Quick Installation

### Option A: One-Click Install for Antigravity (Recommended)

Download [`np-nmr-suite-v1.0.0.zip`](https://github.com/1918141147/np-nmr-suite/releases/latest) (or clone this repo), extract it, and run:

- **Windows**: Double-click **`一键安装插件.bat`** (auto-copies plugin to `%USERPROFILE%\.gemini\config\plugins\np-nmr-suite`, checks/installs `uv`, optionally uses Tsinghua PyPI mirror, runs both `doctor` checks + Menthol MILP test + PyMOL 600-dpi pre-warming, and auto-detects MestReNova).
- **macOS / Linux**:
  ```bash
  chmod +x install_macos_linux.sh
  ./install_macos_linux.sh
  ```
Restart Antigravity and start using natural-language prompts right away.

### Option B: Install for DSH Next / Claude Code / Codex / Cursor

Copy the two self-contained skill folders inside `np-nmr-suite/skills/` directly into your host's flat skills directory (e.g., `~/.dsh/skills/`, `~/.claude/skills/`, `~/.codex/skills/`, or `~/.cursor/skills/`):

```powershell
# Example for DSH Next on Windows PowerShell:
Copy-Item -Recurse -Force ".\np-nmr-suite\skills\nmr-pub-curator" "$env:USERPROFILE\.dsh\skills\nmr-pub-curator"
Copy-Item -Recurse -Force ".\np-nmr-suite\skills\local-nmr-bridge" "$env:USERPROFILE\.dsh\skills\local-nmr-bridge"
```

---

## Typical Workflows (Natural-Language Prompts)

| Scenario | What to Say to Your AI Agent |
| :--- | :--- |
| **1. 2D NMR Elucidation** | `Elucidate 2D NMR: <Bruker folder or .mnova path>` *(emits validated single-source `<id>_spec.json` with full `rows[*].hmbc_all`)* |
| **2. Stage-2 2D Structure Review** | `Generate a 2D draft first so I can adjust the drawing in ChemDraw: <spec.json>` |
| **3. Full Publication Package** | `Curate publication figures and tables: <folder or spec.json>` *(works smoothly even with fast/low-cost models!)* |
| **4. Lock Hand-Redrawn ChemDraw** | `Lock structure using my redrawn <file.cdxml> and build the full suite` *(say "preserve my native style" for `--preserve-user-style`, or "switch to JNP style" for `--style JNP风`)* |
| **5. Known Compound (Lean Mode)** | `Known compound — prepare JNP comparison tables and plain ACS 1996 ChemDraw: <path>` |
| **6. Spec-Guided SI 1D** | `Generate SI 1D peak-picked & integrated spectra (.mnova + _NMR.txt + 300 dpi PNG) using <spec.json>` |
| **7. Environment Check** | `Run nmr doctor to verify my local environment` |

### Recommended Model Strategy (Best Accuracy & Lowest Quota Cost)

Because all 2D cleanup, Joint MILP HMBC routing, 5-layer RDKit validation, Kabsch 2D↔3D alignment, PyMOL 600-dpi rendering, and Excel/Word/PPTX export are executed by **deterministic local Python algorithms**, you only need a top-tier reasoning model for the chemistry-intensive step:

| Stage | Task | Recommended Model & Thinking Effort | Why |
| :--- | :--- | :--- | :--- |
| **Stage 1 (Elucidation → JSON)** | 2D NMR structure elucidation **or** converting legacy text/notes into a validated `<id>_spec.json` | **Gemini Neon 4** or **GPT-6.3 Astra** at **Maximum / Highest Thinking** (`XHigh`) | Guarantees accurate multi-ring topology reasoning, chiral stereochemistry, full `hmbc_all` extraction, and 0-error `atom_map_to_label` mapping passing the 5-layer `validate` gate. |
| **Stage 2 (Publication Curation)** | Generating the full 8-deliverable suite, switching `JACS` / `JNP` styles, locking hand-redrawn `.cdxml`, or exporting SI 1D from a validated `spec.json` | **Any lowest-cost / fastest model** (e.g., Flash / Hydrogen / Mini tiers) | Downstream outputs are 100% deterministic Python/MILP/PyMOL — economical models produce **pixel-identical publication figures and tables** at a fraction of the quota cost. |

### Already Elucidated Without `spec.json`? (Legacy Handoff)

- **If your old elucidation chat is still open**: Ask the agent in that chat to run `inspect-smiles`, export `<id>_spec.json` conforming to `schema_v1.json` (preserving all clean HMBCs in `hmbc_all`), and pass `validate` (`ok=True`). Then open a clean chat (using your most economical model) to generate the full publication package.
- **If you only have old notes / tables / `.cdxml` / PNG**: Put them in one folder and ask the agent (Stage 1 model) to run `inspect-smiles` (for PNG-only inputs, pasting SMILES via ChemDraw `Copy As SMILES` takes 5 seconds and guarantees zero chirality error), pass the 5-layer `validate` gate, and run the full pipeline.

---

## Repository Structure

```text
np-nmr-suite/
├── README.md                              # English documentation (this file)
├── README_CN.md                           # 中文完整说明文档
├── LICENSE                                # MIT License
├── CITATION.cff                           # Citation metadata
├── CHANGELOG.md                           # Public release history
├── docs/images/                           # Public showcase figures (Artemisinin & Menthol)
├── 一键安装插件.bat                        # Windows one-click installer (Latest)
├── install_windows.ps1                    # Windows PowerShell installer (UTF-8 BOM)
├── install_macos_linux.sh                 # macOS / Linux installer (LF)
├── np-nmr-suite/                          # Latest (v1.0.0) self-contained plugin
│   ├── plugin.json
│   ├── standalone/3D_NOESY_Studio_Standalone.html
│   └── skills/
│       ├── local-nmr-bridge/              # Dual-engine Mnova + pure-Python Bruker NUS 2D + SI 1D
│       └── nmr-pub-curator/               # Joint MILP + inspect-smiles + 5-layer validate + PyMOL 3D
└── 1.0/                                   # Immutable frozen snapshot of v1.0.0
```

---

## Companion Repository (Standalone CASE-Certified Solver)

For the standalone, deterministic **Bidirectional LSD-CEGAR** spectroscopic certification engine, 21-molecule published natural-product benchmark corpus, and reproducible *Journal of Natural Products* scripts (MIT License), see our companion repository:
- **[`nmr-cegar`](https://github.com/1918141147/nmr-cegar)** — couples Joint MILP layout synthesis with LSD 3.5.3 isomer enumeration (`18/18 = 100.0%` exact equivalence across all completed full-table enumerations, `0.0000 pt` native `.cdxml` drift).

---

## Citation & License

Released under the [MIT License](LICENSE). If **NP NMR Suite** assists your structure elucidation or manuscript figures, please cite this repository using [CITATION.cff](CITATION.cff).
