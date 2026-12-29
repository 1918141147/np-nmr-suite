# NP NMR Suite (`v1.3.0`)

<p align="center">
  <strong>End-to-End Natural Product 1D/2D NMR Elucidation, Bidirectional LSD-CEGAR CASE Certification, Publication-Clean SI 1D/2D Export & Minimal-Crossing Figure/Table Curation Suite</strong>
</p>

<p align="center">
  <a href="README_CN.md"><strong>中文文档 (Chinese README)</strong></a> ·
  <a href="CHANGELOG.md">Changelog</a> ·
  <a href="LICENSE">MIT License</a> ·
  <a href="CITATION.cff">Cite</a>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/release-v1.3.0-blue" alt="Release v1.3.0" />
  <img src="https://img.shields.io/badge/license-MIT-green" alt="MIT License" />
  <img src="https://img.shields.io/badge/python-zero--setup%20via%20uv-orange" alt="Zero-setup Python via uv" />
  <img src="https://img.shields.io/badge/platform-Windows%20%7C%20macOS%20%7C%20Linux-lightgrey" alt="Cross-platform" />
</p>

---

## Visual Showcase (100% Public Natural Products)

Generated directly by **NP NMR Suite** via the **Bidirectional LSD-CEGAR + Joint MILP Minimal-Crossing HMBC Engine** and **Kabsch 2D↔3D PyMOL 600-dpi NOESY Renderer** in selectable journal presets:

### 1. (+)-Artemisinin (`C₁₅H₂₂O₅`) — JACS Style vs. JNP Style
> Joint MILP automatically selects `6` mathematically sufficient HMBC arrows from `61` observed correlations (`10/10` skeletal bonds & `5/5` local anti-isomers pinned, `0` crossings, `0` clashes, solved in `0.5 s`).

**JACS Style** (default `v1.1.4`: bold black COSY, crimson-red HMBC, crimson β-face / sapphire-blue α-face NOESY; showcase rendered in earlier teal/red preset):
![Artemisinin JACS Style](docs/images/showcase_artemisinin_JACS.png)

**JNP Style** (classic bold black COSY, electric-blue HMBC, violet/magenta NOESY):
![Artemisinin JNP Style](docs/images/showcase_artemisinin_JNP.png)

### 2. (-)-Menthol (`C₁₀H₂₀O`) — Pure SMILES Auto-2D + Auto-3D (No 2D Template Required)
![Menthol Pure SMILES Showcase](docs/images/showcase_menthol_JACS.png)

---

## Why NP NMR Suite?

Most AI-assisted NMR workflows fail in three places: burning massive image tokens on raw spectra, producing tangled or spectroscopically insufficient HMBC figures, or breaking across different laptops and Python environments. **NP NMR Suite `v1.3.0`** solves the entire pipeline from raw FID/Mnova to editable journal deliverables, clean SI spectra, and bidirectional quantum-chemistry (DP4+/ECD) manuscript integration:

1. **Dual-Engine 1D/2D NMR Reader & Publication-Clean SI Exporter (`local-nmr-bridge v1.8.0`)**:
   - **MestReNova (`.mnova`, optional)**: Headless CLI reads 2D real matrices directly **even when `0` 2D peaks are stored**, preserving signed NOESY phase while keeping source `.mnova` files **100% byte-for-byte read-only**.
   - **Bruker Raw/Processed Folders (pure Python, zero Mnova needed)**: Supports `pdata/1/1r`, `2rr`, and raw `fid`/`ser` FFT + **NUS-IST** 2D reconstruction & phase-sensitive States-TPPI NOESY.
   - **Automatic SI 1D + 2D Bundle (`analyze-1d`, auto-invoked into `<OUT_DIR>/NMR/` by `run-all`)**:
     - Auto-removes DEPT-only, redundant stacked `13C+DEPT` pages (`--include-dept` to keep), AND duplicate same-nucleus 1D/2D pages (`--keep-duplicates` to keep);
     - **¹H**: rigid first-order multiplet cores (never slices doublets/methyls in half), broad exchangeable `OH`/`NH` (`br s`) anti-bridging, aliphatic grease & water-side tight guards, auto-skip of giant water-buried brackets, downfield `9–15 ppm` NH/OH anti-clipping (DMSO-d₆ ready), Style-1 multiplet peak filtering strictly inside active compound brackets (TMS-safe + `≤4`-apex complex-multiplet cap), dilute-sample vertical zoom (`~70%` height with `-14%` bottom breathing room so integral labels never touch the baseline), and optional `integral_overrides_1h` in `spec.json`;
     - **¹³C**: automatic `Metabonomics` auto-phasing on raw Bruker `fid` imports, multiplet-aware `±3.0 ppm` solvent center detection with exact 3-arg `Ref.Shift` + post-process verification (immune to large unreferenced shifts and isolated protic solvent impurities), empty-`BC.algorithm` + post-process `Whittaker` baseline guard (eliminating U-shaped baseline bowls on re-processed `.mnova` files), adaptive dilute-sample GSD sensitivity rescue + strict `≥4.0σ` real-matrix apex rescue (captures real carbons dwarfed by strong impurities without ever fabricating `<4σ` noise), spec-guided carbon claiming with `¹³C–¹⁹F`/`¹³C–³¹P` resolved doublet-arm support (`≥0.06 ppm`), spec-informed horizontal framing (never clips downfield carbonyls or HMBC F1), zero-wipeout fallback guard, and single center solvent peak labeling (`77.2 CDCl3` / `39.5 DMSO` / `49.0 MeOD`);
     - **Smart referencing & 2D cleanup**: preserves user manual solvent/TMS calibration without duplicating manual solvent labels; synchronizes unreferenced 2D `F1`/`F2` axes with the exact 1D referencing shift so 2D cross-peaks align 100% with linked external 1D traces; applies `Whittaker` baseline only to phase-sensitive 2D (`HSQC`/`NOESY`/`ROESY`/`TOCSY`, never magnitude `COSY`/`HMBC`) and `Regions2D` auto-phase on raw Bruker HSQC; normalizes oversized/crushed 2D contours (`lineWidth 0.65`, `scaling 1.38`), frames HSQC F1 tightly to protonated carbons, and exports new versioned `*_NMR_v1.mnova` + clean 1D `*_NMR_v1.txt` + 300-dpi cropped 1D & 2D PNGs with live `¹³C` coverage audit reporting.
     - *(Tip for MestReNova users: close any open desktop MestReNova window before running `NMR/` SI export; if MestReNova is not installed or busy, `run-all` gracefully skips `NMR/` without affecting any other deliverable.)*
2. **Bidirectional LSD-CEGAR Global CASE Certification + Clean 3-Stage Numbering Gate + `spec_v2` Quantum-Chemistry Integration (`nmr-pub-curator v1.3.0`)**:
   - Feeds **all observed HMBC correlations** (`rows[*].hmbc_all`) into a single exact Mixed-Integer Linear Program (`SciPy HiGHS`, `~1.1` CPU cores) that **jointly optimizes** edge selection, curved Bezier routing, SAT arrowhead clearance, carbon-number placement, formal charges (`[O+]`/`[N+]`), reversed wedges, and explicit-H/`NH₂` takeoff — using classic journal styling (**bold black COSY `#000000` + crimson-red HMBC `#CC1E25`**) and silent **ChemDraw COM 1200-dpi native PNG rendering** on Windows (with proportional pure-Python fallback on macOS/Linux).
   - **Optional Bidirectional LSD-CEGAR (`--cegar auto`)**: When official **LSD 3.5.3** is installed (see [Optional LSD 3.5.3 Setup](#optional-enabling-bidirectional-lsd-cegar-lsd-353-setup) below), automatically verifies exact constitutional-isomer equivalence between the compact drawn HMBC subset and the full experimental table, and logs any proton-deficient blind-zone skeletal bonds into the Word review appendix. **When LSD is not installed, `run-all` seamlessly falls back to Local Joint MILP with zero errors.**
   - **Clean 3-Stage Structure & Numbering Gate (`draft-2d` → `lock-numbering` → `run-all`)**:
     - **Stage 1 (`draft-2d`)**: Emits a **clean UNNUMBERED** `<id>_2D_Draft.cdxml/.png` (0 loose textboxes) so you can freely run ChemDraw `Clean Up Structure`, redraw half the structure, or replace it with your own house drawing with zero floating-label risk.
     - **Stage 2 (`lock-numbering`)**: Choose **Option A** (hand back unnumbered `.cdxml` → locks coordinates with `0.000 pt` drift and stamps clean outward-bisector numbers onto `<id>_2D_Numbered.cdxml/.png`) OR **Option B** (manually number all carbons supporting `1`, `1'`, `C-1`, `C1` → enforces 5 hard checks: single structure, `Structure-Diff`, 0 floating labels, 0 duplicates/overcrowded carbons, and 100% carbon coverage before saving versioned `*_spec_v2.json`).
     - **Stage 3 (`run-all`)**: Strips temporary manual labels from plain `<id>_Structure.cdxml`, Kabsch-aligns 3D PyMOL to your locked 2D orientation (automatically upgrading from MMFF94s to DFT-optimized lowest-energy conformers with chirality-aware matching when `spec_v2` `qc_results` are attached), generates unified pure-black Word/SI quantum-chemistry prose, tables, and figures using native Word `SEQ TableS`/`FigureS` numbering, and prints a **5-branch smart stereochemistry pathway advisor** `[NEXT-STEP HANDOFF]` card (distinguishing X-ray available, achiral, mandatory DP4+, rigid NOESY-locked direct ECD vs. chromophore-free Mosher/VCD, and flexible macrocycle A/B choice).
3. **One-Command 9-Deliverable Publication Package**:
   - Full-stereochemistry plain ACS Document 1996 **`.cdxml` + 600-dpi `.png`**
   - Editable minimal-crossing **COSY/HMBC `.cdxml`** (strict ACS Document 1996 `14.4 pt` bonds)
   - Combined 600-dpi **Fig 1A + PyMOL 3D NOESY `.png` & `.pdf`** (with pure-Python 3D fallback & `--fast-3d` mode)
   - Native editable **`.pptx`** & offline interactive browser **`3D_NOESY_Studio.html`**
   - 100%-synced **Excel `.xlsx`** (journal table + complete 2D audit) & **Word `.docx`** manuscript draft (with CASE/CEGAR & blind-zone audit appendix)
   - Auto-exported **`NMR/` SI 1D + 2D bundle** (`*_NMR_v1.mnova` + `*_NMR_v1.txt` + 300-dpi PNGs)
   - Plus **Known-Compound / Multi-Compound Series Lean Mode** (`build-series-tables`) for JNP gray-header comparison tables!
4. **Built-In Anti-Hallucination & Legacy No-JSON Bridge**:
   - **`inspect-smiles`** (`--smiles` / `--cdxml` / `--mol`) outputs exact chiral `Mapped SMILES` (`:1..:N`) and a readable heavy-atom topology table so LLMs never miscount SMILES indices.
   - **5-Layer Deterministic RDKit `validate` Gate** strictly halts `run-all` on any atom-map scramble, multiplicity mismatch, non-oxygenated downfield `sp³` carbon (`≥ 72 ppm`), disconnected COSY pair, impossible `≥5J` HMBC distance, or `alpha`/`beta` NOESY face conflict — **0 LLM tokens, works with every model (Gemini, Claude, DeepSeek, GPT, Qwen)**.
5. **Zero-Python Setup Across Any Laptop**:
   - Powered by version-pinned PEP 0723 headers via [`uv`](https://docs.astral.sh/uv/) — **no pre-installed Python, Conda, PyMOL, ChemDraw, or Office required**. Built-in `doctor` checks environment health in one command.

---

## Quick Installation & Upgrading

> **Upgrading from an older version (`v1.0` / `v1.1.x`)**: Simply extract the new archive and re-run the installer (or overwrite the two skill folders for DSH/Codex/Claude/Cursor). Existing `tools/lsd/` binaries and `uv`/PyMOL caches are automatically preserved — upgrades finish in ~10 seconds without re-downloading Python or PyMOL!

### Option A: One-Click Install for Antigravity (Recommended)

Download the latest release archive (e.g., `np-nmr-suite-v1.3.0.zip` or colleague `all-in-one` bundle), **extract all files first**, and run:

- **Windows**: Double-click **`一键安装插件.bat`** (auto-copies plugin to `%USERPROFILE%\.gemini\config\plugins\np-nmr-suite`, preserves any existing `tools/lsd/` on upgrades, checks/installs `uv`, optionally uses Tsinghua PyPI mirror, runs both `doctor` checks + Menthol MILP test + PyMOL 600-dpi pre-warming, and auto-detects MestReNova).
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

## Optional: Enabling Bidirectional LSD-CEGAR (LSD 3.5.3 Setup)

> **Not required to start!** Because **LSD 3.5.3** (Jean-Marc Nuzillard, CNRS / Université de Reims) is distributed under the **GNU GPL** license, this pure **MIT** repository does **not** bundle LSD binaries or source code. Without LSD installed, `np-nmr-suite` runs smoothly with **Local Joint MILP** (zero errors). Installing LSD 3.5.3 unlocks full **Bidirectional LSD-CEGAR** global constitutional-isomer certification automatically (`--cegar auto`).

### Step 1: Download Official LSD 3.5.3
Download the free open-source LSD 3.5.3 package from the official GitHub Pages site:
- Official GitHub Pages: **https://nuzillard.github.io/LSD/**
- Source repository: **https://github.com/nuzillard/LSD**

- **Windows**: Download the official Windows binary archive and extract `lsd.exe` and `outlsd.exe`.
- **macOS (Apple Silicon M1–M4 / Intel) & Linux**: Download the official LSD C source archive (`LSD-*.tar.gz`), extract it, and build native binaries (~3 seconds; macOS requires `xcode-select --install`, Linux requires `gcc` & `make`):
  ```bash
  cd LSD-*/Src && make
  ```
  This produces native `lsd` and `outlsd` binaries. *(If using a prebuilt macOS archive and macOS Gatekeeper blocks execution, run `xattr -dr com.apple.quarantine lsd outlsd`.)*

### Step 2: Configure Discovery (Choose Any One of 3 Methods)

`lsd_bridge.py` checks these 3 locations automatically (in priority order):

1. **Method 1 — Drop directly into the plugin folder (Simplest, no env vars)**:
   Copy `lsd` & `outlsd` (`lsd.exe` & `outlsd.exe` on Windows) into `tools/lsd/` inside the installed `nmr-pub-curator` skill:
   - **Antigravity**: `~/.gemini/config/plugins/np-nmr-suite/skills/nmr-pub-curator/tools/lsd/`
   - **DSH Next / Claude Code / Codex / Cursor**: `~/.<host>/skills/nmr-pub-curator/tools/lsd/`
   - *(Our `install_windows.ps1` and `install_macos_linux.sh` installers automatically preserve your existing `tools/lsd/` folder during future upgrades.)*
2. **Method 2 — Set `LSD_BIN_DIR` environment variable (Best if sharing LSD across multiple tools)**:
   - **Windows PowerShell** (persisted to User Registry; detected immediately even by open terminals via `winreg` fallback):
     ```powershell
     [Environment]::SetEnvironmentVariable("LSD_BIN_DIR", "D:\tools\LSDos-3.5.3", "User")
     ```
   - **macOS / Linux** (add to `~/.zshrc` or `~/.bashrc`):
     ```bash
     export LSD_BIN_DIR="$HOME/tools/LSDos-3.5.3"
     ```
3. **Method 3 — Add to system `PATH`**: Place the directory containing `lsd` and `outlsd` on your system `PATH`.

### Step 3: Verify in One Command
Ask your AI agent to **"Run nmr doctor"** (or run `uv run .../nmr_pub_cli.py doctor`). You should see:
```text
LSD-CEGAR       : OK (.../lsd) [Bidirectional global CASE certification active]
```

---

## Typical Workflows (Natural-Language Prompts)

| Scenario | What to Say to Your AI Agent |
| :--- | :--- |
| **1. 2D NMR Elucidation** | `Elucidate 2D NMR: <Bruker folder or .mnova path>` *(emits validated single-source `<id>_spec.json` with full `rows[*].hmbc_all`)* |
| **2. Stage-2 2D Structure Review** | `Generate a 2D draft first so I can adjust the drawing in ChemDraw: <spec.json>` |
| **3. Full Publication Package + SI NMR** | `Curate publication figures, tables, and SI NMR spectra: <folder or spec.json>` *(works smoothly even with fast/low-cost models!)* |
| **4. Lock Hand-Redrawn ChemDraw** | `Lock structure using my redrawn <file.cdxml> and build the full suite` *(say "preserve my native style" for `--preserve-user-style`, or "switch to JNP style" for `--style JNP风`)* |
| **5. Known Compound (Lean Mode)** | `Known compound — prepare JNP comparison tables and plain ACS 1996 ChemDraw: <path>` |
| **6. Spec-Guided SI 1D+2D Only** | `Generate SI 1D/2D peak-picked & integrated spectra (.mnova + _NMR.txt + 300 dpi PNGs) using <spec.json>` |
| **7. Environment Check** | `Run nmr doctor to verify my local environment` |

### Recommended Model Strategy (Best Accuracy & Lowest Quota Cost)

Because all 2D cleanup, Bidirectional LSD-CEGAR + Joint MILP HMBC routing, 5-layer RDKit validation, Kabsch 2D↔3D alignment, PyMOL 600-dpi rendering, SI NMR processing, and Excel/Word/PPTX export are executed by **deterministic local scripts**, you only need a top-tier reasoning model for the chemistry-intensive step:

| Stage | Task | Recommended Model & Thinking Effort | Why |
| :--- | :--- | :--- | :--- |
| **Stage 1 (Elucidation → JSON)** | 2D NMR structure elucidation **or** converting legacy text/notes into a validated `<id>_spec.json` | **Gemini Neon 4** or **GPT-6.3 Astra** at **Maximum / Highest Thinking** (`XHigh`) | Guarantees accurate multi-ring topology reasoning, chiral stereochemistry, full `hmbc_all` extraction, and 0-error `atom_map_to_label` mapping passing the 5-layer `validate` gate. |
| **Stage 2 (Publication Curation)** | Generating the full 9-deliverable suite, switching `JACS` / `JNP` styles, locking hand-redrawn `.cdxml`, or exporting SI 1D+2D from a validated `spec.json` | **Any lowest-cost / fastest model** (e.g., Flash / Hydrogen / Mini tiers) | Downstream outputs are 100% deterministic Python/MILP/CEGAR/PyMOL/Mnova — economical models produce **pixel-identical publication figures, tables, and SI spectra** at a fraction of the quota cost. |

### Already Elucidated Without `spec.json`? (Legacy Handoff)

- **If your old elucidation chat is still open**: Ask the agent in that chat to run `inspect-smiles`, export `<id>_spec.json` conforming to `schema_v1.json` (preserving all clean HMBCs in `hmbc_all`), and pass `validate` (`ok=True`). Then open a clean chat (using your most economical model) to generate the full publication package.
- **If you only have old notes / tables / `.cdxml` / PNG**: Put them in one folder and ask the agent (Stage 1 model) to run `inspect-smiles` (for PNG-only inputs, pasting SMILES via ChemDraw `Copy As SMILES` takes 5 seconds and guarantees zero chirality error), pass the 5-layer `validate` gate, and run the full pipeline.

---

## Repository Structure

```text
np-nmr-suite/
├── README.md                              # English documentation (this file)
├── README_CN.md                           # 中文完整说明文档
├── LICENSE                                # MIT License (pure MIT, zero GPL binaries)
├── CITATION.cff                           # Citation metadata
├── CHANGELOG.md                           # Public release history
├── docs/images/                           # Public showcase figures (Artemisinin & Menthol)
├── 一键安装插件.bat                        # Windows one-click installer (Latest)
├── install_windows.ps1                    # Windows PowerShell installer (UTF-8 BOM)
├── install_macos_linux.sh                 # macOS / Linux installer (LF)
├── np-nmr-suite/                          # Latest (v1.3.0) self-contained plugin
│   ├── plugin.json
│   ├── standalone/3D_NOESY_Studio_Standalone.html
│   └── skills/
│       ├── local-nmr-bridge/              # Dual-engine Mnova + pure-Python Bruker NUS 2D + SI 1D/2D (v1.8.0)
│       └── nmr-pub-curator/               # LSD-CEGAR + Joint MILP + 3-Stage Gate + spec_v2 QC + PyMOL 3D
├── 1.0/                                   # Immutable frozen snapshot of v1.0.0
├── 1.1/                                   # Immutable frozen snapshot of v1.1.0
├── 1.1.1/                                 # Immutable frozen snapshot of v1.1.1
├── 1.1.2/                                 # Immutable frozen snapshot of v1.1.2
├── 1.1.4/                                 # Immutable frozen snapshot of v1.1.4
└── 1.3.0/                                 # Immutable frozen snapshot of v1.3.0
```

---

## Companion Repository (Standalone CASE-Certified Solver)

For the standalone, deterministic **Bidirectional LSD-CEGAR** spectroscopic certification engine, 21-molecule published natural-product benchmark corpus, and one-command benchmark reproduction scripts (MIT License), see our companion repository:
- **[`nmr-cegar`](https://github.com/1918141147/nmr-cegar)** — couples Joint MILP layout synthesis with LSD 3.5.3 isomer enumeration (`18/18 = 100.0%` exact equivalence across all completed full-table enumerations, `0.0000 pt` native `.cdxml` drift).

---

## Citation & License

Released under the [MIT License](LICENSE). If **NP NMR Suite** assists your structure elucidation, SI spectra processing, or manuscript figures, please cite this repository using [CITATION.cff](CITATION.cff).
