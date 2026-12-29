---
name: nmr-pub-curator
description: >-
  Publication-grade 2D NMR data curation and figure generation workflow (v1.2.0) for
  natural products and organic small molecules. Powered by Bidirectional LSD-CEGAR
  global CASE certification (auto-enabled when LSD 3.5.3 is installed, with seamless
  fallback to Local Joint MILP) and minimal-crossing HMBC selection & layout (3x
  lossless acceleration) with Clean 3-Stage Structure & Numbering Gate (Stage 1
  unnumbered 2D draft -> Stage 2 lock-numbering auto or strict 5-rule manual check ->
  Stage 3 locked user-redrawn ChemDraw .cdxml with 0.000 pt drift,
  --preserve-user-style native XML overlay, and Kabsch 2D-to-3D PyMOL sync). Builds 100%-synced Excel NMR tables, ACS
  1996 plain structure + COSY/HMBC CDXML/SVG/PDF, PyMOL 600-dpi 3D NOESY overlays
  (with pure-Python fallback), native editable PPTX, offline interactive 3D HTML
  studio, and journal-ready Word (.docx) drafts in selectable "JACS风" or "JNP风"
  presets.
---

# NP NMR Publication Curator (`nmr-pub-curator`, v1.2.0)

Single-source publication CLI (`scripts/nmr_pub_cli.py`, zero system Python required via `uv run` with version-pinned dependencies) powered by the **Bidirectional LSD-CEGAR + Joint MILP HMBC Layout Engine (`scripts/hmbc_layout_engine/`)** (auto-runs global LSD 3.5.3 isomer equivalence certification whenever `lsd` is installed via `LSD_BIN_DIR` or `PATH`, and gracefully falls back to Local Joint MILP with zero error when LSD is absent), producing 100%-synced **Full-Stereo Plain Structure (`<id>_Structure.cdxml/.png`) + Excel Table 1 + ACS 1996 minimal-crossing COSY/HMBC `.cdxml` + PyMOL 600-dpi 3D NOESY `.pdf`/`.png` + Editable `.pptx` + Offline `3D_NOESY_Studio.html` + Journal `.docx` (with CASE/CEGAR & blind-zone review notes)** (all intermediates tucked in `_build/`). Default style: **`JACS风`** (optional **`JNP风`**); default HMBC mode: **`auto_aesthetic`** (minimal-crossing + 100% structural pinning from full `rows[*].hmbc_all`).

> **Token-Saving Rule**: Only read `references/workflow_guide.md`, `references/schema_v1.json`, or `references/journal_checklist.md` when you need to **build/fix a spec from scratch** or use advanced overrides. When a valid `*_spec.json` already exists on disk, follow the **Fast Path** below directly!

## 1. Route by User Request

### Route A — Standard New-Compound Handoff (`*_spec.json` already exists — Fast Path!)
1. **Locate `*_spec.json`** in the user-provided folder (or reuse the one just created in this chat). **Do NOT `read_file` the entire large JSON into context** unless `validate` reports errors — pass its path straight to the CLI!
2. **Stage-1 Clean Unnumbered 2D Structure & Stage-2 Mandatory Numbering Lock Gate** (auto-run right after `local-nmr-bridge` 2D elucidation, OR whenever starting a new compound):
   - **Stage 1 (`draft-2d`)**: Emits a **clean UNNUMBERED** `<id>_2D_Draft.cdxml` + `<id>_2D_Draft.png` (ZERO loose carbon-number textboxes, so the user can freely `Clean Up Structure`, delete/redraw half the molecule, or replace the entire file with their own ChemDraw template without ever causing floating-label swaps!).
     ```powershell
     uv run "<skill_dir>/scripts/nmr_pub_cli.py" draft-2d --spec "<SPEC.json>" --out-dir "<OUT_DIR>"
     ```
   - **Stage 2 (`lock-numbering`)**: Once the user finalizes their ChemDraw layout (only 1 target molecule on canvas), lock carbon numbering via ONE of two clean modes BEFORE publication or QC calculations:
     ```powershell
     uv run "<skill_dir>/scripts/nmr_pub_cli.py" lock-numbering --spec "<SPEC.json>" --user-cdxml "<USER.cdxml>" --out-dir "<OUT_DIR>"
     ```
     - **Option A (Unnumbered `.cdxml` → Auto-Numbering)**: 0 manual labels → locks user's 2D coordinates (`0.000 pt` drift), stamps clean outward-bisector carbon numbers from `spec.json` onto `<id>_2D_Numbered.cdxml/.png` for quick inspection, and passes straight to Stage 3!
     - **Option B (User-Numbered `.cdxml` → Strict 5-Rule Verification Gate)**: User manually numbers ALL carbons (supports `1`, `1'`, `C-1`, `C1`) → CLI enforces **0 multi-structure canvases, exact `Structure-Diff` connectivity match, 0 floating/`Clean-Up`-displaced labels, 0 overcrowded carbons, 0 duplicates, and 100% carbon coverage** (`Exit 1` hard block if anything is missing/wrong!). Only when 100% valid does it write a new versioned `*_spec_v2.json` (original preserved) and emit `[NEXT-STEP HANDOFF]`!
3. **Stage-3 Run full pipeline in ONE command** (default style: **`JACS风` = bold black COSY `#000000` + preprint crimson red HMBC `#CC1E25`**, pure black Word prose with **black-text yellow-highlighted** missing placeholders; auto-exports `NMR/` SI 1D+2D bundle whenever `nmr_source_path` & Mnova are available; passing `--user-cdxml` automatically enforces the exact same Stage-2 Numbering Lock Gate and strips temporary labels from plain `<id>_Structure.cdxml`!):
   ```powershell
   # Standard run (uses spec's structure_2d_cdxml or auto-2D, JACS风 default; auto-exports NMR/ when Mnova + nmr_source_path exist):
   uv run "<skill_dir>/scripts/nmr_pub_cli.py" run-all --spec "<SPEC.json>" --out-dir "<OUT_DIR>" --style JACS风

   # With user-finalized ChemDraw .cdxml (enforces Numbering Gate + 0.000 pt structure lock; add --preserve-user-style for native XML overlay):
   uv run "<skill_dir>/scripts/nmr_pub_cli.py" run-all --spec "<SPEC.json>" --user-cdxml "<USER.cdxml>" --out-dir "<OUT_DIR>" --style JACS风
   ```
   - **Auto `NMR/` SI Subfolder**: `run-all` automatically invokes `local-nmr-bridge analyze-1d` into `<OUT_DIR>/NMR/` to save a new versioned `<id>_NMR_v1.mnova` (spec-guided 1D ¹H/¹³C peak-picked/integrated/referenced + clean SI-framed 2D pages with zero 2D peak clutter), clean 1D `<id>_NMR_v1.txt`, and 300 dpi whitespace-trimmed PNGs for ALL 1D+2D pages (gracefully skipped with a note if Mnova is unavailable or GUI-locked; pass `--no-nmr-export` to skip explicitly).
   - **Auto `spec_v2` Quantum-Chemistry Integration (`auto-ecd-dp4 export-back` handback)**: When `<SPEC.json>` contains a `qc_results` block (schema `spec_schema_version: "2.0"`, 100% optional/backward-compatible), `run-all` automatically (a) validates `qc_results` connectivity/bounds in Layer 7, (b) renders 600-dpi PyMOL 3D NOESY directly from the promoted **DFT lowest-energy conformer** with chirality-aware mapping (X-ray `.cif` still takes precedence), and (c) merges pure-black DP4+/ECD configuration prose, 3-line summary tables (`SEQ TableS`), and high-res QC figures (`SEQ FigureS`, numbering continuously into Experimental Spectra) into the final Word manuscript.
   - **Natural-Language Intent Translation (NEVER dump CLI flag menus to the user — translate plain speech quietly!)**:
     - “先出无编号 2D 草稿让我改画法” → `draft-2d`
     - “给这个 ChemDraw 自动编号并确认” / “校验我手动编号的 ChemDraw 并同步 JSON” → `lock-numbering --user-cdxml <file>`
     - “用我重画的 cdxml，按默认（JACS）画风出全套” → `run-all --user-cdxml <file>`
     - “保留我原图自己的画风/字体，不要改样式” → add `--preserve-user-style`
     - “换成 JNP 蓝箭头 / 黑粗 COSY” → add `--style JNP风`
     - “箭头越少越好” → add `--hmbc-mode auto_compact`; “只画我指定的箭头 / 必画某条 / 别画某条” → `--hmbc-mode fixed_manual` or `hmbc_must_include`/`hmbc_must_exclude`
     - “不用 CEGAR / 跳过全局 LSD 认证快速出图” → add `--no-cegar` (default `--cegar auto` auto-runs Bidirectional LSD-CEGAR when LSD 3.5.3 is installed)
     - “不需要导出 Mnova/NMR 谱图” → add `--no-nmr-export`
     - “老电脑快速预览 3D” → add `--fast-3d` (12 conformers + 300 dpi 3D; HMBC MILP stays 100% lossless exact)
     - “检查一下环境/依赖” → `uv run "<skill_dir>/scripts/nmr_pub_cli.py" doctor`
   - **Structure-Diff safety**: if the user altered chemical connectivity in `<USER.cdxml>`, CLI halts with a structured `Structure-Diff` report instead of mislabeling atoms — sync `smiles`/`spec.json` upstream before re-running.
4. **Visually inspect `<id>_Fig1_Combined.png` once** (`read_file`) to confirm clean layout (and spot-check `<OUT_DIR>/NMR/` PNGs if exported), then deliver.

### Route B — Known-Compound Lean Mode (Trigger: “这是已知化合物，整理发文数据”)
Skip PyMOL 3D NOESY, COSY/HMBC arrows, `Fig1_Combined`, `.pptx`, and HTML Studio. Deliver **ONLY** inside `<项目目录>\发文级数据整理\<id或系列名>_已知化合物整理_v<N>_<YYYY-MM-DD>\`:
1. **JNP Gray-Header NMR Tables (`.docx` + `.xlsx`)**:
   ```powershell
   uv run "<skill_dir>/scripts/nmr_pub_cli.py" build-series-tables --series-spec "<SERIES.json>" --out-dir "<OUT_DIR>"
   ```
   *(Or pass `--specs A_spec.json B_spec.json ...`; schema at `references/series_schema_v1.json`.)*
2. **Plain Editable ACS 1996 ChemDraw Structure (`.cdxml` + `.png`)**: Generate via the `chemdraw` skill if installed, OR use the built-in zero-dependency fallback:
   ```powershell
   uv run "<skill_dir>/scripts/nmr_pub_cli.py" build-structure --smiles "<SMILES>" --compound-id "<id>" --out-dir "<OUT_DIR>"
   ```
3. Keep `<id>_series_spec.json` alongside for future series merging. Skip the 3D HTML/PPT hint block below.

### Route C — No `*_spec.json` Yet (Raw Notes / Legacy Elucidation / Ugly Draft / Raw Spectrum)
- If only raw `.mnova`/Bruker data exists (unelucidated): invoke **`local-nmr-bridge`** first to elucidate and emit `<id>_spec.json`, then run Route A.
- If prior elucidation notes (Markdown/Word/chat/table) or an ugly legacy figure exist without `*_spec.json`:
  1. **Zero-guessing SMILES & atom-index inspection (NEVER count SMILES characters by eye!)**:
     - If a `.cdxml` or `.mol`/`.sdf` exists: run `uv run "<skill_dir>/scripts/nmr_pub_cli.py" inspect-smiles --cdxml "<FILE.cdxml>"` (or `--mol`) to extract exact chiral `Mapped SMILES` (`:1..:N`), CIP centers, and the heavy-atom topology table (`ctype`, `env`, `neighbors`).
     - If a text SMILES exists: run `uv run "<skill_dir>/scripts/nmr_pub_cli.py" inspect-smiles --smiles "<SMILES>"` first.
     - If ONLY a PNG structure image exists (no SMILES, no `.cdxml`): ask the user to copy SMILES from ChemDraw (`Copy As SMILES`, 5 s, 0 chirality error); if unavailable, visually transcribe, run `inspect-smiles`, and **mandatorily pause on `draft-2d`** for user stereochemistry confirmation.
  2. **Build & pass the 5-layer `validate` gate (Exit 0)**: Read `references/schema_v1.json`, paste `Mapped SMILES` into `spec["smiles"]`, map `"1".."N"` strictly from the `inspect-smiles` table into `atom_map_to_label`, preserve **ALL clean observed HMBCs in `rows[*].hmbc_all`** (no manual pre-pruning), populate `elucidation_paragraphs` (leave missing `[α]`/mp/HRMS as `[...]`), and verify `validate` exits 0 (0 multiplicity / heteroatom / COSY / HMBC-distance / NOESY-face errors).
  3. **Never inherit distorted legacy `.cdxml` coordinates**: generate clean 2D via `draft-2d` (for review/ChemDraw tweak) or `run-all` directly without `--user-cdxml` unless the user explicitly hands over a polished ChemDraw drawing.

## 2. Default Output Paths & Guardrails
- **Default Output Root** (unless user specifies a custom path): `<当前课题目录>\发文级数据整理\`
  - New compound: `<id>_JNP发文级整理_v<N>_<YYYY-MM-DD>\`
  - Known compound: `<id或系列名>_已知化合物整理_v<N>_<YYYY-MM-DD>\`
- **Appended Word SI Spectra Format (Rule 9)**: Whenever raw NMR/HRMS/UV/IR data are supplied, append `Supporting Information — Experimental Spectra (<id>)` at the end of `<id>_Structure_Elucidation.docx` in JMC house order (`¹H → ¹³C → HSQC → COSY → HMBC → NOESY/ROESY → HRMS → UV → IR`, 2 centered figures/page, captions below, native `SEQ FigureS` numbering, `HSQC`/`HMBC` omit single frequency). Use **original instrument images** without redrawing (only fix wrong preset frequency headers in a versioned `.mnova` copy). Format HRMS as **1 clean spectrum + 1-row editable 6-column `af1` table (`Measured m/z | Cal m/z | Error(mmu) | Error(ppm) | Ion Formula | Ion`, single-line `Ion` column) + caption**. Keep all confirmed text, tables, and captions **pure black (`#000000`)**, and mark **missing experimental `[...]` placeholders with black text + yellow highlight** (`--track-blue` reserved strictly for revision tracking) — see `references/journal_checklist.md` Rule 9.
- **Hard Rules**: Never overwrite source `.mnova`/`.docx`/prior versions (use `--word-out` + `--track-blue` for `.docx` revisions); never fabricate missing physical constants (`[α]`, mp, UV, IR, CCDC, HRMS → leave yellow-highlighted `[...]`); never call an MMFF94 conformer an X-ray crystal structure; cap local CPU concurrency `<= 4` threads.

## 3. Mandatory Post-Delivery Hints & Next-Step Handoff Card (New-Compound Full Suite Only)
Always end `draft-2d` and `run-all` deliveries with:
1. The concise interactive-editing & style-switch hints (for `run-all`):
   - **交互编辑**：如需开关任意氢、增删/弯曲 α/β NOESY 箭头或换 3D 视角，用浏览器双击 `<化合物名>_3D_NOESY_Studio.html` 即可编辑并**一键导出高清图/可编辑 PPT**（导出配置 JSON 发给我可光追重跑 PyMOL 600 dpi）；也可用 PowerPoint/WPS 打开 `<化合物名>_Fig1_Editable.pptx`、ChemDraw 打开 `<化合物名>_Fig1A_COSY_HMBC.cdxml` 直接微调。
   - **风格切换**：当前默认 **JACS 风**；如需黑粗 COSY / 蓝箭头 HMBC / 紫箭头 NOESY，可随时切 **JNP 风**（`--style JNP风` 或 HTML 右上角一键切换）。
2. **Verbatim `[NEXT-STEP HANDOFF]` Card**: Copy the exact `立体与计算路径诊断` and `可直接复制提示词` printed by the CLI at the end of stdout (containing the exact `<id>_spec*.json` / `<id>_2D_Draft.cdxml` absolute paths and automatic rigid-vs-flexible DP4+/ECD/chromophore/X-ray routing so rigid NOESY-locked molecules skip unnecessary DP4+ and go straight to ECD) so the user can paste directly into a fresh chat or lower-tier model with zero path typos!
