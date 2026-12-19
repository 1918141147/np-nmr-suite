# NP NMR Suite v1.0.0 (Initial Public Release / 首次公开发布)

## English Summary

**NP NMR Suite v1.0.0** is an end-to-end, zero-Python-setup natural-product NMR elucidation and publication curation suite for AI agents (**Antigravity**, **DSH Next**, **Claude Code**, **Codex**, and **Cursor**).

### What's Included
- **Dual-Engine 1D/2D NMR Bridge (`local-nmr-bridge`)**:
  - Headless **MestReNova** `.mnova` reader (direct real-matrix slicing even with `0` stored 2D peaks, read-only source protection) + **pure-Python Bruker** engine (`1r`/`2rr` and raw `fid`/`ser` FFT + NUS-IST + phase-sensitive States-TPPI NOESY, zero Mnova needed).
  - Publication-clean **SI 1D (`analyze-1d`)**: spec-guided valley-split ¹H integration skipping solvent/H₂O/grease, clean 1D `_NMR.txt`, 300-dpi cropped PNGs, and versioned `*_SI1D_v1.mnova`.
- **Joint MILP Minimal-Crossing Publication Engine (`nmr-pub-curator`)**:
  - Jointly optimizes HMBC selection (100% bond + local anti-isomer pinning from full `rows[*].hmbc_all`), curved Bezier routing, SAT arrowhead clearance, carbon numbering, and explicit-H/`NH₂` takeoff (`SciPy HiGHS`, `~1.1` CPU cores).
  - Stage-2 `draft-2d` → ChemDraw tweak → `--user-cdxml` zero-drift structure lock (`0.000 pt`) with optional `--preserve-user-style` native XML overlay & Kabsch 2D↔3D PyMOL 600-dpi sync.
  - One-command 8-deliverable suite (ACS 1996 plain `.cdxml`/`.png`, COSY/HMBC `.cdxml`, 600-dpi Fig 1A+1B `.png`/`.pdf`, editable `.pptx`, offline `3D_NOESY_Studio.html`, synced Excel & Word drafts in **`JACS`** or **`JNP`** presets) + lean **Known-Compound / Series Table Mode**.
- **Anti-Hallucination & Legacy No-JSON Bridge**:
  - `inspect-smiles` (`--smiles` / `--cdxml` / `--mol`) for error-free atom-index mapping + strict **5-layer deterministic RDKit `validate` gate** (0 LLM tokens).
  - Layer-0 direct cached-venv PyMOL 600-dpi launcher + pure-Python 3D fallback + `--fast-3d` mode + built-in `doctor` health checks.

- **Recommended Model Strategy**: Use **Gemini Neon 4** or **GPT-6.3 Astra** at **Maximum Thinking (`XHigh`)** for 2D elucidation and generating the validated `<id>_spec.json`; once `spec.json` passes `validate`, switch to **any lowest-cost / fastest model** for all downstream figure/table generation (100% deterministic Python/MILP/PyMOL outputs).

### Quick Start
1. Download **`np-nmr-suite-v1.0.0.zip`** from Assets below and extract it.
2. **Windows**: Double-click `一键安装插件.bat` (installs to Antigravity, sets up `uv`, runs `doctor` + Menthol MILP test + PyMOL pre-warming).
3. **macOS / Linux**: Run `chmod +x install_macos_linux.sh && ./install_macos_linux.sh`.
4. **DSH Next / Claude Code / Codex / Cursor**: Copy `np-nmr-suite/skills/local-nmr-bridge` and `np-nmr-suite/skills/nmr-pub-curator` into your host's `skills/` directory.

---

## 中文发布说明

**NP NMR Suite v1.0.0** 是一套免系统 Python 配置、跨平台开箱即用的天然产物 1D/2D 核磁解谱与发表级数据整理 AI 技能套件（兼容 **Antigravity / DSH Next / Claude Code / Codex / Cursor**）。

### 核心亮点
- **双引擎解谱 + SI 1D 处理（`local-nmr-bridge`）**：同时支持 MestReNova `.mnova`（可穿透 0 存盘 2D 峰表直读实矩阵，原文件严格只读）与纯 Python Bruker 原始目录（含 NUS-IST 与相敏 NOESY，无需安装 Mnova）；内置归属指导型谷值拆分 ¹H 积分、去杂峰灰线、导出纯 1D `_NMR.txt` 与 300 dpi 高清图。
- **联合 MILP 最少交叉制图 + 一键发表级 8 件套（`nmr-pub-curator`）**：从全量实测 HMBC 自动求得 100% 锁定结构且最少交叉的全局最优排布；支持 `draft-2d` → ChemDraw 重画 → `--user-cdxml` 零漂移锁结构（可选 `--preserve-user-style` 原位保真画风）与 Kabsch 2D↔3D PyMOL 600 dpi 对齐；一键交付纯手性 `.cdxml`、COSY/HMBC `.cdxml`、600 dpi 合图、可编辑 `.pptx`、离线 3D HTML 工作台、Excel 审计表与 **`JACS风` / `JNP风`** Word 初稿，并内置已知化合物三线对比表精简模式。
- **旧解谱无痛衔接 & 防假图双保险**：新增 `inspect-smiles`（支持 `--smiles` / `--cdxml` / `--mol` 提取精确手性与拓扑表）+ 严格 5 层 RDKit `validate` 化学逻辑硬门禁（0 Token，拦截碳号串位、COSY/HMBC 键距异常及 NOESY α/β 冲突）；Layer 0 直调本地缓存 PyMOL 彻底避免宿主 `uv` 版本冲突导致的 3D 降级。

- **推荐模型分工**：2D 解谱与首次生成 `spec.json` 推荐使用 **Gemini Neon 4** 或 **GPT-6.3 Astra**（开启**最高思考深度** / `XHigh`）；拿到通过 5 层校验的 `spec.json` 后，后续出全套图、换风格与制表切换**任意最省额度轻量模型**即可（全由本地确定性脚本完成，画质 100% 一致）。

### 快速安装
1. 下载下方附件 **`np-nmr-suite-v1.0.0.zip`** 并完整解压；
2. **Windows**：双击 `一键安装插件.bat`（零 Python 环境自动配置并预热 PyMOL + 双 `doctor` 体检）；**macOS / Linux**：运行 `./install_macos_linux.sh`；
3. **DSH Next / Claude Code / Codex / Cursor**：直接把压缩包里 `np-nmr-suite/skills/` 下的两个技能目录拷入对应宿主的 `skills/` 文件夹即可。
