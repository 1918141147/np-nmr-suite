# NP NMR Suite v1.1.4

Major publication-polish and workflow-ergonomics release for **NP NMR Suite** (includes all `v1.1.3` `[ChemEnv]` validator fixes).

## Highlights
- **Native ChemDraw COM 1200-dpi PNG Rendering (Windows) & Pure-Python Fallback Hardening**:
  - Automatically exports 1200-dpi anti-aliased native ChemDraw PNGs silently via isolated ASCII temp copies (without interfering with open ChemDraw windows, restoring user preferences cleanly) for combined figures, PPTX, HTML Studio, and Word drafts.
  - Fixes proportional `pt_scale` scaling and macrocycle COSY double-bond rendering in the cross-platform pure-Python fallback renderer (macOS/Linux / non-ChemDraw machines).
- **Classic Journal `JACS风` Default Palette**:
  - Default `JACS风` now uses bold black COSY bonds (`#000000`) + crimson-red HMBC arrows (`#CC1E25`) and crimson-red β-face NOESY arrows (`#CC1E25`).
- **Stage-2 Pre-Numbered 2D Draft + `sync-labels` Isomorphism Writeback**:
  - `draft-2d` pre-annotates editable carbon numbers on `<id>_2D_Draft.cdxml/.png`; editing numbers in ChemDraw and passing `--user-cdxml` automatically syncs renamed labels into a new versioned `*_spec_v2.json` via topology isomorphism (original spec untouched, duplicate/collision guarded).
- **Pure-Black Word Drafts, Yellow-Highlighted Missing Placeholders & `[NEXT-STEP HANDOFF]` Cards**:
  - Confirmed manuscript/SI text and HR-ESI-MS tables stay strictly pure black (`#000000`), while pending `[...]` placeholders use black text with yellow highlight (`WD_COLOR_INDEX.YELLOW`).
  - `draft-2d` and `run-all` print copy-paste `[NEXT-STEP HANDOFF]` cards with exact paths so downstream curation can be handed off to fast/economical models with zero path typos.

## 中文更新说明
本次 `v1.1.4` 正式版聚焦**发文审美保真、人机编号回写与跨模型无缝接力**（完整包含 `v1.1.3` 校验补丁）：
- **ChemDraw COM 原生 1200 dpi 静默出图**：Windows 装有 ChemDraw 时优先走独立纯 ASCII 临时副本静默导出 1200 dpi 白底抗锯齿原生 PNG（不打断已开窗口、自动还原偏好设置），同步修复无 ChemDraw 及 macOS/Linux 纯 Python 渲染器的 `pt_scale` 等比缩放与大环 COSY 双键均匀度。
- **默认 `JACS风` 升级为经典期刊黑红配色**：黑加粗 COSY（`#000000`）+ 绯红 HMBC（`#CC1E25`）+ 绯红 β 面 NOESY。
- **2D 草稿碳号预标与 `sync-labels` 拓扑同构回写**：完整 2D 解谱后自动输出带可编辑碳号的 `<id>_2D_Draft.cdxml/.png`；在 ChemDraw 中直接改碳号再运行 `run-all --user-cdxml`，自动安全回写为新版 `*_spec_v2.json`（不覆盖原文件）。
- **纯黑 Word + 黄底占位符 + `[NEXT-STEP HANDOFF]` 交接卡片**：正文、表格及 SI HR-ESI-MS 全部保持纯黑 `#000000`，缺失实验数据 `[...]` 统一改为黑字黄底高亮；`draft-2d` / `run-all` 结尾自动输出可直接复制的下一步交接卡片，方便切低成本模型一键续跑。
