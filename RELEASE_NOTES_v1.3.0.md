# NP NMR Suite v1.3.0

Major workflow, quantum-chemistry integration, and dual-audit hardening release for **NP NMR Suite** (supersedes `v1.1.4` and folds in all `v1.2.0` Clean 3-Stage Gate upgrades).

## Highlights
- **Clean 3-Stage Structure & Numbering Gate (`draft-2d` → `lock-numbering` → `run-all`)**:
  - `draft-2d` emits a **clean UNNUMBERED** `<id>_2D_Draft.cdxml/.png` (0 loose textboxes) so chemists can run ChemDraw `Clean Up Structure`, redraw scaffolds, or substitute house templates with zero floating-label corruption.
  - `lock-numbering` supports **Mode A** (unnumbered `.cdxml` → `0.000 pt` lock + outward-bisector auto-numbering onto `<id>_2D_Numbered.cdxml/.png`) and **Mode B** (manual carbon numbering → 5 hard rules + `[Stereo-Diff]` wedge-flip verification + full atomic cascade rename across string/list NMR tables, `ring_labels`, and `qc_results` into a validated versioned `*_spec_v2.json`).
- **Bidirectional `spec_v2` Quantum-Chemistry (DP4+/ECD) Integration**:
  - Backward-compatible `spec_schema_version: "2.0"` schema (`schema_v1.json`, `references/spec_qc_contract.md`) accepting upstream/downstream `lifecycle` and `qc_results` (`dp4`, `ecd`, `dft_3d_conformer`) without breaking legacy `v1.0` specs.
  - `build_3d_mol` automatically upgrades PyMOL 3D NOESY overlays from MMFF94s to DFT-optimized lowest-energy conformers (keeping X-ray `.cif` highest priority) with chirality-aware and NOESY-ranked automorphism selection.
  - `cmd_build_word` automatically generates pure-black (`#000000`) DP4+/ECD manuscript conclusions and a `Supporting Information — Quantum-Chemical Calculations` section with native Word `SEQ TableS`/`FigureS` numbering, OOXML-compliant 3-line tables, mirror cosine formatting (`"0.923 (mirror)"`), and portrait figure height clamping (`≤ 4.6 in`).
- **5-Branch Smart Stereochemistry Pathway Advisor**:
  - `run-all` `[NEXT-STEP HANDOFF]` cards automatically distinguish X-ray available, achiral molecules, mandatory DP4+ (`≥2` centers with any unassigned stereocenter), rigid NOESY-locked structures that can skip DP4+ directly to ECD (or warn Mosher/VCD when UV-transparent chromophores are absent), and flexible macrocycles / uncovered centers (A/B choice).
- **Dual-Audit Hardening & Laptop-Safe CPU Concurrency Cap**:
  - Passed full Mode A dual-model code audit (`Gemini Carbon High` + `Gemini Helium XHigh`) with 100% P0/P1 closure, including fixing `AtomMapNum`-before-CIP priority perturbation on symmetric rings, macrocycle-fused Wiseman–Bredt `bredt_min_s`, broadened J-coupling parsing, and hard CPU thread clamping (`≤ 4`) in both `nmr_pub_cli.py` and `nmr_bridge.py`.

## 中文更新说明
本次 `v1.3.0` 正式版完整整合了本地 `v1.2.0` 3 阶段编号门禁与 `v1.3.0` 量子化学（DP4+/ECD）双向回流闭环，并通过了双模型代码封板双审（`Gemini Carbon High` + `Gemini Helium XHigh`）全量 P0/P1 排雷：
- **全新 3 阶段防错画法与编号锁定门禁**：`draft-2d` 默认输出**纯无编号** `.cdxml/.png`（随便 `Clean Up` 绝不飘字）；`lock-numbering` 支持方案 A（交回无编号图自动 `0.000 pt` 锁画法并外角平分线贴齐碳号）与方案 B（手打碳号过 5 重硬拦截 + `[Stereo-Diff]` 楔形翻转检验 + 全表/字符串/`qc_results` 原子级联改号并先跑 `validate` 再存 `*_spec_v2.json`）。
- **`spec_v2` 双向量子化学回流闭环（100% 向下兼容 `v1.0`）**：支持自动识别 DFT 最低能 3D 构象用于手性感知的 PyMOL 600 dpi 3D NOESY 渲染（仍严格保持单晶 `.cif` 最高优先级），并在 Word 中自动写入纯黑字 DP4+/ECD 结论段及带原生 `SEQ TableS`/`FigureS` 连续编号的量子化学 SI 章节。
- **5 分支刚性/柔性智能立体化学选路卡片**：`run-all` 结尾自动根据手性中心数、环系刚性、NOESY 连通覆盖与真实 UV 发色团（排除 `-C#N`/`S=O`/`P=O` 假发色团），精准分流「单晶已有 / 非手性 / 必跑 DP4+ / 刚性直奔 ECD（跳过 DP4+）或无发色团提示 Mosher/VCD / 柔性大环 A/B 二选一」。
- **双审深度加固 + 本机 CPU `≤ 4` 核硬钳制**：修复 RDKit 清 map 前调 CIP 导致的对称环手性误判、大环嵌套反 Bredt 校验、拓宽 `J` 值解析、规范 Word OOXML 表格与竖图限高，并在 `nmr_pub_cli.py` 与 `nmr_bridge.py` 顶部强制钳制线程数 `≤ 4`。
