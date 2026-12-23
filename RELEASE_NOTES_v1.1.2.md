# NP NMR Suite v1.1.2 (SI 1D/2D Referencing, Baseline, Heteronuclear Doublet & Page-Dedup Bug Fixes)

## English Summary

**NP NMR Suite v1.1.2** (pure MIT license — no third-party GPL binaries bundled) fixes six interrelated bugs in MestReNova headless SI 1D/2D NMR processing (`local-nmr-bridge v1.8.0`) and adds automated coverage audit reporting in `nmr-pub-curator v1.1.2`.

### What's Fixed in `v1.1.2`
- **Large-Offset ¹³C Solvent Referencing (`local-nmr-bridge v1.8.0`)**:
  - Widened ¹³C solvent search window from `±1.1 ppm` to `±3.0 ppm` with a multiplet-aware arithmetic-progression detector (`J_CD = 14–38 Hz`) so deuterated triplets/septets are accurately centered even when unreferenced by `>1.4 ppm`, without being distracted by isolated protic solvent singlet impurities.
  - Switched from built-in `Ref.ReferenceBySolvent` (which silently failed on `>1 ppm` offsets) to exact 3-argument `Ref.Shift(observed, expected)` + `Ref.Apply = true`, with post-process offset verification and `spec.reference(1, ...)` fallback.
- **Empty `BC.algorithm` Baseline Bowl Fix & Dilute ¹H Margin (`local-nmr-bridge v1.8.0`)**:
  - Fixed a regression where `.mnova` files saved with `BC.Apply = true` and `BC.algorithm = ""` reverted to a U-shaped baseline bowl upon `spec.process(pr)`: now explicitly applies `Whittaker (Filter=0)` for ¹³C (`Bernstein` for ¹H) and re-verifies post-process ¹³C baseline drift.
  - Increased dilute-sample ¹H vertical zoom bottom margin (`-5% → -14%`) so integral labels stay clearly separated below the baseline.
- **¹³C Peak-Claiming Fixes: ¹³C–¹⁹F / ¹³C–³¹P Doublets, Anti-Clipping, Dilute Apex Rescue & Zero-Wipeout Guard (`local-nmr-bridge v1.8.0`)**:
  - Parses `J_CF` / `J_CP` splitting from spec rows/footnotes and claims both arms of resolvable heteronuclear doublets (`split ≥ 0.06 ppm`), with symmetric-doublet fallback for F/P-containing formulas.
  - Fixed ¹³C horizontal framing (`maxCompShift`) to include `specCarbons` maxima so downfield carbonyl peaks and 2D HMBC F1 cross-peaks are never clipped out of the displayed window.
  - Added a strict `≥4.0σ` real-matrix local-apex rescue for dilute/impurity-heavy ¹³C spectra where GSD skips genuine `4.0–5.5σ` peaks dwarfed by strong impurities/solvent (strictly never fabricates `<4.0σ` noise), plus a zero-wipeout fallback guard if spec matching fails unexpectedly.
- **Redundant Page Deduplication & 2D F1/F2 Referencing Sync (`local-nmr-bridge v1.8.0`)**:
  - Automatically deduplicates redundant copies of identical same-nucleus 1D (`¹H`/`¹³C`) or 2D pages inside `.mnova` files (keeping the highest-metadata page; opt out with `--keep-duplicates`), avoiding duplicate PNG exports and doubled `_NMR.txt` entries.
  - Synchronizes unreferenced 2D `F1`/`F2` axes with the exact 1D referencing shift via `sp2.reference(dim, old, new)` so 2D cross-peaks align 100% with linked external 1D traces.
- **Live ¹³C Coverage Audit in `run-all` (`nmr-pub-curator v1.1.2`)**:
  - Prints `dedup`, `13C_ref`, and `13C=matched/expected` directly in the `NMR/` summary line and emits an explicit `[WARN]` whenever ¹³C coverage is low (`<60%`).

### Quick Install / Upgrade
1. Download **`np-nmr-suite-v1.1.2.zip`** from Assets below and extract it.
2. **Windows**: Double-click `一键安装插件.bat` (automatically preserves any existing `tools/lsd/` during upgrades).
3. **macOS / Linux**: Run `chmod +x install_macos_linux.sh && ./install_macos_linux.sh`.
4. **DSH Next / Claude Code / Codex / Cursor**: Copy `np-nmr-suite/skills/{local-nmr-bridge,nmr-pub-curator}` into your host's `skills/` directory.

---

## 中文发布说明

**NP NMR Suite v1.1.2**（纯净 MIT 协议，不含第三方 GPL 二进制）集中修复了 MestReNova 无头 SI 1D/2D 核磁自动整理流程（`local-nmr-bridge v1.8.0`）中的 6 类连锁 Bug，并在 `nmr-pub-curator v1.1.2` 中加入了自动覆盖率审计提示。

### `v1.1.2` 核心修复
- **修复大偏移未定标 ¹³C 碳谱定标静默失效（`local-nmr-bridge v1.8.0`）**：
  - 将碳谱溶剂峰搜索窗由 `±1.1 ppm` 扩宽至 `±3.0 ppm`，改用等距多重峰主链算法（`J_CD = 14–38 Hz`）精准锁定氘代溶剂三重峰/七重峰中心，彻底免疫质子溶剂单峰杂质干扰。
  - 改用精确 3 参数 `Ref.Shift(observed, expected)` + `Ref.Apply = true` 替代内置 `Ref.ReferenceBySolvent`（避免大偏移静默失效），并在处理后二次复核与 `spec.reference(1, ...)` 兜底。
- **修复空 `BC.algorithm=""` 导致的 U 型碗状基线与稀样 ¹H 积分贴线（`local-nmr-bridge v1.8.0`）**：
  - 修复部分 `.mnova` 原文件因 `BC.Apply = true` 且 `BC.algorithm = ""` 在重处理时基线回弹成 U 型大碗的 Bug：自动补齐 `Whittaker (Filter=0)`（¹³C）/ `Bernstein`（¹H）并在处理后复核基线漂移。
  - 将稀样 ¹H 纵轴底部留白由 `-5%` 增至 `-14%`，避免积分数字贴近基线。
- **修复 ¹³C 认领与显示中的 4 项问题（`local-nmr-bridge v1.8.0`）**：
  - **支持 ¹³C–¹⁹F / ¹³C–³¹P 裂分双峰**：自动解析 spec 中的 `J_CF`/`J_CP` 裂距并对可分辨双峰（`≥0.06 ppm`）执行双线认领，避免强偶合双峰被误删。
  - **修复 ¹³C 与 2D HMBC 低场羰基截断**：`maxCompShift` 现同步纳入 `specCarbons` 最大值，避免低场羰基及 HMBC 相关峰被切出画外。
  - **稀样/强杂质谱图 `≥4.0σ` 实矩阵极值救援 + 零清空护栏**：对高倍杂质/溶剂压制下 GSD 漏检的真实 `4.0–5.5σ` 化合物碳峰执行严格 `≥4.0σ` 实矩阵补标（严禁编造 `<4.0σ` 噪声）；若异常场景下 spec 匹配率极低，自动保底保留完整 GSD 峰表并输出告警。
- **同核重复页自动去重 + 2D `F1/F2` 轴联动定标（`local-nmr-bridge v1.8.0`）**：
  - 自动合并 `.mnova` 中同一实验的冗余重复 `¹H`/`¹³C`/2D 页（保留信息最完整的一页，可通过 `--keep-duplicates` 保留），消除重复 PNG 与双倍 `_NMR.txt`。
  - 当 1D 触发定标平移后，自动同步对未定标的 2D `F1`/`F2` 轴执行 `sp2.reference(dim, old, new)`，保证 2D 交叉峰与外挂 1D 投影 100% 对齐。
- **`run-all` 新增 ¹³C 覆盖率审计输出（`nmr-pub-curator v1.1.2`）**：
  - 自动打印 `dedup`、`13C_ref` 与 `13C=matched/expected` 指标，覆盖率 `<60%` 时显式输出 `[WARN]` 提示。

### 快速安装 / 覆盖升级
1. 下载下方纯净 MIT 附件 **`np-nmr-suite-v1.1.2.zip`** 并解压；
2. **Windows**：双击 `一键安装插件.bat`（老用户升级自动保留 `tools/lsd/`）；**macOS / Linux**：运行 `./install_macos_linux.sh`；
3. **DSH Next / Claude Code / Codex / Cursor**：直接覆盖拷入 `np-nmr-suite/skills/` 下的两个技能文件夹即可。
