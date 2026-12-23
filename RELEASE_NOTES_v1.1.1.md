# NP NMR Suite v1.1.1 (Dilute-Sample SI 1D/2D Hardening + Diastereotopic CH₂ 3D NOESY Fix)

## English Summary

**NP NMR Suite v1.1.1** (pure MIT license — no third-party GPL binaries bundled) is a targeted bug-fix and robustness release validated end-to-end on a dilute 800/125 MHz cyclooctapeptide (`CD3OD`) dataset.

### What's Fixed in `v1.1.1`
- **Dilute-Sample 1D ¹³C/¹H Peak Recovery & Scaling (`local-nmr-bridge v1.7.7`)**:
  - Added pre-backup and adaptive GSD sensitivity rescue (`PP.Sensitivity=1`, `PP.NoiseFactor=3.0` for ¹³C / `3.5` for ¹H) whenever forced re-analysis drops below expected compound count or `spec` coverage (`<75%` ¹H / `<70%` ¹³C) — preventing flattened/blank ¹³C spectra when source `.mnova` files store coarse `NoiseFactor=10` thresholds on trace samples (`CD3OD`/solvent >100× analyte).
  - Rescues real ¹³C and ¹H compound peaks falsely auto-tagged by MestReNova as `Impurity`/`Artifact` when matching `spec` assignments (`±0.15 ppm` ¹³C / `±0.05 ppm` ¹H).
  - Excludes unassigned `0.00 ppm` TMS from poisoning global ¹H `maxCompInt`, delegates spec-guided ¹H filtering to per-bracket Style-1 (with a `≤4`-apex cap for dense complex multiplets), adds direct `spec.real()` vertical-zoom fallback for ¹³C, and automatically zooms dilute ¹H spectra to `~72%` compound height when giant HOD/solvent exceeds `2.2×` compound height.
- **2D SI Contour & External 1D Trace Normalization (`local-nmr-bridge v1.7.7`)**:
  - Automatically normalizes oversized/crushed 2D contours (`contours.lineWidth > 1.0 → 0.65`, `contours.scaling < 1.15 → 1.38`), links cleaned external 1D ¹H/¹³C spectra as 2D F2/F1 traces (`setTrace` + `updateTraces`) to eliminate jagged internal noise projections, and frames HSQC F1 tightly to protonated carbons (`docRanges.c_hsqc`).
- **Diastereotopic CH₂ 3D NOESY 1-to-1 Bijection & Deduplication (`nmr-pub-curator v1.1.1`)**:
  - Fixed `resolve_noesy_3d_atoms` so any diastereotopic CH₂ carrying two distinct proton labels (e.g., `H-10a`/`H-10b`, `H-5a`/`H-5b`) without explicit `h1_face`/`h2_face` is resolved via a global minimum-distance 1-to-1 bijection across all referenced NOESY entries, plus undirected 3D atom-pair deduplication (`seen_pairs`) — completely eliminating stacked duplicate arrows on the same hydrogen atom.

### Quick Install / Upgrade
1. Download **`np-nmr-suite-v1.1.1.zip`** from Assets below and extract it.
2. **Windows**: Double-click `一键安装插件.bat` (automatically preserves any existing `tools/lsd/` during upgrades).
3. **macOS / Linux**: Run `chmod +x install_macos_linux.sh && ./install_macos_linux.sh`.
4. **DSH Next / Claude Code / Codex / Cursor**: Copy `np-nmr-suite/skills/{local-nmr-bridge,nmr-pub-curator}` into your host's `skills/` directory.

---

## 中文发布说明

**NP NMR Suite v1.1.1**（纯净 MIT 协议，不含第三方 GPL 二进制）聚焦修复实际微量天然产物（800/125 MHz `CD3OD` 环八肽）实战中暴露的两类通用缺陷，并已完成全流程回归验证。

### `v1.1.1` 核心修复
- **稀样 1D ¹³C/¹H 防丢峰/压扁与精准缩放（`local-nmr-bridge v1.7.7`）**：
  - 在 `--force` 重寻峰前备份原峰表，并在检出峰数不足或 `spec` 覆盖率偏低（¹H `<75%` / ¹³C `<70%`）时自动启用低噪 GSD 灵敏度挽救（`PP.Sensitivity=1`，`PP.NoiseFactor=3.0/3.5`），彻底修复旧 `.mnova` 残留粗阈值（`NoiseFactor=10`）导致微量样品碳谱丢峰并被溶剂峰压成平线的问题。
  - 自动挽救被 Mnova 误标为 `Impurity`/`Artifact` 但匹配 `spec` 归属的真实碳/氢峰（¹³C `±0.15 ppm` / ¹H `±0.05 ppm`）。
  - 排除未归属 `0.00 ppm` TMS 污染 ¹H 全局峰高上限 `maxCompInt`；归属指导模式下改由每积分框独立 Style-1 过滤（复杂多重峰限流 `≤4` 条主峰标注）；新增 ¹³C `spec.real()` 纵轴兜底，并在稀样 ¹H 遇巨水峰/溶剂峰（`>2.2×`）时自动将化合物主峰缩放至 `~72%` 高度。
- **2D SI 等高线与外挂 1D 投影规范化（`local-nmr-bridge v1.7.7`）**：
  - 自动将异常粗大/挤压的 2D 等高线（`lineWidth > 1.0 → 0.65`、`scaling < 1.15 → 1.38`）规整为发表级细线条；调用 `setTrace` + `updateTraces` 将净化后的 1D ¹H/¹³C 外挂到 2D F2/F1 轴，消除毛刺噪声投影；HSQC F1 纵轴自动紧框至质子化碳区间。
- **非对映异位 CH₂ 3D NOESY 双射与去重修复（`nmr-pub-curator v1.1.1`）**：
  - 修复 `resolve_noesy_3d_atoms`：当同一 CH₂ 同时出现两个不同氢标签（如 `H-10a`/`H-10b`、`H-5a`/`H-5b`）且未手写 `face` 时，先统筹所有相关 NOESY 条目求全局距离和最优的 1-to-1 双射，并加入无向 3D 原子对去重，彻底杜绝同一对氢原子上叠画双 NOESY 箭头。

### 快速安装 / 覆盖升级
1. 下载下方纯净 MIT 附件 **`np-nmr-suite-v1.1.1.zip`** 并解压；
2. **Windows**：双击 `一键安装插件.bat`（老用户升级自动保留 `tools/lsd/`）；**macOS / Linux**：运行 `./install_macos_linux.sh`；
3. **DSH Next / Claude Code / Codex / Cursor**：直接覆盖拷入 `np-nmr-suite/skills/` 下的两个技能文件夹即可。
