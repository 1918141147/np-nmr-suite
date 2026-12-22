# NP NMR Suite v1.1.0 (Bidirectional LSD-CEGAR + Full SI 1D/2D Auto-Export)

## English Summary

**NP NMR Suite v1.1.0** (pure MIT license — no third-party GPL binaries bundled) adds optional **Bidirectional LSD-CEGAR global CASE certification** and a thoroughly hardened **automatic SI 1D + 2D NMR bundle exporter (`local-nmr-bridge v1.7.6`)** verified across both **CDCl₃** and **DMSO-d₆** (`.mnova` and raw Bruker folders).

### What's New in `v1.1.0`
- **Bidirectional LSD-CEGAR Global Certification (`--cegar auto`)**:
  - Automatically detects user-installed official **LSD 3.5.3** (`LSD_BIN_DIR`, `PATH`, or `<skill>/tools/lsd/`) to verify exact constitutional-isomer equivalence between the compact drawn HMBC subset and the full experimental table, and logs proton-deficient blind-zone bonds into the Word review appendix.
  - **Zero-error graceful fallback**: works out of the box with **Local Joint MILP** even without LSD installed. See the README for 1-minute LSD 3.5.3 download & setup instructions.
  - Includes formal charge (`[O+]`/`[N+]`), reversed wedge (`WedgeEnd`/`WedgedHashEnd`), and ChemDraw Desktop right-alignment fixes.
- **Automatic SI 1D + 2D NMR Bundle (`<OUT_DIR>/NMR/`, `bridge v1.7.6`)**:
  - `run-all` automatically exports `<id>_NMR_v1.mnova` (source `.mnova` strictly read-only), clean 1D `<id>_NMR_v1.txt`, and 300-dpi cropped PNGs for all 1D & 2D pages (auto-removes DEPT and redundant stacked `13C+DEPT` pages by default).
  - **¹H**: rigid first-order multiplet cores (never splits methyls/doublets), broad exchangeable `OH`/`NH` anti-bridging, grease/water guards, auto-skip of water-buried brackets, downfield `9–15 ppm` NH/OH anti-clipping (DMSO-d₆ ready), and Style-1 peak filtering strictly inside active compound brackets.
  - **¹³C**: `Metabonomics` auto-phasing on raw Bruker `fid` imports, flat `Whittaker` baseline keeping authentic trace texture, 1-to-1 spec carbon claiming (zero impurity clutter), and single center solvent peak labeling (`77.2 CDCl3` / `39.5 DMSO` / `49.0 MeOD`).
  - **Smart Referencing & 2D Cleanup**: preserves user manual solvent/TMS calibration without duplicating manual solvent labels; applies `Whittaker` baseline only to phase-sensitive 2D (`HSQC`/`NOESY`, never magnitude `COSY`/`HMBC`) and `Regions2D` auto-phase on raw Bruker HSQC.
  - *(MestReNova users: close any open desktop MestReNova window before SI export; gracefully skipped if unavailable.)*

### Quick Install / Upgrade
1. Download **`np-nmr-suite-v1.1.0.zip`** from Assets below and extract it.
2. **Windows**: Double-click `一键安装插件.bat` (preserves any existing `tools/lsd/` during upgrades).
3. **macOS / Linux**: Run `chmod +x install_macos_linux.sh && ./install_macos_linux.sh`.
4. **DSH Next / Claude Code / Codex / Cursor**: Copy `np-nmr-suite/skills/{local-nmr-bridge,nmr-pub-curator}` into your host's `skills/` directory.

---

## 中文发布说明

**NP NMR Suite v1.1.0**（纯净 MIT 协议，不含第三方 GPL 二进制）正式集成可选的 **双向 LSD-CEGAR 全局 CASE 结构认证**，并全面升级 **随 `run-all` 自动导出 `NMR/` 发表级 SI 1D/2D 谱包（`local-nmr-bridge v1.7.6`）**，已在 **CDCl₃** 与 **DMSO-d₆**（`.mnova` 及原始 Bruker 目录）双溶剂实战验证通过。

### `v1.1.0` 核心升级
- **双向 LSD-CEGAR 全局同分异构体认证（默认 `--cegar auto`）**：
  - 检测到本机已配置官方 **LSD 3.5.3**（支持 `tools/lsd/`、`LSD_BIN_DIR` 或 `PATH`，详见 README 下载与 3 种极简配置指南）时自动满血激活，验证精简 HMBC 箭头集与全表严格等价，并将贫氢盲区骨架键写入 Word 复查附录；未装 LSD 时零报错平滑回退 Local Joint MILP。
  - 同步修复形式电荷、反向楔形键及 ChemDraw Desktop 右对齐防双翻。
- **自动导出 `NMR/` 完整 SI 1D/2D 谱包（`bridge v1.7.6`）**：
  - 源 `.mnova` 严格只读零覆写；默认剔除纯 DEPT 与冗余 `13C+DEPT` 堆叠页；
  - **¹H**：刚性多重峰包络不劈半甲基、宽活泼氢防桥接、油脂/水峰护栏与巨型水峰自动跳过、低场 `9–15 ppm` 活泼氢防裁边（完美支持 DMSO-d₆）、仅在有效积分框内保留真实裂分峰标；
  - **¹³C**：原始 Bruker `fid` 自动 `Metabonomics` 定相防倒峰、`Whittaker` 平基线保留原谱质感、1:1 归属精准认领零杂质多标、仅标单根溶剂中心峰（`77.2 CDCl3` / `39.5 DMSO` / `49.0 MeOD`）；
  - **智能定标与 2D 净化**：保留原谱手动溶剂/TMS 定标且不叠加双溶剂标签；相敏 2D（HSQC/NOESY）自动 `Whittaker` 消 `t1` 竖纹，绝对值 COSY/HMBC 零波浪假象；原始 Bruker HSQC 自动 `Regions2D` 调相。
  - *（提示：导出 `NMR/` 前请先关闭桌面版 MestReNova 窗口；未装 Mnova 时自动优雅跳过。）*

### 快速安装 / 覆盖升级
1. 下载下方纯净 MIT 附件 **`np-nmr-suite-v1.1.0.zip`** 并解压；
2. **Windows**：双击 `一键安装插件.bat`（老用户升级自动保留 `tools/lsd/`）；**macOS / Linux**：运行 `./install_macos_linux.sh`；
3. **DSH Next / Claude Code / Codex / Cursor**：直接覆盖拷入 `np-nmr-suite/skills/` 下的两个技能文件夹即可。
