# NP NMR Suite（`v1.3.0`）— 天然产物 NMR 零配置科研套件

<p align="center">
  <strong>免系统 Python · 跨电脑开箱即用 · 1D/2D 核磁双引擎解谱 + 双向 LSD-CEGAR 全局认证 + SI 1D/2D 自动出图 + 联合 MILP 最少交叉发表级 9 件套</strong>
</p>

<p align="center">
  <a href="README.md"><strong>English README</strong></a> ·
  <a href="CHANGELOG.md">更新日志</a> ·
  <a href="LICENSE">MIT 协议</a> ·
  <a href="CITATION.cff">学术引用</a>
</p>

---

## 效果展示（均使用 100% 公开天然产物实机一键生成）

### 1. 青蒿素 (+)-Artemisinin（`C₁₅H₂₂O₅`）— `JACS风` vs `JNP风` 双风格一键切换
> 联合 MILP 引擎从 `61` 条全量实测 HMBC 中自动选出 `6` 条数学最优箭头（`10/10` 骨架键与 `5/5` 局部反例异构体 100% 锁定，**`0` 交叉、`0` 碰撞**，仅 `0.5 s`），同步 Kabsch 2D↔3D 对齐并调用 PyMOL 600 dpi 光追渲染：

**JACS 风（默认）**（`v1.1.4` 默认采用黑加粗 COSY `#000000` / 绯红 HMBC `#CC1E25` / 绯红 β 面与蓝虚线 α 面 NOESY；下图为早期青绿配色展示样例）：
![Artemisinin JACS Style](docs/images/showcase_artemisinin_JACS.png)

**JNP 风**（经典黑粗 COSY / 电光蓝 HMBC / 紫色 NOESY）：
![Artemisinin JNP Style](docs/images/showcase_artemisinin_JNP.png)

### 2. 薄荷醇 (-)-Menthol（`C₁₀H₂₀O`）— 纯 SMILES 自动 2D + 3D（无需预先画结构）
![Menthol Pure SMILES Showcase](docs/images/showcase_menthol_JACS.png)

---

## 核心特性

1. **零配置跨电脑开箱即用（免装 Python / Conda / PyMOL / ChemDraw / Office）**：
   - 全套脚本内置版本区间锁定的 PEP 0723 依赖头，通过 [`uv`](https://docs.astral.sh/uv/) 自动托管独立 Python 3.12 环境；支持 **Windows / macOS / Linux**，兼容 **Antigravity / DSH Next / Claude Code / Codex / Cursor**。
   - **低配轻薄本友好**：MILP 求解仅占 `~1.1` CPU 核、峰值内存 `< 500 MB`，老电脑另支持 `--fast-3d` 快速预览模式；内置 Layer 0 本地缓存 PyMOL 600 dpi 直调通道（免疫宿主不同 `uv` 版本与沙盒离线限制）及纯 Python 3D 自动兜底。
2. **双引擎 1D/2D 核磁解谱 + 发表级 SI 1D/2D 一键整理（`local-nmr-bridge v1.8.0`）**：
   - **MestReNova（可选）**：自动发现本机 Mnova 12/14/15+，无头模式可穿透“未手工标 2D 峰（0 stored peaks）”的谱图直接读实矩阵与相敏 NOESY，**源 `.mnova` 严格只读零覆写**。
   - **纯 Python Bruker 引擎（无需装 Mnova）**：支持 `1r`/`2rr` 及原始 `fid`/`ser` FFT + **NUS-IST** 2D 重建与相敏 States-TPPI NOESY。
   - **随 `run-all` 自动导出 `NMR/` 完整 SI 1D+2D 谱包（`analyze-1d`）**：
     - 默认自动剔除纯 DEPT、冗余 `13C+DEPT` 堆叠页（`--include-dept` 可保留）以及同核重复 1D/2D 页（`--keep-duplicates` 可保留）；
     - **¹H**：一阶刚性多重峰包络（绝不劈半甲基/双峰）、宽活泼氢（`OH`/`NH`）防桥接、脂肪族油脂/水峰紧框护栏、巨型水峰自动跳过、低场 `9–15 ppm` 活泼氢防裁边（完美适配 DMSO-d₆）、仅在有效积分框内保留真实裂分峰标（排除 TMS 干扰 + 复杂多重峰 `≤4` 峰标限流）、稀样面对巨水峰自动放大至 `~70%` 高度并保留 `-14%` 底部留白防止积分数字贴线，支持在 `spec.json` 通过 `integral_overrides_1h` 精准锁边；
     - **¹³C**：原始 Bruker `fid` 自动施加 `Metabonomics` 定相；多重峰感知的 `±3.0 ppm` 碳谱溶剂中心定位 + 3 参数精确 `Ref.Shift` 定标与后置复核（攻克大偏移未定标谱图且不受质子溶剂单峰杂质干扰）；空 `BC.algorithm` 防护与后置 `Whittaker` 基线核验（彻底消除重处理 `.mnova` 导致的 U 型碗状基线）；稀样 GSD 灵敏度挽救 + `≥4.0σ` 实矩阵极值救援（捕获被高倍杂质压制的真实碳峰，严禁编造 `<4σ` 噪声）；支持 `¹³C–¹⁹F`/`¹³C–³¹P` 裂分双峰双线认领（`≥0.06 ppm`）、按 `spec` 碳上限防羰基及 HMBC 截断、零误删保底护栏，以及单根溶剂中心峰标注（`77.2 CDCl3`、`39.5 DMSO`、`49.0 MeOD`）；
     - **智能定标、2D 轴联动与净化**：原谱已手动定标溶剂/TMS 则免重定标且不重复叠加双溶剂标签；1D 触发定标后自动联动平移未定标的 2D `F1`/`F2` 轴，确保 2D 交叉峰与外挂 1D 投影 100% 对齐；相敏 2D（HSQC/NOESY/ROESY/TOCSY）缺基线自动施加 `Whittaker` 消 `t1` 竖纹，绝对值 COSY/HMBC 严禁做多项式基线；原始 Bruker HSQC 自动 `Regions2D` 调相；自动规整异常粗大/挤压的 2D 等高线（`lineWidth 0.65 / scaling 1.38`）、HSQC F1 自动紧框至质子化碳区间；一次性输出新版 `*_NMR_v1.mnova` + 纯 1D `*_NMR_v1.txt` + 全部 1D/2D 的 **300 dpi 去白边 PNG**，并在控制台实时汇报 `¹³C` 覆盖率自检结果。
     - **MestReNova 用户小提示**：导出 `NMR/` 谱包前请先**关闭桌面版 MestReNova 窗口**以免独占冲突；若本机未装 Mnova 或正开着窗口，`run-all` 会自动优雅跳过 `NMR/`，绝不影响前面全套发文图/表/Word 导出。
3. **双向 LSD-CEGAR 全局认证 + 3 阶段防错编号门禁 + `spec_v2` 量子化学（DP4+/ECD）双向闭环（`nmr-pub-curator v1.3.0`）**：
   - 接收全量 `rows[*].hmbc_all`，由 SciPy HiGHS 混合整数线性规划联合优化“100% 锁定骨架与反例异构体 + 零交叉 Bézier 弧线 + SAT 箭尖避障 + 碳号贴边 + 形式电荷/反向楔形键 + 显式 H/`NH₂` 下标起飞”，默认采用经典期刊配色（**黑加粗 COSY `#000000` + 绯红 HMBC `#CC1E25`**）；Windows 下优先经 ChemDraw COM 静默导出 **1200 dpi 原生抗锯齿 PNG**（无 ChemDraw 或 macOS/Linux 自动走等比缩放纯 Python 渲染器）。
   - **可选启用双向 LSD-CEGAR（`--cegar auto`）**：按下方指引配置官方 **LSD 3.5.3** 后，自动验证精简 HMBC 箭头集与全表同分异构体严格等价，并把贫氢盲区骨架键写入 Word 复查附录；**未安装 LSD 时零报错平滑回退 Local Joint MILP，所有功能照常运行**。
   - **全新 3 阶段防错画法与编号锁定门禁（根治 `Clean Up` 飘字与半删残缺号）**：
     - **Stage 1（`draft-2d`）**：默认输出**纯无编号** `<id>_2D_Draft.cdxml` + `.png`（0 文本框），可随意 `Clean Up`、删一半重画或替换为自己的 ChemDraw 母版；
     - **Stage 2（`lock-numbering`）**：2 选 1 锁编号——交回**无编号图**自动 `0.000 pt` 锁画法并贴齐碳号出 `2D_Numbered.cdxml/.png`（方案 A）；**手动打碳号**须通过 5 重硬拦截（单分子画布、骨架 `Structure-Diff`、0 飘字、0 重号、100% 全碳覆盖，兼容 `C-1`/`C1`）才安全另存 `*_spec_v2.json`（方案 B）；
     - **Stage 3（`run-all`）**：锁定画法与编号后一键出全套 9 件套，自动从纯结构剥离临时编号框、Kabsch 同步 3D NOESY 视角（挂载 `spec_v2` `qc_results` 后自动升级使用 DFT 最低能构象并做手性感知对齐，同步在 Word 中写入纯黑字 DP4+/ECD 结论段与原生 `SEQ TableS`/`FigureS` 连续编号 SI 章节），并在结尾按 **5 分支智能立体化学选路** 打印 `[NEXT-STEP HANDOFF]` 卡片（自动区分已有单晶、非手性、强制 DP4+、刚性环系 NOESY 锁定直奔 ECD 或无发色团提示 Mosher/VCD，以及柔性大环 A/B 二选一）。
   - **一键交付 9 件套**：全手性纯结构 ACS 1996 `.cdxml/.png` + 最少交叉 COSY/HMBC `.cdxml` + 600 dpi 3D NOESY 合图 `.png/.pdf` + 原生可编辑 `.pptx` + 离线浏览器交互工作台 `3D_NOESY_Studio.html` + 100% 同源 Excel 审计表 + 纯黑字体（缺失项黄底黑字高亮）期刊版 Word `.docx` 初稿 + **`NMR/` 完整 SI 1D/2D 谱包**；另配 **已知化合物精简模式**（JNP 灰底三线多化合物对比表 + 纯结构 `.cdxml`）。
4. **防弱模型假图双保险（`inspect-smiles` + 5 层 RDKit `validate` 铁壁门禁）**：
   - **`inspect-smiles`** 支持直接从 `--smiles` / `--cdxml` / `--mol` 提取精确手性 `Mapped SMILES`（`:1..:N`）与可读重原子化学环境/邻居表，彻底杜绝 AI 凭肉眼数 SMILES 字符导致碳号串位。
   - **5 层纯 Python + RDKit 化学逻辑硬校验（0 Token，全模型通用）**：自动核对分子式/环数、碳行归属与 `ctype` 带氢数、`δC ≥ 72 ppm` 连杂原子/羰基环境、COSY 共价连通性、HMBC 键距（拦 `≥5J` 错标）以及 NOESY `alpha`/`beta` 朝向一致性，不通过直接熔断 `run-all`，绝不出假图。

---

## 一、一键安装与老用户升级

> **老用户升级极速提示**：覆盖安装时脚本会自动备份旧版、保留已有的 `tools/lsd/` 与 `uv`/PyMOL 缓存，**无需重装 Python/PyMOL，约 10 秒即可升级完成**；DSH Next / Codex / Claude Code / Cursor 老用户直接覆盖拷贝两个技能目录后重启即可。

### Windows 用户（Antigravity 推荐）
1. 在 [Releases](https://github.com/1918141147/np-nmr-suite/releases/latest) 下载最新压缩包（纯 MIT 开源版 `np-nmr-suite-v1.3.0.zip`，或同事全包版 **`np-nmr-suite-v1.3.0-all-in-one.zip`**）并**完整解压**（勿在压缩软件预览窗直接运行）。
2. 双击运行 **`一键安装插件.bat`**（自动装入 `%USERPROFILE%\.gemini\config\plugins\np-nmr-suite`，覆盖升级时自动保留已有的 `tools/lsd/`，自动检查/安装 `uv`、可选清华 PyPI 镜像预热、连跑双 `doctor` 体检 + 薄荷醇 MILP 自检 + PyMOL 600 dpi 预热，并自动探测 MestReNova）。
3. 重启一次 Antigravity 即可直接对话触发。

### macOS / Linux 用户
```bash
chmod +x install_macos_linux.sh
./install_macos_linux.sh
```

### DSH Next / Claude Code / Codex / Cursor 用户
直接把 `np-nmr-suite/skills/` 下的 `nmr-pub-curator` 与 `local-nmr-bridge` 两个子目录复制到对应宿主的全局技能目录（如 `~/.dsh/skills/`、`~/.claude/skills/`、`~/.codex/skills/`、`~/.cursor/skills/`）后重启即可：
```powershell
# DSH Next (Windows PowerShell 示例):
Copy-Item -Recurse -Force ".\np-nmr-suite\skills\nmr-pub-curator" "$env:USERPROFILE\.dsh\skills\nmr-pub-curator"
Copy-Item -Recurse -Force ".\np-nmr-suite\skills\local-nmr-bridge" "$env:USERPROFILE\.dsh\skills\local-nmr-bridge"
```

---

## 二、可选配置：启用双向 LSD-CEGAR 全局认证（LSD 3.5.3 下载与配置）

> **不装也能直接用！** 第三方 CASE 引擎 **LSD 3.5.3**（Jean-Marc Nuzillard, CNRS / Université de Reims）遵循 **GNU GPL** 许可证，因此本纯 **MIT** 仓库**不随仓分发其二进制或源码**。未安装 LSD 时，`run-all`（默认 `--cegar auto`）会自动零报错回退为 **Local Joint MILP**，不影响任何解谱、出图、制表或 SI 谱图功能；装好 LSD 3.5.3 后自动满血激活**双向 LSD-CEGAR 全局同分异构体等价认证**。

### 第 1 步：从官方渠道下载 LSD 3.5.3
从官方 GitHub Pages 页面下载免费的 LSD 3.5.3：
- 官方主页（GitHub Pages）：**https://nuzillard.github.io/LSD/**
- 官方源码仓库：**https://github.com/nuzillard/LSD**

- **Windows 用户**：下载官方 Windows 预编译包，解压取出 `lsd.exe` 与 `outlsd.exe` 两个核心程序即可。
- **macOS（M1/M2/M3/M4 & Intel）/ Linux 用户**：推荐下载官方 C 源码包（`LSD-*.tar.gz`），解压后在终端原地编译（约 3 秒；macOS 需先运行一次 `xcode-select --install`，Linux 需装有 `gcc` 与 `make`）：
  ```bash
  cd LSD-*/Src && make
  ```
  编译完成即得到原生架构的 `lsd` 与 `outlsd`。（若直接下载了官方预编译 macOS 二进制被系统拦截，可运行 `xattr -dr com.apple.quarantine lsd outlsd` 解除隔离。）

### 第 2 步：3 种极简配置方式（任选其一即可）

`lsd_bridge.py` 按以下优先级自动探测，任选一种配置即可立即生效：

1. **方式 1（最省事，免配任何环境变量）**：直接把 `lsd` 与 `outlsd`（Windows 为 `lsd.exe`、`outlsd.exe`）放进已安装插件的 `tools/lsd/` 目录：
   - **Antigravity**：`~/.gemini/config/plugins/np-nmr-suite/skills/nmr-pub-curator/tools/lsd/`
   - **DSH Next / Claude Code / Codex / Cursor**：`~/.<宿主目录>/skills/nmr-pub-curator/tools/lsd/`
   - *（本仓库的 Windows / macOS / Linux 一键安装脚本在后续覆盖升级时会自动保留你放好的 `tools/lsd/`，无需重复拷贝。）*
2. **方式 2（推荐多工具共享，配置 `LSD_BIN_DIR` 环境变量）**：
   - **Windows PowerShell**（写入用户环境变量，插件自带注册表兜底读取，旧窗口免重启立即生效）：
     ```powershell
     [Environment]::SetEnvironmentVariable("LSD_BIN_DIR", "D:\tools\LSDos-3.5.3", "User")
     ```
   - **macOS / Linux**（写入 `~/.zshrc` 或 `~/.bashrc`）：
     ```bash
     export LSD_BIN_DIR="$HOME/tools/LSDos-3.5.3"
     ```
3. **方式 3（加入系统 `PATH`）**：将 `lsd` 与 `outlsd` 所在文件夹加入系统 `PATH`。

### 第 3 步：1 句体检验收
在对话里说一句 **“运行 nmr doctor 检查一下本机环境”**（或终端运行 `uv run .../nmr_pub_cli.py doctor`），看到下面这行即表示满血激活：
```text
LSD-CEGAR       : OK (.../lsd) [Bidirectional global CASE certification active]
```

---

## 三、常用自然语言口令（直接在对话里说）

| 场景 | 直接对 AI 说 |
| :--- | :--- |
| **1. 2D 核磁解谱** | `解二维：<Bruker 文件夹或 .mnova 路径>`（自动落盘含全量 `hmbc_all` 与英文解析段的单源 `<id>_spec.json` 并自检） |
| **2. Stage 1 无编号 2D 结构草稿** | `先出无编号 2D 草稿让我改画法：<spec.json 路径>`（可随意 `Clean Up`、删一半重画或换成自己母版，零飘字） |
| **3. Stage 2 编号锁定门禁（2 选 1）** | 方案 A（无编号自动贴号）：`给这个 ChemDraw <file.cdxml> 结合 <spec.json> 自动编号并确认`<br>方案 B（手编全套严检）：`校验我手动编号的 ChemDraw <file.cdxml> 并同步 <spec.json>` |
| **4. Stage 3 一键出发文级 9 件套（含 SI 谱）** | `用这个 ChemDraw <file.cdxml> 结合 <spec.json> 整理发文级别数据`（支持新开窗口切低成本/快模型直接接力！若要自动导 `NMR/` 请先关闭桌面 Mnova 窗口） |
| **5. 风格与样式切换** | `保留我原图样式`（`--preserve-user-style`） / `换 JNP 风`（黑粗 COSY + 蓝箭头 HMBC + 紫 NOESY） / `老电脑快速预览 3D`（`--fast-3d`） |
| **6. 已知化合物精简模式** | `这是已知化合物，整理发文数据：<路径>`（仅出 JNP 灰底三线表 Word+Excel + 纯结构 ACS 1996 `.cdxml`） |
| **7. 单独出 SI 1D+2D 谱包** | `用这个 spec.json 出 SI 1D/2D 谱和图`（刚性多重峰 ¹H 积分、1:1 ¹³C 认领、输出新版 `*_NMR_v1.mnova` + 纯 1D `.txt` + 300 dpi PNG） |
| **8. 一键环境体检** | `运行 nmr doctor 检查一下本机环境` |

### 常见注意事项（防踩坑速查）
- **先完整解压**：切勿在压缩包内直接双击 `.bat`。
- **关掉桌面 Mnova 窗口**：自动导出 `NMR/` SI 谱包前请先关闭打开的 MestReNova 窗口（纯 Bruker 目录读谱不受影响）。
- **ChemDraw 改图 4 红线**：改画法/`Clean Up` 只在**无编号草图**上操作；画布**只留 1 个目标分子**；手动编号须 **100% 全碳标齐且不重号**（兼容 `1` / `1'` / `C-1` / `C1`），编完号后勿再点 `Clean Up`；不要在未更新 `smiles` 时私自增删键改骨架。
- **黄底黑字占位符**：未测定的 `[α]`/熔点/HRMS 等一律以纯黑字+黄底 `[...]` 留白，绝不编造数据。
- **源文件零覆写**：源 `.mnova`、Bruker 原始目录与原始 `*_spec.json` 全程只读，改号另存 `*_spec_v2.json`，SI 谱另存 `*_NMR_v1.mnova`。

### 推荐模型分工策略（精度拉满 · 极致省额度）

由于 2D 规整、双向 LSD-CEGAR + 联合 MILP 最少交叉排布、5 层 RDKit 化学校验、Kabsch 2D↔3D 对齐、PyMOL 600 dpi 光追、SI 谱图处理及 Word/Excel/PPTX 导出 **100% 由本地确定性脚本完成**，无需全程烧顶级模型额度，强烈推荐两段式接力：

| 阶段 | 任务内容 | 推荐模型与思考深度 | 原因 |
| :--- | :--- | :--- | :--- |
| **阶段 1（解谱 / 出 JSON）** | 2D 核磁从零解谱，或将旧文字/笔记首次整理为单源 `<id>_spec.json` | **Gemini Neon 4** 或 **GPT-6.3 Astra**（开启**最高思考深度** / `XHigh`） | 确保复杂多环拓扑推理、手性判断、全量 `hmbc_all` 提取与 `atom_map_to_label` 零错位，一次通过 5 层 `validate` 硬门禁。 |
| **阶段 2（发文级出图、制表与 SI 谱）** | 基于已校验的 `spec.json` 一键出全套 9 件套、切换 `JACS风`/`JNP风`、锁手绘 `.cdxml` 或出 SI 1D/2D 谱 | **任意最省额度 / 最快的轻量模型**（如 Flash / Hydrogen / Mini 档） | 下游绘图、制表与 Mnova SI 处理全由确定性脚本接管，省额度模型跑出的图谱与顶级模型 **像素级 100% 一致**。 |

---

## 四、以前已经解完谱、但没有 `spec.json` 怎么无缝衔接？

- **情况 A（推荐：原解谱窗口还在）**：回到原窗口发一句：
  > `请先运行 inspect-smiles 核对原子拓扑，再按 nmr-pub-curator 的 schema_v1.json 补导出一份 <化合物名>_spec.json（保留全部干净 HMBC 至 hmbc_all，缺失常数留空），并通过 5 层 validate 校验到 ok=True。`
  拿到校验通过的 `spec.json` 后，新开干净对话（切换最省额度轻量模型）说 `发文级别整理：<spec.json>` 即可一键出全套。
- **情况 B（只有旧报告/表格/结构图）**：把旧文件放进同一个文件夹，发一句（建议用阶段 1 强模型）：
  > `我之前已经解完谱了（没有 spec.json），请读取这个文件夹里的旧报告和结构文件，先用 inspect-smiles 提取精确原子编号，构建并通过 5 层 validate 校验生成 spec.json，再按默认 JACS 风整理发文全套：<文件夹路径>`
- **小贴士（仅 PNG 截图时）**：若手里只有 PNG 结构图（无 SMILES 也无 `.cdxml`），推荐在 ChemDraw 选中结构按 `Ctrl+Alt+C`（`Copy As SMILES`）贴给 AI（5 秒零手性误差）；否则 AI 识别后会强制先出 `2D_Draft` 供你核对手性。

---

## 五、目录结构与版本保留规范

本仓库按版本目录保留历史正式版（永不覆盖旧版，最新正式版同步位于根目录方便开箱即用）：
```text
np-nmr-suite/
├── README.md / README_CN.md     # 中英双语主文档（含 LSD 3.5.3 下载与配置指南）
├── LICENSE / CITATION.cff       # 纯 MIT 开源协议（不含 GPL 二进制）与引用元数据
├── CHANGELOG.md                 # 公开版本更新记录
├── docs/images/                 # 青蒿素 / 薄荷醇公开实机展示图
├── 一键安装插件.bat / install_*  # 跨平台一键安装脚本（升级自动保留 tools/lsd/）
├── np-nmr-suite/                # 最新版自包含插件本体（v1.3.0，含 bridge v1.8.0）
├── 1.0/                         # v1.0.0 冻结归档目录
├── 1.1/                         # v1.1.0 冻结归档目录
├── 1.1.1/                       # v1.1.1 冻结归档目录
├── 1.1.2/                       # v1.1.2 冻结归档目录
├── 1.1.4/                       # v1.1.4 冻结归档目录
└── 1.3.0/                       # v1.3.0 冻结归档目录
```

---

## 配套纯算法复现仓库（`nmr-cegar`）

如需用于严格 CASE（LSD 3.5.3）同分异构体完备性验证的独立确定性算法包、21 个已发表天然产物基准数据集及一键基准复现脚本（MIT 协议），请参阅配套仓库：
- **[`nmr-cegar`](https://github.com/1918141147/nmr-cegar)** —— 联合 MILP 最少交叉布图与双向 LSD-CEGAR 光谱等价性认证引擎（完成全表枚举的 18/18 分子 100% 精确等价，原生 `.cdxml` 零漂移 `0.0000 pt`）。

---

## 开源协议与引用

本项目基于 [MIT License](LICENSE) 开源（不含任何第三方 GPL 程序）。若本套件辅助了你的结构解析、SI 谱图整理或论文作图，欢迎按 [CITATION.cff](CITATION.cff) 引用本仓库。
