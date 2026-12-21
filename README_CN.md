# NP NMR Suite（`v1.0.0`）— 天然产物 NMR 零配置科研套件

<p align="center">
  <strong>免系统 Python · 跨电脑开箱即用 · 1D/2D 核磁双引擎解谱 + SI 1D 标峰积分 + 联合 MILP 最少交叉制图与发表级 8 件套</strong>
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

**JACS 风（默认）**（青绿粗 COSY / 红箭头 HMBC / 砖红 β 面与蓝虚线 α 面 NOESY）：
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
2. **双引擎 1D/2D 核磁解谱 + SI 级 1D 标峰积分（`local-nmr-bridge`）**：
   - **MestReNova（可选）**：自动发现本机 Mnova 12/14/15+，无头模式可穿透“未手工标 2D 峰（0 stored peaks）”的谱图直接读实矩阵与相敏 NOESY，源 `.mnova` 严格只读。
   - **纯 Python Bruker 引擎（无需装 Mnova）**：支持 `1r`/`2rr` 及原始 `fid`/`ser` FFT + **NUS-IST** 2D 重建与相敏 States-TPPI NOESY。
   - **归属指导型 SI 1D（`analyze-1d`）**：按解谱 JSON 谷值拆分 ¹H 积分（自动跳过溶剂峰/水峰/油脂峰）、隐去原始文件名/纵轴/杂峰灰线，输出新版 `*_SI1D_v1.mnova` + 纯 1D `_NMR.txt` + 300 dpi 高清图。
3. **联合 MILP 最少交叉绘图 + 四阶段人机协作发表套件（`nmr-pub-curator`）**：
   - 接收全量 `rows[*].hmbc_all`，由 SciPy HiGHS 混合整数线性规划联合优化“100% 锁定骨架与反例异构体 + 零交叉 Bézier 弧线 + SAT 箭尖避障 + 碳号贴边 + 显式 H/`NH₂` 下标起飞”。
   - 支持 **`draft-2d` 先审 2D 草稿 → ChemDraw 微调 → `--user-cdxml` 零漂移（`0.000 pt`）锁结构出全套**（可选 `--preserve-user-style` 原位保真个人画风），并自动将 3D NOESY 视角 Kabsch 同步到你的手绘 2D 朝向。
   - **一键交付 8 件套**：全手性纯结构 ACS 1996 `.cdxml/.png` + 最少交叉 COSY/HMBC `.cdxml` + 600 dpi 3D NOESY 合图 `.png/.pdf` + 原生可编辑 `.pptx` + 离线浏览器交互工作台 `3D_NOESY_Studio.html` + 100% 同源 Excel 审计表 + 期刊版 Word `.docx` 初稿；另配 **已知化合物精简模式**（JNP 灰底三线多化合物对比表 + 纯结构 `.cdxml`）。
4. **防弱模型假图双保险（`inspect-smiles` + 5 层 RDKit `validate` 铁壁门禁）**：
   - **`inspect-smiles`** 支持直接从 `--smiles` / `--cdxml` / `--mol` 提取精确手性 `Mapped SMILES`（`:1..:N`）与可读重原子化学环境/邻居表，彻底杜绝 AI 凭肉眼数 SMILES 字符导致碳号串位。
   - **5 层纯 Python + RDKit 化学逻辑硬校验（0 Token，全模型通用）**：自动核对分子式/环数、碳行归属与 `ctype` 带氢数、`δC ≥ 72 ppm` 连杂原子/羰基环境、COSY 共价连通性、HMBC 键距（拦 `≥5J` 错标）以及 NOESY `alpha`/`beta` 朝向一致性，不通过直接熔断 `run-all`，绝不出假图。

---

## 一、一键安装

### Windows 用户（Antigravity 推荐）
1. 在 [Releases](https://github.com/1918141147/np-nmr-suite/releases/latest) 下载 `np-nmr-suite-v1.0.0.zip`（或克隆本仓库）并完整解压。
2. 双击运行 **`一键安装插件.bat`**（自动装入 `%USERPROFILE%\.gemini\config\plugins\np-nmr-suite`，自动检查/安装 `uv`、可选清华 PyPI 镜像预热、连跑双 `doctor` 体检 + 薄荷醇 MILP 自检 + PyMOL 600 dpi 预热，并自动探测 MestReNova）。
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

## 二、常用自然语言口令（直接在对话里说）

| 场景 | 直接对 AI 说 |
| :--- | :--- |
| **1. 2D 核磁解谱** | `解二维：<Bruker 文件夹或 .mnova 路径>`（自动落盘含全量 `hmbc_all` 与英文解析段的单源 `<id>_spec.json` 并自检） |
| **2. 先审 2D 结构草稿** | `先出 2D 草稿让我用 ChemDraw 调一下画法：<spec.json 路径>` |
| **3. 一键出发表级 8 件套** | `发文级别整理：<目录或 spec.json 路径>`（支持新开窗口用低成本/快模型直接接力！） |
| **4. 锁用户重画 `.cdxml` 出图** | `用我重画的 <file.cdxml> 按默认（JACS）画风锁结构出全套`（说“保留我原图样式”启用 `--preserve-user-style`；说“换 JNP 风”切蓝箭头/黑粗 COSY） |
| **5. 已知化合物精简模式** | `这是已知化合物，整理发文数据：<路径>`（仅出 JNP 灰底三线表 Word+Excel + 纯结构 ACS 1996 `.cdxml`） |
| **6. SI 1D 标峰积分** | `用这个 spec.json 出 SI 1D 谱和图`（谷值拆分 ¹H 积分、输出新版 `*_SI1D_v1.mnova` + 纯 1D `_NMR.txt` + 300 dpi PNG） |
| **7. 一键环境体检** | `运行 nmr doctor 检查一下本机环境` |

### 推荐模型分工策略（精度拉满 · 极致省额度）

由于 2D 规整、联合 MILP 最少交叉排布、5 层 RDKit 化学校验、Kabsch 2D↔3D 对齐、PyMOL 600 dpi 光追及 Word/Excel/PPTX 导出 **100% 由本地确定性 Python 算法完成**，无需全程烧顶级模型额度，强烈推荐两段式接力：

| 阶段 | 任务内容 | 推荐模型与思考深度 | 原因 |
| :--- | :--- | :--- | :--- |
| **阶段 1（解谱 / 出 JSON）** | 2D 核磁从零解谱，或将旧文字/笔记首次整理为单源 `<id>_spec.json` | **Gemini Neon 4** 或 **GPT-6.3 Astra**（开启**最高思考深度** / `XHigh`） | 确保复杂多环拓扑推理、手性判断、全量 `hmbc_all` 提取与 `atom_map_to_label` 零错位，一次通过 5 层 `validate` 硬门禁。 |
| **阶段 2（发文级出图与制表）** | 基于已校验的 `spec.json` 一键出全套 8 件套、切换 `JACS风`/`JNP风`、锁手绘 `.cdxml` 或出 SI 1D | **任意最省额度 / 最快的轻量模型**（如 Flash / Hydrogen / Mini 档） | 下游绘图与制表全由确定性脚本接管，省额度模型跑出的图和文字与顶级模型 **像素级 100% 一致**。 |

---

## 三、以前已经解完谱、但没有 `spec.json` 怎么无缝衔接？

- **情况 A（推荐：原解谱窗口还在）**：回到原窗口发一句：
  > `请先运行 inspect-smiles 核对原子拓扑，再按 nmr-pub-curator 的 schema_v1.json 补导出一份 <化合物名>_spec.json（保留全部干净 HMBC 至 hmbc_all，缺失常数留空），并通过 5 层 validate 校验到 ok=True。`
  拿到校验通过的 `spec.json` 后，新开干净对话（切换最省额度轻量模型）说 `发文级别整理：<spec.json>` 即可一键出全套。
- **情况 B（只有旧报告/表格/结构图）**：把旧文件放进同一个文件夹，发一句（建议用阶段 1 强模型）：
  > `我之前已经解完谱了（没有 spec.json），请读取这个文件夹里的旧报告和结构文件，先用 inspect-smiles 提取精确原子编号，构建并通过 5 层 validate 校验生成 spec.json，再按默认 JACS 风整理发文全套：<文件夹路径>`
- **小贴士（仅 PNG 截图时）**：若手里只有 PNG 结构图（无 SMILES 也无 `.cdxml`），推荐在 ChemDraw 选中结构按 `Ctrl+Alt+C`（`Copy As SMILES`）贴给 AI（5 秒零手性误差）；否则 AI 识别后会强制先出 `2D_Draft` 供你核对手性。

---

## 四、目录结构与版本保留规范

本仓库按版本目录保留历史正式版（永不覆盖旧版，最新正式版同步位于根目录方便开箱即用）：
```text
np-nmr-suite/
├── README.md / README_CN.md     # 中英双语主文档
├── LICENSE / CITATION.cff       # MIT 开源协议与学术引用元数据
├── CHANGELOG.md                 # 公开版本更新记录
├── docs/images/                 # 青蒿素 / 薄荷醇公开实机展示图
├── 一键安装插件.bat / install_*  # 跨平台一键安装脚本（最新版）
├── np-nmr-suite/                # 最新版自包含插件本体（v1.0.0）
└── 1.0/                         # v1.0.0 冻结归档目录
```

---

## 配套纯算法复现仓库（`nmr-cegar`）

如需用于论文评审与严格 CASE（LSD 3.5.3）同分异构体完备性验证的独立确定性算法包、21 个已发表天然产物基准数据集及 JNP 论文一键复现脚本（MIT 协议），请参阅配套仓库：
- **[`nmr-cegar`](https://github.com/1918141147/nmr-cegar)** —— 联合 MILP 最少交叉布图与双向 LSD-CEGAR 光谱等价性认证引擎（完成全表枚举的 18/18 分子 100% 精确等价，原生 `.cdxml` 零漂移 `0.0000 pt`）。

---

## 开源协议与引用

本项目基于 [MIT License](LICENSE) 开源。若本套件辅助了你的结构解析或论文作图，欢迎按 [CITATION.cff](CITATION.cff) 引用本仓库。
