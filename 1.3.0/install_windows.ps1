# NP NMR Suite v1.3.0 - Windows 一键安装与环境体检脚本（免系统 Python · 双向 LSD-CEGAR + SI 1D/2D NMR + spec_v2 QC 闭环）
$ErrorActionPreference = 'Stop'
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8

Write-Host "========================================================================" -ForegroundColor Cyan
Write-Host "  NP NMR Suite v1.3.0 一键安装与环境体检（免系统 Python · 双向 LSD-CEGAR）" -ForegroundColor Cyan
Write-Host "========================================================================" -ForegroundColor Cyan
Write-Host ""

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$SrcPlugin = Join-Path $ScriptDir "np-nmr-suite"
$PluginsRoot = Join-Path $env:USERPROFILE ".gemini\config\plugins"
$DstPlugin = Join-Path $PluginsRoot "np-nmr-suite"

if (-not (Test-Path (Join-Path $SrcPlugin "plugin.json"))) {
    Write-Host "[错误] 未找到插件目录: $SrcPlugin" -ForegroundColor Red
    Write-Host "请确保完整解压压缩包后再双击运行本安装脚本。" -ForegroundColor Yellow
    exit 1
}

# [1/5] 安装插件文件到 Antigravity 插件目录（自动保留旧版 tools\lsd）
Write-Host "[1/5] 正在安装插件到: $DstPlugin" -ForegroundColor White
New-Item -ItemType Directory -Force -Path $PluginsRoot | Out-Null
$PrevLsdDir = $null
if (Test-Path $DstPlugin) {
    $ts = Get-Date -Format "yyyyMMdd_HHmmss"
    $bak = "$DstPlugin.bak_$ts"
    Write-Host "  检测到旧版已存在，先自动备份至: $bak" -ForegroundColor Yellow
    Move-Item -Path $DstPlugin -Destination $bak -Force
    $candPrev = Join-Path $bak "skills\nmr-pub-curator\tools\lsd"
    if (Test-Path (Join-Path $candPrev "lsd.exe")) {
        $PrevLsdDir = $candPrev
    }
}
Copy-Item -Path $SrcPlugin -Destination $DstPlugin -Recurse -Force
# 清理 Windows 下无需保留的 POSIX 源码/macOS 预编译子目录，保持插件目录精简
foreach ($posixDir in @(
    (Join-Path $DstPlugin "skills\nmr-pub-curator\tools\lsd_src"),
    (Join-Path $DstPlugin "skills\nmr-pub-curator\tools\lsd_mac_x86_64")
)) {
    if (Test-Path $posixDir) { Remove-Item -Recurse -Force $posixDir -ErrorAction SilentlyContinue }
}
$DstLsdDir = Join-Path $DstPlugin "skills\nmr-pub-curator\tools\lsd"
if ($PrevLsdDir -and -not (Test-Path (Join-Path $DstLsdDir "lsd.exe"))) {
    New-Item -ItemType Directory -Force -Path $DstLsdDir | Out-Null
    Copy-Item -Path (Join-Path $PrevLsdDir "*") -Destination $DstLsdDir -Force -ErrorAction SilentlyContinue
    Write-Host "  [OK] 已自动迁移旧版中的 LSD 3.5.3 二进制至新版插件目录。" -ForegroundColor Green
}
Write-Host "  [OK] 插件文件安装完成（无需手动修改 config.json）。" -ForegroundColor Green
Write-Host ""

# [2/5] 检查 Bidirectional LSD-CEGAR（LSD 3.5.3）引擎状态
Write-Host "[2/5] 检查 Bidirectional LSD-CEGAR（LSD 3.5.3）引擎状态..." -ForegroundColor White
$lsdFound = $null
$lsdEnv = $env:LSD_BIN_DIR
if (-not $lsdEnv) { $lsdEnv = [Environment]::GetEnvironmentVariable("LSD_BIN_DIR", "User") }
if (-not $lsdEnv) { $lsdEnv = [Environment]::GetEnvironmentVariable("LSD_BIN_DIR", "Machine") }
if ($lsdEnv -and (Test-Path (Join-Path $lsdEnv "lsd.exe"))) {
    $lsdFound = Join-Path $lsdEnv "lsd.exe"
}
if (-not $lsdFound) {
    $lsdCmd = Get-Command lsd.exe -ErrorAction SilentlyContinue
    if ($lsdCmd) { $lsdFound = $lsdCmd.Source }
}
if (-not $lsdFound -and (Test-Path (Join-Path $DstLsdDir "lsd.exe"))) {
    $lsdFound = Join-Path $DstLsdDir "lsd.exe"
}
if ($lsdFound) {
    Write-Host "  [OK] Bidirectional LSD-CEGAR 已就绪（免配环境变量即开即用）: $lsdFound" -ForegroundColor Green
} else {
    Write-Host "  [提示] 未检测到 LSD 3.5.3（可选组件：未安装时自动优雅回退为 Local Joint MILP，绝不报错）。" -ForegroundColor Yellow
    Write-Host "         如需启用全局 CASE 认证，请前往 https://nuzillard.github.io/LSD/ 下载 LSDos-3.5.3.zip，" -ForegroundColor Yellow
    Write-Host "         并将 lsd.exe 与 outlsd.exe 放入: $DstLsdDir （或配置环境变量 LSD_BIN_DIR）。" -ForegroundColor Yellow
}
Write-Host ""

# [3/5] 检查并按需一键安装 uv（原生二进制，完全不需要先装 Python）
Write-Host "[3/5] 检查 uv 运行环境（免系统 Python / 免 Anaconda）..." -ForegroundColor White
function Find-Uv {
    $cmd = Get-Command uv -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }
    foreach ($p in @(
        (Join-Path $env:USERPROFILE ".local\bin\uv.exe"),
        (Join-Path $env:USERPROFILE ".cargo\bin\uv.exe"),
        (Join-Path $env:LOCALAPPDATA "Programs\uv\uv.exe")
    )) {
        if (Test-Path $p) { return $p }
    }
    return $null
}

$uvExe = Find-Uv
if ($uvExe) {
    $uvVer = & $uvExe --version
    Write-Host "  [OK] 已检测到 uv: $uvVer ($uvExe)" -ForegroundColor Green
} else {
    Write-Host "  [提示] 本机尚未安装 uv（uv 会自动管理独立 Python 3.12 与锁版本依赖，无需手动装 Python）。" -ForegroundColor Yellow
    $ans = Read-Host "  是否现在自动下载安装官方 uv？(直接回车或输入 Y 安装，输入 N 跳过)"
    if ($ans -eq "" -or $ans -match "^[Yy]") {
        Write-Host "  正在运行官方安装脚本: irm https://astral.sh/uv/install.ps1 | iex ..." -ForegroundColor Cyan
        try {
            Invoke-Expression (Invoke-RestMethod "https://astral.sh/uv/install.ps1")
            $env:Path = "$env:USERPROFILE\.local\bin;$env:USERPROFILE\.cargo\bin;$env:Path"
            $uvExe = Find-Uv
            if ($uvExe) {
                Write-Host "  [OK] uv 安装成功: $(& $uvExe --version)" -ForegroundColor Green
            } else {
                Write-Host "  [警告] 安装完成但尚未加入当前终端 PATH，请重开终端或重启电脑后重试。" -ForegroundColor Yellow
            }
        } catch {
            Write-Host "  [警告] 自动安装 uv 失败: $_" -ForegroundColor Yellow
            Write-Host "  请手动在 PowerShell 运行: irm https://astral.sh/uv/install.ps1 | iex" -ForegroundColor Yellow
        }
    } else {
        Write-Host "  已跳过 uv 安装。使用前请先安装 uv（无需装 Python）。" -ForegroundColor Yellow
    }
}
Write-Host ""

# [4/5] 环境预热、Doctor 体检与薄荷醇 CEGAR/MILP 自检
Write-Host "[4/5] 环境预热、Doctor 体检与薄荷醇 CEGAR/MILP 自检..." -ForegroundColor White
if ($uvExe) {
    $ansPre = Read-Host "  是否现在预热独立 Python 3.12 与依赖并运行自检？（首次约 1-3 分钟，老用户升级约 10 秒，回车/Y 执行，N 跳过）"
    if ($ansPre -eq "" -or $ansPre -match "^[Yy]") {
        $ansMirror = Read-Host "  国内网络是否启用清华 PyPI 镜像加速？(回车/Y 启用，N 使用默认源)"
        if ($ansMirror -eq "" -or $ansMirror -match "^[Yy]") {
            $env:UV_DEFAULT_INDEX = "https://pypi.tuna.tsinghua.edu.cn/simple"
            Write-Host "  已启用清华镜像: $env:UV_DEFAULT_INDEX" -ForegroundColor Cyan
        }
        $bridgePy = Join-Path $DstPlugin "skills\local-nmr-bridge\scripts\nmr_bridge.py"
        $pubPy = Join-Path $DstPlugin "skills\nmr-pub-curator\scripts\nmr_pub_cli.py"
        $demoSpec = Join-Path $DstPlugin "skills\nmr-pub-curator\examples\menthol_demo\menthol_spec.json"
        $tmpCheck = Join-Path $env:TEMP "np_nmr_suite_v110_check"

        Write-Host "  -> [1/4] local-nmr-bridge doctor..." -ForegroundColor Cyan
        & $uvExe run $bridgePy doctor --pretty
        if ($LASTEXITCODE -eq 0) {
            Write-Host "  [OK] local-nmr-bridge 就绪！" -ForegroundColor Green
        } else {
            Write-Host "  [警告] local-nmr-bridge 体检返回非零状态，请检查网络。" -ForegroundColor Yellow
        }

        Write-Host "  -> [2/4] nmr-pub-curator doctor (LSD-CEGAR + SciPy HiGHS + RDKit + 字体)..." -ForegroundColor Cyan
        & $uvExe run $pubPy doctor
        if ($LASTEXITCODE -eq 0) {
            Write-Host "  [OK] nmr-pub-curator 依赖与 CEGAR/MILP 引擎就绪！" -ForegroundColor Green
        } else {
            Write-Host "  [警告] nmr-pub-curator 体检未通过，请检查网络。" -ForegroundColor Yellow
        }

        Write-Host "  -> [3/4] 薄荷醇双向 LSD-CEGAR / 联合 MILP 实战自检..." -ForegroundColor Cyan
        & $uvExe run $pubPy build-fig1a --spec $demoSpec --out-dir $tmpCheck --style "JACS风"
        if ($LASTEXITCODE -eq 0) {
            Write-Host "  [OK] 薄荷醇自检通过！" -ForegroundColor Green
        } else {
            Write-Host "  [警告] 薄荷醇自检未通过，请检查上方输出。" -ForegroundColor Yellow
        }

        Write-Host "  -> [4/4] 预热 PyMOL 600 dpi 3D 渲染环境（可选，失败时自动走纯 Python 3D）..." -ForegroundColor Cyan
        $pymolWorker = Join-Path $DstPlugin "skills\nmr-pub-curator\scripts\pymol_render_worker.py"
        & $uvExe run $pymolWorker --help | Out-Null
        if ($LASTEXITCODE -eq 0) {
            Write-Host "  [OK] PyMOL 600 dpi 3D 环境预热完成（后续秒开，不降级）！" -ForegroundColor Green
        } else {
            Write-Host "  [提示] PyMOL 预热未命中预编译包，后续将自动使用纯 Python 3D 兜底渲染。" -ForegroundColor Yellow
        }
        if (Test-Path $tmpCheck) { Remove-Item -Recurse -Force $tmpCheck -ErrorAction SilentlyContinue }
    } else {
        Write-Host "  已跳过预热（首次在 Antigravity 调用时 uv 会自动完成拉取）。" -ForegroundColor Yellow
    }
} else {
    Write-Host "  [跳过] 尚未检测到 uv，跳过预热。" -ForegroundColor Yellow
}
Write-Host ""

# [5/5] 检查 MestReNova 安装路径（可选：.mnova 读谱及发文目录自动导出 NMR\ SI 1D+2D 谱图时需要）
Write-Host "[5/5] 检查 MestReNova 安装状态（可选）..." -ForegroundColor White
$mnovaFound = $null
if ($env:MNOVA_EXE -and (Test-Path $env:MNOVA_EXE)) { $mnovaFound = $env:MNOVA_EXE }
if (-not $mnovaFound) {
    foreach ($regPath in @(
        "HKCU:\SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\MestReNova.exe",
        "HKLM:\SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\MestReNova.exe",
        "HKLM:\SOFTWARE\WOW6432Node\Microsoft\Windows\CurrentVersion\App Paths\MestReNova.exe"
    )) {
        if (Test-Path $regPath) {
            $val = (Get-ItemProperty -Path $regPath -ErrorAction SilentlyContinue).'(default)'
            if ($val -and (Test-Path $val)) { $mnovaFound = $val; break }
        }
    }
}
if (-not $mnovaFound) {
    foreach ($drv in @("C", "D", "E")) {
        foreach ($pat in @(
            "${drv}:\Program Files\Mestrelab Research S.L\*\MestReNova.exe",
            "${drv}:\Program Files (x86)\Mestrelab Research S.L\*\MestReNova.exe",
            "${drv}:\MestReNova*\MestReNova.exe",
            "${drv}:\Mnova*\MestReNova.exe"
        )) {
            $hit = Get-ChildItem -Path $pat -ErrorAction SilentlyContinue | Select-Object -First 1
            if ($hit) { $mnovaFound = $hit.FullName; break }
        }
        if ($mnovaFound) { break }
    }
}

if ($mnovaFound) {
    Write-Host "  [OK] 自动探测到 MestReNova: $mnovaFound" -ForegroundColor Green
    Write-Host "       提醒：运行 .mnova / SI 1D 标峰积分前请先关闭桌面版 Mnova 窗口。" -ForegroundColor Gray
} else {
    Write-Host "  [提示] 未自动探测到 MestReNova.exe。" -ForegroundColor Yellow
    Write-Host "       • 仅分析 Bruker 原始文件夹 + 全部发文 6 件套（含 MILP/3D NOESY）完全无需 Mnova。" -ForegroundColor Yellow
    Write-Host "       • 如已安装在其他路径，可设置环境变量 MNOVA_EXE 指向 MestReNova.exe。" -ForegroundColor Yellow
}

Write-Host ""
Write-Host "================================================================" -ForegroundColor Cyan
Write-Host "  安装完成！打开 Antigravity 新对话即可直接使用：" -ForegroundColor Green
Write-Host "  • 发谱图说：“解二维”" -ForegroundColor White
Write-Host "  • 发目录说：“先出 2D 草稿” / “发文级别整理”（自动带出 NMR\ 完整 1D+2D SI 谱与文本） / “这是已知化合物，整理发文数据”" -ForegroundColor White
Write-Host "  • 发 spec 说：“用这个 spec 出 SI 1D 谱和图”" -ForegroundColor White
Write-Host "  （如在 Plugins 界面暂未显示，重启一次 Antigravity 即可）" -ForegroundColor Gray
Write-Host "================================================================" -ForegroundColor Cyan
