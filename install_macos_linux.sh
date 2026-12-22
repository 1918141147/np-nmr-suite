#!/usr/bin/env bash
# NP NMR Suite v1.1.0 - macOS / Linux One-Click Installer & Doctor (Zero System Python + Bidirectional LSD-CEGAR)
set -euo pipefail

echo "========================================================================"
echo "  NP NMR Suite v1.1.0 Installer & Doctor (macOS / Linux)"
echo "  Bidirectional LSD-CEGAR + Joint MILP + Auto SI 1D/2D NMR Bundle"
echo "========================================================================"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_PLUGIN="${SCRIPT_DIR}/np-nmr-suite"
PLUGINS_ROOT="${HOME}/.gemini/config/plugins"
DST_PLUGIN="${PLUGINS_ROOT}/np-nmr-suite"
TOOLS_DIR="${DST_PLUGIN}/skills/nmr-pub-curator/tools"
LSD_DIR="${TOOLS_DIR}/lsd"

if [[ ! -f "${SRC_PLUGIN}/plugin.json" ]]; then
  echo "[ERROR] Plugin directory not found: ${SRC_PLUGIN}"
  exit 1
fi

echo "[1/5] Installing plugin to ${DST_PLUGIN} ..."
mkdir -p "${PLUGINS_ROOT}"
PREV_LSD_BAK=""
if [[ -d "${DST_PLUGIN}" ]]; then
  TS="$(date +%Y%m%d_%H%M%S)"
  BAK="${DST_PLUGIN}.bak_${TS}"
  echo "  Existing installation backed up to: ${BAK}"
  mv "${DST_PLUGIN}" "${BAK}"
  if [[ -x "${BAK}/skills/nmr-pub-curator/tools/lsd/lsd" ]]; then
    PREV_LSD_BAK="${BAK}/skills/nmr-pub-curator/tools/lsd"
  fi
fi
cp -R "${SRC_PLUGIN}" "${DST_PLUGIN}"
# Clean any Windows-only .exe files from POSIX plugin installation
rm -f "${LSD_DIR}/lsd.exe" "${LSD_DIR}/outlsd.exe" 2>/dev/null || true
# Preserve previously installed native LSD binaries across upgrades
if [[ -n "${PREV_LSD_BAK}" && ! -x "${LSD_DIR}/lsd" ]]; then
  mkdir -p "${LSD_DIR}"
  cp -f "${PREV_LSD_BAK}/lsd" "${LSD_DIR}/lsd" 2>/dev/null || true
  cp -f "${PREV_LSD_BAK}/outlsd" "${LSD_DIR}/outlsd" 2>/dev/null || true
  chmod +x "${LSD_DIR}/lsd" "${LSD_DIR}/outlsd" 2>/dev/null || true
  echo "  [OK] Preserved existing native LSD 3.5.3 binaries from previous install."
fi
echo "  [OK] Plugin installed."

echo ""
echo "[2/5] Configuring Bidirectional LSD-CEGAR (LSD 3.5.3, optional)..."
OS_NAME="$(uname -s)"
ARCH_NAME="$(uname -m)"

smoke_test_lsd() {
  local bin_path="$1"
  [[ -x "${bin_path}" ]] || return 1
  local tdir
  tdir="$(mktemp -d)"
  cat > "${tdir}/t.lsd" <<'EOF'
MULT 1 C 3 3
MULT 2 C 3 3
BOND 1 2
EOF
  if (cd "${tdir}" && "${bin_path}" t.lsd >/dev/null 2>&1) && [[ -f "${tdir}/t.sol" ]]; then
    rm -rf "${tdir}"
    return 0
  fi
  rm -rf "${tdir}"
  return 1
}

LSD_READY=0
if [[ -n "${LSD_BIN_DIR:-}" && -x "${LSD_BIN_DIR}/lsd" ]] && smoke_test_lsd "${LSD_BIN_DIR}/lsd"; then
  echo "  [OK] Using LSD 3.5.3 from LSD_BIN_DIR: ${LSD_BIN_DIR}/lsd"
  LSD_READY=1
elif command -v lsd >/dev/null 2>&1 && smoke_test_lsd "$(command -v lsd)"; then
  echo "  [OK] Using LSD 3.5.3 from PATH: $(command -v lsd)"
  LSD_READY=1
elif [[ -x "${LSD_DIR}/lsd" ]] && smoke_test_lsd "${LSD_DIR}/lsd"; then
  echo "  [OK] Native LSD 3.5.3 already ready in ${LSD_DIR}"
  LSD_READY=1
fi

# Priority 1: Native compile from bundled official LSD 3.5.3 C source (works on Apple Silicon M1-M4, Intel Mac, and Linux)
if [[ "${LSD_READY}" -eq 0 && -d "${TOOLS_DIR}/lsd_src/LsdSrc" ]]; then
  CAN_COMPILE=0
  if [[ "${OS_NAME}" == "Darwin" ]]; then
    if xcode-select -p >/dev/null 2>&1 && command -v cc >/dev/null 2>&1 && command -v make >/dev/null 2>&1; then
      CAN_COMPILE=1
    fi
  else
    if command -v cc >/dev/null 2>&1 && command -v make >/dev/null 2>&1; then
      CAN_COMPILE=1
    fi
  fi
  if [[ "${CAN_COMPILE}" -eq 1 ]]; then
    echo "  Compiling native ${OS_NAME} (${ARCH_NAME}) LSD 3.5.3 from bundled official C source (~3 s)..."
    BUILD_TMP="$(mktemp -d)"
    cp -R "${TOOLS_DIR}/lsd_src/." "${BUILD_TMP}/"
    CC_FLAGS="cc -O2 -Wno-implicit-function-declaration -Wno-implicit-int -Wno-return-type"
    if (cd "${BUILD_TMP}/LsdSrc" && make clean >/dev/null 2>&1 || true; make "CC=${CC_FLAGS}" AR=ar RL=ranlib >/dev/null 2>&1) \
       && (cd "${BUILD_TMP}/OutlsdSrc" && make clean >/dev/null 2>&1 || true; make "CC=${CC_FLAGS}" >/dev/null 2>&1) \
       && [[ -x "${BUILD_TMP}/LsdSrc/lsd" && -x "${BUILD_TMP}/OutlsdSrc/outlsd" ]]; then
      mkdir -p "${LSD_DIR}"
      cp -f "${BUILD_TMP}/LsdSrc/lsd" "${LSD_DIR}/lsd"
      cp -f "${BUILD_TMP}/OutlsdSrc/outlsd" "${LSD_DIR}/outlsd"
      [[ -f "${TOOLS_DIR}/lsd_src/license.txt" ]] && cp -f "${TOOLS_DIR}/lsd_src/license.txt" "${LSD_DIR}/license.txt"
      chmod +x "${LSD_DIR}/lsd" "${LSD_DIR}/outlsd"
      if smoke_test_lsd "${LSD_DIR}/lsd"; then
        echo "  [OK] Compiled & verified native ${OS_NAME}/${ARCH_NAME} LSD 3.5.3 -> ${LSD_DIR}"
        LSD_READY=1
      else
        rm -f "${LSD_DIR}/lsd" "${LSD_DIR}/outlsd"
      fi
    else
      echo "  [INFO] Native LSD C compilation did not finish; checking precompiled fallback..."
    fi
    rm -rf "${BUILD_TMP}"
  fi
fi

# Priority 2: Precompiled official macOS x86_64 fallback (works on Intel Mac & Apple Silicon w/ Rosetta 2)
if [[ "${LSD_READY}" -eq 0 && "${OS_NAME}" == "Darwin" && -f "${TOOLS_DIR}/lsd_mac_x86_64/lsd" ]]; then
  echo "  Trying bundled official macOS precompiled LSD 3.5.3 (x86_64)..."
  mkdir -p "${LSD_DIR}"
  cp -f "${TOOLS_DIR}/lsd_mac_x86_64/lsd" "${LSD_DIR}/lsd"
  cp -f "${TOOLS_DIR}/lsd_mac_x86_64/outlsd" "${LSD_DIR}/outlsd"
  chmod +x "${LSD_DIR}/lsd" "${LSD_DIR}/outlsd"
  xattr -dr com.apple.quarantine "${LSD_DIR}" >/dev/null 2>&1 || true
  if smoke_test_lsd "${LSD_DIR}/lsd"; then
    echo "  [OK] Precompiled macOS LSD 3.5.3 verified -> ${LSD_DIR}"
    LSD_READY=1
  else
    rm -f "${LSD_DIR}/lsd" "${LSD_DIR}/outlsd"
    echo "  [INFO] Precompiled x86_64 binary cannot run without Rosetta 2 on ${ARCH_NAME}."
  fi
fi

if [[ "${LSD_READY}" -eq 1 ]]; then
  # Keep installed plugin lean once native binaries are ready
  rm -rf "${TOOLS_DIR}/lsd_src" "${TOOLS_DIR}/lsd_mac_x86_64" 2>/dev/null || true
else
  echo "  [INFO] LSD 3.5.3 not active yet (plugin works 100% via Local Joint MILP fallback)."
  if [[ "${OS_NAME}" == "Darwin" ]]; then
    echo "         To enable full Bidirectional LSD-CEGAR on Mac: run 'xcode-select --install' once, then re-run ./install_macos_linux.sh"
  else
    echo "         To enable full Bidirectional LSD-CEGAR: install gcc/make (or download LSD 3.5.3 from https://nuzillard.github.io/LSD/) and re-run."
  fi
fi

echo ""
echo "[3/5] Checking uv runtime (manages isolated Python 3.12 automatically)..."
if ! command -v uv >/dev/null 2>&1; then
  export PATH="${HOME}/.local/bin:${HOME}/.cargo/bin:${PATH}"
fi
if command -v uv >/dev/null 2>&1; then
  echo "  [OK] uv found: $(uv --version)"
else
  read -r -p "  uv not found. Install official uv now? [Y/n]: " ANS
  if [[ -z "${ANS}" || "${ANS}" =~ ^[Yy]$ ]]; then
    curl -LsSf https://astral.sh/uv/install.sh | sh
    export PATH="${HOME}/.local/bin:${HOME}/.cargo/bin:${PATH}"
    echo "  [OK] uv installed: $(uv --version)"
  else
    echo "  [WARN] Skipped uv install. Install uv from https://docs.astral.sh/uv/ before running."
    exit 0
  fi
fi

echo ""
echo "[4/5] Running environment doctor & Menthol CEGAR/MILP self-check..."
read -r -p "  Use Tsinghua PyPI mirror for faster downloads in China? [Y/n]: " MIR
if [[ -z "${MIR}" || "${MIR}" =~ ^[Yy]$ ]]; then
  export UV_DEFAULT_INDEX="https://pypi.tuna.tsinghua.edu.cn/simple"
fi

BRIDGE_PY="${DST_PLUGIN}/skills/local-nmr-bridge/scripts/nmr_bridge.py"
PUB_PY="${DST_PLUGIN}/skills/nmr-pub-curator/scripts/nmr_pub_cli.py"
DEMO_SPEC="${DST_PLUGIN}/skills/nmr-pub-curator/examples/menthol_demo/menthol_spec.json"
TMP_CHECK="$(mktemp -d)"

echo "  -> local-nmr-bridge doctor:"
uv run "${BRIDGE_PY}" doctor --pretty
echo "  -> nmr-pub-curator doctor:"
uv run "${PUB_PY}" doctor
echo "  -> Menthol CEGAR/MILP quick verification:"
uv run "${PUB_PY}" build-fig1a --spec "${DEMO_SPEC}" --out-dir "${TMP_CHECK}" --style "JACS风"
echo "  -> Pre-warming PyMOL 600-dpi 3D worker (optional, pure-Python fallback if unavailable):"
PYMOL_WORKER="${DST_PLUGIN}/skills/nmr-pub-curator/scripts/pymol_render_worker.py"
if uv run "${PYMOL_WORKER}" --help >/dev/null 2>&1; then
  echo "  [OK] PyMOL 600-dpi 3D worker pre-warmed!"
else
  echo "  [INFO] PyMOL wheel unavailable on this platform; pure-Python 3D fallback will be used automatically."
fi
rm -rf "${TMP_CHECK}"

echo ""
echo "[5/5] Checking MestReNova (optional — Bruker folders need 0 Mnova; required for NMR/ .mnova export)..."
if [[ -x "/Applications/MestReNova.app/Contents/MacOS/MestReNova" ]]; then
  echo "  [OK] MestReNova found in /Applications/MestReNova.app"
else
  echo "  [INFO] MestReNova not auto-detected. Pure-Python Bruker 2D + full CEGAR/MILP publication suite still works 100%."
  echo "         If installed elsewhere, export MNOVA_EXE=/path/to/MestReNova."
fi

echo ""
echo "========================================================================"
echo "  NP NMR Suite v1.1.0 installation complete! Restart Antigravity."
echo "========================================================================"
