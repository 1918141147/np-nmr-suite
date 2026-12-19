#!/usr/bin/env bash
# NP NMR Suite v1.0.0 - macOS / Linux One-Click Installer & Environment Doctor (Zero System Python)
set -euo pipefail

echo "============================================================"
echo "  NP NMR Suite v1.0.0 Installer & Doctor (macOS / Linux)"
echo "============================================================"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_PLUGIN="${SCRIPT_DIR}/np-nmr-suite"
PLUGINS_ROOT="${HOME}/.gemini/config/plugins"
DST_PLUGIN="${PLUGINS_ROOT}/np-nmr-suite"

if [[ ! -f "${SRC_PLUGIN}/plugin.json" ]]; then
  echo "[ERROR] Plugin directory not found: ${SRC_PLUGIN}"
  exit 1
fi

echo "[1/4] Installing plugin to ${DST_PLUGIN} ..."
mkdir -p "${PLUGINS_ROOT}"
if [[ -d "${DST_PLUGIN}" ]]; then
  TS="$(date +%Y%m%d_%H%M%S)"
  BAK="${DST_PLUGIN}.bak_${TS}"
  echo "  Existing installation backed up to: ${BAK}"
  mv "${DST_PLUGIN}" "${BAK}"
fi
cp -R "${SRC_PLUGIN}" "${DST_PLUGIN}"
echo "  [OK] Plugin installed."

echo ""
echo "[2/4] Checking uv runtime (manages isolated Python 3.12 automatically)..."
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
echo "[3/4] Running environment doctor & Menthol MILP self-check..."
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
echo "  -> Menthol Joint MILP quick verification:"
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
echo "[4/4] Checking MestReNova (optional — Bruker folders need 0 Mnova)..."
if [[ -x "/Applications/MestReNova.app/Contents/MacOS/MestReNova" ]]; then
  echo "  [OK] MestReNova found in /Applications/MestReNova.app"
else
  echo "  [INFO] MestReNova not auto-detected. Pure-Python Bruker 2D + full MILP publication suite still works 100%."
  echo "         If installed elsewhere, export MNOVA_EXE=/path/to/MestReNova."
fi

echo ""
echo "============================================================"
echo "  Installation complete! Restart Antigravity if needed."
echo "============================================================"
