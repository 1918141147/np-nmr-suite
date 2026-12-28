# NP NMR Suite (v1.0.0)

Self-contained Antigravity plugin bundling `local-nmr-bridge` (Mnova + pure-Python Bruker NUS 2D reader + spec-guided SI 1D) and `nmr-pub-curator` (v1.0.0 Joint MILP minimal-crossing HMBC engine + Stage-2 `draft-2d` / locked `--user-cdxml` + Kabsch 2D↔3D PyMOL 600-dpi NOESY + editable PPTX + offline 3D Studio HTML + JACS风/JNP风 Word & Excel tables).

- **Zero system Python needed**: All scripts declare version-pinned PEP 0723 headers (`uv run` auto-provisions an isolated Python 3.12 runtime).
- **Environment Doctor**:
  ```bash
  uv run skills/local-nmr-bridge/scripts/nmr_bridge.py doctor --pretty
  uv run skills/nmr-pub-curator/scripts/nmr_pub_cli.py doctor
  ```
- **Offline 3D Studio**: Open `standalone/3D_NOESY_Studio_Standalone.html` in any browser to edit 3D NOESY arrows and export 600-dpi PNG / SVG / native PPTX directly.
