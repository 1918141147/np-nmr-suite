# NP NMR Suite v1.1.3

Patch release fixing false-positive `[ChemEnv]` hard blocks in `nmr_pub_cli.py validate`.

## Bug Fixes
- **1,3-Dicarbonyl `sp³` carbon exemption**: Downgraded `[ChemEnv]` from a blocking `WARNING` to a non-blocking `ADVISORY` for `sp³` carbons directly bonded to `≥ 2` carbonyl or non-aromatic `sp² C–O/N` neighbors in the `72.0 ≤ δC < 82.0 ppm` range (previously falsely blocked valid `1,3`-dicarbonyl carbons during `validate` / `run-all`).
- **Strained epoxide `C–O` floor alignment**: Lowered the hard lower bound for `O`-bonded `sp³` carbons from `42.0 ppm` to `38.0 ppm`; resonances in `38.0–42.0 ppm` now emit a non-blocking `ADVISORY` instead of aborting.

## 中文说明
本次补丁修复了 `nmr_pub_cli.py validate` 中 `[ChemEnv]` 化学环境规则的误拦截 Bug：
- **1,3-二羰基 `sp³` 碳豁免**：直接连接 `≥ 2` 个羰基或非芳 `sp² C–O/N` 碳的 `sp³` 碳在 `72.0 ≤ δC < 82.0 ppm` 区间内不再触发硬阻断报错，改为非阻断 `ADVISORY` 提示（`≥ 82.0 ppm` 及普通无杂原子饱和碳仍保持严格拦截）。
- **含氧 `sp³` 碳下限调整**：含氧 `sp³` 碳硬下限由 `42.0 ppm` 放宽至 `38.0 ppm`，`38.0–42.0 ppm` 区间（常见于张力环氧化合物）改为非阻断 `ADVISORY` 提示。
