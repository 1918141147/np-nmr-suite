# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "numpy>=1.26,<2.3",
#     "scipy>=1.13,<1.17",
#     "matplotlib>=3.8,<3.11",
#     "pymupdf>=1.24,<2",
#     "pillow>=10.0,<12",
#     "rdkit>=2024.3,<2026.9",
# ]
# ///
"""Unified dual-engine local NMR bridge for NP NMR Suite (v1.8.0).

Zero-Python-setup compatible via `uv run` (PEP 0723). Supports BOTH:
  - MestReNova 12/14/15+ (.mnova via headless CLI, auto-discovered via Windows registry / macOS / PATH / MNOVA_EXE)
  - Raw/processed Bruker folders (pdata 1r/2rr and raw fid/ser + NUS-IST in pure Python, zero Mnova needed)

Commands: doctor, summary, probe, zoom, predict, analyze-1d (spec-guided or auto SI 1D).
Source files are ALWAYS treated read-only; analyze-1d saves strictly to new versioned copies.
"""

from __future__ import annotations

import argparse
import contextlib
import glob
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
import uuid
from pathlib import Path
from typing import Any

# Keep local BLAS/OpenMP threads hard-capped (<= 4) for thermal/stability safety on laptops
for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    try:
        _cur_n = int(os.environ.get(_env_k, "4"))
    except ValueError:
        _cur_n = 4
    os.environ[_env_k] = str(min(max(_cur_n, 1), 4))

import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import bruker_engine  # noqa: E402


BRIDGE_VERSION = "1.8.0"
MNOVA_SCRIPT = THIS_DIR / "mnova_bridge.qs"


def temp_work_dir() -> Path:
    d = Path(tempfile.gettempdir()) / "antigravity_nmr_cache"
    d.mkdir(parents=True, exist_ok=True)
    return d


def log_err(msg: str) -> None:
    print(f"[nmr_bridge] {msg}", file=sys.stderr)


def unique_file(out_dir: Path, filename: str) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    base = Path(filename)
    cand = out_dir / filename
    idx = 2
    while cand.exists():
        cand = out_dir / f"{base.stem}_{idx}{base.suffix}"
        idx += 1
    return cand


def _cleanup(*paths: Path | None) -> None:
    for p in paths:
        if p is not None:
            try:
                if p.is_file():
                    p.unlink()
            except OSError:
                pass


def find_mnova_exe(explicit: str | None = None) -> Path | None:
    """Auto-discover MestReNova executable across explicit arg, env, PATH, Windows Registry, and common drives."""
    candidates: list[Path] = []
    for raw in (explicit, os.environ.get("MNOVA_EXE")):
        if raw:
            candidates.append(Path(raw.strip().strip('"')))
    which = shutil.which("MestReNova.exe") or shutil.which("MestReNova")
    if which:
        candidates.append(Path(which))

    local_app = os.environ.get("LOCALAPPDATA")
    if local_app:
        cfg = Path(local_app) / "MnovaNMRExporter" / "mnova-path.txt"
        if cfg.is_file():
            try:
                candidates.append(Path(cfg.read_text(encoding="utf-8-sig").strip().strip('"')))
            except Exception:
                pass

    sys_name = platform.system()
    if sys_name == "Windows":
        # 1. Windows Registry App Paths (finds any custom installation drive/folder)
        try:
            import winreg
            for hive in (winreg.HKEY_CURRENT_USER, winreg.HKEY_LOCAL_MACHINE):
                for subkey in (
                    r"SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\MestReNova.exe",
                    r"SOFTWARE\WOW6432Node\Microsoft\Windows\CurrentVersion\App Paths\MestReNova.exe",
                ):
                    try:
                        with winreg.OpenKey(hive, subkey) as k:
                            val, _ = winreg.QueryValueEx(k, "")
                            if val:
                                candidates.append(Path(str(val).strip().strip('"')))
                    except OSError:
                        pass
        except ImportError:
            pass
        # 2. Common install locations across C:/D:/E: drives
        for drive in ("C", "D", "E"):
            for pat in (
                f"{drive}:\\Program Files\\Mestrelab Research S.L\\*\\MestReNova.exe",
                f"{drive}:\\Program Files (x86)\\Mestrelab Research S.L\\*\\MestReNova.exe",
                f"{drive}:\\MestReNova*\\MestReNova.exe",
                f"{drive}:\\Mnova*\\MestReNova.exe",
            ):
                for hit in sorted(glob.glob(pat), reverse=True):
                    candidates.append(Path(hit))
    elif sys_name == "Darwin":
        candidates.append(Path("/Applications/MestReNova.app/Contents/MacOS/MestReNova"))

    seen: set[str] = set()
    for cand in candidates:
        key = str(cand).lower()
        if key in seen:
            continue
        seen.add(key)
        try:
            if cand.is_file():
                return cand.resolve()
        except PermissionError:
            log_err(f"Sandbox denied access to {cand}; run unsandboxed for Mnova CLI.")
    return None


def check_mnova_running() -> list[int]:
    if os.name != "nt":
        return []
    try:
        proc = subprocess.run(
            ["tasklist", "/FI", "IMAGENAME eq MestReNova.exe", "/FO", "CSV", "/NH"],
            capture_output=True, text=True, timeout=10, check=False,
        )
        pids: list[int] = []
        for line in proc.stdout.splitlines():
            line = line.strip()
            if not line or "No tasks are running" in line or "信息:" in line:
                continue
            parts = [p.strip('"') for p in line.split(",")]
            if len(parts) >= 2 and parts[0].lower() == "mestrenova.exe" and parts[1].isdigit():
                pids.append(int(parts[1]))
        return pids
    except Exception:
        return []


@contextlib.contextmanager
def mnova_mutex_lock(timeout_sec: float = 180.0):
    lock_base = Path(os.environ.get("LOCALAPPDATA") or tempfile.gettempdir()) / "MnovaNMRExporter"
    lock_base.mkdir(parents=True, exist_ok=True)
    lock_path = lock_base / "mnova_bridge.lock"
    fh = open(lock_path, "a+b")
    acquired = False
    deadline = time.monotonic() + timeout_sec
    try:
        if os.name == "nt":
            import msvcrt
            while True:
                try:
                    fh.seek(0)
                    msvcrt.locking(fh.fileno(), msvcrt.LK_NBLCK, 1)
                    acquired = True
                    break
                except OSError:
                    if time.monotonic() >= deadline:
                        raise TimeoutError(f"Timed out waiting for Mnova lock: {lock_path}")
                    time.sleep(0.25)
        else:
            import fcntl
            while True:
                try:
                    fcntl.flock(fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                    acquired = True
                    break
                except OSError:
                    if time.monotonic() >= deadline:
                        raise TimeoutError(f"Timed out waiting for Mnova lock: {lock_path}")
                    time.sleep(0.25)
        yield
    finally:
        if acquired:
            try:
                if os.name == "nt":
                    import msvcrt
                    fh.seek(0)
                    msvcrt.locking(fh.fileno(), msvcrt.LK_UNLCK, 1)
                else:
                    import fcntl
                    fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
            except OSError:
                pass
        fh.close()


def invoke_mnova_bridge(payload: dict[str, Any], mnova_exe: str | None = None, timeout_sec: float = 120.0) -> dict[str, Any]:
    scratch = temp_work_dir()
    exe = find_mnova_exe(mnova_exe)
    if exe is None:
        raise RuntimeError("MestReNova.exe not found or blocked by sandbox.")
    if not MNOVA_SCRIPT.is_file():
        raise FileNotFoundError(f"Missing bridge script: {MNOVA_SCRIPT}")

    with mnova_mutex_lock(timeout_sec=timeout_sec):
        running = check_mnova_running()
        if running:
            raise RuntimeError(
                f"MNOVA_GUI_RUNNING: MestReNova is currently running (PIDs: {running}). "
                "Close Mnova GUI or use the raw Bruker folder instead."
            )
        req_id = uuid.uuid4().hex[:10]
        req_path = scratch / f"req_{req_id}.json"
        res_path = Path(str(req_path) + ".result")
        req_path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
        try:
            cmd = [str(exe), "-nogui", "-w", str(MNOVA_SCRIPT), "-sf", f"runBridge,{req_path}"]
            log_err(f"Mnova({payload.get('action')})")
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_sec, check=False)
            deadline = time.monotonic() + 30.0
            while not res_path.is_file() and time.monotonic() < deadline:
                time.sleep(0.15)
            if not res_path.is_file():
                raise RuntimeError(f"Mnova exited ({proc.returncode}) without result. stderr={proc.stderr.strip()}")
            res = json.loads(res_path.read_text(encoding="utf-8-sig"))
            if res.get("status") != "OK":
                raise RuntimeError(f"Mnova bridge error: {res.get('error')}")
            return res["result"]
        finally:
            _cleanup(req_path, res_path)


def detect_source_kind(source_path: Path) -> str:
    p = Path(source_path).resolve()
    if p.is_file() and p.suffix.lower() == ".mnova":
        return "mnova"
    if p.is_file() and p.name.lower() in ("fid", "1r"):
        return "bruker_file"
    if p.is_dir() and bruker_engine.find_bruker_exp_dirs(p):
        return "bruker"
    raise ValueError(f"Unsupported NMR source (expected .mnova, Bruker dir, or fid): {p}")


def _robust_noise_sigma(arr: np.ndarray) -> float:
    flat = arr[np.isfinite(arr)]
    if flat.size == 0:
        return 1.0
    med = float(np.median(flat))
    sigma = 1.4826 * float(np.median(np.abs(flat - med)))
    if sigma <= 0:
        p75, p25 = np.percentile(flat, [75, 25])
        sigma = float((p75 - p25) / 1.349)
    return max(sigma, 1e-12)


def _resolve_2d_axes(
    f1_nuc: str, f2_nuc: str,
    f1_range_ppm: tuple[float, float] | None, f2_range_ppm: tuple[float, float] | None,
    h_range_ppm: tuple[float, float] | None, c_range_ppm: tuple[float, float] | None,
) -> tuple[tuple[float, float] | None, tuple[float, float] | None]:
    n1 = re.sub(r"[^0-9A-Za-z]", "", f1_nuc).upper()
    n2 = re.sub(r"[^0-9A-Za-z]", "", f2_nuc).upper()
    r1, r2 = f1_range_ppm, f2_range_ppm
    if r1 is None:
        r1 = c_range_ppm if (n1 == "13C" and c_range_ppm is not None) else (h_range_ppm if n1 == "1H" else None)
    if r2 is None:
        r2 = h_range_ppm if (n2 == "1H" and h_range_ppm is not None) else (c_range_ppm if n2 == "13C" else None)
    return r1, r2


def _load_mnova_slice2d_csv(csv_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lines = csv_path.read_text(encoding="utf-8-sig").splitlines()
    if len(lines) < 2:
        raise ValueError(f"Empty 2D slice CSV: {csv_path}")
    f2_ppm = np.array([float(x) for x in lines[0].split(",")[1:]], dtype=np.float64)
    f1_vals, rows = [], []
    for ln in lines[1:]:
        if not ln.strip():
            continue
        parts = ln.split(",")
        f1_vals.append(float(parts[0]))
        rows.append([float(x) for x in parts[1:]])
    return np.array(rows, dtype=np.float64), np.array(f1_vals, dtype=np.float64), f2_ppm


def _select_bruker_exp(root: Path, dim: int, expno: str | None = None, spectrum_type: str | None = None) -> Path:
    summary = bruker_engine.summarize_bruker_dir(root)
    pool = summary["spectra_2d"] if dim == 2 else summary["spectra_1d"]
    if expno is not None:
        for item in pool:
            if str(item["expno"]) == str(expno):
                return Path(item["exp_path"])
        raise ValueError(f"Bruker expno={expno} not found among {dim}D experiments in {root}")
    if spectrum_type:
        key = spectrum_type.upper()
        for item in pool:
            blob = f"{item.get('experiment_type','')} {item.get('pulse_sequence','')} {item.get('exp_name','')}".upper()
            if key in blob:
                return Path(item["exp_path"])
        raise ValueError(f"No {dim}D Bruker experiment matching '{spectrum_type}' in {root}")
    if not pool:
        raise ValueError(f"No {dim}D Bruker experiments found in {root}")
    return Path(pool[0]["exp_path"])


def _compact_mnova_summary(full: dict[str, Any]) -> dict[str, Any]:
    s1d_out = []
    for sp in full.get("spectra_1d", []):
        cal = sp.get("calibration_check") or {}
        cal_str = cal.get("status", "unknown")
        if cal.get("offset_ppm") is not None:
            cal_str += f" (ref={cal.get('expected_solvent_ppm')},obs={cal.get('nearest_peak_ppm'):.4f},off={cal.get('offset_ppm'):+.4f})"
        entry: dict[str, Any] = {
            "page": sp.get("page_number"), "exp": sp.get("experiment_type"),
            "nuc": sp.get("nucleus"), "mhz": sp.get("display_frequency_mhz"),
            "solv": sp.get("solvent"), "pulse": sp.get("pulse_sequence"), "cal": cal_str,
        }
        mults = sp.get("multiplets") or []
        peaks = sp.get("peaks") or []
        if mults:
            fmt_m = []
            for m in sorted(mults, key=lambda x: -(x.get("delta_ppm") or 0)):
                d = m.get("delta_ppm")
                if d is None:
                    continue
                cat = m.get("category") or ""
                if cat == "m" and m.get("range_min_ppm") is not None and m.get("range_max_ppm") is not None:
                    s_shift = f"{m['range_max_ppm']:.2f}-{m['range_min_ppm']:.2f}"
                else:
                    s_shift = f"{d:.2f}" if sp.get("nucleus") == "1H" else f"{d:.1f}"
                js = [f"{j:.1f}" for j in (m.get("j_hz_reduced") or []) if j is not None]
                hc = m.get("h_count_from_integral")
                parts = [cat] if cat else []
                if js:
                    parts.append(",".join(js))
                if sp.get("nucleus") == "1H" and hc is not None:
                    parts.append(f"{hc}H")
                fmt_m.append(f"{s_shift} ({', '.join(parts)})" if parts else s_shift)
            entry["multiplets"] = fmt_m
            entry["peak_count"] = len(peaks)
        elif peaks:
            comp = [round(p["delta_ppm"], 2) for p in sorted(peaks, key=lambda x: -(x.get("delta_ppm") or 0))
                    if p.get("delta_ppm") is not None and p.get("type") == "Compound"]
            other = [f"{p['delta_ppm']:.2f}[{p.get('type')}]" for p in sorted(peaks, key=lambda x: -(x.get("delta_ppm") or 0))
                     if p.get("delta_ppm") is not None and p.get("type") != "Compound"]
            entry["peaks_compound_ppm"] = comp
            if other:
                entry["peaks_other"] = other[:12]
        else:
            entry["peaks"] = 0
        s1d_out.append(entry)

    s2d_out = []
    for sp in full.get("spectra_2d", []):
        dims = sp.get("dimensions") or []
        d_str = " x ".join(
            f"F{d['index']}:{d['nucleus']}({d['frequency_mhz']:.1f}MHz,{d['ppm_low']:.1f}..{d['ppm_high']:.1f})"
            if d.get("frequency_mhz") and d.get("ppm_low") is not None else f"F{d['index']}:{d.get('nucleus')}"
            for d in dims
        )
        e2: dict[str, Any] = {
            "page": sp.get("page_number"), "exp": sp.get("experiment_type"),
            "pulse": sp.get("pulse_sequence"), "solv": sp.get("solvent"),
            "dims": d_str, "matrix_readable": sp.get("matrix_readable", False),
        }
        pks = sp.get("peaks") or []
        if pks:
            e2["stored_peaks_f1_f2_int"] = [
                [round(p["f1_dim1_ppm"], 2), round(p["f2_dim2_ppm"], 3), round(p["intensity"])]
                for p in pks if p.get("f1_dim1_ppm") is not None and p.get("f2_dim2_ppm") is not None
            ]
        else:
            e2["stored_peaks"] = 0
        s2d_out.append(e2)

    return {
        "v": BRIDGE_VERSION, "engine": "mnova14-nogui",
        "source": Path(full.get("source_path", "")).name,
        "pages": full.get("page_count"), "ms": full.get("elapsed_ms"),
        "1d": s1d_out, "2d": s2d_out,
    }


def _compact_bruker_summary(full: dict[str, Any]) -> dict[str, Any]:
    s1 = [
        f"exp{s['expno']}:{s['experiment_type']}({s['nucleus']},{s['frequency_mhz']:.1f}MHz,{s['solvent']},NS={s['ns']},{s['read_mode']},{s['ppm_low']}..{s['ppm_high']})"
        for s in full.get("spectra_1d", [])
    ]
    s2 = []
    for s in full.get("spectra_2d", []):
        dims = s.get("dimensions") or []
        d_str = "x".join(f"F{d['index']}:{d['nucleus']}({d['ppm_low']}..{d['ppm_high']})" for d in dims)
        s2.append(f"exp{s['expno']}:{s['experiment_type']}({s['pulse_sequence']},{s['solvent']},Fn={s['fn_mode']},{s['read_mode']},{d_str})")
    return {
        "v": BRIDGE_VERSION, "engine": "python-bruker-readonly",
        "source": Path(full.get("source_path", "")).name,
        "exps": full.get("experiment_count"), "1d": s1, "2d": s2,
    }


# =====================================================================
# PUBLIC API 1: extract_nmr_summary
# =====================================================================
def extract_nmr_summary(
    source_path: str | Path,
    out_dir: str | Path | None = None,
    compact: bool = True,
    save_json: bool = False,
    mnova_exe: str | None = None,
) -> dict[str, Any]:
    src = Path(source_path).resolve()
    kind = detect_source_kind(src)
    safe_stem = re.sub(r'[\\/:*?"<>|]', "_", src.stem) or "NMR"

    if kind == "mnova":
        tmp_json = temp_work_dir() / f"sum_{uuid.uuid4().hex[:10]}.json"
        try:
            invoke_mnova_bridge(
                {"action": "summary", "source_path": str(src), "output_json": str(tmp_json)},
                mnova_exe=mnova_exe,
            )
            full_data = json.loads(tmp_json.read_text(encoding="utf-8-sig"))
        finally:
            _cleanup(tmp_json)
        result = _compact_mnova_summary(full_data) if compact else full_data
    else:
        full_data = bruker_engine.summarize_bruker_dir(src)
        result = _compact_bruker_summary(full_data) if compact else full_data

    if save_json and out_dir is not None:
        out = Path(out_dir).resolve()
        saved = unique_file(out, f"{safe_stem}_summary.json")
        saved.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
        result["saved_json"] = str(saved)
    return result


# =====================================================================
# PUBLIC API 2: render_region_zoom
# =====================================================================
def _find_local_peaks_2d(
    mat: np.ndarray, f1_ppm: np.ndarray, f2_ppm: np.ndarray,
    noise_sigma: float, phase_sensitive: bool, top_k: int = 10, min_snr: float = 5.0,
) -> list[dict[str, Any]]:
    from scipy.ndimage import maximum_filter, minimum_filter

    peaks: list[dict[str, Any]] = []
    if mat.shape[0] < 3 or mat.shape[1] < 3:
        return peaks

    pos_mask = (mat == maximum_filter(mat, size=3)) & (mat > min_snr * noise_sigma)
    for r, c in zip(*np.where(pos_mask)):
        val = float(mat[r, c])
        peaks.append({"f1": round(float(f1_ppm[r]), 2), "f2": round(float(f2_ppm[c]), 3), "snr": round(val / noise_sigma, 1), "sign": "+"})

    if phase_sensitive:
        neg_mask = (mat == minimum_filter(mat, size=3)) & (mat < -min_snr * noise_sigma)
        for r, c in zip(*np.where(neg_mask)):
            val = float(mat[r, c])
            peaks.append({"f1": round(float(f1_ppm[r]), 2), "f2": round(float(f2_ppm[c]), 3), "snr": round(val / noise_sigma, 1), "sign": "-"})

    peaks.sort(key=lambda x: abs(x["snr"]), reverse=True)
    span_f1 = max(1e-6, float(np.max(f1_ppm) - np.min(f1_ppm)))
    span_f2 = max(1e-6, float(np.max(f2_ppm) - np.min(f2_ppm)))
    dedup: list[dict[str, Any]] = []
    for pk in peaks:
        if any(pk["sign"] == k["sign"] and abs(pk["f1"] - k["f1"]) < 0.03 * span_f1 and abs(pk["f2"] - k["f2"]) < 0.03 * span_f2 for k in dedup):
            continue
        dedup.append(pk)
        if len(dedup) >= top_k:
            break
    return dedup


def render_region_zoom(
    source_path: str | Path,
    out_dir: str | Path | None = None,
    spectrum_type: str | None = None,
    page: int | None = None,
    expno: str | None = None,
    f2_range_ppm: tuple[float, float] | None = None,
    f1_range_ppm: tuple[float, float] | None = None,
    h_range_ppm: tuple[float, float] | None = None,
    c_range_ppm: tuple[float, float] | None = None,
    threshold_scale: float = 1.0,
    phase_sensitive: bool | None = None,
    dim: int = 2,
    annotate_top_k: int = 8,
    mnova_exe: str | None = None,
) -> dict[str, Any]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    src = Path(source_path).resolve()
    out = Path(out_dir).resolve() if out_dir is not None else temp_work_dir()
    out.mkdir(parents=True, exist_ok=True)
    kind = detect_source_kind(src)
    safe_stem = re.sub(r'[\\/:*?"<>|]', "_", src.stem) or "NMR"
    scratch = temp_work_dir()

    if dim == 1:
        ppm_range = f2_range_ppm or h_range_ppm or c_range_ppm
        if kind == "mnova":
            uid = uuid.uuid4().hex[:10]
            tmp_json, tmp_csv = scratch / f"s1d_{uid}.json", scratch / f"s1d_{uid}.csv"
            try:
                invoke_mnova_bridge(
                    {
                        "action": "slice1d", "source_path": str(src), "page_number": page,
                        "spectrum_type": spectrum_type, "ppm_range": list(ppm_range) if ppm_range else None,
                        "output_json": str(tmp_json), "output_csv": str(tmp_csv),
                    },
                    mnova_exe=mnova_exe,
                )
                meta = json.loads(tmp_json.read_text(encoding="utf-8-sig"))
                arr = np.loadtxt(tmp_csv, delimiter=",", skiprows=1)
                ppm, inten = arr[:, 0], arr[:, 1]
            finally:
                _cleanup(tmp_json, tmp_csv)
        else:
            exp_dir = _select_bruker_exp(src, dim=1, expno=expno, spectrum_type=spectrum_type)
            ppm, inten, meta = bruker_engine.read_bruker_1d(exp_dir)
            if ppm_range:
                lo, hi = min(ppm_range), max(ppm_range)
                mask = (ppm >= lo) & (ppm <= hi)
                ppm, inten = ppm[mask], inten[mask]

        png_path = unique_file(out, f"{safe_stem}_{meta.get('nucleus','1D')}_zoom.png")
        fig, ax = plt.subplots(figsize=(9.5, 4.0), dpi=180)
        ax.plot(ppm, inten, color="#0B559F", lw=0.9)
        ax.invert_xaxis()
        ax.set_xlabel(f"δ ({meta.get('nucleus', '1D')}, ppm)", fontsize=10)
        ax.set_ylabel("Intensity", fontsize=9)
        ax.set_title(f"{safe_stem} | {meta.get('experiment_type','1D')} ({meta.get('solvent','')})", fontsize=10.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        fig.savefig(png_path, dpi=180)
        plt.close(fig)
        return {"png_path": str(png_path), "dim": 1, "points": int(len(ppm)), "exp": meta.get("experiment_type")}

    if kind == "mnova":
        r1, r2 = f1_range_ppm, f2_range_ppm
        if (r1 is None or r2 is None) and (h_range_ppm is not None or c_range_ppm is not None):
            is_hetero = bool(spectrum_type and re.search(r"HSQC|HMBC|HMQC", spectrum_type, re.I))
            r1, r2 = _resolve_2d_axes("13C" if is_hetero else "1H", "1H", r1, r2, h_range_ppm, c_range_ppm)
        uid = uuid.uuid4().hex[:10]
        tmp_json, tmp_csv = scratch / f"s2d_{uid}.json", scratch / f"s2d_{uid}.csv"
        try:
            invoke_mnova_bridge(
                {
                    "action": "slice2d", "source_path": str(src), "page_number": page,
                    "spectrum_type": spectrum_type,
                    "f1_range_ppm": list(r1) if r1 else None, "f2_range_ppm": list(r2) if r2 else None,
                    "output_json": str(tmp_json), "output_csv": str(tmp_csv),
                },
                mnova_exe=mnova_exe,
            )
            meta = json.loads(tmp_json.read_text(encoding="utf-8-sig"))
            mat, f1_ppm, f2_ppm = _load_mnova_slice2d_csv(tmp_csv)
            noise_sigma = float(meta.get("global_noise_sigma") or _robust_noise_sigma(mat))
        finally:
            _cleanup(tmp_json, tmp_csv)
    else:
        exp_dir = _select_bruker_exp(src, dim=2, expno=expno, spectrum_type=spectrum_type)
        full_mat, full_f1, full_f2, meta = bruker_engine.read_bruker_2d(exp_dir)
        noise_sigma = _robust_noise_sigma(full_mat)
        r1, r2 = _resolve_2d_axes(meta.get("f1_nucleus", ""), meta.get("f2_nucleus", ""), f1_range_ppm, f2_range_ppm, h_range_ppm, c_range_ppm)
        m1 = ((full_f1 >= min(r1)) & (full_f1 <= max(r1))) if r1 else np.ones(len(full_f1), dtype=bool)
        m2 = ((full_f2 >= min(r2)) & (full_f2 <= max(r2))) if r2 else np.ones(len(full_f2), dtype=bool)
        mat, f1_ppm, f2_ppm = full_mat[np.ix_(m1, m2)], full_f1[m1], full_f2[m2]

    if mat.size == 0:
        raise ValueError("Requested ppm window yielded empty 2D slice.")

    exp_label = str(meta.get("experiment_type", spectrum_type or "2D"))
    if phase_sensitive is None:
        phase_sensitive = bool(meta.get("phase_sensitive") or re.search(r"NOESY|ROESY|HSQC", exp_label, re.I) or float(np.min(mat)) < -6.0 * noise_sigma)

    abs_max = float(np.max(np.abs(mat)))
    base_level = max(5.5 * noise_sigma, 0.015 * abs_max) * float(threshold_scale)
    if base_level >= abs_max:
        base_level = max(abs_max * 0.25, 3.0 * noise_sigma)
    pos_levels = [base_level * (1.45 ** k) for k in range(10) if base_level * (1.45 ** k) < abs_max * 1.05] or [base_level]

    tag = re.sub(r"[^A-Za-z0-9_-]", "_", exp_label)
    png_path = unique_file(out, f"{safe_stem}_{tag}_zoom.png")

    fig, ax = plt.subplots(figsize=(7.8, 6.4), dpi=180)
    X, Y = np.meshgrid(f2_ppm, f1_ppm)
    if float(np.max(mat)) > pos_levels[0]:
        ax.contour(X, Y, mat, levels=pos_levels, colors="#0B559F", linewidths=0.75)
    if phase_sensitive and float(np.min(mat)) < -pos_levels[0]:
        ax.contour(X, Y, mat, levels=sorted([-lv for lv in pos_levels]), colors="#C62828", linewidths=0.75)

    ax.set_xlim(float(np.max(f2_ppm)), float(np.min(f2_ppm)))
    ax.set_ylim(float(np.max(f1_ppm)), float(np.min(f1_ppm)))
    ax.grid(True, linestyle=":", linewidth=0.45, color="#BDBDBD", alpha=0.8)

    top_peaks = _find_local_peaks_2d(mat, f1_ppm, f2_ppm, noise_sigma, phase_sensitive, top_k=max(annotate_top_k, 10))
    for pk in top_peaks[:annotate_top_k]:
        color = "#C62828" if pk["sign"] == "-" else "#0B559F"
        ax.plot(pk["f2"], pk["f1"], marker="+", markersize=5, color=color, alpha=0.85)
        ax.annotate(
            f"({pk['f2']:.2f}, {pk['f1']:.1f})", xy=(pk["f2"], pk["f1"]), xytext=(4, 4),
            textcoords="offset points", fontsize=7.0, color="#222222",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.72),
        )

    ax.set_xlabel(f"F2 δ ({meta.get('f2_nucleus', 'F2')}, ppm)", fontsize=10, fontweight="bold")
    ax.set_ylabel(f"F1 δ ({meta.get('f1_nucleus', 'F1')}, ppm)", fontsize=10, fontweight="bold")
    mode_note = "Blue=Pos / Red=Neg" if phase_sensitive else "Magnitude"
    ax.set_title(f"{safe_stem} | {exp_label} ({meta.get('solvent','')}) | {mode_note} | thr={threshold_scale:.2f}x", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(png_path, dpi=180)
    plt.close(fig)

    return {
        "png_path": str(png_path), "engine": meta.get("engine", meta.get("read_mode")),
        "exp": exp_label, "axes": f"F2:{meta.get('f2_nucleus')}, F1:{meta.get('f1_nucleus')}",
        "sigma": round(noise_sigma, 3), "top_peaks": top_peaks,
    }


# =====================================================================
# PUBLIC API 3: raw_matrix_probe
# =====================================================================
def parse_targets_spec(spec: str, default_f2_win: float, default_f1_win: float) -> list[dict[str, Any]]:
    items = [tok.strip() for tok in re.split(r"[;,]+", spec) if tok.strip()]
    targets: list[dict[str, Any]] = []
    for item in items:
        label, coord = (item.split("=", 1) if "=" in item else (None, item))
        label = label.strip() if label else None
        parts = [p.strip() for p in re.split(r"[:/]", coord.strip()) if p.strip()]
        if len(parts) != 2:
            raise ValueError(f"Invalid target '{item}'; expected 'f2:f1' or 'label=f2:f1'")
        t: dict[str, Any] = {
            "f2_ppm": float(parts[0]), "f1_ppm": float(parts[1]),
            "f2_window": float(default_f2_win), "f1_window": float(default_f1_win),
        }
        if label:
            t["label"] = label
        targets.append(t)
    return targets


def raw_matrix_probe(
    source_path: str | Path,
    targets: list[dict[str, Any]] | None = None,
    f2_ppm: float | None = None, f1_ppm: float | None = None,
    h_ppm: float | None = None, c_ppm: float | None = None,
    f2_window: float = 0.12, f1_window: float = 1.5,
    spectrum_type: str | None = None, page: int | None = None, expno: str | None = None,
    mnova_exe: str | None = None,
) -> dict[str, Any]:
    src = Path(source_path).resolve()
    kind = detect_source_kind(src)

    if not targets:
        is_hetero = bool(spectrum_type and re.search(r"HSQC|HMBC|HMQC", spectrum_type, re.I))
        t_f1 = f1_ppm if f1_ppm is not None else (c_ppm if (is_hetero and c_ppm is not None) else h_ppm)
        t_f2 = f2_ppm if f2_ppm is not None else (h_ppm if h_ppm is not None else c_ppm)
        if t_f1 is None or t_f2 is None:
            raise ValueError("Provide --targets 'f2:f1,...' or (--f2-ppm & --f1-ppm) / (--h-ppm & --c-ppm).")
        targets = [{"f2_ppm": float(t_f2), "f1_ppm": float(t_f1), "f2_window": float(f2_window), "f1_window": float(f1_window)}]

    if kind == "mnova":
        tmp_json = temp_work_dir() / f"probe_{uuid.uuid4().hex[:10]}.json"
        try:
            invoke_mnova_bridge(
                {
                    "action": "probe2d_batch", "source_path": str(src), "page_number": page,
                    "spectrum_type": spectrum_type, "targets": targets, "output_json": str(tmp_json),
                },
                mnova_exe=mnova_exe,
            )
            return json.loads(tmp_json.read_text(encoding="utf-8-sig"))
        finally:
            _cleanup(tmp_json)

    exp_dir = _select_bruker_exp(src, dim=2, expno=expno, spectrum_type=spectrum_type)
    full_mat, full_f1, full_f2, meta = bruker_engine.read_bruker_2d(exp_dir)
    global_sigma = _robust_noise_sigma(full_mat)
    probes: list[dict[str, Any]] = []

    for tgt in targets:
        f2c, f1c = float(tgt["f2_ppm"]), float(tgt["f1_ppm"])
        f2w, f1w = float(tgt["f2_window"]), float(tgt["f1_window"])
        m1 = (full_f1 >= f1c - f1w) & (full_f1 <= f1c + f1w)
        m2 = (full_f2 >= f2c - f2w) & (full_f2 <= f2c + f2w)
        box = full_mat[np.ix_(m1, m2)]
        b_f1, b_f2 = full_f1[m1], full_f2[m2]
        if box.size == 0:
            row = {"target": [f2c, f1c], "error": "out_of_bounds"}
            if tgt.get("label"):
                row["label"] = tgt["label"]
            probes.append(row)
            continue
        max_idx = np.unravel_index(int(np.argmax(box)), box.shape)
        min_idx = np.unravel_index(int(np.argmin(box)), box.shape)
        max_val, min_val = float(box[max_idx]), float(box[min_idx])
        dom_f2 = float(b_f2[min_idx[1]] if abs(min_val) > abs(max_val) else b_f2[max_idx[1]])
        col_idx = int(np.argmin(np.abs(full_f2 - dom_f2)))
        s1 = (full_f1 >= f1c - 4.0 * f1w) & (full_f1 <= f1c + 4.0 * f1w)
        col_sigma = _robust_noise_sigma(full_mat[s1, col_idx])
        t1_ratio = col_sigma / global_sigma if global_sigma > 0 else 1.0
        row = {
            "target": [round(f2c, 4), round(f1c, 3)],
            "pos_snr": round(max_val / global_sigma, 1),
            "pos_snr_t1": round(max_val / col_sigma, 1),
            "pos_at": [round(float(b_f2[max_idx[1]]), 4), round(float(b_f1[max_idx[0]]), 2)],
            "neg_snr": round(min_val / global_sigma, 1),
            "neg_snr_t1": round(min_val / col_sigma, 1),
            "neg_at": [round(float(b_f2[min_idx[1]]), 4), round(float(b_f1[min_idx[0]]), 2)],
            "t1_ratio": round(t1_ratio, 2),
            "t1_warn": bool(t1_ratio > 2.5),
        }
        if tgt.get("label"):
            row["label"] = tgt["label"]
        probes.append(row)

    return {
        "schema": "antigravity-nmr-probe-batch/1.2",
        "engine": meta.get("read_mode"), "source": src.name,
        "exp": meta.get("experiment_type"),
        "axes": f"F2:{meta.get('f2_nucleus')}, F1:{meta.get('f1_nucleus')}",
        "global_sigma": round(global_sigma, 4), "count": len(probes), "probes": probes,
    }


# =====================================================================
# PUBLIC API 4: predict_structure
# =====================================================================
def predict_structure(
    smiles: str | None = None, mol_path: str | Path | None = None,
    nuclei: tuple[str, ...] = ("13C", "1H"), mnova_exe: str | None = None,
) -> dict[str, Any]:
    scratch = temp_work_dir()
    uid = uuid.uuid4().hex[:10]
    tmp_mol: Path | None = None
    tmp_json = scratch / f"pred_{uid}.json"
    actual_mol: Path | None = Path(mol_path).resolve() if mol_path else None

    if actual_mol is None:
        if not smiles:
            raise ValueError("Provide --smiles or --mol-path.")
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid SMILES: {smiles}")
            AllChem.Compute2DCoords(mol)
            tmp_mol = scratch / f"cand_{uid}.mol"
            tmp_mol.write_text(Chem.MolToMolBlock(mol), encoding="utf-8")
            actual_mol = tmp_mol
        except ImportError:
            log_err("RDKit unavailable; falling back to Mnova importSMILES")

    payload: dict[str, Any] = {"action": "predict", "nuclei": list(nuclei), "output_json": str(tmp_json)}
    if actual_mol is not None:
        payload["mol_path"] = str(actual_mol)
    else:
        payload["smiles"] = smiles

    try:
        invoke_mnova_bridge(payload, mnova_exe=mnova_exe)
        return json.loads(tmp_json.read_text(encoding="utf-8-sig"))
    finally:
        _cleanup(tmp_mol, tmp_json)


# =====================================================================
# PUBLIC API 5: analyze_1d_si (v1.0.0) — Spec-Guided / Auto SI 1D Engine
# =====================================================================
def _infer_proton_label(pos: str, subpos: str, ctype: str | None) -> str:
    p = pos.strip()
    sp = subpos.strip()
    pu = p.upper()
    if any(tok in pu for tok in ("OH", "NH", "OCH3", "NCH3", "OME", "NME", "CHO", "COOH")):
        return f"{p}{sp}" if sp else p
    if (ctype or "").upper() == "CH3":
        return f"H3-{p}{sp}"
    return f"H-{p}{sp}"


def _parse_mult_physics(rest: str, js: list[float], freq_h_mhz: float) -> tuple[str, str, float]:
    """Infer physical multiplet kind ('s', 'br_s', 'j_mult', 'm'), pattern letters, and exact first-order total J span (ppm)."""
    rest_l = rest.lower()
    is_broad = bool(re.search(r"\bbr\.?\b", rest_l))
    # Strip parenthetical J-value clauses & noise words to read multiplicity token cleanly
    no_paren = re.sub(r"\([^)]*\)", " ", rest_l)
    no_paren = re.sub(r"\b(?:br\.?|app\.?|apparent|overlapped|overlap|ovlp\.?|h|\d+h)\b", " ", no_paren)
    no_paren = re.sub(r"[,;:/\-]+", " ", no_paren).strip()
    m_tok = re.search(r"\b(sept|sext|quint|pent|[dtq]{1,4}|s|m|p)\b", no_paren)
    tok = m_tok.group(1) if m_tok else ""

    if js:
        # Compute exact first-order outer-to-outer splitting sum:
        # d=1*J, t=2*J, q=3*J, quint/p=4*J, sext=5*J, sept=6*J
        factors: list[int] = []
        if tok in {"quint", "pent", "p"}:
            factors = [4]
        elif tok == "sext":
            factors = [5]
        elif tok == "sept":
            factors = [6]
        elif tok and all(ch in "dtq" for ch in tok):
            fmap = {"d": 1, "t": 2, "q": 3}
            factors = [fmap[ch] for ch in tok]

        if factors and len(factors) == len(js):
            total_j_hz = sum(f * j for f, j in zip(factors, js))
        elif factors and len(js) == 1:
            total_j_hz = sum(factors) * js[0]
        else:
            total_j_hz = sum(js)
        total_j_ppm = total_j_hz / max(freq_h_mhz, 200.0)
        return ("j_mult", tok or ("d" if len(js) == 1 else "m"), round(total_j_ppm, 5))

    if tok == "s" or (is_broad and tok in {"", "s"}):
        return ("br_s" if is_broad else "s", "br s" if is_broad else "s", 0.0)
    return ("m", tok or "m", 0.0)


def _parse_single_dh_segment(seg: str, freq_h_mhz: float) -> dict[str, Any] | None:
    s = seg.strip()
    if not s or s.lower() in {"-", "—", "–", "nd", "n.d.", "none", "n/a"}:
        return None
    # Match either range "2.33-2.26" / "2.33–2.26" or single shift "3.42"
    m_rng = re.search(r"(-?\d+(?:\.\d+)?)\s*[–—\-]\s*(-?\d+(?:\.\d+)?)", s)
    has_explicit_range = False
    if m_rng:
        a, b = float(m_rng.group(1)), float(m_rng.group(2))
        center = 0.5 * (a + b)
        base_half = 0.5 * abs(a - b) + 0.008
        has_explicit_range = True
        rest = s[m_rng.end():]
    else:
        m_one = re.search(r"(-?\d+(?:\.\d+)?)", s)
        if not m_one:
            return None
        center = float(m_one.group(1))
        base_half = None
        rest = s[m_one.end():]

    rest_l = rest.lower()
    overlapped = ("overlap" in rest_l) or ("overlapp" in rest_l)
    explicit_h = None
    m_eh = re.search(r"\b(\d+)\s*H\b", rest)
    if m_eh:
        explicit_h = int(m_eh.group(1))

    # Extract J values inside parentheses (e.g. "(10.5, 8.9, 3.1)" or "(dd, J = 13.3, 8.9 Hz)")
    # Strip explicit proton counts like "(2H)" first so "2H" is NEVER misparsed as J = 2.0 Hz!
    js: list[float] = []
    for paren in re.findall(r"\(([^)]*)\)", rest):
        paren_clean = re.sub(r"\b\d+\s*H\b", " ", paren, flags=re.I)
        for tok in re.findall(r"\d+(?:\.\d+)?", paren_clean):
            val = float(tok)
            if 0.4 <= val <= 32.0:
                js.append(val)

    mult_kind, mult_letters, total_j_ppm = _parse_mult_physics(rest, js, freq_h_mhz)

    if base_half is None:
        if mult_kind == "j_mult" and total_j_ppm > 0:
            half_span = max(0.009, 0.5 * total_j_ppm + 0.0045)
        elif mult_kind == "br_s":
            half_span = 0.022
        elif mult_kind == "s":
            half_span = 0.008
        else:
            half_span = 0.015
    else:
        half_span = max(0.010, base_half)

    return {
        "center_ppm": round(center, 4),
        "half_span_ppm": round(min(half_span, 0.12), 4),
        "mult_kind": mult_kind,
        "mult_letters": mult_letters,
        "total_j_ppm": total_j_ppm,
        "has_explicit_range": has_explicit_range,
        "explicit_h": explicit_h,
        "overlapped_hint": overlapped,
        "js": js,
        "raw_seg": s,
    }


def _parse_spec_for_1d(spec_path: str | Path, compound_id: str | None = None) -> dict[str, Any]:
    """Parse single-compound (*_spec.json) or multi-compound (series_spec.json) for SI 1D guidance."""
    sp = Path(spec_path).resolve()
    raw = json.loads(sp.read_text(encoding="utf-8-sig"))

    # Support both schema_v1.json and series_schema_v1.json
    if "compounds" in raw and isinstance(raw["compounds"], list):
        comps = raw["compounds"]
        if not comps:
            raise ValueError(f"Empty compounds list in series spec: {sp}")
        chosen = None
        if compound_id:
            for c in comps:
                if str(c.get("compound_id", "")).strip() == str(compound_id).strip():
                    chosen = c
                    break
            if chosen is None:
                raise ValueError(f"compound_id '{compound_id}' not found in {sp}")
        else:
            chosen = comps[0]
        comp_id = str(chosen.get("compound_id", sp.stem))
        formula_str = str(chosen.get("formula") or raw.get("formula") or "")
        solvent = str(chosen.get("solvent") or raw.get("solvent") or "CDCl3")
        freq_h = float(chosen.get("freq_h_mhz") or 600)
        freq_c = float(chosen.get("freq_c_mhz") or 150)
        rows = chosen.get("rows") or []
        footnotes = dict(raw.get("footnotes_1h") or {})
        footnotes.update(raw.get("footnotes_13c") or {})
        footnotes.update(chosen.get("footnotes") or {})
        nmr_src = chosen.get("nmr_source_path") or raw.get("nmr_source_path")
        int_overrides = chosen.get("integral_overrides_1h") or raw.get("integral_overrides_1h") or None
    else:
        comp_id = str(raw.get("compound_id") or sp.stem)
        formula_str = str(raw.get("formula") or "")
        solvent = str(raw.get("solvent") or "CDCl3")
        freq_h = float(raw.get("freq_h_mhz") or 600)
        freq_c = float(raw.get("freq_c_mhz") or 150)
        rows = raw.get("rows") or []
        footnotes = raw.get("footnotes") or {}
        nmr_src = raw.get("nmr_source_path")
        int_overrides = raw.get("integral_overrides_1h") or None
    has_hetero_spin = bool(re.search(r"(?:^|[^A-Za-z])(?:F|P)(?:\d|$|[^a-z])", formula_str))

    # Pre-pass: inherit parent ctype for split CH2 a/b rows & count rows per pos
    pos_ctype: dict[str, str] = {}
    pos_h_row_count: dict[str, int] = {}
    for r in rows:
        pos = str(r.get("pos", "")).strip()
        ct = r.get("ctype")
        if pos and ct:
            pos_ctype[pos] = str(ct).strip().upper()
        dh = str(r.get("dH") or "").strip()
        if pos and dh and dh.lower() not in {"-", "—", "–", "nd", "none"}:
            pos_h_row_count[pos] = pos_h_row_count.get(pos, 0) + 1

    protons: list[dict[str, Any]] = []
    carbons_raw: list[dict[str, Any]] = []
    seen_carbon_keys: set[tuple[str, float]] = set()
    spec_1h_items: list[tuple[float, str, int]] = []

    for r in rows:
        pos = str(r.get("pos", "")).strip()
        subpos = str(r.get("subpos") or "").strip()
        ct_raw = r.get("ctype")
        ctype = str(ct_raw).strip().upper() if ct_raw else pos_ctype.get(pos, "")
        dh_raw_cell = str(r.get("dH") or "").strip()
        dh_norm = "" if dh_raw_cell.lower() in {"", "-", "—", "–", "nd", "none"} else re.sub(r"\s+", " ", dh_raw_cell).lower()
        dc = r.get("dC")
        if dc is not None:
            try:
                dc_val = float(dc)
                pos_base = re.sub(r"[abAB]$", "", pos) if not subpos else pos
                ckey = (pos_base, round(dc_val, 2))
                if ckey not in seen_carbon_keys:
                    seen_carbon_keys.add(ckey)
                    is_sym_pos = bool(re.search(r"[/,]", pos_base))
                    # Detect 13C-19F / 13C-31P spin-1/2 doublet splitting from row fields or c_footnote
                    j_split_hz = 0.0
                    allow_dbl = False
                    for jk in ("j_cf_hz", "j_cp_hz", "j_split_hz"):
                        if r.get(jk) is not None:
                            try:
                                j_split_hz = max(j_split_hz, float(r[jk]))
                            except (TypeError, ValueError):
                                pass
                    cf = str(r.get("c_footnote") or "").strip()
                    cf_text = str(footnotes.get(cf, "")) if cf else ""
                    if cf_text:
                        m_jcf = re.search(
                            r"(?:[1-4]?J[_\s]*(?:C-?F|F-?C|C-?P|P-?C)|[1-4]?J)\s*[=≈~]\s*(\d+(?:\.\d+)?)\s*Hz",
                            cf_text,
                            re.I,
                        )
                        if m_jcf:
                            j_split_hz = max(j_split_hz, float(m_jcf.group(1)))
                        if re.search(r"doublet|19F|31P|J_?CF|J_?CP", cf_text, re.I):
                            allow_dbl = True
                    if has_hetero_spin and j_split_hz <= 0:
                        allow_dbl = True
                    c_entry: dict[str, Any] = {
                        "pos": pos_base,
                        "dC": dc_val,
                        "ctype": ctype or "C",
                        "dh_norm": dh_norm,
                        "equiv_carbons": 2 if is_sym_pos else 1,
                    }
                    if j_split_hz > 0:
                        c_entry["j_split_hz"] = round(j_split_hz, 2)
                        c_entry["split_ppm"] = round(j_split_hz / max(freq_c, 50.0), 4)
                    if allow_dbl:
                        c_entry["allow_doublet"] = True
                    carbons_raw.append(c_entry)
            except (TypeError, ValueError):
                pass

        dh = str(r.get("dH") or "").strip()
        if not dh or dh.lower() in {"-", "—", "–", "nd", "none"}:
            continue

        # Check footnote for overlap hint
        hf = str(r.get("h_footnote") or "").strip()
        fn_overlap = False
        if hf and hf in footnotes and "overlap" in str(footnotes[hf]).lower():
            fn_overlap = True

        # Split multi-proton cell if delimited by ';' or newline
        segs = [x.strip() for x in re.split(r"[;\n]+", dh) if x.strip()]
        parsed_segs = [p for p in (_parse_single_dh_segment(sg, freq_h) for sg in segs) if p is not None]
        if not parsed_segs:
            continue

        pos_u = pos.upper()
        is_exch = bool(re.search(r"(?:^|[\d\-'])(?:OH|NH2?|COOH|SH)$", pos_u))
        is_sym_pair = bool(re.search(r"[/,]", pos)) and not is_exch

        for idx_s, ps in enumerate(parsed_segs):
            seg_sub = subpos if subpos else (chr(ord("a") + idx_s) if len(parsed_segs) > 1 else "")
            lbl = _infer_proton_label(pos, seg_sub, ctype)

            if ps["explicit_h"] is not None:
                exp_h = ps["explicit_h"]
            elif is_exch:
                if pos_u.endswith("NH2"):
                    # Split amide NH2 (e.g. "5.40, br s; 5.30, br s" or a/b rows) -> 1H each
                    exp_h = 1 if (subpos or pos_h_row_count.get(pos, 1) >= 2 or len(parsed_segs) >= 2) else 2
                else:
                    exp_h = 1
            elif ctype == "CH3" or any(k in pos_u for k in ("OCH3", "NCH3", "OME", "NME")):
                exp_h = 6 if is_sym_pair else 3
            elif ctype == "CH2":
                # 1H per row if split across a/b rows (via subpos, pos suffix like "18a", or multiple segments); else 2H
                pos_is_split_ab = bool(re.search(r"\d['′]?[ab]$", pos, re.I))
                if subpos or pos_is_split_ab or pos_h_row_count.get(pos, 1) >= 2 or len(parsed_segs) >= 2:
                    exp_h = 1
                else:
                    exp_h = 2
            elif ctype == "CH":
                exp_h = 2 if is_sym_pair else 1
            else:
                exp_h = 1

            protons.append({
                "label": lbl,
                "pos": pos,
                "ctype": ctype or ("EXCH" if is_exch else "CH"),
                "center_ppm": ps["center_ppm"],
                "half_span_ppm": ps["half_span_ppm"],
                "mult_kind": ps["mult_kind"],
                "mult_letters": ps["mult_letters"],
                "total_j_ppm": ps["total_j_ppm"],
                "has_explicit_range": ps["has_explicit_range"],
                "expected_h": exp_h,
                "exchangeable": is_exch,
                "overlapped_hint": ps["overlapped_hint"] or fn_overlap,
                "dH_raw": ps["raw_seg"],
            })

            raw_clean = re.sub(r"\s+", " ", ps["raw_seg"]).strip()
            spec_1h_items.append((ps["center_ppm"], raw_clean, exp_h))

    # Merge identical (center_ppm, raw_clean) entries (e.g. symmetric para-aryl H-5'/9' or exact overlap) in 1H text
    merged_1h: list[tuple[float, str, int]] = []
    for c_ppm, raw_clean, eh in sorted(spec_1h_items, key=lambda x: -x[0]):
        if merged_1h and abs(merged_1h[-1][0] - c_ppm) < 1e-4 and merged_1h[-1][1] == raw_clean:
            prev_c, prev_raw, prev_h = merged_1h[-1]
            merged_1h[-1] = (prev_c, prev_raw, prev_h + eh)
        else:
            merged_1h.append((c_ppm, raw_clean, eh))

    formatted_1h_tokens: list[str] = []
    for _, raw_clean, exp_h in merged_1h:
        # Format clean JMC/JNP 1H text token: "δ (mult, J = ... Hz, nH)"
        m_jnp = re.match(r"^([\-0-9.]+(?:\s*[–\-]\s*[\-0-9.]+)?)\s*,\s*(.+)$", raw_clean)
        if m_jnp:
            sh_part, tail = m_jnp.group(1).strip(), m_jnp.group(2).strip()
            m_tp = re.match(r"^([a-zA-Z\s]+?)\s*\(([^)]+)\)$", tail)
            if m_tp:
                mult_str, inner = m_tp.group(1).strip(), m_tp.group(2).strip()
                if re.search(r"^\d", inner):
                    desc = f"{mult_str}, J = {inner} Hz, {exp_h}H"
                else:
                    desc = f"{mult_str}, {inner}, {exp_h}H"
            else:
                desc = f"{tail}, {exp_h}H"
            token = f"{sh_part} ({desc})"
        else:
            if not re.search(r"\b\d+H\b", raw_clean):
                token = f"{raw_clean} ({exp_h}H)" if "(" not in raw_clean else raw_clean.rstrip(")") + f", {exp_h}H)"
            else:
                token = raw_clean
        formatted_1h_tokens.append(token)

    spec_1h_text = (
        f"¹H NMR ({int(round(freq_h))} MHz, {solvent}) δ "
        + ", ".join(formatted_1h_tokens)
        + "."
        if formatted_1h_tokens
        else ""
    )

    # Collapse chemically equivalent protonated carbons (e.g. para-phenyl C-5'/9' or C-6'/8' sharing
    # identical dC, ctype, and non-empty dH) into 1 experimental 13C target (equiv_carbons=2), while
    # preserving non-equivalent closely-spaced carbons (e.g. C-4 [C, 51.0] vs C-7 [CH, 51.0]) as 2 targets!
    carbons: list[dict[str, Any]] = []
    equiv_map: dict[tuple[float, str, str], int] = {}
    for c_item in carbons_raw:
        ct = c_item["ctype"]
        dh_n = c_item["dh_norm"]
        if ct in {"CH", "CH2", "CH3"} and dh_n:
            ekey = (round(c_item["dC"], 1), ct, dh_n)
            if ekey in equiv_map:
                idx_e = equiv_map[ekey]
                carbons[idx_e]["pos"] = f"{carbons[idx_e]['pos']}/{c_item['pos']}"
                carbons[idx_e]["equiv_carbons"] += c_item["equiv_carbons"]
                continue
            equiv_map[ekey] = len(carbons)
        c_out_item: dict[str, Any] = {
            "pos": c_item["pos"],
            "dC": c_item["dC"],
            "ctype": ct,
            "equiv_carbons": c_item["equiv_carbons"],
        }
        if c_item.get("j_split_hz"):
            c_out_item["j_split_hz"] = c_item["j_split_hz"]
            c_out_item["split_ppm"] = c_item["split_ppm"]
        if c_item.get("allow_doublet"):
            c_out_item["allow_doublet"] = True
        carbons.append(c_out_item)

    return {
        "spec_path": str(sp),
        "compound_id": comp_id,
        "solvent": solvent,
        "freq_h_mhz": int(round(freq_h)),
        "freq_c_mhz": int(round(freq_c)),
        "nmr_source_path": nmr_src,
        "protons": protons,
        "carbons": carbons,
        "integral_overrides_1h": int_overrides,
        "spec_1h_text": spec_1h_text,
    }


def _render_pdf_pages_to_png(
    pdf_path: Path,
    processed_pages: list[dict[str, Any]],
    png_prefix: Path,
    dpi: int = 300,
    pad: int = 14,
) -> list[str]:
    """Rasterize processed SI vector PDF pages (1D + 2D) to crisp high-DPI whitespace-trimmed PNGs."""
    import fitz
    from PIL import Image, ImageChops

    out_pngs: list[str] = []
    doc = fitz.open(str(pdf_path))
    try:
        for pinfo in processed_pages:
            p_idx = int(pinfo["idx"])
            p_num = int(pinfo["page"])
            nuc = str(pinfo.get("nuc", "1D"))
            if p_idx < 0 or p_idx >= len(doc):
                continue
            page = doc[p_idx]
            pix = page.get_pixmap(dpi=dpi, alpha=False)
            im = Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
            bg = Image.new("RGB", im.size, (255, 255, 255))
            bbox = ImageChops.difference(im, bg).getbbox()
            if bbox:
                l, t, r, b = bbox
                im = im.crop((max(0, l - pad), max(0, t - pad), min(im.width, r + pad), min(im.height, b + pad)))
            out_path = Path(f"{png_prefix}_p{p_num}_{nuc}.png")
            im.save(str(out_path), dpi=(dpi, dpi))
            out_pngs.append(str(out_path))
    finally:
        doc.close()
    return out_pngs


def _format_mnova_multiplets_1h_line(sp: dict[str, Any]) -> str:
    mhz = sp.get("mhz") or 600
    solv = sp.get("solv") or "solvent"
    mults = sp.get("saved_multiplets") or []
    parts: list[str] = []
    if mults:
        for m in sorted(mults, key=lambda x: -(x.get("delta") or 0)):
            d = m.get("delta")
            if d is None:
                continue
            cat = str(m.get("category") or "m")
            rmin, rmax = m.get("range_min"), m.get("range_max")
            if cat == "m" and rmin is not None and rmax is not None and abs(rmax - rmin) > 0.03:
                sh = f"{max(rmin, rmax):.2f}–{min(rmin, rmax):.2f}"
            else:
                sh = f"{d:.2f}"
            js = [f"{float(j):.1f}" for j in sorted((m.get("j_hz") or []), reverse=True) if j is not None]
            nh = int(round(m["nH"])) if m.get("nH") else 0
            detail = cat
            if js:
                detail += f", J = {', '.join(js)} Hz"
            if nh > 0:
                detail += f", {nh}H"
            parts.append(f"{sh} ({detail})")
    elif sp.get("integrals_hi_lo_H"):
        for hi, lo, hval in sp["integrals_hi_lo_H"]:
            nh = max(1, int(round(float(hval))))
            sh = f"{hi:.2f}–{lo:.2f}" if abs(hi - lo) >= 0.04 else f"{0.5 * (hi + lo):.2f}"
            parts.append(f"{sh} (m, {nh}H)")
    elif sp.get("compound_peaks_ppm"):
        parts = [f"{float(p):.2f}" for p in sp["compound_peaks_ppm"]]
    if not parts:
        return ""
    return f"¹H NMR ({mhz} MHz, {solv}) δ {', '.join(parts)}."


def _match_13c_against_spec(obs_peaks: list[float], spec_carbons: list[dict[str, Any]], tol: float = 0.45) -> dict[str, Any]:
    obs_rem = list(obs_peaks)
    matched: list[dict[str, Any]] = []
    missing: list[dict[str, Any]] = []
    total_c_atoms = sum(int(sc.get("equiv_carbons", 1)) for sc in spec_carbons)
    matched_c_atoms = 0
    for sc in sorted(spec_carbons, key=lambda x: -x["dC"]):
        split_ppm = float(sc.get("split_ppm") or 0.0)
        eq_c = int(sc.get("equiv_carbons", 1))
        if split_ppm >= 0.06:
            # Match resolved C-F / C-P doublet arms (dC + half, dC - half)
            half_sp = 0.5 * split_ppm
            arm_hits: list[float] = []
            for target_arm in (sc["dC"] + half_sp, sc["dC"] - half_sp):
                bi, bd = -1, 1e9
                for i, op in enumerate(obs_rem):
                    d_arm = abs(op - target_arm)
                    if d_arm < bd:
                        bd, bi = d_arm, i
                if bi >= 0 and bd <= max(0.30, tol * 0.75):
                    arm_hits.append(obs_rem.pop(bi))
            if arm_hits:
                matched_c_atoms += eq_c
                obs_center = round(sum(arm_hits) / len(arm_hits), 2)
                matched.append({
                    "pos": sc["pos"],
                    "spec": sc["dC"],
                    "obs": arm_hits if len(arm_hits) == 2 else arm_hits[0],
                    "diff": round(obs_center - sc["dC"], 2),
                    "equiv_carbons": eq_c,
                })
                continue
        best_i, best_d = -1, 1e9
        for i, op in enumerate(obs_rem):
            diff = abs(op - sc["dC"])
            if diff < best_d:
                best_d, best_i = diff, i
        if best_i >= 0 and best_d <= tol:
            op = obs_rem.pop(best_i)
            matched_c_atoms += eq_c
            matched.append({"pos": sc["pos"], "spec": sc["dC"], "obs": op, "diff": round(op - sc["dC"], 2), "equiv_carbons": eq_c})
        else:
            missing.append({"pos": sc["pos"], "spec": sc["dC"], "ctype": sc["ctype"], "equiv_carbons": eq_c})
    return {
        "expected_signals": len(spec_carbons),
        "matched_signals": len(matched),
        "expected_carbons": total_c_atoms,
        "matched_carbons": matched_c_atoms,
        "missing": missing,
        "extra_obs_ppm": [round(x, 1) for x in obs_rem],
    }


def _build_1d_nmr_txt(res: dict[str, Any], spec_info: dict[str, Any] | None, header_label: str) -> str:
    """Export clean, paste-ready 1D 1H and 13C NMR characterization text only."""
    lines: list[str] = [header_label]

    for sp in res.get("spectra", []):
        nuc = sp.get("nuc")
        exp_u = str(sp.get("exp") or "").upper()
        if "DEPT" in exp_u:
            continue
        mhz = sp.get("mhz") or (150 if nuc == "13C" else 600)
        solv = sp.get("solv") or (spec_info["solvent"] if spec_info else "solvent")
        if nuc == "1H":
            if spec_info and spec_info.get("spec_1h_text"):
                lines.append(spec_info["spec_1h_text"])
            else:
                h_line = _format_mnova_multiplets_1h_line(sp)
                if h_line:
                    lines.append(h_line)
        elif nuc == "13C":
            pks = sp.get("compound_peaks_ppm") or []
            if pks:
                c_str = ", ".join(f"{float(v):.1f}" for v in pks)
                lines.append(f"¹³C NMR ({mhz} MHz, {solv}) δ {c_str}.")
            if spec_info and spec_info.get("carbons") and pks:
                sp["carbon_spec_audit"] = _match_13c_against_spec([float(v) for v in pks], spec_info["carbons"])

    return "\n".join(lines).rstrip() + "\n"


def analyze_1d_si(
    source_path: str | Path | None = None,
    out_dir: str | Path | None = None,
    spec_path: str | Path | None = None,
    compound_id: str | None = None,
    save_mnova: bool = True,
    export_pdf: bool = False,
    export_png: bool = False,
    export_txt: bool = True,
    dpi: int = 300,
    force_reanalyze: bool = False,
    auto_ref: bool | None = None,
    auto_baseline: bool | None = None,
    ref_ppm: float | None = None,
    ref_h: float | None = None,
    total_h: float | None = None,
    min_rel_peak: float = 0.015,
    min_integral_h: float = 0.25,
    drop_impurities: bool = True,
    include_dept: bool = False,
    include_2d: bool = True,
    keep_duplicates: bool = False,
    file_tag: str = "SI1D",
    hide_title: bool = True,
    hide_1d_yaxis: bool = True,
    range_1h: tuple[float, float] | None = None,
    range_13c: tuple[float, float] | None = None,
    mnova_exe: str | None = None,
) -> dict[str, Any]:
    """Run Mnova 14 publication-clean 1D 1H/13C peak picking + spec-guided 1H integration + clean SI 2D export.

    NEVER overwrites source .mnova. Outputs go strictly to new versioned files in out_dir.
    """
    spec_info = _parse_spec_for_1d(spec_path, compound_id=compound_id) if spec_path else None
    if source_path is None or str(source_path).strip().lower() in {"", "auto"}:
        if spec_info and spec_info.get("nmr_source_path"):
            source_path = spec_info["nmr_source_path"]
        else:
            raise ValueError("Provide a source .mnova/Bruker path or a --spec JSON containing 'nmr_source_path'.")

    src = Path(source_path).resolve()
    kind = detect_source_kind(src)
    base_name = spec_info["compound_id"] if spec_info else src.stem
    safe_stem = re.sub(r'[\\/:*?"<>|]', "_", base_name) or "NMR"

    if kind == "mnova":
        input_paths = [str(src)]
        is_mnova = True
    elif kind == "bruker_file":
        input_paths = [str(src)]
        is_mnova = False
    else:
        summ = bruker_engine.summarize_bruker_dir(src)
        h_fids, c_fids, dept_fids = [], [], []
        for sp in summ.get("spectra_1d", []):
            ep = Path(sp["exp_path"])
            fid_f = ep / "fid"
            if not fid_f.is_file():
                continue
            et = sp.get("experiment_type", "")
            if et == "1D-1H":
                h_fids.append(str(fid_f))
            elif et == "1D-13C":
                c_fids.append(str(fid_f))
            elif "DEPT" in et and include_dept:
                dept_fids.append(str(fid_f))
        twod_paths: list[str] = []
        if include_2d:
            # Standard publication SI order: HSQC -> COSY -> HMBC -> NOESY -> ROESY -> TOCSY -> other
            _order_2d = {"HSQC": 0, "HMQC": 0, "COSY": 1, "HMBC": 2, "NOESY": 3, "ROESY": 4, "TOCSY": 5}
            cand_2d: list[tuple[int, str, str]] = []
            for sp2 in summ.get("spectra_2d", []):
                ep2 = Path(sp2["exp_path"])
                et2 = str(sp2.get("experiment_type", "")).upper()
                # For standard (non-NUS) 2D, open raw `ser` so Mnova performs clean FT + auto-phasing (avoids unphased Bruker 2rr);
                # for NUS 2D (`nuslist` present), prefer Bruker-reconstructed `pdata/1/2rr` if available, else `ser`.
                f_2rr = ep2 / "pdata" / "1" / "2rr"
                f_ser = ep2 / "ser"
                is_nus = (ep2 / "nuslist").is_file()
                if is_nus:
                    chosen = f_2rr if f_2rr.is_file() else (f_ser if f_ser.is_file() else None)
                else:
                    chosen = f_ser if f_ser.is_file() else (f_2rr if f_2rr.is_file() else None)
                if chosen is None:
                    continue
                rank = 99
                for k_name, k_rank in _order_2d.items():
                    if k_name in et2:
                        rank = k_rank
                        break
                cand_2d.append((rank, str(sp2.get("expno", "")), str(chosen)))
            cand_2d.sort(key=lambda x: (x[0], x[1]))
            twod_paths = [x[2] for x in cand_2d]
        input_paths = h_fids + c_fids + dept_fids + twod_paths
        if not input_paths:
            raise ValueError(f"No 1D/2D Bruker NMR files found in {src}")
        is_mnova = False

    write_any = save_mnova or export_pdf or export_png or (export_txt and out_dir is not None)
    out = Path(out_dir).resolve() if out_dir is not None else temp_work_dir()
    if write_any:
        out.mkdir(parents=True, exist_ok=True)

    # Pick a clean shared versioned stem (_SI1D_v1 or _NMR_v1, ...) so all outputs stay synced & never overwrite
    clean_tag = re.sub(r"[^A-Za-z0-9_-]+", "", (file_tag or "SI1D")).strip("_-") or "SI1D"
    txt_suffix = ".txt" if clean_tag.upper() == "NMR" else "_NMR.txt"
    ver = 1
    while True:
        ver_stem = f"{safe_stem}_{clean_tag}_v{ver}"
        cand_mnova = out / f"{ver_stem}.mnova"
        cand_pdf = out / f"{ver_stem}.pdf"
        cand_txt = out / f"{ver_stem}{txt_suffix}"
        existing_pngs = list(out.glob(f"{ver_stem}_p*.png"))
        conflict = (
            cand_mnova.exists()
            or cand_pdf.exists()
            or cand_txt.exists()
            or bool(existing_pngs)
            or (cand_mnova.resolve() == src)
        )
        if not conflict:
            break
        ver += 1

    # Check if PyMuPDF + Pillow are available for high-DPI vector-PDF -> PNG rendering
    has_fitz = False
    if export_png:
        try:
            import fitz  # noqa: F401
            from PIL import Image  # noqa: F401
            has_fitz = True
        except ImportError:
            has_fitz = False

    output_mnova = str(out / f"{ver_stem}.mnova") if save_mnova else None
    tmp_pdf: Path | None = None
    if export_pdf:
        output_pdf = str(out / f"{ver_stem}.pdf")
    elif export_png and has_fitz:
        tmp_pdf = temp_work_dir() / f"si1d_{uuid.uuid4().hex[:10]}.pdf"
        output_pdf = str(tmp_pdf)
    else:
        output_pdf = None

    # Only fall back to Mnova 96 dpi native PNG export if PyMuPDF is missing
    output_png_prefix_js = str(out / ver_stem) if (export_png and not has_fitz) else None
    tmp_json = temp_work_dir() / f"a1d_{uuid.uuid4().hex[:10]}.json"

    payload: dict[str, Any] = {
        "action": "analyze1d",
        "is_mnova": is_mnova,
        "input_paths": input_paths,
        "force_reanalyze": force_reanalyze,
        "auto_ref": auto_ref,
        "auto_baseline": auto_baseline,
        "ref_ppm": ref_ppm,
        "ref_h": ref_h,
        "total_h": total_h,
        "min_rel_peak": min_rel_peak,
        "min_integral_h": min_integral_h,
        "drop_artifacts": True,
        "drop_impurities": drop_impurities,
        "show_multiplets": False,
        "hide_title": hide_title,
        "hide_1d_yaxis": hide_1d_yaxis,
        "include_dept": include_dept,
        "include_2d": include_2d,
        "keep_duplicates": keep_duplicates,
        "range_1h": list(range_1h) if range_1h else None,
        "range_13c": list(range_13c) if range_13c else None,
        "spec_protons": spec_info["protons"] if spec_info else None,
        "spec_carbons": spec_info["carbons"] if (spec_info and spec_info.get("carbons")) else None,
        "spec_integral_overrides": spec_info.get("integral_overrides_1h") if spec_info else None,
        "output_mnova": output_mnova,
        "output_pdf": output_pdf,
        "output_png_prefix": output_png_prefix_js,
        "output_json": str(tmp_json),
    }

    try:
        invoke_mnova_bridge(payload, mnova_exe=mnova_exe)
        res = json.loads(tmp_json.read_text(encoding="utf-8-sig"))

        # High-DPI vector-PDF -> trimmed PNG rasterization for processed 1D pages
        if export_png and has_fitz and output_pdf and Path(output_pdf).is_file():
            pngs = _render_pdf_pages_to_png(
                Path(output_pdf),
                res.get("processed_pages") or [],
                out / ver_stem,
                dpi=dpi,
            )
            if pngs:
                res.setdefault("saved", {})["pngs"] = pngs
                res["png_dpi"] = dpi
            # Do not report temp PDF in saved when user did not ask for --pdf
            if tmp_pdf is not None and "pdf" in res.get("saved", {}):
                del res["saved"]["pdf"]

        # Export publication-style 1D characterization text (+ spec self-audit)
        if export_txt and (out_dir is not None or save_mnova or export_pdf or export_png):
            txt_content = _build_1d_nmr_txt(res, spec_info, header_label=base_name)
            txt_path = out / f"{ver_stem}{txt_suffix}"
            txt_path.write_text(txt_content, encoding="utf-8")
            res.setdefault("saved", {})["nmr_txt"] = str(txt_path)
        elif spec_info and spec_info.get("carbons"):
            # Even in dry-run JSON-only mode, attach 13C coverage audit
            for sp in res.get("spectra", []):
                if sp.get("nuc") == "13C" and sp.get("compound_peaks_ppm"):
                    sp["carbon_spec_audit"] = _match_13c_against_spec(
                        [float(v) for v in sp["compound_peaks_ppm"]], spec_info["carbons"]
                    )

        # Strip verbose raw saved_multiplets from JSON stdout to stay token-lean (already in _NMR.txt)
        for sp in res.get("spectra", []):
            sp.pop("saved_multiplets", None)
        res.pop("processed_pages", None)
        if spec_info:
            res["spec_used"] = Path(spec_info["spec_path"]).name
        return res
    finally:
        _cleanup(tmp_json, tmp_pdf)


def _parse_range(text_val: str | None) -> tuple[float, float] | None:
    if not text_val:
        return None
    parts = [float(x.strip()) for x in re.split(r"[,:;]", text_val) if x.strip()]
    if len(parts) != 2:
        raise argparse.ArgumentTypeError(f"Range must have two numbers like '6.5,7.5', got: {text_val}")
    return (parts[0], parts[1])


def build_cli() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=f"Antigravity dual-engine local NMR bridge (v{BRIDGE_VERSION})")
    p.add_argument("--mnova-exe", default=None)
    p.add_argument("--pretty", action="store_true")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_sum = sub.add_parser("summary", help="Compact summary from .mnova or Bruker folder (0 files written)")
    p_sum.add_argument("source")
    p_sum.add_argument("--out-dir", default=None)
    p_sum.add_argument("--full", action="store_true")
    p_sum.add_argument("--save-json", action="store_true")

    p_zoom = sub.add_parser("zoom", help="Render zoomed 1D/2D PNG (writes ONLY the PNG)")
    p_zoom.add_argument("source")
    p_zoom.add_argument("--out-dir", default=None)
    p_zoom.add_argument("--type", dest="spectrum_type", default=None)
    p_zoom.add_argument("--page", type=int, default=None)
    p_zoom.add_argument("--expno", default=None)
    p_zoom.add_argument("--dim", type=int, default=2, choices=[1, 2])
    p_zoom.add_argument("--f1-range", type=_parse_range, default=None)
    p_zoom.add_argument("--f2-range", type=_parse_range, default=None)
    p_zoom.add_argument("--h-range", type=_parse_range, default=None)
    p_zoom.add_argument("--c-range", type=_parse_range, default=None)
    p_zoom.add_argument("--threshold-scale", type=float, default=1.0)
    p_zoom.add_argument("--phase-sensitive", choices=["auto", "true", "false"], default="auto")
    p_zoom.add_argument("--annotate-top", type=int, default=8)

    p_probe = sub.add_parser("probe", help="Single-launch batch multi-point 2D signed SNR & t1 probe (0 files)")
    p_probe.add_argument("source")
    p_probe.add_argument("--type", dest="spectrum_type", default=None)
    p_probe.add_argument("--page", type=int, default=None)
    p_probe.add_argument("--expno", default=None)
    p_probe.add_argument("--targets", default=None)
    p_probe.add_argument("--f1-ppm", type=float, default=None)
    p_probe.add_argument("--f2-ppm", type=float, default=None)
    p_probe.add_argument("--h-ppm", type=float, default=None)
    p_probe.add_argument("--c-ppm", type=float, default=None)
    p_probe.add_argument("--f1-window", type=float, default=1.5)
    p_probe.add_argument("--f2-window", type=float, default=0.12)

    p_doc = sub.add_parser("doctor", help="Check Python, Bruker engine packages, uv, and MestReNova auto-discovery")
    p_doc.add_argument("--pretty", action="store_true", default=argparse.SUPPRESS)

    p_pred = sub.add_parser("predict", help="Headless Mnova NMRPredictor shift screening (0 files)")
    p_pred.add_argument("--smiles", default=None)
    p_pred.add_argument("--mol-path", default=None)
    p_pred.add_argument("--nuclei", default="13C,1H")

    p_a1d = sub.add_parser("analyze-1d", help="SI-ready Mnova 1D 1H/13C peak picking + spec-guided/auto 1H integration + NMR.txt + 300 dpi PNG")
    p_a1d.add_argument("source", nargs="?", default=None, help=".mnova file, Bruker sample dir, single fid, or omit/'auto' when --spec provides nmr_source_path")
    p_a1d.add_argument("--spec", default=None, help="Elucidated <id>_spec.json or series_spec.json to guide 1H integration (valley-split CH3/CH2/CH) & 13C audit")
    p_a1d.add_argument("--compound-id", default=None, help="Compound ID inside a multi-compound series_spec.json")
    p_a1d.add_argument("--out-dir", default=None, help="Output directory for new _SI1D_v<N>.mnova / _NMR.txt / PDF / PNG")
    p_a1d.add_argument("--no-save-mnova", action="store_true", help="Do not save .mnova copy")
    p_a1d.add_argument("--no-txt", action="store_true", help="Do not export _NMR.txt 1D characterization text")
    p_a1d.add_argument("--pdf", action="store_true", help="Also keep SI multi-page vector PDF")
    p_a1d.add_argument("--png", action="store_true", help="Also export high-DPI whitespace-trimmed 1D PNG preview(s)")
    p_a1d.add_argument("--dpi", type=int, default=300, help="PNG rendering DPI from vector PDF (default: 300)")
    p_a1d.add_argument("--force", action="store_true", help="Re-run peak picking/integration on new copy even if peaks/integrals already exist")
    p_a1d.add_argument("--auto-ref", choices=["auto", "true", "false"], default="auto")
    p_a1d.add_argument("--auto-baseline", choices=["auto", "true", "false"], default="auto")
    p_a1d.add_argument("--ref-ppm", type=float, default=None, help="1H anchor peak ppm for integral normalization (e.g. 5.99)")
    p_a1d.add_argument("--ref-h", type=float, default=None, help="Exact proton count at --ref-ppm (e.g. 1)")
    p_a1d.add_argument("--total-h", type=float, default=None, help="Total non-exchangeable compound H count for blind auto-normalization")
    p_a1d.add_argument("--min-rel-peak", type=float, default=0.015, help="Drop tiny compound noise peaks below fraction of max peak (default 0.015)")
    p_a1d.add_argument("--min-integral-h", type=float, default=0.25, help="Drop sub-threshold noise integrals below H count in blind mode (default 0.25)")
    p_a1d.add_argument("--keep-impurities", action="store_true", help="Keep Mnova-classified Impurity/CS_Ref grey peak ticks (hidden by default for clean SI)")
    p_a1d.add_argument("--include-dept", action="store_true", help="Include DEPT spectra when importing from Bruker dir")
    p_a1d.add_argument("--no-2d", action="store_true", help="Skip 2D SI styling/inclusion & 2D PNG export (1D only)")
    p_a1d.add_argument("--keep-duplicates", action="store_true", help="Keep duplicate same-nucleus 1D/2D pages instead of deduplicating")
    p_a1d.add_argument("--file-tag", default="SI1D", help="Filename tag before _v<N> (default 'SI1D'; use 'NMR' for run-all NMR/ bundle)")
    p_a1d.add_argument("--show-title", action="store_true", help="Keep top-left raw filename visible (hidden by default for SI)")
    p_a1d.add_argument("--show-yaxis", action="store_true", help="Keep 1D vertical Y-axis ticks visible (hidden by default for SI)")
    p_a1d.add_argument("--range-1h", type=_parse_range, default=None, help="1H display window 'low,high' ppm")
    p_a1d.add_argument("--range-13c", type=_parse_range, default=None, help="13C display window 'low,high' ppm")
    return p


def main() -> None:
    parser = build_cli()
    args = parser.parse_args()
    try:
        if args.cmd == "doctor":
            import importlib.metadata
            pkgs = {}
            for dist_name, mod_name in (
                ("numpy", "numpy"), ("scipy", "scipy"), ("matplotlib", "matplotlib"),
                ("pymupdf", "pymupdf"), ("pillow", "PIL"), ("rdkit", "rdkit"),
            ):
                try:
                    __import__(mod_name)
                    try:
                        pkgs[dist_name] = importlib.metadata.version(dist_name)
                    except Exception:
                        pkgs[dist_name] = "installed"
                except Exception as e:
                    pkgs[dist_name] = f"MISSING ({e})"
            mnova = find_mnova_exe(args.mnova_exe)
            res = {
                "status": "OK",
                "bridge_version": BRIDGE_VERSION,
                "os": f"{platform.system()} {platform.release()} ({platform.machine()})",
                "python": platform.python_version(),
                "uv": shutil.which("uv") or "not_found",
                "bruker_pure_python_ready": not any(str(v).startswith("MISSING") for v in pkgs.values()),
                "mnova_exe": str(mnova) if mnova else None,
                "mnova_mode": "mnova+bruker" if mnova else "bruker_only (set MNOVA_EXE or install MestReNova for .mnova/SI-1D)",
                "packages": pkgs,
            }
        elif args.cmd == "summary":
            res = extract_nmr_summary(args.source, out_dir=args.out_dir, compact=(not args.full), save_json=args.save_json, mnova_exe=args.mnova_exe)
        elif args.cmd == "zoom":
            ps = None if args.phase_sensitive == "auto" else (args.phase_sensitive == "true")
            res = render_region_zoom(
                args.source, out_dir=args.out_dir, spectrum_type=args.spectrum_type, page=args.page, expno=args.expno,
                f2_range_ppm=args.f2_range, f1_range_ppm=args.f1_range, h_range_ppm=args.h_range, c_range_ppm=args.c_range,
                threshold_scale=args.threshold_scale, phase_sensitive=ps, dim=args.dim, annotate_top_k=args.annotate_top, mnova_exe=args.mnova_exe,
            )
        elif args.cmd == "probe":
            tgts = parse_targets_spec(args.targets, args.f2_window, args.f1_window) if args.targets else None
            res = raw_matrix_probe(
                args.source, targets=tgts, f2_ppm=args.f2_ppm, f1_ppm=args.f1_ppm, h_ppm=args.h_ppm, c_ppm=args.c_ppm,
                f2_window=args.f2_window, f1_window=args.f1_window, spectrum_type=args.spectrum_type,
                page=args.page, expno=args.expno, mnova_exe=args.mnova_exe,
            )
        elif args.cmd == "predict":
            nucs = tuple(x.strip() for x in args.nuclei.split(",") if x.strip())
            res = predict_structure(smiles=args.smiles, mol_path=args.mol_path, nuclei=nucs, mnova_exe=args.mnova_exe)
        elif args.cmd == "analyze-1d":
            ar_flag = None if args.auto_ref == "auto" else (args.auto_ref == "true")
            ab_flag = None if args.auto_baseline == "auto" else (args.auto_baseline == "true")
            res = analyze_1d_si(
                args.source, out_dir=args.out_dir, spec_path=args.spec, compound_id=args.compound_id,
                save_mnova=(not args.no_save_mnova), export_pdf=args.pdf, export_png=args.png,
                export_txt=(not args.no_txt), dpi=args.dpi, force_reanalyze=args.force,
                auto_ref=ar_flag, auto_baseline=ab_flag, ref_ppm=args.ref_ppm, ref_h=args.ref_h,
                total_h=args.total_h, min_rel_peak=args.min_rel_peak, min_integral_h=args.min_integral_h,
                drop_impurities=(not args.keep_impurities), include_dept=args.include_dept,
                include_2d=(not args.no_2d), keep_duplicates=args.keep_duplicates, file_tag=args.file_tag,
                hide_title=(not args.show_title), hide_1d_yaxis=(not args.show_yaxis),
                range_1h=args.range_1h, range_13c=args.range_13c, mnova_exe=args.mnova_exe,
            )
        else:
            raise ValueError(f"Unknown command: {args.cmd}")

        text = json.dumps(res, ensure_ascii=False, indent=2) if args.pretty else json.dumps(res, ensure_ascii=False, separators=(",", ":"))
        sys.stdout.buffer.write((text + "\n").encode("utf-8"))
    except Exception as exc:
        err = {"status": "ERROR", "error": str(exc)}
        sys.stdout.buffer.write((json.dumps(err, ensure_ascii=False, separators=(",", ":")) + "\n").encode("utf-8"))
        sys.exit(1)


if __name__ == "__main__":
    main()
