"""Pure-Python read-only Bruker NMR engine (v1.1.0: 1D & 2D, pdata 1r/2rr + raw fid/ser/NUS-IST).

Zero modification to source Bruker directories. Reconstructed 2D caches are placed strictly
in the system temp directory (never inside project or source folders) and keyed by path +
file size + mtime for automatic invalidation.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np


def default_temp_cache_dir() -> Path:
    d = Path(tempfile.gettempdir()) / "antigravity_nmr_cache"
    d.mkdir(parents=True, exist_ok=True)
    return d


def log_err(msg: str) -> None:
    print(f"[bruker_engine] {msg}", file=sys.stderr)


def parse_jcamp(path: Path) -> dict[str, Any]:
    params: dict[str, Any] = {}
    if not path.is_file():
        return params
    lines = path.read_text(encoding="latin-1", errors="replace").splitlines()
    i, n = 0, len(lines)
    while i < n:
        line = lines[i]
        m = re.match(r"^##\$([A-Za-z0-9_]+)=\s*(.*)$", line)
        if not m:
            i += 1
            continue
        key, val = m.group(1), m.group(2).strip()
        if re.match(r"^\(\d+\.\.\d+\)$", val):
            arr_tokens: list[str] = []
            i += 1
            while i < n and not lines[i].startswith("##"):
                arr_tokens.extend(lines[i].strip().split())
                i += 1
            params[key] = arr_tokens
            continue
        if val.startswith("<") and val.endswith(">"):
            params[key] = val[1:-1].strip()
        else:
            try:
                params[key] = float(val) if ("." in val or "e" in val.lower()) else int(val)
            except ValueError:
                params[key] = val
        i += 1
    return params


def classify_experiment(acqus: dict[str, Any], acqu2s: dict[str, Any] | None) -> str:
    pulprog = str(acqus.get("PULPROG", "")).lower()
    exp = str(acqus.get("EXP", "")).lower()
    nuc1 = str(acqus.get("NUC1", "")).upper()
    blob = f"{pulprog} {exp}"
    if not acqu2s:
        if "dept" in blob:
            if "135" in blob:
                return "1D-DEPT-135"
            if "90" in blob:
                return "1D-DEPT-90"
            return "1D-DEPT"
        if "13C" in nuc1:
            return "1D-13C"
        if "1H" in nuc1:
            return "1D-1H"
        return f"1D-{nuc1 or 'UNKNOWN'}"
    if "hsqc" in blob:
        return "2D-HSQC"
    if "hmbc" in blob:
        return "2D-HMBC"
    if "noesy" in blob:
        return "2D-NOESY"
    if "roesy" in blob:
        return "2D-ROESY"
    if "tocsy" in blob or "mlev" in blob or "dipsi" in blob:
        return "2D-TOCSY"
    if "cosy" in blob:
        return "2D-COSY"
    return "2D-NMR"


def is_bruker_exp_dir(path: Path) -> bool:
    return path.is_dir() and (path / "acqus").is_file() and (
        (path / "fid").is_file()
        or (path / "ser").is_file()
        or (path / "pdata" / "1" / "1r").is_file()
        or (path / "pdata" / "1" / "2rr").is_file()
    )


def find_bruker_exp_dirs(root: Path) -> list[Path]:
    root = root.resolve()
    if is_bruker_exp_dir(root):
        return [root]
    exps: list[Path] = []
    if not root.is_dir():
        return exps
    for child in sorted(root.iterdir(), key=lambda p: (not p.name.isdigit(), int(p.name) if p.name.isdigit() else 0, p.name)):
        if is_bruker_exp_dir(child):
            exps.append(child)
    if not exps:
        for child in sorted(root.iterdir()):
            if child.is_dir():
                sub = [c for c in child.iterdir() if is_bruker_exp_dir(c)]
                if sub:
                    exps.extend(sorted(sub, key=lambda p: (not p.name.isdigit(), int(p.name) if p.name.isdigit() else 0, p.name)))
                    break
    return exps


def summarize_bruker_dir(root: Path) -> dict[str, Any]:
    root = Path(root).resolve()
    exp_dirs = find_bruker_exp_dirs(root)
    spectra_1d: list[dict[str, Any]] = []
    spectra_2d: list[dict[str, Any]] = []
    for exp_dir in exp_dirs:
        acqus = parse_jcamp(exp_dir / "acqus")
        acqu2s = parse_jcamp(exp_dir / "acqu2s") if (exp_dir / "acqu2s").is_file() else None
        procs = parse_jcamp(exp_dir / "pdata" / "1" / "procs")
        exp_type = classify_experiment(acqus, acqu2s)
        solvent = str(acqus.get("SOLVENT", ""))
        pulprog = str(acqus.get("PULPROG", ""))
        has_1r = (exp_dir / "pdata" / "1" / "1r").is_file()
        has_2rr = (exp_dir / "pdata" / "1" / "2rr").is_file()
        has_fid = (exp_dir / "fid").is_file()
        has_ser = (exp_dir / "ser").is_file()
        has_nus = (exp_dir / "nuslist").is_file() or acqus.get("FnTYPE") == 2

        if not acqu2s:
            freq = float(acqus.get("SFO1") or acqus.get("BF1") or 0.0)
            bf1 = float(acqus.get("BF1") or freq or 1.0)
            sw = float(acqus.get("SW") or 0.0)
            o1p = float(acqus.get("O1") or 0.0) / bf1 if bf1 else 0.0
            spectra_1d.append({
                "expno": exp_dir.name,
                "exp_path": str(exp_dir),
                "experiment_type": exp_type,
                "pulse_sequence": pulprog,
                "exp_name": str(acqus.get("EXP", "")),
                "solvent": solvent,
                "nucleus": str(acqus.get("NUC1", "")),
                "frequency_mhz": round(freq, 4),
                "ns": acqus.get("NS"),
                "td": acqus.get("TD"),
                "has_pdata_1r": has_1r,
                "has_raw_fid": has_fid,
                "ppm_high": round(float(procs["OFFSET"]), 3) if "OFFSET" in procs else round(o1p + sw / 2.0, 3),
                "ppm_low": (
                    round(float(procs["OFFSET"]) - float(procs["SW_p"]) / float(procs["SF"]), 3)
                    if all(k in procs for k in ("OFFSET", "SW_p", "SF")) and float(procs["SF"]) > 0
                    else round(o1p - sw / 2.0, 3)
                ),
                "read_mode": "pdata_1r" if has_1r else "raw_fid_fft",
            })
        else:
            bf1_f1 = float(acqu2s.get("BF1") or acqu2s.get("SFO1") or 1.0)
            bf1_f2 = float(acqus.get("BF1") or acqus.get("SFO1") or 1.0)
            sw1 = float(acqu2s.get("SW") or 0.0)
            sw2 = float(acqus.get("SW") or 0.0)
            o1p_1 = float(acqu2s.get("O1") or 0.0) / bf1_f1 if bf1_f1 else 0.0
            o1p_2 = float(acqus.get("O1") or 0.0) / bf1_f2 if bf1_f2 else 0.0
            spectra_2d.append({
                "expno": exp_dir.name,
                "exp_path": str(exp_dir),
                "experiment_type": exp_type,
                "pulse_sequence": pulprog,
                "exp_name": str(acqus.get("EXP", "")),
                "solvent": solvent,
                "ns": acqus.get("NS"),
                "fn_mode": acqu2s.get("FnMODE"),
                "is_nus": bool(has_nus),
                "has_pdata_2rr": has_2rr,
                "has_raw_ser": has_ser,
                "read_mode": "pdata_2rr" if has_2rr else ("raw_ser_nus_ist" if has_nus else "raw_ser_fft"),
                "dimensions": [
                    {
                        "index": 1,
                        "axis_role": "F1_indirect_row",
                        "nucleus": str(acqu2s.get("NUC1", "")),
                        "frequency_mhz": round(float(acqu2s.get("SFO1") or bf1_f1), 4),
                        "td": acqu2s.get("TD"),
                        "nus_td": acqu2s.get("NusTD") if has_nus else None,
                        "ppm_low": round(o1p_1 - sw1 / 2.0, 2),
                        "ppm_high": round(o1p_1 + sw1 / 2.0, 2),
                    },
                    {
                        "index": 2,
                        "axis_role": "F2_direct_col",
                        "nucleus": str(acqus.get("NUC1", "")),
                        "frequency_mhz": round(float(acqus.get("SFO1") or bf1_f2), 4),
                        "td": acqus.get("TD"),
                        "ppm_low": round(o1p_2 - sw2 / 2.0, 2),
                        "ppm_high": round(o1p_2 + sw2 / 2.0, 2),
                    },
                ],
                "matrix_readable": has_2rr or has_ser,
            })
    return {
        "schema": "antigravity-nmr-bridge/1.1",
        "engine": "python-bruker-readonly",
        "source_path": str(root),
        "experiment_count": len(exp_dirs),
        "spectra_1d": spectra_1d,
        "spectra_2d": spectra_2d,
    }


def _dtype_from_bruker(bytord: int, dtypa: int) -> np.dtype:
    endian = ">" if int(bytord) == 1 else "<"
    if int(dtypa) == 2:
        return np.dtype(endian + "f8")
    if int(dtypa) == 1:
        return np.dtype(endian + "f4")
    return np.dtype(endian + "i4")


def _remove_grpdly_and_fft(fid: np.ndarray, grpdly: float, n_fft: int, lb_hz: float, sw_h: float, window: str = "em") -> np.ndarray:
    n = len(fid)
    fid = fid.astype(np.complex128).copy()
    if n > 64:
        fid -= np.mean(fid[int(0.85 * n):])
    if window == "em" and lb_hz > 0 and sw_h > 0:
        t = np.arange(n, dtype=np.float64) / sw_h
        fid *= np.exp(-math.pi * lb_hz * t)
    elif window == "qsine":
        fid *= np.sin(math.pi * np.arange(n, dtype=np.float64) / max(1, n - 1)) ** 2
    elif window == "cos2":
        fid *= np.cos(0.5 * math.pi * np.arange(n, dtype=np.float64) / max(1, n - 1)) ** 2

    fid[0] *= 0.5
    spec = np.fft.fft(fid, n=n_fft)
    if grpdly and abs(grpdly) > 1e-6:
        k = np.arange(n_fft, dtype=np.float64)
        spec *= np.exp(2j * math.pi * grpdly * k / n_fft)
    return np.fft.fftshift(spec)[::-1]


def _autophase_p0(spec_complex: np.ndarray) -> tuple[np.ndarray, float]:
    mag = np.abs(spec_complex)
    thresh = np.percentile(mag, 98.0)
    sub = spec_complex[mag >= thresh] if np.any(mag >= thresh) else spec_complex
    best_ang, best_score = 0.0, -1e99
    for ang in np.linspace(0.0, 2.0 * math.pi, 180, endpoint=False):
        r = (sub * np.exp(1j * ang)).real
        score = float(np.sum(np.maximum(r, 0.0) ** 2)) - 6.0 * float(np.sum(np.minimum(r, 0.0) ** 2))
        if score > best_score:
            best_score, best_ang = score, ang
    for ang in np.linspace(best_ang - 0.06, best_ang + 0.06, 49):
        r = (sub * np.exp(1j * ang)).real
        score = float(np.sum(np.maximum(r, 0.0) ** 2)) - 6.0 * float(np.sum(np.minimum(r, 0.0) ** 2))
        if score > best_score:
            best_score, best_ang = score, ang
    return (spec_complex * np.exp(1j * best_ang)).real, float(math.degrees(best_ang))


def read_bruker_1d(exp_dir: Path) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    exp_dir = Path(exp_dir).resolve()
    acqus = parse_jcamp(exp_dir / "acqus")
    procs = parse_jcamp(exp_dir / "pdata" / "1" / "procs")
    r_path = exp_dir / "pdata" / "1" / "1r"
    nuc = str(acqus.get("NUC1", "1H"))
    solvent = str(acqus.get("SOLVENT", ""))

    if r_path.is_file() and procs:
        dt = _dtype_from_bruker(procs.get("BYTORDP", 0), procs.get("DTYPP", 0))
        data = np.fromfile(r_path, dtype=dt).astype(np.float64)
        nc_proc = int(procs.get("NC_proc", 0))
        if nc_proc != 0:
            data *= (2.0 ** nc_proc)
        si = len(data)
        offset = float(procs.get("OFFSET", 0.0))
        sw_p = float(procs.get("SW_p", 0.0))
        sf = float(procs.get("SF", acqus.get("BF1", 600.0)))
        sw_ppm = sw_p / sf if sf > 0 else float(acqus.get("SW", 16.0))
        ppm = np.linspace(offset, offset - sw_ppm, si)
        return ppm, data, {
            "expno": exp_dir.name, "read_mode": "pdata_1r", "nucleus": nuc,
            "experiment_type": classify_experiment(acqus, None), "solvent": solvent,
            "freq_mhz": sf, "point_count": si,
        }

    fid_path = exp_dir / "fid"
    if not fid_path.is_file():
        raise FileNotFoundError(f"Neither pdata/1/1r nor fid found in {exp_dir}")
    dt = _dtype_from_bruker(acqus.get("BYTORDA", 0), acqus.get("DTYPA", 0))
    raw = np.fromfile(fid_path, dtype=dt).astype(np.float64)
    fid = raw[0::2] + 1j * raw[1::2]
    n_fft = max(32768, 1 << (len(fid) - 1).bit_length())
    sw_h = float(acqus.get("SW_h", 10000.0))
    sw = float(acqus.get("SW", 16.0))
    bf1 = float(acqus.get("BF1", acqus.get("SFO1", 600.0)))
    o1 = float(acqus.get("O1", 0.0))
    grpdly = float(acqus.get("GRPDLY", 0.0))
    lb = 1.0 if "13C" in nuc.upper() else 0.3
    spec_c = _remove_grpdly_and_fft(fid, grpdly, n_fft, lb_hz=lb, sw_h=sw_h, window="em")
    real_spec, p0_deg = _autophase_p0(spec_c)
    center_ppm = o1 / bf1 if bf1 > 0 else 0.0
    ppm = np.linspace(center_ppm + sw / 2.0, center_ppm - sw / 2.0, n_fft, endpoint=False)
    return ppm, real_spec, {
        "expno": exp_dir.name, "read_mode": "raw_fid_fft", "nucleus": nuc,
        "experiment_type": classify_experiment(acqus, None), "solvent": solvent,
        "freq_mhz": float(acqus.get("SFO1", bf1)), "point_count": n_fft,
        "autophase_p0_deg": round(p0_deg, 2),
    }


def _ist_1d_batch(sampled_rows: np.ndarray, schedule: np.ndarray, n_full: int, n_fft: int, n_iter: int = 35, decay: float = 0.90) -> np.ndarray:
    n_f2 = sampled_rows.shape[1]
    full_t1 = np.zeros((n_full, n_f2), dtype=np.complex128)
    valid = (schedule >= 0) & (schedule < n_full)
    sched, obs = schedule[valid], sampled_rows[valid]
    if len(sched) == 0:
        return np.zeros((n_fft, n_f2), dtype=np.complex128)

    apod = np.cos(0.5 * math.pi * (sched / max(1.0, float(n_full)))) ** 2
    obs_apod = obs * apod[:, None]
    full_t1[sched] = obs_apod
    spec_accum = np.zeros((n_fft, n_f2), dtype=np.complex128)
    residual_t1 = full_t1.copy()

    spec_res = np.fft.fft(residual_t1, n=n_fft, axis=0)
    peak_max = float(np.max(np.abs(spec_res)))
    if peak_max <= 0:
        return np.fft.fftshift(spec_res, axes=0)
    thresh = 0.5 * peak_max

    for _ in range(n_iter):
        spec_res = np.fft.fft(residual_t1, n=n_fft, axis=0)
        mag = np.abs(spec_res)
        over = mag > thresh
        if np.any(over):
            shrink = np.zeros_like(spec_res)
            shrink[over] = spec_res[over] * (1.0 - thresh / mag[over])
            spec_accum += shrink
            back_t1 = np.fft.ifft(spec_accum, n=n_fft, axis=0)[:n_full]
            residual_t1.fill(0.0)
            residual_t1[sched] = obs_apod - back_t1[sched]
        thresh *= decay

    final_spec = spec_accum + np.fft.fft(residual_t1, n=n_fft, axis=0)
    return np.fft.fftshift(final_spec, axes=0)


def _read_bruker_2rr(exp_dir: Path, acqus: dict, acqu2s: dict, procs: dict, proc2s: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    r2_path = exp_dir / "pdata" / "1" / "2rr"
    dt = _dtype_from_bruker(procs.get("BYTORDP", 0), procs.get("DTYPP", 0))
    raw = np.fromfile(r2_path, dtype=dt).astype(np.float64)
    nc_proc = int(procs.get("NC_proc", 0))
    if nc_proc != 0:
        raw *= (2.0 ** nc_proc)

    si2 = int(procs.get("SI", 1024))
    si1 = int(proc2s.get("SI", 512))
    xdim2 = int(procs.get("XDIM", si2))
    xdim1 = int(proc2s.get("XDIM", si1))
    if xdim2 <= 0 or si2 % xdim2 != 0:
        xdim2 = si2
    if xdim1 <= 0 or si1 % xdim1 != 0:
        xdim1 = si1

    mat = raw[: si1 * si2].reshape(si1 // xdim1, si2 // xdim2, xdim1, xdim2).transpose(0, 2, 1, 3).reshape(si1, si2)
    off2 = float(procs.get("OFFSET", 0.0))
    sw2 = float(procs.get("SW_p", 0.0)) / float(procs.get("SF", acqus.get("BF1", 600.0)))
    off1 = float(proc2s.get("OFFSET", 0.0))
    sw1 = float(proc2s.get("SW_p", 0.0)) / float(proc2s.get("SF", acqu2s.get("BF1", 150.0)))
    f2_ppm = np.linspace(off2, off2 - sw2, si2)
    f1_ppm = np.linspace(off1, off1 - sw1, si1)
    exp_type = classify_experiment(acqus, acqu2s)
    return mat, f1_ppm, f2_ppm, {
        "expno": exp_dir.name, "read_mode": "pdata_2rr", "experiment_type": exp_type,
        "pulse_sequence": str(acqus.get("PULPROG", "")), "solvent": str(acqus.get("SOLVENT", "")),
        "f1_nucleus": str(acqu2s.get("NUC1", "")), "f2_nucleus": str(acqus.get("NUC1", "")),
        "f1_freq_mhz": float(proc2s.get("SF", acqu2s.get("SFO1", 0.0))),
        "f2_freq_mhz": float(procs.get("SF", acqus.get("SFO1", 0.0))),
        "phase_sensitive": exp_type in ("2D-NOESY", "2D-ROESY", "2D-HSQC"),
    }


def read_bruker_2d(exp_dir: Path, cache_dir: Path | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    """Read Bruker 2D spectrum (pdata 2rr preferred; raw ser/NUS-IST cached strictly in %TEMP%)."""
    exp_dir = Path(exp_dir).resolve()
    acqus = parse_jcamp(exp_dir / "acqus")
    acqu2s = parse_jcamp(exp_dir / "acqu2s")
    procs = parse_jcamp(exp_dir / "pdata" / "1" / "procs")
    proc2s = parse_jcamp(exp_dir / "pdata" / "1" / "proc2s")
    if not acqu2s:
        raise ValueError(f"Not a 2D Bruker experiment (missing acqu2s): {exp_dir}")

    if (exp_dir / "pdata" / "1" / "2rr").is_file() and procs and proc2s:
        return _read_bruker_2rr(exp_dir, acqus, acqu2s, procs, proc2s)

    ser_path = exp_dir / "ser"
    if not ser_path.is_file():
        raise FileNotFoundError(f"Neither pdata/1/2rr nor ser found in {exp_dir}")

    # Store 2D cache strictly in system temp directory (never inside user's project directory)
    cdir = Path(cache_dir) if cache_dir is not None else default_temp_cache_dir()
    cdir.mkdir(parents=True, exist_ok=True)
    st = ser_path.stat()
    key = hashlib.sha1(f"v2|{exp_dir}|{st.st_size}|{st.st_mtime_ns}".encode("utf-8")).hexdigest()[:16]
    cache_file = cdir / f"bruker2d_{key}.npz"
    if cache_file.is_file():
        z = np.load(cache_file, allow_pickle=False)
        return z["mat"], z["f1_ppm"], z["f2_ppm"], json.loads(str(z["meta_json"]))

    exp_type = classify_experiment(acqus, acqu2s)
    dt = _dtype_from_bruker(acqus.get("BYTORDA", 0), acqus.get("DTYPA", 0))
    td2 = int(acqus.get("TD", 1024))
    td1 = int(acqu2s.get("TD", 128))
    fn_mode = int(acqu2s.get("FnMODE", 1))
    grpdly = float(acqus.get("GRPDLY", 0.0))
    sw2_h = float(acqus.get("SW_h", 10000.0))
    sw2 = float(acqus.get("SW", 16.0))
    bf2 = float(acqus.get("BF1", acqus.get("SFO1", 600.0)))
    o1_2 = float(acqus.get("O1", 0.0))
    sw1 = float(acqu2s.get("SW", 200.0))
    bf1 = float(acqu2s.get("BF1", acqu2s.get("SFO1", 150.0)))
    o1_1 = float(acqu2s.get("O1", 0.0))

    vals_per_block = 1024 // dt.itemsize
    td2_padded = int(math.ceil(td2 / vals_per_block) * vals_per_block)
    raw = np.fromfile(ser_path, dtype=dt).astype(np.float64)
    n_rows = min(td1, len(raw) // td2_padded) if td1 > 0 else (len(raw) // td2_padded)
    rows_ri = raw[: n_rows * td2_padded].reshape(n_rows, td2_padded)[:, :td2]
    fids = rows_ri[:, 0::2] + 1j * rows_ri[:, 1::2]
    n_fft2 = max(1024, 1 << (fids.shape[1] - 1).bit_length())

    is_mag = fn_mode == 1 or exp_type in ("2D-COSY", "2D-HMBC")
    f2_win = "qsine" if is_mag else "cos2"
    spec_f2 = np.empty((n_rows, n_fft2), dtype=np.complex128)
    for r in range(n_rows):
        spec_f2[r] = _remove_grpdly_and_fft(fids[r], grpdly, n_fft2, lb_hz=0.0, sw_h=sw2_h, window=f2_win)

    nus_path = exp_dir / "nuslist"
    schedule = None
    if nus_path.is_file():
        sched_vals = [int(tok) for tok in nus_path.read_text(encoding="latin-1").split() if tok.strip().isdigit()]
        if sched_vals:
            schedule = np.array(sched_vals, dtype=np.int64)

    nus_td = int(acqu2s.get("NusTD", 0)) if schedule is not None else 0
    phase_sensitive = False

    if fn_mode == 1:
        n_full_1 = max(nus_td, int(np.max(schedule)) + 1) if schedule is not None else n_rows
        n_fft1 = max(512, 1 << max(n_full_1 - 1, 1).bit_length() << 1)
        if schedule is not None:
            m_use = min(len(schedule), n_rows)
            spec_2d = _ist_1d_batch(spec_f2[:m_use], schedule[:m_use], n_full_1, n_fft1)
        else:
            w1 = (np.sin(math.pi * np.arange(n_rows) / max(1, n_rows - 1)) ** 2)[:, None]
            spec_2d = np.fft.fftshift(np.fft.fft(spec_f2 * w1, n=n_fft1, axis=0), axes=0)
        mat = np.abs(spec_2d)[::-1, :]
    elif fn_mode == 6:
        n_pairs = n_rows // 2
        P, N = spec_f2[0 : 2 * n_pairs : 2], spec_f2[1 : 2 * n_pairs : 2]
        _, p0_deg = _autophase_p0(P[0] + np.conj(N[0]))
        ph = np.exp(1j * math.radians(p0_deg))
        hcomplex = ((P + N) * ph).real + 1j * (1j * (P - N) * ph).real
        n_full_1 = max(nus_td // 2, int(np.max(schedule)) + 1) if schedule is not None else n_pairs
        n_fft1 = max(512, 1 << max(n_full_1 - 1, 1).bit_length() << 1)
        if schedule is not None:
            m_use = min(len(schedule), n_pairs)
            spec_2d = _ist_1d_batch(hcomplex[:m_use], schedule[:m_use], n_full_1, n_fft1)
        else:
            w1 = (np.cos(0.5 * math.pi * np.arange(n_pairs) / max(1, n_pairs - 1)) ** 2)[:, None]
            spec_2d = np.fft.fftshift(np.fft.fft(hcomplex * w1, n=n_fft1, axis=0), axes=0)
        mat_r, _ = _autophase_p0(spec_2d.ravel())
        mat = mat_r.reshape(spec_2d.shape)[::-1, :]
        phase_sensitive = True
    elif fn_mode in (4, 5):
        n_pairs = n_rows // 2
        cos_rows, sin_rows = spec_f2[0 : 2 * n_pairs : 2], spec_f2[1 : 2 * n_pairs : 2]
        _, p0_deg = _autophase_p0(cos_rows[0])
        ph = np.exp(1j * math.radians(p0_deg))
        hcomplex = (cos_rows * ph).real + 1j * (sin_rows * ph).real
        if fn_mode == 5:
            if schedule is not None:
                signs = np.where((schedule[:n_pairs] % 2) == 1, -1.0, 1.0)[:, None]
            else:
                signs = np.where((np.arange(n_pairs) % 2) == 1, -1.0, 1.0)[:, None]
            hcomplex *= signs
        if schedule is None or (len(schedule) > 0 and schedule[0] == 0):
            hcomplex[0] *= 0.5
        n_full_1 = max(nus_td // 2, int(np.max(schedule)) + 1) if schedule is not None else n_pairs
        n_fft1 = max(512, 1 << max(n_full_1 - 1, 1).bit_length() << 1)
        if schedule is not None:
            m_use = min(len(schedule), n_pairs)
            spec_2d = _ist_1d_batch(hcomplex[:m_use], schedule[:m_use], n_full_1, n_fft1)
        else:
            w1 = (np.cos(0.5 * math.pi * np.arange(n_pairs) / max(1, n_pairs - 1)) ** 2)[:, None]
            spec_2d = np.fft.fftshift(np.fft.fft(hcomplex * w1, n=n_fft1, axis=0), axes=0)

        spec_2d = spec_2d[::-1, :]
        c2_t = o1_2 / bf2 if bf2 > 0 else 0.0
        c1_t = o1_1 / bf1 if bf1 > 0 else 0.0
        f2_t = np.linspace(c2_t + sw2 / 2.0, c2_t - sw2 / 2.0, spec_2d.shape[1], endpoint=False)
        f1_t = np.linspace(c1_t + sw1 / 2.0, c1_t - sw1 / 2.0, spec_2d.shape[0], endpoint=False)
        diag_c = np.array([int(np.argmin(np.abs(f2_t - fp))) for fp in f1_t])
        rows_in = np.where((f1_t >= np.min(f2_t)) & (f1_t <= np.max(f2_t)))[0]
        if float(np.sum(np.abs(spec_2d[spec_2d.shape[0] - 1 - rows_in, diag_c[rows_in]]))) > 1.5 * float(np.sum(np.abs(spec_2d[rows_in, diag_c[rows_in]]))):
            spec_2d = spec_2d[::-1, :]

        band = np.stack([spec_2d[np.clip(rows_in + dr, 0, spec_2d.shape[0] - 1), diag_c[rows_in]] for dr in range(-3, 4)], axis=0)
        k_axis = np.linspace(-0.5, 0.5, spec_2d.shape[0])[:, None]
        best_score, best_p0, best_p1 = -1e99, 0.0, 0.0
        for p1_deg in (0.0, 180.0):
            db = band * np.exp(1j * math.radians(p1_deg) * k_axis[rows_in, 0])[None, :]
            for ang in np.linspace(0.0, 2.0 * math.pi, 72, endpoint=False):
                rb = (db * np.exp(1j * ang)).real
                sc = float(np.sum(np.maximum(rb[3], 0.0) ** 2)) - 4.0 * float(np.sum(np.minimum(rb, 0.0) ** 2))
                if sc > best_score:
                    best_score, best_p0, best_p1 = sc, ang, p1_deg
        db = band * np.exp(1j * math.radians(best_p1) * k_axis[rows_in, 0])[None, :]
        for ang in np.linspace(best_p0 - 0.12, best_p0 + 0.12, 49):
            rb = (db * np.exp(1j * ang)).real
            sc = float(np.sum(np.maximum(rb[3], 0.0) ** 2)) - 4.0 * float(np.sum(np.minimum(rb, 0.0) ** 2))
            if sc > best_score:
                best_score, best_p0 = sc, ang
        mat = (spec_2d * np.exp(1j * (best_p0 + math.radians(best_p1) * k_axis))).real
        phase_sensitive = True
    else:
        n_fft1 = max(512, 1 << max(n_rows - 1, 1).bit_length() << 1)
        mat = np.abs(np.fft.fftshift(np.fft.fft(spec_f2, n=n_fft1, axis=0), axes=0))[::-1, :]

    center2 = o1_2 / bf2 if bf2 > 0 else 0.0
    center1 = o1_1 / bf1 if bf1 > 0 else 0.0
    f2_ppm = np.linspace(center2 + sw2 / 2.0, center2 - sw2 / 2.0, mat.shape[1], endpoint=False)
    f1_ppm = np.linspace(center1 + sw1 / 2.0, center1 - sw1 / 2.0, mat.shape[0], endpoint=False)

    meta = {
        "expno": exp_dir.name, "read_mode": "raw_ser_nus_ist" if schedule is not None else "raw_ser_fft",
        "experiment_type": exp_type, "pulse_sequence": str(acqus.get("PULPROG", "")),
        "solvent": str(acqus.get("SOLVENT", "")), "f1_nucleus": str(acqu2s.get("NUC1", "")),
        "f2_nucleus": str(acqus.get("NUC1", "")), "f1_freq_mhz": float(acqu2s.get("SFO1", bf1)),
        "f2_freq_mhz": float(acqus.get("SFO1", bf2)), "fn_mode": fn_mode,
        "is_nus": schedule is not None, "phase_sensitive": phase_sensitive,
        "shape": [int(mat.shape[0]), int(mat.shape[1])],
    }
    try:
        np.savez_compressed(cache_file, mat=mat.astype(np.float32), f1_ppm=f1_ppm, f2_ppm=f2_ppm, meta_json=json.dumps(meta))
    except Exception as exc:
        log_err(f"Temp cache save skipped: {exc}")
    return mat, f1_ppm, f2_ppm, meta
