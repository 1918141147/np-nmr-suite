# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "numpy>=1.26,<2.3",
#     "scipy>=1.13,<1.17",
#     "networkx>=3.2,<4",
#     "pillow>=10.0,<12",
#     "matplotlib>=3.8,<3.11",
#     "rdkit>=2024.3,<2026.9",
#     "openpyxl>=3.1,<4",
#     "python-docx>=1.1,<2",
#     "python-pptx>=0.6.23,<2",
#     "lxml>=4.9,<6",
# ]
# ///
"""NP NMR Publication Kit — Unified Single-Source CLI (`nmr_pub_cli.py`, v1.3.0).

Subcommands:
    doctor          Check Python, SciPy/HiGHS, RDKit, fonts, uv, and PyMOL environment health
    draft-2d        Generate editable ACS 1996 2D structure draft (.cdxml + .png) for chemist review/tweaking
    validate        Audit single-source compound_spec.json consistency
    build-excel     Generate journal 3-line Excel Table 1 + 10-col 2D Audit
    build-fig1a     Generate ACS 1996 14.4 pt COSY/HMBC CDXML + vector SVG/PDF/PNG via Joint MILP
    render-3d       Generate 600-dpi transparent PyMOL 3D ball-and-stick PNG + PSE (w/ Python fallback)
    build-combined  Generate Combined PDF/SVG/PNG + Native Layered Editable PPTX + Offline 3D HTML Viewer
    build-word      Generate journal-ready Word (.docx) manuscript with synced figure & Table 1
    run-all         Execute full end-to-end publication pipeline (with optional --user-cdxml locked-structure!)
"""
from __future__ import annotations

import os
# Hard-cap local CPU concurrency <= 4 (prevents full-core thermal/power spikes even if parent shell sets >4)
for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    try:
        _cur_n = int(os.environ.get(_ev, "2"))
    except ValueError:
        _cur_n = 2
    os.environ[_ev] = str(min(max(_cur_n, 1), 4))

import argparse
import base64
import io
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
import uuid
from collections import deque
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image, ImageDraw
from rdkit import Chem
from rdkit.Chem import AllChem, rdCoordGen, rdDetermineBonds, rdMolDescriptors
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.path as mpath
import matplotlib.patheffects as pe

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from studio_html_template import render_studio_html

try:
    from hmbc_layout_engine import (
        StructureMismatchError,
        build_pinning_model,
        build_scene_geometry,
        export_overlay_cdxml,
        export_styled_cdxml,
        find_lsd_binaries,
        load_cdxml_2d as milp_load_cdxml_2d,
        load_molecule as milp_load_molecule,
        make_dual_configs,
        solve_joint_milp,
        solve_joint_milp_cegar,
        solve_pure_pinning,
    )
    HAS_HMBC_MILP_ENGINE = True
    HAS_LSD_CEGAR_ENGINE = True
except Exception as _milp_imp_err:
    HAS_HMBC_MILP_ENGINE = False
    HAS_LSD_CEGAR_ENGINE = False
    _HMBC_MILP_IMPORT_ERR = str(_milp_imp_err)

SKILL_DIR = SCRIPT_DIR.parent
CLI_VERSION = "1.3.0"
PRESETS_PATH = SKILL_DIR / "references" / "style_presets.json"
PYMOL_WORKER = SCRIPT_DIR / "pymol_render_worker.py"


def bdir(out_dir: Path) -> Path:
    d = out_dir / "_build"
    d.mkdir(parents=True, exist_ok=True)
    return d

def _pick_sans_font() -> str:
    try:
        from matplotlib import font_manager
        avail = {f.name for f in font_manager.fontManager.ttflist}
        for cand in ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"):
            if cand in avail:
                return cand
    except Exception:
        pass
    return "DejaVu Sans"


_SANS_FONT = _pick_sans_font()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = [_SANS_FONT, "Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["mathtext.fontset"] = "custom"
plt.rcParams["mathtext.rm"] = _SANS_FONT
plt.rcParams["mathtext.bf"] = f"{_SANS_FONT}:bold"
plt.rcParams["mathtext.it"] = f"{_SANS_FONT}:italic"
plt.rcParams["mathtext.default"] = "bf"


def load_preset(style_name: str) -> tuple[str, dict]:
    presets = json.loads(PRESETS_PATH.read_text(encoding="utf-8"))
    if style_name in presets:
        return style_name, presets[style_name]
    low = style_name.strip().lower()
    for key, cfg in presets.items():
        if low in [a.lower() for a in cfg.get("aliases", [])]:
            return key, cfg
    raise SystemExit(f"ERROR: Unknown style '{style_name}'. Available: {list(presets.keys())}")


def hex_to_rgb01(h: str) -> tuple[float, float, float]:
    h = h.lstrip("#")
    return (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0)


def hex_to_rgb255(h: str) -> tuple[int, int, int]:
    h = h.lstrip("#")
    return (int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16))


def safe_id(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_") or "compound"


def load_overrides(path: str | None) -> dict:
    if path and os.path.isfile(path):
        return json.loads(Path(path).read_text(encoding="utf-8"))
    return {}


# ==============================================================================
# MOLECULE / MAPPING HELPERS (ANY SMILES / CDXML / CIF / XYZ / ETKDGv3-MMFF94)
# ==============================================================================
def build_labeled_mol(spec: dict) -> tuple[Chem.Mol, dict[str, int]]:
    """Build RDKit heavy-atom Mol from spec['smiles'] with label -> atom_idx mapping."""
    mol = Chem.MolFromSmiles(spec["smiles"])
    if mol is None:
        raise SystemExit(f"ERROR: Invalid SMILES in spec: {spec['smiles']}")
    amap_dict = spec.get("atom_map_to_label") or {}
    lbl_to_idx: dict[str, int] = {}
    auto_c = 1
    for at in mol.GetAtoms():
        am = at.GetAtomMapNum()
        if am and str(am) in amap_dict:
            lbl = amap_dict[str(am)]
        elif am:
            lbl = str(am)
        elif at.GetAtomicNum() == 6:
            lbl = str(auto_c)
            auto_c += 1
        else:
            lbl = f"{at.GetSymbol()}{at.GetIdx()+1}"
        at.SetProp("jnp", lbl)
        at.SetAtomMapNum(0)  # clear map number so depiction stays clean
        lbl_to_idx[lbl] = at.GetIdx()
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol, lbl_to_idx


def parse_cif_to_mol(cif_path: str, formal_charge: int = 0) -> tuple[Chem.Mol, list[str]]:
    txt = Path(cif_path).read_text(encoding="latin1")
    gv = lambda k: float(re.search(rf"^{k}\s+([0-9.\-]+)", txt, re.M).group(1).split("(")[0])
    a, b, c = gv("_cell_length_a"), gv("_cell_length_b"), gv("_cell_length_c")
    al, be, ga = [math.radians(gv(k)) for k in ("_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")]
    v = math.sqrt(1 - math.cos(al) ** 2 - math.cos(be) ** 2 - math.cos(ga) ** 2 + 2 * math.cos(al) * math.cos(be) * math.cos(ga))
    M = np.array([
        [a, b * math.cos(ga), c * math.cos(be)],
        [0, b * math.sin(ga), c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)],
        [0, 0, c * v / math.sin(ga)],
    ])
    lines = txt.splitlines()
    cif_atoms = {}
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            cols = []
            j = i + 1
            while j < len(lines) and lines[j].strip().startswith("_"):
                cols.append(lines[j].strip()); j += 1
            if "_atom_site_label" in cols and "_atom_site_fract_x" in cols:
                il, it, ix, iy, iz = [cols.index(k) for k in ("_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z")]
                while j < len(lines) and lines[j].strip() and not lines[j].strip().startswith(("loop_", "_", "#")):
                    ps = lines[j].split()
                    if len(ps) > max(il, it, ix, iy, iz):
                        f = lambda s: float(s.split("(")[0])
                        cif_atoms[ps[il]] = {"elem": ps[it], "cart": M @ np.array([f(ps[ix]), f(ps[iy]), f(ps[iz])])}
                    j += 1
                break
        i += 1
    labels = list(cif_atoms.keys())
    xyz = [str(len(labels)), "cif"] + [
        f"{cif_atoms[k]['elem']} {cif_atoms[k]['cart'][0]:.6f} {cif_atoms[k]['cart'][1]:.6f} {cif_atoms[k]['cart'][2]:.6f}"
        for k in labels
    ]
    mol_h = Chem.MolFromXYZBlock("\n".join(xyz))
    rdDetermineBonds.DetermineBonds(mol_h, charge=0)
    # Keep largest connected fragment (drops co-crystallized H2O/solvent automatically!)
    frags = Chem.GetMolFrags(mol_h, asMols=False, sanitizeFrags=False)
    largest = set(max(frags, key=len))
    kept_labels = [labels[idx] for idx in sorted(largest)]
    xyz_main = [str(len(kept_labels)), "cif_main"] + [
        f"{cif_atoms[k]['elem']} {cif_atoms[k]['cart'][0]:.6f} {cif_atoms[k]['cart'][1]:.6f} {cif_atoms[k]['cart'][2]:.6f}"
        for k in kept_labels
    ]
    mol_main = Chem.MolFromXYZBlock("\n".join(xyz_main))
    rdDetermineBonds.DetermineBonds(mol_main, charge=formal_charge)
    return mol_main, kept_labels


def build_3d_mol(spec: dict, fast_3d: bool = False) -> tuple[Chem.Mol, list[str], dict[str, int], str]:
    """3-Tier 3D conformer loader: .cif > .mol/.sdf/.xyz (incl. spec_v2 qc_results.dft_3d_conformer) > RDKit ETKDGv3 + MMFF94."""
    mol_ref, _ = build_labeled_mol(spec)
    ref_charge = int(Chem.GetFormalCharge(mol_ref))
    p3d = spec.get("structure_3d_path")
    prov_override = spec.get("conformer_source_note")
    # spec_v2 auto-discovery: if structure_3d_path is absent or missing, check qc_results.dft_3d_conformer (prefer .mol over .xyz)
    if not (p3d and os.path.isfile(p3d)):
        d3d = (spec.get("qc_results") or {}).get("dft_3d_conformer") if isinstance(spec.get("qc_results"), dict) else None
        if isinstance(d3d, dict):
            for k_p in ("mol_path", "xyz_path"):
                cand_p = d3d.get(k_p)
                if cand_p and os.path.isfile(cand_p):
                    p3d = cand_p
                    prov_override = prov_override or d3d.get("method_note")
                    break
    if p3d and os.path.isfile(p3d):
        ext = Path(p3d).suffix.lower()
        if ext == ".cif":
            mol_h, atom_names = parse_cif_to_mol(p3d, formal_charge=ref_charge)
            prov = prov_override or "single-crystal X-ray conformer"
        elif ext == ".xyz":
            mol_h = Chem.MolFromXYZBlock(Path(p3d).read_text(encoding="utf-8", errors="ignore"))
            rdDetermineBonds.DetermineBonds(mol_h, charge=ref_charge)
            atom_names = [
                (f"{a.GetSymbol()}{a.GetIdx()+1}" if len(f"{a.GetSymbol()}{a.GetIdx()+1}") <= 4 else f"{a.GetSymbol()[:1]}{a.GetIdx()+1}")
                for a in mol_h.GetAtoms()
            ]
            prov = prov_override or "DFT-optimized conformer"
        elif ext in (".sdf", ".mol"):
            mol_h = Chem.MolFromMolBlock(Path(p3d).read_text(encoding="utf-8", errors="ignore"), removeHs=False)
            if mol_h is None:
                raise SystemExit(f"ERROR: Failed to parse 3D SDF/MOL file: {p3d}")
            if mol_h.GetNumAtoms() == Chem.RemoveHs(mol_h).GetNumAtoms():
                mol_h = Chem.AddHs(mol_h, addCoords=True)
            atom_names = [
                (f"{a.GetSymbol()}{a.GetIdx()+1}" if len(f"{a.GetSymbol()}{a.GetIdx()+1}") <= 4 else f"{a.GetSymbol()[:1]}{a.GetIdx()+1}")
                for a in mol_h.GetAtoms()
            ]
            prov = prov_override or "DFT-optimized conformer"
        else:
            raise SystemExit(f"Unsupported 3D format: {ext}")
        # Assign 3D stereochemistry before RemoveHs and prefer chirality-consistent substructure mapping!
        try:
            Chem.AssignStereochemistryFrom3D(mol_h, replaceExistingTags=True)
        except Exception:
            pass
        mol_no_h = Chem.RemoveHs(mol_h)
        Chem.AssignStereochemistry(mol_no_h, cleanIt=True, force=True)
        matches = list(mol_no_h.GetSubstructMatches(mol_ref, uniquify=False, useChirality=True, maxMatches=256))
        if not matches:
            matches = list(mol_no_h.GetSubstructMatches(mol_ref, uniquify=False, useChirality=False, maxMatches=256))
            if not matches:
                raise SystemExit("ERROR: 3D structure topology does not match spec['smiles']!")
            print(
                f"[3D-STEREO-ADVISORY] 3D conformer '{Path(p3d).name}' matched topology only (useChirality=False); "
                f"verify whether spec['smiles'] has unassigned centers or opposite enantiomer vs 3D file."
            )
        heavy_indices = [i for i, a in enumerate(mol_h.GetAtoms()) if a.GetAtomicNum() != 1]
        # When molecule has topological automorphisms (e.g. gem-dimethyls), pick the match minimizing NOESY distance violations!
        match = matches[0]
        if len(matches) > 1 and spec.get("fig1b_noesy") and mol_h.GetNumConformers() > 0:
            conf_3d = mol_h.GetConformer()
            noesy_lbl_pairs = [
                (_norm_nmr_lbl(it.get("atom1", "")), _norm_nmr_lbl(it.get("atom2", "")))
                for it in spec.get("fig1b_noesy", [])
                if it.get("atom1") and it.get("atom2")
            ]
            ref_lbls = [_norm_nmr_lbl(mol_ref.GetAtomWithIdx(ri).GetProp("jnp")) for ri in range(mol_ref.GetNumAtoms())]
            def _auto_noesy_pen(mt: tuple[int, ...]) -> float:
                l2h = {ref_lbls[ri]: heavy_indices[h_no_i] for ri, h_no_i in enumerate(mt)}
                pen = 0.0
                for l1, l2 in noesy_lbl_pairs:
                    if l1 in l2h and l2 in l2h:
                        p1 = conf_3d.GetAtomPosition(l2h[l1])
                        p2 = conf_3d.GetAtomPosition(l2h[l2])
                        d_cc = math.dist((p1.x, p1.y, p1.z), (p2.x, p2.y, p2.z))
                        pen += max(0.0, d_cc - 4.5)
                return pen
            match = min(matches, key=_auto_noesy_pen)
        jnp_to_3d_heavy = {}
        for ref_i, h_no_i in enumerate(match):
            lbl = mol_ref.GetAtomWithIdx(ref_i).GetProp("jnp")
            jnp_to_3d_heavy[lbl] = heavy_indices[h_no_i]
        return mol_h, [n.replace("'", "p") for n in atom_names], jnp_to_3d_heavy, prov

    # Tier 3: Fast, lightweight, NOESY-consistent ETKDGv3 + MMFF94/UFF conformer (capped <= 4 threads)
    mol_h = Chem.AddHs(mol_ref)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261216
    params.numThreads = 4
    params.pruneRmsThresh = 0.35
    n_confs = 12 if fast_3d else 28
    n_iters = 150 if fast_3d else 250
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=10 if fast_3d else 16, params=params))
    if not cids:
        AllChem.EmbedMolecule(mol_h, randomSeed=20261216)
        cids = [0]

    # Fast force-field minimization (MMFF94, auto-fallback to UFF if parameters missing)
    energies: dict[int, float] = {}
    used_ff = "MMFF94"
    if AllChem.MMFFHasAllMoleculeParams(mol_h):
        res_ff = AllChem.MMFFOptimizeMoleculeConfs(mol_h, numThreads=4, maxIters=n_iters)
        for cid, (conv, eng) in zip(cids, res_ff):
            if math.isfinite(eng):
                energies[cid] = float(eng)
    else:
        used_ff = "UFF"
        res_ff = AllChem.UFFOptimizeMoleculeConfs(mol_h, numThreads=4, maxIters=n_iters)
        for cid, (conv, eng) in zip(cids, res_ff):
            if math.isfinite(eng):
                energies[cid] = float(eng)
    if not energies:
        energies = {cid: 0.0 for cid in cids}

    # Build quick JNP-heavy -> H-idx lookup for lightweight NOESY-consistency tie-breaker.
    # IMPORTANT: PyMOL's MOL2 reader truncates atom names to 4 characters; always emit unique <=4-char IDs!
    jnp_to_3d_heavy: dict[str, int] = {}
    atom_names: list[str] = []
    for at in mol_h.GetAtoms():
        if at.GetAtomicNum() != 1:
            lbl = at.GetProp("jnp")
            jnp_to_3d_heavy[lbl] = at.GetIdx()
        nm = f"{at.GetSymbol()}{at.GetIdx()+1}"
        if len(nm) > 4:
            nm = f"{at.GetSymbol()[:1]}{at.GetIdx()+1}"
        atom_names.append(nm)

    min_e = min(energies.values())
    cand_cids = [cid for cid, eng in energies.items() if eng - min_e <= 6.0] or [min(energies, key=energies.get)]
    noesy_pairs = []
    for item in spec.get("fig1b_noesy", []):
        i1 = jnp_to_3d_heavy.get(item.get("atom1"))
        i2 = jnp_to_3d_heavy.get(item.get("atom2"))
        if i1 is not None and i2 is not None:
            hs1 = [nb.GetIdx() for nb in mol_h.GetAtomWithIdx(i1).GetNeighbors() if nb.GetAtomicNum() == 1] or [i1]
            hs2 = [nb.GetIdx() for nb in mol_h.GetAtomWithIdx(i2).GetNeighbors() if nb.GetAtomicNum() == 1] or [i2]
            noesy_pairs.append((item.get("h1", ""), item.get("h2", ""), hs1, hs2))

    best_cid, best_score = cand_cids[0], 1e18
    for cid in cand_cids:
        conf_c = mol_h.GetConformer(cid)
        viol = 0.0
        for _, _, hs1, hs2 in noesy_pairs:
            dmin = min(conf_c.GetAtomPosition(a).Distance(conf_c.GetAtomPosition(b)) for a in hs1 for b in hs2)
            if dmin > 4.2:
                viol += (dmin - 4.2) ** 2 * 3.0
        score = viol + 0.15 * (energies[cid] - min_e)
        if score < best_score:
            best_score, best_cid = score, cid

    conf_best = Chem.Conformer(mol_h.GetConformer(best_cid))
    # Gentle non-blocking diagnostic if any NOESY distance is unusually long in the chosen conformer
    long_pairs = []
    for h1_s, h2_s, hs1, hs2 in noesy_pairs:
        dmin = min(conf_best.GetAtomPosition(a).Distance(conf_best.GetAtomPosition(b)) for a in hs1 for b in hs2)
        if dmin > 4.5:
            long_pairs.append(f"{h1_s}<->{h2_s} ({dmin:.2f} A)")
    if long_pairs:
        print(f"[render-3d] Note: NOESY pair(s) > 4.5 A in {used_ff} conformer: {', '.join(long_pairs)}")

    mol_h.RemoveAllConformers()
    mol_h.AddConformer(conf_best, assignId=True)
    prov = spec.get("conformer_source_note") or f"{used_ff}-minimized conformer"
    return mol_h, atom_names, jnp_to_3d_heavy, prov


def write_mol2(mol_h: Chem.Mol, atom_names: list[str], out_path: Path, title: str):
    m_k = Chem.Mol(mol_h)
    try:
        Chem.Kekulize(m_k, clearAromaticFlags=True)
    except Exception:
        pass
    conf = m_k.GetConformer()
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(f"@<TRIPOS>MOLECULE\n{title}\n")
        f.write(f" {m_k.GetNumAtoms()} {m_k.GetNumBonds()} 1 0 0\n")
        f.write("SMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n")
        for idx, at in enumerate(m_k.GetAtoms()):
            p = conf.GetAtomPosition(idx)
            f.write(f"{idx+1:7d} {atom_names[idx]:<8s} {p.x:10.4f} {p.y:10.4f} {p.z:10.4f} {at.GetSymbol():<5s} 1 LIG 0.0000\n")
        f.write("@<TRIPOS>BOND\n")
        for b_idx, b in enumerate(m_k.GetBonds()):
            bo = max(1, int(round(b.GetBondTypeAsDouble())))
            f.write(f"{b_idx+1:6d} {b.GetBeginAtomIdx()+1:5d} {b.GetEndAtomIdx()+1:5d} {bo}\n")


# ==============================================================================
# SUBCOMMAND 1: VALIDATE (SINGLE-SOURCE 5-LAYER CHEMICAL INTEGRITY AUDIT)
# ==============================================================================
def _norm_nmr_lbl(s: str) -> str:
    return re.sub(r"[′’`]", "'", str(s).strip())


def _split_row_pos_labels(pos: str, norm_lbl_to_idx: dict[str, int]) -> list[str]:
    p = _norm_nmr_lbl(pos)
    if not p:
        return []
    if p in norm_lbl_to_idx:
        return [p]
    # Handle diastereotopic CH2 split rows such as '9a', '11b', "3'a", '18a' -> carbon stem '9', '11', "3'", '18'
    m_ab = re.match(r"^(\d+'?)[ab]$", p)
    if m_ab and m_ab.group(1) in norm_lbl_to_idx:
        return [m_ab.group(1)]
    if "/" in p:
        parts = []
        for x in p.split("/"):
            xn = _norm_nmr_lbl(x)
            if not xn:
                continue
            if xn in norm_lbl_to_idx:
                parts.append(xn)
            else:
                m2 = re.match(r"^(\d+'?)[ab]$", xn)
                parts.append(m2.group(1) if (m2 and m2.group(1) in norm_lbl_to_idx) else xn)
        if parts:
            return parts
    return [p]


def _parse_hmbc_target_tokens(raw_hmbc: str) -> list[tuple[str, bool]]:
    """Parse comma/semicolon-separated HMBC targets from rows[*].hmbc_all.
    Returns list of (normalized_label, is_annotated_long_range_4J).
    """
    txt = str(raw_hmbc or "").strip()
    if not txt or txt in ("-", "—", "–", "none", "None", "N/A"):
        return []
    # Skip non-HMBC prose notes like "(NOESY +EXCH <-> H2O)"
    if re.match(r"^\s*\([^)]*(?:NOESY|EXCH|H2O|exchange)[^)]*\)\s*$", txt, re.I):
        return []
    out: list[tuple[str, bool]] = []
    for chunk in re.split(r"[,;]+", txt):
        c = chunk.strip()
        if not c or c in ("-", "—", "–"):
            continue
        is_lr = bool(re.search(r"\b[45]J\b|[⁴⁵]J|long[- ]?range", c, re.I))
        # Strip parenthetical remarks such as (weak), (4J), (overlapped)
        c_clean = re.sub(r"\([^)]*\)", "", c).strip()
        if not c_clean:
            continue
        # Remove leading C- / H- / Me- prefix when numeric/prime label follows
        c_clean = re.sub(r"^(?:C-|H3?-|H2-|Me-)", "", c_clean, flags=re.I).strip()
        c_clean = re.sub(r"^C(?=\d)", "", c_clean)
        for sub in c_clean.split("/"):
            sub_n = _norm_nmr_lbl(sub)
            sub_n = re.sub(r"^(?:C-|H3?-|H2-|Me-)", "", sub_n, flags=re.I).strip()
            if sub_n and re.match(r"^[0-9A-Za-z][0-9A-Za-z'\-]*$", sub_n):
                out.append((sub_n, is_lr))
    return out


def _bond_pair_is_trans(
    mol: Chem.Mol,
    bond: Chem.Bond,
    u: int,
    x_u: Optional[int],
    v: int,
    y_v: Optional[int],
) -> Optional[bool]:
    """Exact topological cis/trans parity of substituents (x_u on u, y_v on v) across double bond u=v.

    Pass None for x_u (or y_v) to represent the implicit hydrogen on a CH alkene carbon.
    Returns True if TRANS, False if CIS, or None if double-bond geometry is unspecified.
    """
    st = bond.GetStereo()
    if st not in (
        Chem.BondStereo.STEREOE,
        Chem.BondStereo.STEREOZ,
        Chem.BondStereo.STEREOTRANS,
        Chem.BondStereo.STEREOCIS,
    ):
        return None
    sa = list(bond.GetStereoAtoms())
    if len(sa) != 2:
        return None
    u_nbs = {nb.GetIdx() for nb in mol.GetAtomWithIdx(u).GetNeighbors() if nb.GetIdx() != v}
    v_nbs = {nb.GetIdx() for nb in mol.GetAtomWithIdx(v).GetNeighbors() if nb.GetIdx() != u}
    if sa[0] in u_nbs and sa[1] in v_nbs:
        ref_u, ref_v = sa[0], sa[1]
    elif sa[1] in u_nbs and sa[0] in v_nbs:
        ref_u, ref_v = sa[1], sa[0]
    else:
        return None
    refs_trans = st in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
    flip_u = True if x_u is None else (x_u != ref_u)
    flip_v = True if y_v is None else (y_v != ref_v)
    return bool(refs_trans ^ flip_u ^ flip_v)


def _parse_name_stereo_descriptors(name: str) -> tuple[dict[str, str], dict[str, str], bool]:
    """Extract parenthesized IUPAC locant descriptors such as (3E,6E,10E) or (1S,4R,1'S)."""
    ez_map: dict[str, str] = {}
    rs_map: dict[str, str] = {}
    if not name:
        return ez_map, rs_map, False
    is_rel = bool(re.search(r"\brel-|\(±\)|\*", name))
    for grp in re.findall(r"\(([^()]+)\)", name):
        cleaned = re.sub(r"\b(?:rel|ent|all)-|±", "", grp).strip()
        toks = [t.strip() for t in re.split(r"[,;\s]+", cleaned) if t.strip()]
        if not toks:
            continue
        parsed: list[tuple[str, str]] = []
        ok = True
        for t in toks:
            m = re.match(r"^(\d+[′']?)\s*([EZRS])\*?$", t)
            if not m:
                ok = False
                break
            parsed.append((_norm_nmr_lbl(m.group(1)), m.group(2)))
        if not ok:
            continue
        for loc, code in parsed:
            if code in ("E", "Z"):
                ez_map[loc] = code
            else:
                rs_map[loc] = code
    return ez_map, rs_map, is_rel


def _audit_stereo_and_chem_gates(
    mol: Chem.Mol,
    spec: dict,
    norm_lbl_to_idx: dict[str, int],
    idx_to_lbl: dict[int, str],
) -> tuple[list[str], list[str], dict[str, str]]:
    """Layer 6 deterministic IUPAC-2013 CIP, olefin physics (3J/dC/NOESY), and ring-strain gates
    (inspired by Tavassol et al. arXiv:2612.28288 Isolated Verifier)."""
    from rdkit.Chem import rdCIPLabeler

    warnings: list[str] = []
    advisories: list[str] = []

    mol_cip = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(mol_cip)
    pot_double = {
        si.centeredOn
        for si in Chem.FindPotentialStereo(mol_cip)
        if si.type == Chem.StereoType.Bond_Double
    }

    ri = mol.GetRingInfo()
    atom_rings = [set(r) for r in ri.AtomRings()]
    bond_ring_sizes: dict[int, list[int]] = {}
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bond_ring_sizes[b.GetIdx()] = sorted({len(r) for r in atom_rings if u in r and v in r})

    # Collect IUPAC-2013 CIP E/Z for all non-aromatic C=C double bonds
    double_bonds_cip: dict[str, str] = {}
    loc_to_dbonds: dict[str, list[Chem.Bond]] = {}
    dbond_info: list[tuple[Chem.Bond, int, int, str, str, Optional[str]]] = []
    for b in mol_cip.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE or b.GetIsAromatic():
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if a1.GetAtomicNum() != 6 or a2.GetAtomicNum() != 6:
            continue
        u, v = a1.GetIdx(), a2.GetIdx()
        lu, lv = idx_to_lbl.get(u, str(u + 1)), idx_to_lbl.get(v, str(v + 1))
        cip = b.GetProp("_CIPCode") if b.HasProp("_CIPCode") else None
        double_bonds_cip[f"C{lu}=C{lv}"] = cip or ("unspecified" if b.GetIdx() in pot_double else "non-stereogenic")
        dbond_info.append((b, u, v, lu, lv, cip))
        loc_to_dbonds.setdefault(lu, []).append(b)
        loc_to_dbonds.setdefault(lv, []).append(b)

    # --- Gate 6A: IUPAC-2013 E/Z & R/S vs compound_name ---
    ez_name, rs_name, is_rel = _parse_name_stereo_descriptors(str(spec.get("compound_name") or ""))

    def _loc_sort_key(lbl: str) -> tuple[int, int, str]:
        m = re.match(r"^(\d+)", lbl)
        return (1 if "'" in lbl else 0, int(m.group(1)) if m else 9999, lbl)

    for loc, exp_ez in ez_name.items():
        cands = loc_to_dbonds.get(loc, [])
        if not cands:
            continue
        target_b = cands[0]
        if len(cands) > 1:
            # Prefer bond where loc is the lower locant (e.g. 3E -> C3=C4 in conjugated dienes)
            for cb in cands:
                cu, cv = cb.GetBeginAtomIdx(), cb.GetEndAtomIdx()
                clu, clv = idx_to_lbl.get(cu, ""), idx_to_lbl.get(cv, "")
                if min((clu, clv), key=_loc_sort_key) == loc:
                    target_b = cb
                    break
        cu, cv = target_b.GetBeginAtomIdx(), target_b.GetEndAtomIdx()
        clu, clv = idx_to_lbl.get(cu, str(cu + 1)), idx_to_lbl.get(cv, str(cv + 1))
        actual_ez = target_b.GetProp("_CIPCode") if target_b.HasProp("_CIPCode") else None
        if actual_ez is None and target_b.GetIdx() in pot_double:
            warnings.append(
                f"[Stereo-CIP] C{clu}=C{clv}: compound_name specifies '{loc}{exp_ez}', "
                f"but SMILES has NO E/Z slash ('/' or '\\\\') geometry encoded!"
            )
        elif actual_ez in ("E", "Z") and actual_ez != exp_ez:
            warnings.append(
                f"[Stereo-CIP] C{clu}=C{clv}: compound_name specifies '{loc}{exp_ez}', "
                f"but SMILES encodes TRUE IUPAC-2013 '{actual_ez}'! "
                f"(Never put '/' on a bracketed branch methyl by mistake — place '/' on main-chain alkene neighbors.)"
            )

    if rs_name and not is_rel:
        rs_mismatches = []
        rs_checked = 0
        for loc, exp_rs in rs_name.items():
            if loc not in norm_lbl_to_idx:
                continue
            at_c = mol_cip.GetAtomWithIdx(norm_lbl_to_idx[loc])
            act_rs = at_c.GetProp("_CIPCode") if at_c.HasProp("_CIPCode") else None
            if act_rs in ("R", "S"):
                rs_checked += 1
                if act_rs != exp_rs:
                    rs_mismatches.append(f"C-{loc}(name={exp_rs}, SMILES={act_rs})")
        if rs_mismatches:
            if rs_checked >= 2 and len(rs_mismatches) == rs_checked:
                advisories.append(
                    f"[Stereo-CIP] SMILES is the exact enantiomer of compound_name ({len(rs_mismatches)}/{rs_checked} centers inverted): {rs_mismatches[:6]}"
                )
            else:
                warnings.append(
                    f"[Stereo-CIP] Chiral center mismatch vs compound_name: {rs_mismatches[:8]}"
                )

    # Index experimental dC and parenthesized J constants per normalized carbon label
    dc_by_lbl: dict[str, float] = {}
    j_by_lbl: dict[str, list[float]] = {}
    for r in spec.get("rows", []):
        toks = _split_row_pos_labels(str(r.get("pos", "")).strip(), norm_lbl_to_idx)
        for t in toks:
            if r.get("dC") is not None:
                try:
                    dc_by_lbl.setdefault(t, float(r["dC"]))
                except Exception:
                    pass
            dh_s = str(r.get("dH") or "")
            j_vals = _parse_dh_j_constants(dh_s)
            if j_vals:
                j_by_lbl.setdefault(t, []).extend(j_vals)

    # --- Gate 6B: Physical NMR Double-Bond Evidence (3J, allylic dC, cross-C=C NOESY) ---
    for b_cip, u, v, lu, lv, cip in dbond_info:
        b = mol.GetBondBetweenAtoms(u, v)
        r_sizes = bond_ring_sizes.get(b.GetIdx(), [])
        in_small_ring = any(s <= 7 for s in r_sizes)
        au, av = mol.GetAtomWithIdx(u), mol.GetAtomWithIdx(v)

        # Unspecified acyclic / macrocyclic stereogenic double bond advisory
        if cip is None and b.GetIdx() in pot_double and not in_small_ring:
            advisories.append(
                f"[Stereo-CIP] Stereogenic alkene C{lu}=C{lv} has unspecified E/Z geometry in SMILES (consider encoding '/' and '\\\\')."
            )

        # Gate 6C-2: Impossible small-ring (<=7) trans-alkene
        if in_small_ring:
            for rset in atom_rings:
                if len(rset) <= 7 and u in rset and v in rset:
                    nu_ring = [nb.GetIdx() for nb in au.GetNeighbors() if nb.GetIdx() != v and nb.GetIdx() in rset]
                    nv_ring = [nb.GetIdx() for nb in av.GetNeighbors() if nb.GetIdx() != u and nb.GetIdx() in rset]
                    if len(nu_ring) == 1 and len(nv_ring) == 1:
                        if _bond_pair_is_trans(mol, b, u, nu_ring[0], v, nv_ring[0]) is True:
                            warnings.append(
                                f"[ChemGate-RingStrain] Impossible trans-alkene C{lu}=C{lv} inside {len(rset)}-membered ring (<=7)!"
                            )
                            break

        if in_small_ring or cip is None:
            continue

        # Gate 6B-1: Disubstituted CH=CH 3J_HH check
        if au.GetTotalNumHs() == 1 and av.GetTotalNumHs() == 1:
            hh_trans = _bond_pair_is_trans(mol, b, u, None, v, None)
            ju_list = j_by_lbl.get(lu, [])
            jv_list = j_by_lbl.get(lv, [])
            shared_j = [j1 for j1 in ju_list for j2 in jv_list if abs(j1 - j2) <= 0.6 and 5.0 <= j1 <= 19.5]
            if shared_j and hh_trans is not None:
                max_sj = max(shared_j)
                if 14.0 <= max_sj <= 19.0 and hh_trans is False:
                    warnings.append(
                        f"[Stereo-J] C{lu}=C{lv} has large trans 3J={max_sj:.1f} Hz, "
                        f"but SMILES places H-{lu} and H-{lv} CIS (IUPAC {cip})!"
                    )
                elif max_sj <= 11.5 and max(ju_list + jv_list) < 13.5 and hh_trans is True:
                    warnings.append(
                        f"[Stereo-J] C{lu}=C{lv} has cis 3J={max_sj:.1f} Hz, "
                        f"but SMILES places H-{lu} and H-{lv} TRANS (IUPAC {cip})!"
                    )

        # Gate 6B-2: Trisubstituted CH=C(CH3)(R2) allylic CH3 dC gamma-gauche check
        for ch_idx, q_idx, ch_lbl, q_lbl in ((u, v, lu, lv), (v, u, lv, lu)):
            ach, aq = mol.GetAtomWithIdx(ch_idx), mol.GetAtomWithIdx(q_idx)
            if not (ach.GetTotalNumHs() == 1 and aq.GetTotalNumHs() == 0):
                continue
            r1_nbs = [nb for nb in ach.GetNeighbors() if nb.GetIdx() != q_idx]
            q_nbs = [nb for nb in aq.GetNeighbors() if nb.GetIdx() != ch_idx]
            if len(r1_nbs) != 1 or len(q_nbs) != 2:
                continue
            r1 = r1_nbs[0]
            me_cands = [nb for nb in q_nbs if nb.GetAtomicNum() == 6 and nb.GetTotalNumHs() == 3]
            non_me = [nb for nb in q_nbs if nb not in me_cands]
            if len(me_cands) != 1 or len(non_me) != 1:
                continue
            me_at, r2 = me_cands[0], non_me[0]

            def _is_plain_c(at_obj: Chem.Atom) -> bool:
                if at_obj.GetAtomicNum() != 6:
                    return False
                return not any(
                    bn.GetBondTypeAsDouble() >= 2.0 and bn.GetOtherAtom(at_obj).GetAtomicNum() in (7, 8, 16)
                    for bn in at_obj.GetBonds()
                )

            if not (_is_plain_c(r1) and _is_plain_c(r2)):
                continue
            me_lbl = idx_to_lbl.get(me_at.GetIdx(), "")
            r1_lbl = idx_to_lbl.get(r1.GetIdx(), "")
            if me_lbl not in dc_by_lbl:
                continue
            dc_me = dc_by_lbl[me_lbl]
            me_r1_trans = _bond_pair_is_trans(mol, b, ch_idx, r1.GetIdx(), q_idx, me_at.GetIdx())
            if me_r1_trans is True and dc_me <= 18.5:
                warnings.append(
                    f"[Stereo-dC] Allylic CH3 C-{me_lbl} on C{ch_lbl}=C{q_lbl} has shielded dC={dc_me:.1f} ppm "
                    f"(<=18.5 ppm, gamma-gauche requires CH3 CIS to C-{r1_lbl}), "
                    f"but SMILES places CH3 TRANS to C-{r1_lbl} (IUPAC {cip})!"
                )
            elif me_r1_trans is False and dc_me >= 24.0:
                warnings.append(
                    f"[Stereo-dC] Allylic CH3 C-{me_lbl} on C{ch_lbl}=C{q_lbl} has deshielded dC={dc_me:.1f} ppm "
                    f"(>=24.0 ppm, typical of Z-alkene with CH3 TRANS to C-{r1_lbl}), "
                    f"but SMILES places CH3 CIS to C-{r1_lbl} (IUPAC {cip})!"
                )
            elif me_r1_trans is False and dc_me >= 22.5:
                advisories.append(
                    f"[Stereo-dC] Allylic CH3 C-{me_lbl} on C{ch_lbl}=C{q_lbl} has dC={dc_me:.1f} ppm (22.5-24.0 ppm); verify E/Z geometry."
                )

    # Gate 6B-3: Cross-double-bond rigid-plane NOESY check (works even without compound_name!)
    for item in spec.get("fig1b_noesy", []):
        a1_lbl = _norm_nmr_lbl(item.get("atom1", ""))
        a2_lbl = _norm_nmr_lbl(item.get("atom2", ""))
        if a1_lbl not in norm_lbl_to_idx or a2_lbl not in norm_lbl_to_idx or a1_lbl == a2_lbl:
            continue
        i1, i2 = norm_lbl_to_idx[a1_lbl], norm_lbl_to_idx[a2_lbl]
        h1_s, h2_s = item.get("h1", a1_lbl), item.get("h2", a2_lbl)
        for _bc, u, v, lu, lv, cip in dbond_info:
            if cip is None:
                continue
            b = mol.GetBondBetweenAtoms(u, v)
            u_nbs = {nb.GetIdx() for nb in mol.GetAtomWithIdx(u).GetNeighbors() if nb.GetIdx() != v}
            v_nbs = {nb.GetIdx() for nb in mol.GetAtomWithIdx(v).GetNeighbors() if nb.GetIdx() != u}
            is_trans_noe: Optional[bool] = None
            if i1 == u and i2 in v_nbs and mol.GetAtomWithIdx(u).GetTotalNumHs() == 1:
                is_trans_noe = _bond_pair_is_trans(mol, b, u, None, v, i2)
            elif i2 == u and i1 in v_nbs and mol.GetAtomWithIdx(u).GetTotalNumHs() == 1:
                is_trans_noe = _bond_pair_is_trans(mol, b, u, None, v, i1)
            elif i1 == v and i2 in u_nbs and mol.GetAtomWithIdx(v).GetTotalNumHs() == 1:
                is_trans_noe = _bond_pair_is_trans(mol, b, u, i2, v, None)
            elif i2 == v and i1 in u_nbs and mol.GetAtomWithIdx(v).GetTotalNumHs() == 1:
                is_trans_noe = _bond_pair_is_trans(mol, b, u, i1, v, None)
            elif i1 in u_nbs and i2 in v_nbs:
                is_trans_noe = _bond_pair_is_trans(mol, b, u, i1, v, i2)
            elif i2 in u_nbs and i1 in v_nbs:
                is_trans_noe = _bond_pair_is_trans(mol, b, u, i2, v, i1)
            if is_trans_noe is True:
                warnings.append(
                    f"[Stereo-NOESY] fig1b_noesy asserts {h1_s}<->{h2_s} across C{lu}=C{lv} (IUPAC {cip}), "
                    f"but SMILES places them TRANS (opposite sides of rigid C=C plane)!"
                )

    # Gate 6C-1: Wiseman-Bredt bridgehead double bond check (largest cycle S containing u=v in EACH bridged unit <= 7)
    # Collect all bridged pairs (r1, r2) sharing >=3 atoms; for each double bond on a bridgehead,
    # compute the largest simple cycle size S across {r1, r2, symmetric-diff perimeter} that contains BOTH u and v,
    # then take MIN across all locking bridged units containing u=v so an external macrocycle cannot hide a strained cage <= 7
    # (allows bicyclo[3.3.1]non-1-ene S=8 & taxane S=10; blocks [2.2.1] S=6, [2.2.2] S=6, [3.2.1] S=7 even inside a macrocycle).
    bredt_min_s: dict[int, int] = {}
    bredt_lbls: dict[int, tuple[str, str]] = {}
    for i_r in range(len(atom_rings)):
        for j_r in range(i_r + 1, len(atom_rings)):
            r1, r2 = atom_rings[i_r], atom_rings[j_r]
            shared = r1 & r2
            if len(shared) < 3:
                continue
            union_r = r1 | r2
            bridgeheads = {
                a for a in shared
                if sum(1 for nb in mol.GetAtomWithIdx(a).GetNeighbors() if nb.GetIdx() in union_r) >= 3
            }
            if len(bridgeheads) < 2:
                continue
            perim = (r1 ^ r2) | bridgeheads
            cycles = (r1, r2, perim)
            for _bc, u, v, lu, lv, _cip in dbond_info:
                b_uv = mol.GetBondBetweenAtoms(u, v)
                if not b_uv.IsInRing():
                    continue
                if (u in bridgeheads or v in bridgeheads) and u in union_r and v in union_r:
                    s_cand = max((len(c) for c in cycles if u in c and v in c), default=0)
                    if s_cand > 0:
                        bid = b_uv.GetIdx()
                        bredt_min_s[bid] = min(bredt_min_s[bid], s_cand) if bid in bredt_min_s else s_cand
                        bredt_lbls[bid] = (lu, lv)
    for bid, s_min in bredt_min_s.items():
        if s_min <= 7:
            lu, lv = bredt_lbls[bid]
            warnings.append(
                f"[ChemGate-Bredt] Anti-Bredt bridgehead double bond C{lu}=C{lv} in strained bridged system (Wiseman S={s_min} <= 7)!"
            )

    return warnings, advisories, double_bonds_cip


_J_MULT_INSIDE_RE = re.compile(
    r"(?:\bJ\b|Hz|\b(?:sext(?:et)?|sept[dt]?|quint(?:et)?|pent|hept|ABq|[dtq]{1,5})\b)",
    re.IGNORECASE,
)
_J_MULT_PREFIX_RE = re.compile(
    r"\b(?:sext(?:et)?|sept[dt]?|quint(?:et)?|pent|hept|ABq|[dtq]{1,5})\s*,?\s*$",
    re.IGNORECASE,
)
_J_NON_COUPLING_RE = re.compile(r"\b(?:br\s*s|br\s*m|multiplet|m)\b", re.IGNORECASE)
_J_OVERLAP_WITH_RE = re.compile(r"\boverlap(?:ped)?(?:\s+with\s+[A-Za-z0-9'′’\-]+)?\b", re.IGNORECASE)
_J_ATOM_LOCANT_RE = re.compile(r"\b(?:H[23]?|C|Me)-\d+[′’']?[abαβ]?\b", re.IGNORECASE)
_J_COUPLING_ORD_RE = re.compile(r"\b[1-5]\s*J(?:_[A-Za-z0-9]+|[A-Za-z]{2})?\b")


def _parse_dh_j_constants(dh_text: object) -> list[float]:
    """Parse 1H-1H J coupling constants (1.0..22.0 Hz) from JNP ('d (15.8)', 'dtq (15.4, 7.0, 1.5)') or JMC ('(1H, d, J = 15.8 Hz)') dH strings."""
    s = str(dh_text or "")
    out: list[float] = []
    for m in re.finditer(r"\(([^()]+)\)", s):
        pb = m.group(1)
        prefix = s[: m.start()].rstrip()
        pb_work = _J_OVERLAP_WITH_RE.sub(" ", pb)
        pb_work = _J_ATOM_LOCANT_RE.sub(" ", pb_work)
        pb_work = _J_COUPLING_ORD_RE.sub(" J ", pb_work)
        has_inside = bool(_J_MULT_INSIDE_RE.search(pb_work))
        has_prefix = bool(_J_MULT_PREFIX_RE.search(prefix)) and not bool(_J_NON_COUPLING_RE.search(pb_work))
        if not (has_inside or has_prefix):
            continue
        pb_clean = re.sub(r"\d+(?:\.\d+)?\s*[–-]\s*\d+(?:\.\d+)?", " ", pb_work)
        pb_clean = re.sub(r"\b\d+\s*[Hh]\b", " ", pb_clean)
        for num in re.findall(r"\d+(?:\.\d+)?", pb_clean):
            jv = float(num)
            if 1.0 <= jv <= 22.0:
                out.append(jv)
    return out


def _validate_spec_v2_contract(spec: dict, base_mol: Chem.Mol) -> tuple[list[str], list[str]]:
    """Layer 7: Validate optional spec_v2 fields (spec_schema_version, lifecycle, qc_results).
    100% backward-compatible with legacy v1 specs (returns empty lists when v2 blocks are absent).
    """
    warns: list[str] = []
    advs: list[str] = []

    ver = spec.get("spec_schema_version")
    if ver is not None and (not isinstance(ver, str) or ver not in ("1.0", "2.0")):
        warns.append(f"[SpecContract] Invalid spec_schema_version={ver!r} (expected '1.0' or '2.0').")

    lifecycle = spec.get("lifecycle")
    if lifecycle is not None:
        if not isinstance(lifecycle, dict):
            warns.append("[SpecContract] 'lifecycle' must be a JSON object.")
        else:
            st = lifecycle.get("stage")
            valid_st = ("elucidated", "numbering_locked", "qc_dp4_done", "qc_ecd_done", "pub_finalized")
            if st is not None and st not in valid_st:
                warns.append(f"[SpecContract] Invalid lifecycle.stage={st!r} (expected one of {valid_st}).")
            if lifecycle.get("history") is not None and not isinstance(lifecycle.get("history"), list):
                warns.append("[SpecContract] 'lifecycle.history' must be a list.")

    qc = spec.get("qc_results")
    if qc is None:
        return warns, advs
    if not isinstance(qc, dict):
        warns.append("[SpecContract] 'qc_results' must be a JSON object.")
        return warns, advs

    cver = qc.get("contract_version")
    if cver is not None and str(cver) != "1.0":
        warns.append(f"[SpecContract] Unsupported qc_results.contract_version={cver!r} (expected '1.0').")

    raw_base_m = Chem.MolFromSmiles(str(spec.get("smiles") or "")) if spec.get("smiles") else None
    base_map_set = {a.GetAtomMapNum() for a in raw_base_m.GetAtoms() if a.GetAtomMapNum()} if raw_base_m is not None else set()
    m_base = Chem.Mol(base_mol)
    for a in m_base.GetAtoms():
        a.SetAtomMapNum(0)
    base_formula = str(spec.get("formula") or "").strip() or rdMolDescriptors.CalcMolFormula(m_base)
    base_conn = Chem.MolToSmiles(m_base, isomericSmiles=False, canonical=True)
    base_iso = Chem.MolToSmiles(m_base, isomericSmiles=True, canonical=True)

    def _chk_smi(tag: str, val: object, check_stereo_adv: bool = False) -> None:
        if not val:
            return
        if not isinstance(val, str):
            warns.append(f"[SpecContract] {tag} must be a SMILES string.")
            return
        qm = Chem.MolFromSmiles(val)
        if qm is None:
            warns.append(f"[SpecContract] {tag} is not a valid RDKit SMILES: {val!r}")
            return
        q_maps = {a.GetAtomMapNum() for a in qm.GetAtoms() if a.GetAtomMapNum()}
        for a in qm.GetAtoms():
            a.SetAtomMapNum(0)
        qf = rdMolDescriptors.CalcMolFormula(qm)
        qconn = Chem.MolToSmiles(qm, isomericSmiles=False, canonical=True)
        if base_formula and qf != base_formula:
            warns.append(f"[SpecContract] {tag} formula mismatch: QC gives {qf}, spec expects {base_formula}!")
        elif qconn != base_conn:
            warns.append(f"[SpecContract] {tag} heavy-atom connectivity differs from spec['smiles'] (must only refine stereochemistry)!")
        elif base_map_set and q_maps != base_map_set:
            warns.append(f"[SpecContract] {tag} atom-map set mismatch (expected {len(base_map_set)} map numbers, got {len(q_maps)})!")
        elif check_stereo_adv and Chem.MolToSmiles(qm, isomericSmiles=True, canonical=True) != base_iso:
            advs.append(f"[SpecContract] spec['smiles'] stereochemistry differs from {tag} (e.g. --keep-smiles was used); verify 2D/3D consistency.")

    def _chk_pct(tag: str, val: object, allow_none: bool = True) -> bool:
        if val is None:
            if not allow_none:
                warns.append(f"[SpecContract] {tag} must be a finite number in [0, 100], got None.")
                return False
            return True
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not (math.isfinite(float(val)) and 0.0 <= float(val) <= 100.0):
            warns.append(f"[SpecContract] {tag}={val!r} must be a number in [0, 100].")
            return False
        return True

    dp4 = qc.get("dp4")
    if dp4 is not None:
        if not isinstance(dp4, dict):
            warns.append("[SpecContract] 'qc_results.dp4' must be a JSON object.")
        else:
            bank = dp4.get("bank")
            if bank is not None and bank not in ("QM", "xTB", "MM"):
                warns.append(f"[SpecContract] Invalid qc_results.dp4.bank={bank!r} (expected 'QM', 'xTB', or 'MM').")
            _chk_pct("qc_results.dp4.winner_full_prob_pct", dp4.get("winner_full_prob_pct"))
            _chk_pct("qc_results.dp4.dft_lowest_boltzmann_pct", dp4.get("dft_lowest_boltzmann_pct"))
            all_p = dp4.get("all_isomers_prob_pct")
            if all_p is not None:
                if not isinstance(all_p, dict):
                    warns.append("[SpecContract] 'qc_results.dp4.all_isomers_prob_pct' must be a dict.")
                else:
                    v_nums = []
                    for k, v in all_p.items():
                        if _chk_pct(f"qc_results.dp4.all_isomers_prob_pct[{k}]", v, allow_none=False):
                            v_nums.append(float(v))
                    if len(v_nums) >= 2 and len(v_nums) == len(all_p) and not (98.5 <= sum(v_nums) <= 101.5):
                        warns.append(f"[SpecContract] qc_results.dp4.all_isomers_prob_pct sums to {sum(v_nums):.2f}% (expected ~100%).")
                    win_k = dp4.get("winner_isomer_id")
                    if win_k and all_p and str(win_k) not in {str(k) for k in all_p.keys()}:
                        warns.append(f"[SpecContract] qc_results.dp4.winner_isomer_id={win_k!r} not in all_isomers_prob_pct keys.")
            _chk_smi("qc_results.dp4.winner_smiles_mapped", dp4.get("winner_smiles_mapped"), check_stereo_adv=not bool(isinstance(qc.get("ecd"), dict) and qc["ecd"].get("completed")))

    ecd = qc.get("ecd")
    if ecd is not None:
        if not isinstance(ecd, dict):
            warns.append("[SpecContract] 'qc_results.ecd' must be a JSON object.")
        else:
            ae = ecd.get("assigned_enantiomer")
            if ae is not None and ae not in ("primary", "enantiomer", "unassigned"):
                warns.append(f"[SpecContract] Invalid qc_results.ecd.assigned_enantiomer={ae!r}.")
            cos_v = ecd.get("cosine_similarity")
            if cos_v is not None and (isinstance(cos_v, bool) or not isinstance(cos_v, (int, float)) or not (math.isfinite(float(cos_v)) and -1.0 <= float(cos_v) <= 1.0)):
                warns.append(f"[SpecContract] qc_results.ecd.cosine_similarity={cos_v!r} must be in [-1.0, 1.0].")
            _chk_pct("qc_results.ecd.dft_lowest_boltzmann_pct", ecd.get("dft_lowest_boltzmann_pct"))
            _chk_smi("qc_results.ecd.assigned_smiles_mapped", ecd.get("assigned_smiles_mapped"), check_stereo_adv=(ae in ("primary", "enantiomer")))

    d3d = qc.get("dft_3d_conformer")
    if d3d is not None:
        if not isinstance(d3d, dict):
            warns.append("[SpecContract] 'qc_results.dft_3d_conformer' must be a JSON object.")
        else:
            if d3d.get("source_stage") is not None and d3d.get("source_stage") not in ("dp4", "ecd", "opt"):
                warns.append(f"[SpecContract] Invalid qc_results.dft_3d_conformer.source_stage={d3d.get('source_stage')!r}.")
            _chk_pct("qc_results.dft_3d_conformer.boltzmann_pct", d3d.get("boltzmann_pct"))
            for tag_p in ("xyz_path", "mol_path"):
                vp = d3d.get(tag_p)
                if vp and isinstance(vp, str) and not os.path.isfile(vp):
                    advs.append(f"[SpecContract] qc_results.dft_3d_conformer.{tag_p} not found locally: {vp}")

    return warns, advs


def cmd_validate(spec: dict, out_dir: Path, strict_exit: bool = False) -> dict:
    mol, lbl_to_idx = build_labeled_mol(spec)
    norm_lbl_to_idx = {_norm_nmr_lbl(k): v for k, v in lbl_to_idx.items()}
    idx_to_lbl = {v: _norm_nmr_lbl(k) for k, v in lbl_to_idx.items()}
    dmat = Chem.GetDistanceMatrix(mol)

    calc_formula = rdMolDescriptors.CalcMolFormula(mol)
    n_rings_sssr = mol.GetRingInfo().NumRings()
    n_rings_euler = mol.GetNumBonds() - mol.GetNumAtoms() + len(Chem.GetMolFrags(mol))
    n_rings_calc = n_rings_euler
    rows = spec["rows"]
    carbon_rows = [r for r in rows if r.get("dC") is not None]
    nonprot_labels = {_norm_nmr_lbl(r["pos"]) for r in rows if str(r.get("ctype", "")).strip().upper() == "C"}
    fig1a_hmbc_cur = spec.setdefault("fig1a_hmbc", [])
    fig1a_cosy_cur = spec.setdefault("fig1a_cosy", [])
    fig1b_noesy_cur = spec.setdefault("fig1b_noesy", [])
    hmbc_targets = {_norm_nmr_lbl(dst) for _, dst in fig1a_hmbc_cur}
    unlocked_nonprot = sorted(nonprot_labels - hmbc_targets) if fig1a_hmbc_cur else []

    warnings = []
    advisories = []

    # --- Layer 0: Formula, ring count (accept Euler circuit rank OR RDKit symmSSSR for bridged systems), quaternary HMBC lock ---
    if calc_formula != spec["formula"]:
        warnings.append(f"Formula mismatch: SMILES gives {calc_formula}, spec says {spec['formula']}")
    if spec.get("rings") is not None and spec["rings"] not in (n_rings_euler, n_rings_sssr):
        warnings.append(f"Ring count mismatch: SMILES has {n_rings_euler} rings (SSSR {n_rings_sssr}), spec says {spec['rings']}")
    if unlocked_nonprot:
        warnings.append(f"Nonprotonated carbons not locked by fig1a_hmbc: {unlocked_nonprot}")
    for src, dst in fig1a_hmbc_cur:
        sn, dn = _norm_nmr_lbl(src), _norm_nmr_lbl(dst)
        if sn not in norm_lbl_to_idx:
            warnings.append(f"HMBC donor '{src}' not found in SMILES atom labels")
        if dn not in norm_lbl_to_idx:
            warnings.append(f"HMBC target '{dst}' not found in SMILES atom labels")

    # --- Layer 1 & 2: Carbon label mapping, ctype vs RDKit H-count, and dC vs heteroatom/unsaturation ---
    ctype_expected_h = {"C": 0, "CH": 1, "CH2": 2, "CH3": 3}
    covered_c_idxs: set[int] = set()
    for r in carbon_rows:
        pos_raw = str(r.get("pos", "")).strip()
        dC_raw = r.get("dC")
        try:
            dC_val = float(dC_raw)
        except Exception:
            dC_val = None
        ct_raw = str(r.get("ctype") or "").strip()
        ct_norm = re.sub(r"^\d+\s*[×xX]\s*", "", ct_raw).replace("₂", "2").replace("₃", "3").upper().strip()
        exp_h = ctype_expected_h.get(ct_norm)

        toks = _split_row_pos_labels(pos_raw, norm_lbl_to_idx)
        for tok in toks:
            if tok not in norm_lbl_to_idx:
                warnings.append(
                    f"[AtomMap] Carbon row pos='{pos_raw}' (token='{tok}', dC={dC_raw}, {ct_raw}) "
                    f"not found in SMILES atom_map_to_label!"
                )
                continue
            aidx = norm_lbl_to_idx[tok]
            at = mol.GetAtomWithIdx(aidx)
            if at.GetAtomicNum() != 6:
                warnings.append(
                    f"[AtomMap] Carbon row pos='{pos_raw}' (token='{tok}') maps to non-carbon element "
                    f"'{at.GetSymbol()}' in SMILES!"
                )
                continue
            covered_c_idxs.add(aidx)
            actual_h = at.GetTotalNumHs()
            if exp_h is not None and actual_h != exp_h:
                warnings.append(
                    f"[Multiplicity] pos='{tok}' (dC={dC_raw}): Table says '{ct_raw}' ({exp_h}H), "
                    f"but mapped SMILES atom has {actual_h}H — check atom_map_to_label!"
                )
            if dC_val is not None:
                is_unsat = at.GetIsAromatic() or any(b.GetBondTypeAsDouble() >= 2.0 for b in at.GetBonds())
                is_carbonyl = any(
                    b.GetBondTypeAsDouble() >= 2.0 and b.GetOtherAtom(at).GetAtomicNum() in (7, 8, 16)
                    for b in at.GetBonds()
                )
                has_hetero_nb = any(nb.GetAtomicNum() in (7, 8, 9, 15, 16, 17, 35, 53) for nb in at.GetNeighbors())
                has_o_nb = any(nb.GetAtomicNum() == 8 for nb in at.GetNeighbors())
                # Count directly bonded carbonyl / non-aromatic sp2 C-O/N neighbors (JACS Rule S5):
                # 1,3-dicarbonyl / beta-ketoimide sp3 carbons (e.g. spiro C(=O)-C-C(=O) at 72-78 ppm) are exempt <82 ppm.
                n_co_nbs = sum(
                    1 for nb in at.GetNeighbors()
                    if nb.GetAtomicNum() == 6 and (
                        any(
                            b.GetBondTypeAsDouble() >= 2.0 and b.GetOtherAtom(nb).GetAtomicNum() in (7, 8, 16)
                            for b in nb.GetBonds()
                        )
                        or (
                            (not nb.GetIsAromatic())
                            and any(b.GetBondTypeAsDouble() >= 2.0 for b in nb.GetBonds())
                            and any(w.GetAtomicNum() in (7, 8) for w in nb.GetNeighbors())
                        )
                    )
                )
                if (not is_unsat) and dC_val >= 72.0 and (not has_hetero_nb):
                    if n_co_nbs >= 2 and dC_val < 82.0:
                        advisories.append(
                            f"[ChemEnv] C-{tok} (dC={dC_val} ppm): downfield 1,3-dicarbonyl sp3 carbon "
                            f"(bonded to {n_co_nbs} carbonyl/sp2-EWG carbons, <82 ppm) — exempt from heteroatom hard-block; verify assignment."
                        )
                    else:
                        warnings.append(
                            f"[ChemEnv] C-{tok} (dC={dC_val} ppm): downfield sp3 carbon (>=72 ppm) has NO bonded "
                            f"heteroatom (O/N/hal) in SMILES — likely swapped with an oxygenated carbon!"
                        )
                if dC_val >= 165.0 and (not is_unsat):
                    warnings.append(
                        f"[ChemEnv] C-{tok} (dC={dC_val} ppm): >=165 ppm resonance mapped to saturated sp3 carbon!"
                    )
                if is_carbonyl and dC_val <= 145.0:
                    warnings.append(
                        f"[ChemEnv] C-{tok} (dC={dC_val} ppm): C=O/C=N carbonyl atom in SMILES cannot have dC <= 145 ppm!"
                    )
                if (not is_unsat) and has_o_nb and dC_val <= 38.0:
                    warnings.append(
                        f"[ChemEnv] C-{tok} (dC={dC_val} ppm): O-bonded sp3 carbon in SMILES cannot have dC <= 38 ppm!"
                    )
                elif (not is_unsat) and has_o_nb and dC_val <= 42.0:
                    advisories.append(
                        f"[ChemEnv] C-{tok} (dC={dC_val} ppm): unusually upfield O-bonded sp3 carbon (38-42 ppm; plausible for strained epoxide) — double-check assignment."
                    )

    if carbon_rows:
        orphan_c = [
            idx_to_lbl.get(at.GetIdx(), f"idx{at.GetIdx()}")
            for at in mol.GetAtoms()
            if at.GetAtomicNum() == 6 and at.GetIdx() not in covered_c_idxs
        ]
        if orphan_c:
            warnings.append(
                f"[AtomMap] Orphan SMILES carbon(s) not matched by any Table 1 row: {orphan_c[:10]} "
                f"(check atom_map_to_label for typos or swapped labels!)"
            )

    # --- Layer 3: COSY covalent bond connectivity audit ---
    cosy_d2: list[str] = []
    cosy_bad: list[str] = []
    for pair in fig1a_cosy_cur:
        if len(pair) != 2:
            continue
        a, b = _norm_nmr_lbl(pair[0]), _norm_nmr_lbl(pair[1])
        if a not in norm_lbl_to_idx or b not in norm_lbl_to_idx:
            warnings.append(f"[COSY] Atom label missing in SMILES atom_map_to_label: {pair}")
            continue
        d_hb = int(round(float(dmat[norm_lbl_to_idx[a]][norm_lbl_to_idx[b]])))
        if d_hb == 0 or d_hb >= 3:
            cosy_bad.append(f"{a}-{b}(d={d_hb})")
        elif d_hb == 2:
            cosy_d2.append(f"{a}-{b}")
    if cosy_bad:
        warnings.append(
            f"[COSY] Non-adjacent COSY pair(s) >=3 heavy-atom bonds apart (impossible for 1H-1H COSY; "
            f"likely atom_map_to_label scramble): {cosy_bad[:8]}"
        )
    if len(cosy_d2) >= 3 or (len(fig1a_cosy_cur) >= 4 and len(cosy_d2) / max(1, len(fig1a_cosy_cur)) > 0.20):
        warnings.append(
            f"[COSY] Too many non-vicinal COSY pairs (d_heavy=2): {cosy_d2[:8]} — "
            f"likely atom_map_to_label mismatch!"
        )
    elif cosy_d2:
        advisories.append(f"Long-range 4J COSY pair(s) detected (d_heavy=2): {cosy_d2}")

    # --- Layer 4: HMBC 2J/3J topological distance audit (fig1a_hmbc + rows[*].hmbc_all) ---
    fig1a_hmbc_far: list[str] = []
    for src, dst in fig1a_hmbc_cur:
        sn, dn = _norm_nmr_lbl(src), _norm_nmr_lbl(dst)
        if sn in norm_lbl_to_idx and dn in norm_lbl_to_idx:
            d_hb = int(round(float(dmat[norm_lbl_to_idx[sn]][norm_lbl_to_idx[dn]])))
            if d_hb >= 4:
                fig1a_hmbc_far.append(f"{src}->{dst}({d_hb+1}J)")
    if fig1a_hmbc_far:
        warnings.append(
            f"[HMBC] fig1a_hmbc contains >=5J correlations (d_heavy>=4), likely atom_map_to_label error: {fig1a_hmbc_far[:8]}"
        )

    hmbc_all_total = 0
    hmbc_all_ge4: list[str] = []
    hmbc_all_d3_unmarked: list[str] = []
    for r in rows:
        pos_raw = str(r.get("pos", "")).strip()
        src_toks = [t for t in _split_row_pos_labels(pos_raw, norm_lbl_to_idx) if t in norm_lbl_to_idx]
        if not src_toks:
            continue
        dst_items = _parse_hmbc_target_tokens(r.get("hmbc_all", ""))
        for dst_tok, is_lr in dst_items:
            if dst_tok not in norm_lbl_to_idx:
                continue
            # For symmetric paired rows (e.g. 5'/9'), use minimum bond distance across the equivalent carbons
            d_min = min(int(round(float(dmat[norm_lbl_to_idx[st]][norm_lbl_to_idx[dst_tok]]))) for st in src_toks)
            if d_min == 0:
                continue
            hmbc_all_total += 1
            if d_min >= 4 and not is_lr:
                hmbc_all_ge4.append(f"{pos_raw}->{dst_tok}({d_min+1}J)")
            elif d_min == 3 and not is_lr:
                hmbc_all_d3_unmarked.append(f"{pos_raw}->{dst_tok}(4J)")
    if len(hmbc_all_ge4) >= 2:
        warnings.append(
            f"[HMBC] {len(hmbc_all_ge4)} entries in rows[*].hmbc_all are >=5J (d_heavy>=4), strongly indicating "
            f"atom_map_to_label scramble: {hmbc_all_ge4[:8]}"
        )
    n_ge3_unmarked = len(hmbc_all_ge4) + len(hmbc_all_d3_unmarked)
    if hmbc_all_total >= 10 and n_ge3_unmarked >= 4 and (n_ge3_unmarked / hmbc_all_total) > 0.22:
        sample_lr = (hmbc_all_ge4 + hmbc_all_d3_unmarked)[:8]
        warnings.append(
            f"[HMBC] {n_ge3_unmarked}/{hmbc_all_total} ({100.0*n_ge3_unmarked/hmbc_all_total:.0f}%) HMBC correlations "
            f"in hmbc_all are >=4J (d_heavy>=3): {sample_lr} — check atom_map_to_label for ring flips/swaps!"
        )

    # --- Layer 5: NOESY atom existence & alpha/beta face-vs-category consistency ---
    for item in fig1b_noesy_cur:
        a1 = _norm_nmr_lbl(item.get("atom1", ""))
        a2 = _norm_nmr_lbl(item.get("atom2", ""))
        h1, h2 = item.get("h1", a1), item.get("h2", a2)
        if a1 not in norm_lbl_to_idx:
            warnings.append(f"[NOESY] atom1='{item.get('atom1')}' ({h1}<->{h2}) not found in SMILES atom_map_to_label!")
        if a2 not in norm_lbl_to_idx:
            warnings.append(f"[NOESY] atom2='{item.get('atom2')}' ({h1}<->{h2}) not found in SMILES atom_map_to_label!")
        f1 = str(item.get("h1_face", "")).strip().lower()
        f2 = str(item.get("h2_face", "")).strip().lower()
        cat = str(item.get("category", "")).strip().lower()
        if cat not in ("alpha", "beta", "interdomain"):
            warnings.append(f"[NOESY] Invalid category='{item.get('category')}' for {h1}<->{h2} (must be 'alpha', 'beta', or 'interdomain')!")
        elif f1 in ("alpha", "α") and f2 in ("alpha", "α") and cat == "beta":
            warnings.append(
                f"[NOESY] Face/category conflict for {h1}<->{h2}: h1_face='alpha' & h2_face='alpha' "
                f"but category='beta' — must be 'alpha' (or 'interdomain')!"
            )
        elif f1 in ("beta", "β") and f2 in ("beta", "β") and cat == "alpha":
            warnings.append(
                f"[NOESY] Face/category conflict for {h1}<->{h2}: h1_face='beta' & h2_face='beta' "
                f"but category='alpha' — must be 'beta' (or 'interdomain')!"
            )

    # --- Layer 6: IUPAC-2013 CIP E/Z & R/S, olefin physics (3J / dC / cross-C=C NOESY), Bredt & ring-strain gates ---
    l6_warns, l6_advs, dbonds_cip = _audit_stereo_and_chem_gates(mol, spec, norm_lbl_to_idx, idx_to_lbl)
    warnings.extend(l6_warns)
    advisories.extend(l6_advs)

    # --- Layer 7: Optional spec_v2 / qc_results bridge contract integrity check ---
    l7_warns, l7_advs = _validate_spec_v2_contract(spec, mol)
    warnings.extend(l7_warns)
    advisories.extend(l7_advs)

    cosy_set_v = {frozenset((_norm_nmr_lbl(x[0]), _norm_nmr_lbl(x[1]))) for x in fig1a_cosy_cur if len(x) == 2}
    redundant_2bond = [
        f"{s}->{d}" for s, d in fig1a_hmbc_cur
        if frozenset((_norm_nmr_lbl(s), _norm_nmr_lbl(d))) in cosy_set_v and _norm_nmr_lbl(d) not in nonprot_labels
    ]
    if redundant_2bond:
        advisories.append(f"HMBC arrows overlapping existing COSY bold bonds (safe to trim from Fig 1A): {redundant_2bond[:10]}")
    if len(fig1a_hmbc_cur) > 22:
        advisories.append(
            f"fig1a_hmbc has {len(fig1a_hmbc_cur)} arrows (>22); for maximum clarity keep 12-18 key diagnostic HMBCs (all nonprotonated carbons + ring junctions) on Fig 1A and keep the full list in Table 1/Excel."
        )

    report = {
        "ok": len(warnings) == 0,
        "spec_schema_version": str(spec.get("spec_schema_version") or "1.0"),
        "has_qc_results": isinstance(spec.get("qc_results"), dict),
        "compound_id": spec["compound_id"],
        "formula_spec": spec["formula"],
        "formula_smiles": calc_formula,
        "rings_smiles": n_rings_calc,
        "carbon_rows": len(carbon_rows),
        "nonprotonated_carbons": sorted(nonprot_labels),
        "unlocked_nonprotonated": unlocked_nonprot,
        "cosy_count": len(fig1a_cosy_cur),
        "hmbc_count": len(fig1a_hmbc_cur),
        "hmbc_all_checked": hmbc_all_total,
        "noesy_count": len(fig1b_noesy_cur),
        "double_bonds_cip": dbonds_cip,
        "warnings": warnings,
        "advisories": advisories,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    rep_path = bdir(out_dir) / f"{safe_id(spec['compound_id'])}_validation_report.json"
    rep_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[validate] ok={report['ok']} | formula={calc_formula} | rings={n_rings_calc} | "
          f"COSY={report['cosy_count']} HMBC={report['hmbc_count']} (pool={hmbc_all_total}) NOESY={report['noesy_count']} | report={rep_path}")
    if warnings:
        for w in warnings:
            print("  WARNING:", w)
    if advisories:
        for adv in advisories:
            print("  ADVISORY:", adv)
    if strict_exit and not report["ok"]:
        raise SystemExit(
            f"ERROR [validate-gate]: {len(warnings)} chemical integrity error(s) detected in spec.json! "
            f"Run 'inspect-smiles' to verify exact heavy-atom map indices, fix atom_map_to_label / Table 1 / "
            f"COSY / HMBC / NOESY categories in spec.json, and re-run validate until ok=True."
        )
    return report


# ==============================================================================
# SUBCOMMAND 2: BUILD-EXCEL (JNP/JACS 3-LINE TABLE + 10-COL AUDIT SHEET)
# ==============================================================================
def cmd_build_excel(spec: dict, out_dir: Path, style_name: str, preset: dict) -> Path:
    import openpyxl
    from openpyxl.styles import Font, Alignment, Border, Side, PatternFill
    from openpyxl.cell.rich_text import CellRichText, TextBlock
    from openpyxl.cell.text import InlineFont

    out_dir.mkdir(parents=True, exist_ok=True)
    cid = spec["compound_id"]
    rows = spec["rows"]

    # Build Fig 1A HMBC & Fig 1B NOESY reverse maps directly from spec
    hmbc_by_pos: dict[str, list[str]] = {}
    for src, dst in spec["fig1a_hmbc"]:
        hmbc_by_pos.setdefault(src, []).append(f"C-{dst}")
    noesy_by_pos: dict[str, list[str]] = {}
    cat_tag = {"beta": "β", "alpha": "α", "interdomain": "Interdomain"}
    for n in spec["fig1b_noesy"]:
        tag = cat_tag.get(n["category"], n["category"])
        dist_s = f"{n['dist_angstrom']:.2f} Å, " if n.get("dist_angstrom") else ""
        p1 = re.sub(r"^H3?-?", "", n["h1"])
        p2 = re.sub(r"^H3?-?", "", n["h2"])
        noesy_by_pos.setdefault(p1, []).append(f"{n['h2']} ({dist_s}{tag})")
        noesy_by_pos.setdefault(p2, []).append(f"{n['h1']} ({dist_s}{tag})")

    def rt(*parts):
        blocks = []
        for p in parts:
            if isinstance(p, str):
                blocks.append(TextBlock(InlineFont(rFont="Times New Roman", sz=10), p))
            else:
                txt = p[0]; b = p[1] if len(p) > 1 else False; it = p[2] if len(p) > 2 else False
                va = p[3] if len(p) > 3 else None; sz = p[4] if len(p) > 4 else 10
                blocks.append(TextBlock(InlineFont(rFont="Times New Roman", sz=sz, b=b, i=it, vertAlign=va), txt))
        return CellRichText(*blocks)

    def fmt_dc(val, ct, sup=None):
        if val is None: return ""
        parts = [f"{val:.1f}, "]
        if ct == "CH2": parts += ["CH", ("2", False, False, "subscript")]
        elif ct == "CH3": parts += ["CH", ("3", False, False, "subscript")]
        else: parts += [ct or ""]
        if sup: parts += [(sup, False, True, "superscript")]
        return rt(*parts)

    wb = openpyxl.Workbook()
    ws1 = wb.active
    ws1.title = "Table 1_Journal"
    thin = Side(style="thin", color="000000")
    med = Side(style="medium", color="000000")
    fill_hdr = PatternFill(start_color="F2F2F2", end_color="F2F2F2", fill_type="solid")
    font_reg = Font(name="Times New Roman", size=10)
    font_hdr = Font(name="Times New Roman", size=10, bold=True)

    solv = spec["solvent"]
    ws1.merge_cells("A1:C1")
    ws1["A1"] = rt(
        ("Table 1. ", True, False, None, 10.5),
        ("1", True, False, "superscript", 10.5),
        (f"H ({spec['freq_h_mhz']} MHz) and ", True, False, None, 10.5),
        ("13", True, False, "superscript", 10.5),
        (f"C ({spec['freq_c_mhz']} MHz) NMR Spectroscopic Data for ", True, False, None, 10.5),
        (f"{cid}", True, False, None, 10.5),
        (f" in {solv} (", True, False, None, 10.5),
        ("δ", True, True, None, 10.5),
        (" in ppm, ", True, False, None, 10.5),
        ("J", True, True, None, 10.5),
        (" in Hz)", True, False, None, 10.5),
    )
    ws1["A1"].alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
    ws1.row_dimensions[1].height = 24

    ws1.merge_cells("A2:A3"); ws1.merge_cells("B2:C2")
    ws1["A2"] = "position"; ws1["A2"].font = font_hdr; ws1["A2"].alignment = Alignment(horizontal="center", vertical="center")
    ws1["B2"] = rt((f"{cid}", True, False), ("a", False, True, "superscript"))
    ws1["B2"].alignment = Alignment(horizontal="center", vertical="center")
    ws1["B3"] = rt(("δ", False, True), ("C", False, False, "subscript"), (", type", False, False))
    ws1["C3"] = rt(("δ", False, True), ("H", False, False, "subscript"), (" (", False, False), ("J", False, True), (" in Hz)", False, False))
    ws1["B3"].alignment = Alignment(horizontal="center", vertical="center")
    ws1["C3"].alignment = Alignment(horizontal="center", vertical="center")
    for r in (2, 3):
        ws1.row_dimensions[r].height = 19
        for c in range(1, 4): ws1.cell(r, c).fill = fill_hdr
    ws1["A2"].border = Border(top=med)
    ws1["B2"].border = Border(top=med, bottom=thin); ws1["C2"].border = Border(top=med, bottom=thin)
    for c in range(1, 4): ws1.cell(3, c).border = Border(bottom=thin)

    cur_r = 4
    for item in rows:
        pos_disp = item["pos"].replace("'", "′")
        cA = ws1.cell(cur_r, 1, pos_disp); cA.font = font_reg; cA.alignment = Alignment(horizontal="center", vertical="center")
        cB = ws1.cell(cur_r, 2); cB.value = fmt_dc(item.get("dC"), item.get("ctype"), item.get("c_footnote"))
        if isinstance(cB.value, str): cB.font = font_reg
        cB.alignment = Alignment(horizontal="center", vertical="center")
        cC = ws1.cell(cur_r, 3)
        h_fn = item.get("h_footnote")
        cC.value = rt(item["dH"], (h_fn, False, True, "superscript")) if (h_fn and item["dH"] != "—") else item["dH"]
        if isinstance(cC.value, str): cC.font = font_reg
        cC.alignment = Alignment(horizontal="left", vertical="center")
        ws1.row_dimensions[cur_r].height = 17.5
        cur_r += 1
    for c in range(1, 4): ws1.cell(cur_r - 1, c).border = Border(bottom=med)

    fns = spec.get("footnotes") or {"a": f"Recorded in {solv} ({spec['freq_h_mhz']} MHz for 1H, {spec['freq_c_mhz']} MHz for 13C)."}
    for idx_f, (k_f, txt_f) in enumerate(fns.items()):
        rf = cur_r + idx_f
        ws1.merge_cells(start_row=rf, start_column=1, end_row=rf, end_column=3)
        cell = ws1.cell(rf, 1, rt((k_f, False, True, "superscript", 9), (txt_f, False, False, None, 9)))
        cell.alignment = Alignment(horizontal="left", vertical="top", wrap_text=True)
        ws1.row_dimensions[rf].height = 26

    ws1.column_dimensions["A"].width = 13; ws1.column_dimensions["B"].width = 18; ws1.column_dimensions["C"].width = 34

    # Sheet 2: 10-column Single-Source Audit
    ws2 = wb.create_sheet("2D_NMR_Complete_Audit")
    ws2.merge_cells("A1:J1")
    ws2["A1"] = f"{cid} Single-Source 1D/2D NMR Audit ({style_name}, {spec['freq_h_mhz']}/{spec['freq_c_mhz']} MHz, {solv})"
    ws2["A1"].font = Font(name="Times New Roman", size=11, bold=True)
    ws2.row_dimensions[1].height = 24
    headers2 = [
        "Position", "CIF/Map Label", "δC (ppm)", "Type", "δH (mult, J in Hz)",
        "¹H–¹H COSY", "All Observed HMBC", "Fig 1A Arrows (HMBC)", "All Observed NOESY", "Fig 1B NOESY (3-Color)"
    ]
    fill_h2 = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
    fill_sync = PatternFill(start_color="E8F4EA", end_color="E8F4EA", fill_type="solid")
    ws2.row_dimensions[2].height = 28
    for c, h in enumerate(headers2, 1):
        cell = ws2.cell(2, c, h); cell.font = Font(name="Times New Roman", size=9.5, bold=True)
        cell.fill = fill_sync if c in (8, 10) else fill_h2
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = Border(top=med, bottom=thin, left=thin, right=thin)

    r2 = 3
    for item in rows:
        pos = item["pos"]; parent = re.sub(r"[ab]$", "", pos)
        f1a = ", ".join(hmbc_by_pos.get(pos, hmbc_by_pos.get(parent, []))) or "—"
        f1b = "; ".join(noesy_by_pos.get(pos, [])) or "—"
        vals = [
            pos.replace("'", "′") + (f" ({item['subpos']})" if item.get("subpos") else ""),
            item.get("cif_label", ""),
            round(item["dC"], 1) if item.get("dC") is not None else "",
            item.get("ctype") or "",
            item["dH"],
            (item.get("cosy") or "—").replace("'", "′"),
            (item.get("hmbc_all") or "—").replace("'", "′"),
            f1a.replace("'", "′"),
            (item.get("noesy_all") or "—").replace("'", "′"),
            f1b.replace("'", "′"),
        ]
        for c, v in enumerate(vals, 1):
            cell = ws2.cell(r2, c, v)
            cell.font = Font(name="Times New Roman", size=9.5, bold=(c in (8, 10) and v != "—"))
            cell.alignment = Alignment(horizontal="center" if c <= 4 else "left", vertical="center", wrap_text=True)
            cell.border = Border(bottom=Side(style="hair", color="BFBFBF"), left=thin, right=thin)
            if c == 3 and isinstance(v, float): cell.number_format = "0.0"
        ws2.row_dimensions[r2].height = 22
        r2 += 1
    for c in range(1, 11): ws2.cell(r2 - 1, c).border = Border(bottom=med, left=thin, right=thin)
    for idx_w, w in enumerate([13, 12, 11, 10, 24, 18, 26, 22, 28, 30], 1):
        ws2.column_dimensions[openpyxl.utils.get_column_letter(idx_w)].width = w
    ws2.freeze_panes = "A3"

    out_xlsx = out_dir / f"{safe_id(cid)}_NMR_Table.xlsx"
    wb.save(out_xlsx)
    print(f"[build-excel] Saved {out_xlsx} ({out_xlsx.stat().st_size} B)")
    return out_xlsx


# ==============================================================================
# SUBCOMMAND 3: BUILD-FIG1A (STRICT ACS 1996 14.4 PT + AUTO-DECONFLICT HMBC)
# ==============================================================================
def bezier_pts(p0, p3, bulge, ts, te, n=27):
    dv = p3 - p0; L = np.linalg.norm(dv)
    if L < 1e-6: return p0, p0, p3, p3, np.tile(p0, (n, 1))
    u = dv / L; norm = np.array([u[1], -u[0]])
    mid = 0.5 * (p0 + p3)
    Q = mid + (1.35 * bulge) * norm
    t0 = Q - p0; t0 /= (np.linalg.norm(t0) + 1e-9)
    t3 = Q - p3; t3 /= (np.linalg.norm(t3) + 1e-9)
    s0 = p0 + t0 * min(ts, 0.28 * L)
    s3 = p3 + t3 * min(te, 0.28 * L)
    c1 = s0 + 0.62 * (Q - s0)
    c2 = s3 + 0.62 * (Q - s3)
    t_arr = np.linspace(0.0, 1.0, n)
    arr = np.array([((1 - t) ** 3) * s0 + 3 * ((1 - t) ** 2) * t * c1 + 3 * (1 - t) * (t ** 2) * c2 + (t ** 3) * s3 for t in t_arr])
    return s0, c1, c2, s3, arr


def _segments_intersect(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray, eps: float = 1e-6) -> bool:
    """Strict 2D open-segment intersection test (excludes shared endpoints)."""
    def ccw(p1, p2, p3):
        return (p2[0] - p1[0]) * (p3[1] - p1[1]) - (p2[1] - p1[1]) * (p3[0] - p1[0])
    d1, d2 = ccw(a, b, c), ccw(a, b, d)
    d3, d4 = ccw(c, d, a), ccw(c, d, b)
    return (d1 * d2 < -eps) and (d3 * d4 < -eps)


def _audit_2d_layout(pts: dict[str, np.ndarray], bonds: list, elems: dict[str, int],
                     mol=None, bond_len: float = 14.4) -> dict:
    """Quantitative ChemDraw-like 2D structure aesthetics health audit (lower score = cleaner)."""
    hbonds = [(a, b) for a, b, _, _ in bonds if elems.get(a, 6) != 1 and elems.get(b, 6) != 1]
    hkeys = [k for k in pts if elems.get(k, 6) != 1]
    lens = np.array([float(np.linalg.norm(pts[a] - pts[b])) for a, b in hbonds], float) if hbonds else np.array([bond_len])
    ratios = lens / max(bond_len, 1e-6)
    min_r, max_r = float(ratios.min()), float(ratios.max())
    cv = float(np.std(ratios))

    # Count non-adjacent heavy bond crossings
    crossings = 0
    for i in range(len(hbonds)):
        a1, b1 = hbonds[i]
        for j in range(i + 1, len(hbonds)):
            a2, b2 = hbonds[j]
            if a1 in (a2, b2) or b1 in (a2, b2):
                continue
            if _segments_intersect(pts[a1], pts[b1], pts[a2], pts[b2]):
                crossings += 1

    # Non-bonded heavy atom clash check
    bonded_set = {frozenset((a, b)) for a, b in hbonds}
    min_clash = 999.0
    clash_pen = 0.0
    for i in range(len(hkeys)):
        for j in range(i + 1, len(hkeys)):
            u, v = hkeys[i], hkeys[j]
            if frozenset((u, v)) in bonded_set:
                continue
            d = float(np.linalg.norm(pts[u] - pts[v]))
            if d < min_clash:
                min_clash = d
            if d < 0.62 * bond_len:
                clash_pen += (0.62 * bond_len - d) * 3.5

    # Bond-length uniformity penalty (allows gentle 0.78..1.35 flexibility for complex bridged cores, heavily penalizes extremes)
    bond_pen = 0.0
    for r in ratios:
        if r < 0.72:
            bond_pen += ((0.72 - r) * 30.0) ** 2 + 8.0
        elif r > 1.48:
            bond_pen += ((r - 1.48) * 18.0) ** 2 + 6.0
        else:
            bond_pen += ((r - 1.0) * 3.5) ** 2

    # 5- and 6-membered ring regularity check
    ring_pen = 0.0
    if mol is not None:
        ri = mol.GetRingInfo()
        for ring in ri.AtomRings():
            rlen = len(ring)
            if rlen not in (5, 6):
                continue
            ideal = 108.0 if rlen == 5 else 120.0
            lbls = [mol.GetAtomWithIdx(idx).GetProp("jnp") for idx in ring]
            if not all(l in pts for l in lbls):
                continue
            for k in range(rlen):
                p_prev = pts[lbls[(k - 1) % rlen]]
                p_cur = pts[lbls[k]]
                p_next = pts[lbls[(k + 1) % rlen]]
                v1, v2 = p_prev - p_cur, p_next - p_cur
                n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
                if n1 > 1e-4 and n2 > 1e-4:
                    cos_a = max(-1.0, min(1.0, float(np.dot(v1, v2) / (n1 * n2))))
                    ang = math.degrees(math.acos(cos_a))
                    if abs(ang - ideal) > 12.0:
                        ring_pen += (abs(ang - ideal) - 12.0) * 0.25

    total_score = crossings * 42.0 + clash_pen + bond_pen + ring_pen
    return {
        "score": round(total_score, 2),
        "min_ratio": round(min_r, 2),
        "max_ratio": round(max_r, 2),
        "cv": round(cv, 3),
        "crossings": crossings,
        "min_nonbonded_pt": round(min_clash if min_clash < 900 else bond_len, 1),
    }


def _align_2d_horizontal(pts: dict[str, np.ndarray], bonds: list, elems: dict[str, int]) -> dict[str, np.ndarray]:
    """Rotate auto-generated 2D structure to standard horizontal ChemDraw orientation (snapped to 30 deg grid)."""
    hkeys = [k for k in pts if elems.get(k, 6) != 1]
    if len(hkeys) < 3:
        return pts
    arr = np.array([pts[k] for k in hkeys], float)
    ctr = arr.mean(axis=0)
    centered = arr - ctr
    _, _, Vt = np.linalg.svd(centered, full_matrices=False)
    # Principal axis angle -> rotate horizontal
    ang0 = math.atan2(Vt[0, 1], Vt[0, 0])
    # Refine by snapping dominant heavy-bond angles to standard ChemDraw 30-degree multiples (0/30/60/90/...)
    hbonds = [(a, b) for a, b, _, _ in bonds if elems.get(a, 6) != 1 and elems.get(b, 6) != 1]
    best_ang = -ang0
    if hbonds:
        best_err = 1e18
        for delta_deg in np.linspace(-15.0, 15.0, 61):
            cand_ang = -ang0 + math.radians(delta_deg)
            c, s = math.cos(cand_ang), math.sin(cand_ang)
            err = 0.0
            for a, b in hbonds:
                dv = pts[b] - pts[a]
                rx = c * dv[0] - s * dv[1]
                ry = s * dv[0] + c * dv[1]
                deg = (math.degrees(math.atan2(ry, rx)) + 360.0) % 30.0
                d_grid = min(deg, 30.0 - deg)
                err += d_grid * d_grid
            if err < best_err:
                best_err, best_ang = err, cand_ang
    c, s = math.cos(best_ang), math.sin(best_ang)
    R = np.array([[c, -s], [s, c]], float)
    rot = {k: (R @ (v - ctr)) + ctr for k, v in pts.items()}
    # Ensure horizontal span >= vertical span when roughly elongated
    r_arr = np.array([rot[k] for k in hkeys], float)
    if (r_arr[:, 1].max() - r_arr[:, 1].min()) > 1.25 * (r_arr[:, 0].max() - r_arr[:, 0].min()):
        R90 = np.array([[0.0, 1.0], [-1.0, 0.0]], float)
        rot = {k: (R90 @ (v - ctr)) + ctr for k, v in rot.items()}
    return rot


def _relax_2d_outliers(pts: dict[str, np.ndarray], bonds: list, elems: dict[str, int],
                       bond_len: float = 14.4) -> dict[str, np.ndarray]:
    """Bounded gentle Clean-Up relaxation for extreme bond lengths or severe atom clashes (preserves topology)."""
    hbonds = [(a, b) for a, b, _, _ in bonds if elems.get(a, 6) != 1 and elems.get(b, 6) != 1]
    hkeys = [k for k in pts if elems.get(k, 6) != 1]
    if not hbonds:
        return pts
    lens = [float(np.linalg.norm(pts[a] - pts[b])) for a, b in hbonds]
    bonded_set = {frozenset((a, b)) for a, b in hbonds}
    has_outlier = any(l < 0.72 * bond_len or l > 1.50 * bond_len for l in lens)
    has_clash = any(
        float(np.linalg.norm(pts[hkeys[i]] - pts[hkeys[j]])) < 0.55 * bond_len
        for i in range(len(hkeys)) for j in range(i + 1, len(hkeys))
        if frozenset((hkeys[i], hkeys[j])) not in bonded_set
    )
    if not (has_outlier or has_clash):
        return pts

    cur = {k: v.copy() for k, v in pts.items()}
    orig = {k: v.copy() for k, v in pts.items()}
    max_shift = 0.32 * bond_len
    for _ in range(18):
        disp = {k: np.zeros(2, float) for k in hkeys}
        # 1. Gentle bond-length spring pulling extreme bonds smoothly toward [0.88, 1.28]*bond_len
        for a, b in hbonds:
            dv = cur[b] - cur[a]
            L = float(np.linalg.norm(dv))
            if L < 1e-4:
                continue
            u = dv / L
            target = min(1.28 * bond_len, max(0.88 * bond_len, L))
            if abs(L - target) > 0.02 * bond_len:
                f = 0.22 * (L - target) * u
                disp[a] += f
                disp[b] -= f
        # 2. Gentle non-bonded clash repulsion
        for i in range(len(hkeys)):
            for j in range(i + 1, len(hkeys)):
                u_k, v_k = hkeys[i], hkeys[j]
                if frozenset((u_k, v_k)) in bonded_set:
                    continue
                dv = cur[v_k] - cur[u_k]
                d = float(np.linalg.norm(dv))
                if 1e-4 < d < 0.65 * bond_len:
                    push = 0.28 * (0.65 * bond_len - d) * (dv / d)
                    disp[u_k] -= push
                    disp[v_k] += push
        for k in hkeys:
            nxt = cur[k] + disp[k]
            delta = nxt - orig[k]
            dn = float(np.linalg.norm(delta))
            if dn > max_shift:
                nxt = orig[k] + delta * (max_shift / dn)
            cur[k] = nxt
    # 3. Snap any stretched/compressed terminal exocyclic leaf bonds (deg == 1, e.g. -OH, =O, -CH3) to exact 1.00 * bond_len
    deg_map: dict[str, list[str]] = {k: [] for k in hkeys}
    for a, b in hbonds:
        deg_map[a].append(b); deg_map[b].append(a)
    for k, nbs in deg_map.items():
        if len(nbs) == 1:
            parent = nbs[0]
            dv = cur[k] - cur[parent]
            L = float(np.linalg.norm(dv))
            if L > 1e-4 and (L < 0.88 * bond_len or L > 1.12 * bond_len):
                cand_pt = cur[parent] + (dv / L) * bond_len
                # Accept exact bond_len snap if it does not introduce a severe clash with another atom
                min_other = min(
                    (float(np.linalg.norm(cand_pt - cur[o])) for o in hkeys if o not in (k, parent)),
                    default=99.0,
                )
                if min_other >= 0.55 * bond_len:
                    cur[k] = cand_pt

    # Re-normalize median heavy bond back to exact bond_len
    nlens = [float(np.linalg.norm(cur[a] - cur[b])) for a, b in hbonds]
    sc = bond_len / float(np.median(nlens)) if nlens else 1.0
    return {k: v * sc for k, v in cur.items()}


def _build_rdkit_2d_candidate(mol_base, engine: str, bond_len: float):
    """Build one 2D layout candidate ('CoordGen' or 'RDKit'), align horizontally, clean outliers, and wedge."""
    m = Chem.Mol(mol_base)
    if engine == "CoordGen":
        rdCoordGen.AddCoords(m)
    else:
        AllChem.Compute2DCoords(m, canonOrient=True, useCoordGen=False)
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception:
        pass
    conf = m.GetConformer()
    raw_lens = [
        float(np.linalg.norm(np.array(conf.GetAtomPosition(b.GetBeginAtomIdx()))[:2] - np.array(conf.GetAtomPosition(b.GetEndAtomIdx()))[:2]))
        for b in m.GetBonds()
    ]
    sc = bond_len / float(np.median(raw_lens)) if raw_lens else bond_len
    pts, elems, nhyds = {}, {}, {}
    for at in m.GetAtoms():
        lbl = at.GetProp("jnp")
        p = conf.GetAtomPosition(at.GetIdx())
        pts[lbl] = np.array([p.x * sc, -p.y * sc], float)
        elems[lbl] = at.GetAtomicNum()
        if at.GetAtomicNum() != 6:
            nhyds[lbl] = at.GetTotalNumHs()
    raw_bonds = [
        (m.GetAtomWithIdx(b.GetBeginAtomIdx()).GetProp("jnp"),
         m.GetAtomWithIdx(b.GetEndAtomIdx()).GetProp("jnp"),
         str(max(1, int(round(b.GetBondTypeAsDouble())))), "")
        for b in m.GetBonds()
    ]
    pts = _align_2d_horizontal(pts, raw_bonds, elems)
    pts = _relax_2d_outliers(pts, raw_bonds, elems, bond_len=bond_len)

    # Write cleaned coordinates back into conformer (flip Y back to RDKit convention) & recompute wedges
    for at in m.GetAtoms():
        xy = pts[at.GetProp("jnp")]
        conf.SetAtomPosition(at.GetIdx(), (float(xy[0] / bond_len), float(-xy[1] / bond_len), 0.0))
    Chem.WedgeMolBonds(m, conf)
    bonds = []
    for b in m.GetBonds():
        j1 = m.GetAtomWithIdx(b.GetBeginAtomIdx()).GetProp("jnp")
        j2 = m.GetAtomWithIdx(b.GetEndAtomIdx()).GetProp("jnp")
        ord_s = str(max(1, int(round(b.GetBondTypeAsDouble()))))
        bd = b.GetBondDir()
        disp = "WedgeBegin" if bd == Chem.BondDir.BEGINWEDGE else ("WedgedHashBegin" if bd == Chem.BondDir.BEGINDASH else "")
        bonds.append((j1, j2, ord_s, disp))
    audit = _audit_2d_layout(pts, bonds, elems, mol=m, bond_len=bond_len)
    return pts, bonds, elems, nhyds, audit


def get_2d_geometry(spec: dict, bond_len: float = 14.4, quiet: bool = False):
    """Obtain strict 14.40 pt 2D coordinates & stereo bonds (v1.5: chirality-aware CDXML + never overthrows user CDXML!)."""
    mol, lbl_to_idx = build_labeled_mol(spec)
    cdx_src = spec.get("structure_2d_cdxml")
    if cdx_src and os.path.isfile(cdx_src):
        if HAS_HMBC_MILP_ENGINE:
            try:
                pts, bonds, elems, nhyds, _, _, match_audit, _ = milp_load_cdxml_2d(
                    mol, Path(cdx_src), bond_len=bond_len, frag_id=spec.get("structure_2d_frag_id")
                )
            except StructureMismatchError as sme:
                raise SystemExit(
                    f"ERROR [Structure-Diff]: {sme}\n"
                    f"  Diff details: {json.dumps(sme.diff_report, ensure_ascii=False)}"
                ) from sme
            aud = _audit_2d_layout(pts, bonds, elems, mol=mol, bond_len=bond_len)
            if not quiet:
                print(
                    f"[2d-layout] engine=CDXML-ChiralLocked | chiral={match_audit.get('chiral_agreed')}/{match_audit.get('chiral_total_cdx')} "
                    f"| bond_ratio={aud['min_ratio']}..{aud['max_ratio']} | crossings={aud['crossings']} | min_nonbonded={aud['min_nonbonded_pt']}pt"
                )
            # v1.5 rule: NEVER silently overthrow user's hand-drawn CDXML (even macrocycles with long ether bridges!)
            return pts, bonds, elems, nhyds

        root = ET.parse(cdx_src).getroot()
        frags = root.find("page").findall("fragment")
        fid = spec.get("structure_2d_frag_id")
        src_frag = next((f for f in frags if f.attrib.get("id") == fid), frags[0])
        rw = Chem.RWMol(); id_to_idx, node_info = {}, {}
        for n in src_frag.findall("n"):
            nid = n.attrib["id"]; el = int(n.attrib.get("Element", "6"))
            x, y = map(float, n.attrib["p"].split())
            node_info[nid] = {"el": el, "xy": np.array([x, y], float)}
            if el != 1: id_to_idx[nid] = rw.AddAtom(Chem.Atom(el))
        for b in src_frag.findall("b"):
            b1, b2 = b.attrib["B"], b.attrib["E"]
            if b1 in id_to_idx and b2 in id_to_idx:
                rw.AddBond(id_to_idx[b1], id_to_idx[b2], {"1": Chem.BondType.SINGLE, "2": Chem.BondType.DOUBLE, "3": Chem.BondType.TRIPLE}.get(b.attrib.get("Order", "1"), Chem.BondType.SINGLE))
        m_cdx = rw.GetMol(); Chem.SanitizeMol(m_cdx)
        match = m_cdx.GetSubstructMatches(mol, uniquify=True)[0]
        idx_to_id = {v: k for k, v in id_to_idx.items()}
        id_to_lbl = {idx_to_id[cdx_i]: mol.GetAtomWithIdx(ref_i).GetProp("jnp") for ref_i, cdx_i in enumerate(match)}
        for b in src_frag.findall("b"):
            b1, b2 = b.attrib["B"], b.attrib["E"]
            if node_info[b1]["el"] == 1 and b2 in id_to_lbl: id_to_lbl[b1] = "H-" + id_to_lbl[b2]
            if node_info[b2]["el"] == 1 and b1 in id_to_lbl: id_to_lbl[b2] = "H-" + id_to_lbl[b1]
        pts = {id_to_lbl[nid]: node_info[nid]["xy"] for nid in id_to_lbl}
        bonds = [(id_to_lbl[b.attrib["B"]], id_to_lbl[b.attrib["E"]], b.attrib.get("Order", "1"), b.attrib.get("Display", "")) for b in src_frag.findall("b")]
        elems = {id_to_lbl[nid]: node_info[nid]["el"] for nid in id_to_lbl}
        nhyds = {}
        for at in mol.GetAtoms():
            if at.GetAtomicNum() != 6:
                nhyds[at.GetProp("jnp")] = at.GetTotalNumHs()
        hlens = [np.linalg.norm(pts[a] - pts[b]) for a, b, _, _ in bonds if elems[a] != 1 and elems[b] != 1]
        sc = bond_len / float(np.median(hlens)) if hlens else 1.0
        pts = {k: v * sc for k, v in pts.items()}
        aud = _audit_2d_layout(pts, bonds, elems, mol=mol, bond_len=bond_len)
        if not quiet:
            print(f"[2d-layout] engine=CDXML | bond_ratio={aud['min_ratio']}..{aud['max_ratio']} | crossings={aud['crossings']} | min_nonbonded={aud['min_nonbonded_pt']}pt")
        return pts, bonds, elems, nhyds

    # Multi-candidate automatic 2D Clean-Up: compare CoordGen vs classic RDKit & pick highest chemical aesthetics score
    cands = []
    for eng in ("CoordGen", "RDKit"):
        try:
            cands.append((eng, *_build_rdkit_2d_candidate(mol, eng, bond_len)))
        except Exception:
            pass
    if not cands:
        raise RuntimeError("Failed to generate 2D coordinates from SMILES")
    cands.sort(key=lambda item: item[5]["score"])
    best_eng, pts, bonds, elems, nhyds, aud = cands[0]
    if not quiet:
        print(f"[2d-layout] engine={best_eng} | bond_ratio={aud['min_ratio']}..{aud['max_ratio']} | crossings={aud['crossings']} | min_nonbonded={aud['min_nonbonded_pt']}pt | score={aud['score']}")
    return pts, bonds, elems, nhyds


def _format_mpl_chem_label(lbl: str, bold: bool, ljust: str = "Center") -> str:
    """Format heteroatom labels like NH2/H2N/OH with real ChemDraw right-justification flip & chemical subscripts."""
    # ChemDraw 22.2 native XML stores 'OH'/'NH'/'NH2' even when LabelJustification='Right' (which visually renders HO/HN/H2N)
    if ljust == "Right":
        _flip = {"OH": "HO", "NH": "HN", "NH2": "H2N", "SH": "HS", "PH2": "H2P"}
        lbl = _flip.get(lbl, lbl)
    if not re.search(r"[A-Za-z]\d+|\d+[A-Za-z]", lbl):
        return lbl
    subbed = re.sub(r"(\d+)", r"_{\1}", lbl)
    return f"$\\mathbf{{{subbed}}}$" if bold else f"$\\mathrm{{{subbed}}}$"


_CHEMDRAW_COM_AVAIL: bool | None = None


def _strip_cdxml_for_export(
    cdxml_path: Path, out_tmp_cdxml: Path, skip_legend: bool = False, skip_title: bool = False, title_text: str = ""
) -> None:
    """Write a temporary CDXML copy (optionally stripping top-right COSY/HMBC legend & bold title) for ChemDraw COM."""
    if not skip_legend and not skip_title:
        shutil.copy2(cdxml_path, out_tmp_cdxml)
        return
    tree = ET.parse(cdxml_path)
    root = tree.getroot()
    page = root.find("page")
    if page is not None:
        W = float(page.attrib.get("Width", "260"))
        to_remove = []
        for child in list(page):
            if child.tag == "curve" and skip_legend and child.attrib.get("Closed") != "yes":
                vals = list(map(float, child.attrib.get("CurvePoints", "").split()))
                if len(vals) >= 2 and vals[0] > W - 95 and vals[1] < 48:
                    to_remove.append(child)
            elif child.tag == "t":
                s_el = child.find("s")
                txt = s_el.text if (s_el is not None and s_el.text) else ""
                sz = float(s_el.attrib.get("size", "8")) if s_el is not None else 8.0
                bold = (s_el is not None and s_el.attrib.get("face") == "1")
                if skip_legend and txt in ("COSY", "HMBC"):
                    to_remove.append(child)
                elif skip_title and txt == title_text and bold and sz >= 9.5:
                    to_remove.append(child)
        for el in to_remove:
            page.remove(el)
    xml_body = ET.tostring(root, encoding="unicode")
    out_tmp_cdxml.write_text(
        '<?xml version="1.0" encoding="UTF-8" ?>\n'
        '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >\n' + xml_body,
        encoding="utf-8",
    )


def _render_cdxml_via_chemdraw_com(
    cdxml_path: Path,
    png_out: Path,
    dpi: int = 600,
    transparent: bool = False,
    skip_legend: bool = False,
    skip_title: bool = False,
    title_text: str = "",
    pad_px: int = 32,
    timeout_s: int = 25,
) -> bool:
    """Native Windows ChemDraw COM 600-dpi PNG export (zero extra Python deps, safe around open ChemDraw windows).
    Returns True on success, or False to cleanly fall back to the pure-Python Matplotlib ACS 1996 renderer.
    """
    global _CHEMDRAW_COM_AVAIL
    if os.name != "nt" or os.environ.get("NMR_CURATOR_NO_CHEMDRAW", "").strip() == "1":
        return False
    if _CHEMDRAW_COM_AVAIL is False:
        return False

    uid = uuid.uuid4().hex[:10]
    tmp_dir = Path(tempfile.gettempdir())
    tmp_cdxml = tmp_dir / f"_npnmr_cd_{uid}.cdxml"
    tmp_png = tmp_dir / f"_npnmr_cd_{uid}.png"
    try:
        _strip_cdxml_for_export(cdxml_path, tmp_cdxml, skip_legend=skip_legend, skip_title=skip_title, title_text=title_text)
        ps_script = (
            "$ErrorActionPreference='Stop'; "
            f"$inP='{str(tmp_cdxml)}'; $outP='{str(tmp_png)}'; "
            "$wasRunning = @(Get-Process -Name 'ChemDraw' -ErrorAction SilentlyContinue).Count -gt 0; "
            "$app = $null; $launched = $false; "
            "if ($wasRunning) { try { $app = [Runtime.InteropServices.Marshal]::GetActiveObject('ChemDraw.Application') } catch {} } "
            "if ($null -eq $app) { $app = New-Object -ComObject 'ChemDraw.Application'; $launched = $true; try { $app.Visible = $false } catch {} } "
            "$origRes = $null; $origTrans = $null; "
            "try { $origRes = $app.Preferences.PNGResolution; $app.Preferences.PNGResolution = " + str(int(dpi)) + " } catch {} "
            "try { $origTrans = $app.Preferences.TransparentPNGs; $app.Preferences.TransparentPNGs = $false } catch {} "
            "$doc = $null; "
            "try { "
            "  $doc = $app.Documents.Open($inP); "
            "  $doc.SaveAs($outP, 'image/png'); "
            "} finally { "
            "  if ($null -ne $doc) { try { $doc.Close($false) } catch {} } "
            "  if ($null -ne $origRes) { try { $app.Preferences.PNGResolution = $origRes } catch {} } "
            "  if ($null -ne $origTrans) { try { $app.Preferences.TransparentPNGs = $origTrans } catch {} } "
            "  if ($launched) { try { $app.Quit() } catch {} } "
            "}"
        )
        proc = subprocess.run(
            ["powershell.exe", "-NoProfile", "-NonInteractive", "-Command", ps_script],
            capture_output=True, text=True, timeout=timeout_s,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
        if proc.returncode != 0 or not tmp_png.is_file() or tmp_png.stat().st_size < 100:
            err_blob = (proc.stderr or proc.stdout or "").lower()
            if "cannot find" in err_blob or "class not registered" in err_blob or "80040154" in err_blob or "progid" in err_blob:
                _CHEMDRAW_COM_AVAIL = False
            return False

        im = Image.open(tmp_png).convert("RGB")
        arr = np.array(im)
        mask = (arr[:, :, 0] < 248) | (arr[:, :, 1] < 248) | (arr[:, :, 2] < 248)
        ys, xs = np.where(mask)
        if xs.size == 0 or ys.size == 0:
            return False
        x0, x1 = int(xs.min()), int(xs.max()) + 1
        y0, y1 = int(ys.min()), int(ys.max()) + 1
        crop = im.crop((x0, y0, x1, y1))
        cw, ch = crop.size
        p = max(0, int(pad_px))
        canvas = Image.new("RGB", (cw + 2 * p, ch + 2 * p), (255, 255, 255))
        canvas.paste(crop, (p, p))
        png_out.parent.mkdir(parents=True, exist_ok=True)
        canvas.save(png_out, format="PNG", dpi=(dpi, dpi))
        _CHEMDRAW_COM_AVAIL = True
        return True
    except Exception:
        return False
    finally:
        for fp in (tmp_cdxml, tmp_png):
            try:
                if fp.exists():
                    fp.unlink()
            except Exception:
                pass


def render_cdxml_on_ax(ax, cdxml_path: Path, skip_legend=False, skip_title=False, title_text="", auto_crop=False, pt_scale: float = 1.0):
    root = ET.parse(cdxml_path).getroot()
    cols = {2: (1, 1, 1), 3: (0, 0, 0)}
    ct = root.find("colortable")
    if ct is not None:
        for idx, c in enumerate(ct.findall("color"), start=2):
            cols[idx] = (float(c.attrib["r"]), float(c.attrib["g"]), float(c.attrib["b"]))
    page = root.find("page")
    has_wh = ("Width" in page.attrib and "Height" in page.attrib)
    W = float(page.attrib.get("Width", "260")); H = float(page.attrib.get("Height", "260"))
    bond_len = float(root.attrib.get("BondLength", "14.4"))
    bond_sp = float(root.attrib.get("BondSpacing", "18")) / 100.0 * bond_len
    lw_base = float(root.attrib.get("LineWidth", "0.6")) * pt_scale
    lw_bold = float(root.attrib.get("BoldWidth", "2.0")) * pt_scale
    hash_sp = float(root.attrib.get("HashSpacing", "2.5"))

    nodes, bonds = {}, []
    for frag in page.findall("fragment"):
        for n in frag.findall("n"):
            nid = n.attrib["id"]; x, y = map(float, n.attrib["p"].split())
            t_el = n.find("t")
            lbl, lsize, lbold, ljust = "", 10.0, False, "Center"
            if t_el is not None:
                s_els = t_el.findall("s")
                if s_els:
                    lbl = "".join((se.text or "") for se in s_els)
                    lsize = float(s_els[0].attrib.get("size", "10"))
                    fv = int(s_els[0].attrib.get("face", "0")) if s_els[0].attrib.get("face", "0").isdigit() else 0
                    lbold = bool(fv & 1)
                ljust = t_el.attrib.get("LabelJustification", "Center")
            nodes[nid] = {"xy": np.array([x, y]), "lbl": lbl, "lsize": lsize, "lbold": lbold, "ljust": ljust}
        for b in frag.findall("b"):
            bonds.append({
                "B": b.attrib["B"], "E": b.attrib["E"], "Order": b.attrib.get("Order", "1"),
                "Display": b.attrib.get("Display", ""), "color": cols.get(int(b.attrib.get("color", "3")), (0, 0, 0)),
            })

    adj = {nid: set() for nid in nodes}
    for b in bonds:
        adj[b["B"]].add(b["E"]); adj[b["E"]].add(b["B"])

    def ring_ctr(u, v):
        q = deque([[u]]); seen = {u}
        while q:
            path = q.popleft()
            if len(path) > 6: continue
            cur = path[-1]
            for nb in adj[cur]:
                if cur == u and nb == v: continue
                if nb == v and len(path) >= 3:
                    return np.mean([nodes[k]["xy"] for k in path + [v]], axis=0)
                if nb not in seen and len(path) < 6:
                    seen.add(nb); q.append(path + [nb])
        return None

    def trim_end(pf, pt, ni):
        if not ni["lbl"]: return pt
        dv = pt - pf; L = np.linalg.norm(dv)
        if L < 1e-3: return pt
        r = (4.3 if ni["lsize"] >= 9.5 else 3.4) + (0.6 if len(ni["lbl"]) >= 2 else 0.0)
        return pt - (dv / L) * min(r, 0.45 * L)

    page_texts = []
    for t in page.findall("t"):
        x, y = map(float, t.attrib["p"].split()); z = int(t.attrib.get("Z", "100"))
        align = t.attrib.get("Justification", "Center")
        s_el = t.find("s"); txt = s_el.text if (s_el is not None and s_el.text) else ""
        sz = float(s_el.attrib.get("size", "8")) if s_el is not None else 8.0
        col = cols.get(int(s_el.attrib.get("color", "3")), (0, 0, 0)) if s_el is not None else (0, 0, 0)
        bold = (s_el is not None and s_el.attrib.get("face") == "1")
        if skip_legend and txt in ("COSY", "HMBC"): continue
        if skip_title and txt == title_text and bold and sz >= 9.5: continue
        page_texts.append({"x": x, "y": y, "z": z, "align": align, "txt": txt, "sz": sz, "col": col, "bold": bold})

    for pt in page_texts:
        if pt["z"] < 20:
            ax.text(pt["x"], pt["y"] - pt["sz"] * 0.34, pt["txt"], fontsize=pt["sz"] * pt_scale, color=pt["col"],
                    fontweight="bold" if pt["bold"] else "normal", ha=pt["align"].lower(), va="center", zorder=1)

    for b in bonds:
        n1, n2 = nodes[b["B"]], nodes[b["E"]]
        p1 = trim_end(n2["xy"], n1["xy"], n1); p2 = trim_end(n1["xy"], n2["xy"], n2)
        dv = p2 - p1; L = np.linalg.norm(dv)
        if L < 1e-3: continue
        u = dv / L; perp = np.array([-u[1], u[0]])
        col = b["color"]; disp = b["Display"]; order = b["Order"]
        if disp == "WedgeBegin":
            poly = np.array([p1 - perp * 0.28, p1 + perp * 0.28, p2 + perp * 1.65, p2 - perp * 1.65])
            ax.add_patch(mpatches.Polygon(poly, closed=True, facecolor=col, edgecolor=col, lw=0.2 * pt_scale, zorder=4))
        elif disp == "WedgedHashBegin":
            n_bars = max(3, int(round(L / hash_sp)) + 1)
            for ih in range(n_bars):
                fr = ih / max(1, n_bars - 1); cp = p1 + fr * dv; hw = 0.30 + fr * 1.40
                ax.plot([cp[0] - perp[0] * hw, cp[0] + perp[0] * hw], [cp[1] - perp[1] * hw, cp[1] + perp[1] * hw],
                        color=col, lw=0.72 * pt_scale, solid_capstyle="butt", zorder=4)
        elif order == "2":
            lw_use = lw_bold if disp == "Bold" else lw_base
            rc = ring_ctr(b["B"], b["E"])
            if rc is not None:
                sgn = 1.0 if np.dot(rc - 0.5 * (n1["xy"] + n2["xy"]), perp) > 0 else -1.0
                ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=col, lw=lw_use, solid_capstyle="round", zorder=4)
                off = sgn * bond_sp * perp
                in1 = p1 + off + u * 2.0; in2 = p2 + off - u * 2.0
                ax.plot([in1[0], in2[0]], [in1[1], in2[1]], color=col, lw=lw_base, solid_capstyle="butt", zorder=4)
            else:
                off = 0.5 * bond_sp * perp
                # Match ChemDraw: Bold double bond renders one bold main bond + one standard-width companion bond
                ax.plot([p1[0] + off[0], p2[0] + off[0]], [p1[1] + off[1], p2[1] + off[1]], color=col, lw=lw_use, solid_capstyle="round", zorder=4)
                ax.plot([p1[0] - off[0], p2[0] - off[0]], [p1[1] - off[1], p2[1] - off[1]], color=col, lw=lw_base, solid_capstyle="round", zorder=4)
        else:
            lw_use = lw_bold if disp == "Bold" else lw_base
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=col, lw=lw_use, solid_capstyle="round", zorder=5 if disp == "Bold" else 3)

    for nid, n in nodes.items():
        if not n["lbl"]: continue
        lbl = _format_mpl_chem_label(n["lbl"], n["lbold"], n["ljust"])
        ha = "center"; dx = 0.0
        if n["ljust"] == "Right": ha, dx = "right", 3.5
        elif n["ljust"] == "Left": ha, dx = "left", -3.4
        ax.text(n["xy"][0] + dx, n["xy"][1] + 0.3, lbl, fontsize=n["lsize"] * pt_scale, color=(0, 0, 0),
                fontweight="bold" if n["lbold"] else "normal", ha=ha, va="center", zorder=7)

    for crv in page.findall("curve"):
        if crv.attrib.get("Closed") == "yes": continue
        pts_c = np.array(list(map(float, crv.attrib["CurvePoints"].split()))).reshape(-1, 2)
        if skip_legend and pts_c[0][0] > W - 95 and pts_c[0][1] < 48: continue
        lw_c = float(crv.attrib.get("LineWidth", "0.55")) * pt_scale
        col_c = cols.get(int(crv.attrib.get("color", "4")), (0.84, 0.15, 0.16))
        if len(pts_c) == 6:
            s0, c1, c2, s3 = pts_c[0], pts_c[2], pts_c[3], pts_c[4]
            if crv.attrib.get("ArrowheadHead") != "Full":
                ax.plot([s0[0], s3[0]], [s0[1], s3[1]], color=col_c, lw=lw_c, solid_capstyle="butt", zorder=6)
            else:
                te = s3 - c2; nt = np.linalg.norm(te)
                u_end = te / nt if nt > 1e-6 else np.array([1.0, 0.0])
                hl = float(crv.attrib.get("HeadSize", "295")) * 0.0080; hw = hl * 0.34
                sh3 = s3 - u_end * (hl * 0.72)
                path = mpath.Path([s0, c1, c2, sh3], [mpath.Path.MOVETO, mpath.Path.CURVE4, mpath.Path.CURVE4, mpath.Path.CURVE4])
                ax.add_patch(mpatches.PathPatch(path, facecolor="none", edgecolor=col_c, lw=lw_c, capstyle="round", zorder=8))
                pe_v = np.array([-u_end[1], u_end[0]])
                bc = s3 - u_end * hl; nt_p = s3 - u_end * (hl * 0.72)
                ax.add_patch(mpatches.Polygon(np.array([s3, bc + pe_v * hw, nt_p, bc - pe_v * hw]), closed=True, facecolor=col_c, edgecolor=col_c, lw=0.15 * pt_scale, zorder=9))

    for pt in page_texts:
        if pt["z"] >= 20:
            is_num = (pt["sz"] <= 8.0 and not pt["bold"])
            eff = [pe.withStroke(linewidth=0.75 * pt_scale, foreground="white", alpha=0.82)] if is_num else None
            # Place carbon numbers BELOW HMBC arrows (zorder=8..9) so numbers never erase arrowheads; bold titles stay above
            z_txt = 6.5 if is_num else 10.0
            ax.text(pt["x"], pt["y"] - pt["sz"] * 0.34, pt["txt"], fontsize=pt["sz"] * pt_scale, color=pt["col"],
                    fontweight="bold" if pt["bold"] else "normal", ha=pt["align"].lower(), va="center", path_effects=eff, zorder=z_txt)

    if auto_crop or not has_wh:
        xs = [float(n["xy"][0]) for n in nodes.values()]
        ys = [float(n["xy"][1]) for n in nodes.values()]
        for crv in page.findall("curve"):
            if crv.attrib.get("Closed") == "yes": continue
            vals = list(map(float, crv.attrib["CurvePoints"].split()))
            xs.extend(vals[0::2]); ys.extend(vals[1::2])
        for pt in page_texts:
            xs.append(pt["x"]); ys.append(pt["y"])
        if xs and ys:
            pad = 20.0
            x0, x1 = min(xs) - pad, max(xs) + pad
            y0, y1 = min(ys) - pad, max(ys) + pad
            ax.set_xlim(x0, x1); ax.set_ylim(y1, y0); ax.set_aspect("equal"); ax.axis("off")
            return max(60.0, x1 - x0), max(60.0, y1 - y0)
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal"); ax.axis("off")
    return W, H


def _cdxml_content_bounds(
    cdxml_path: Path, pad: float = 16.0, skip_legend: bool = False, skip_title: bool = False, title_text: str = ""
) -> tuple[float, float, float, float, bool]:
    """Return (x0, x1, y0, y1, has_wh). When skip_legend/skip_title are True, tightly crops to rendered atoms/curves/labels."""
    root = ET.parse(cdxml_path).getroot()
    pg = root.find("page")
    has_wh = ("Width" in pg.attrib and "Height" in pg.attrib)
    W = float(pg.attrib.get("Width", "260"))
    if has_wh and not skip_legend and not skip_title:
        wa, ha = float(pg.attrib["Width"]), float(pg.attrib["Height"])
        return 10.0, wa - 20.0, 22.0, ha - 22.0, True
    xs, ys = [], []
    for f in pg.findall("fragment"):
        for n in f.findall("n"):
            x, y = map(float, n.attrib["p"].split()); xs.append(x); ys.append(y)
            t_el = n.find("t")
            if t_el is not None:
                s_els = t_el.findall("s")
                lbl = "".join((se.text or "") for se in s_els)
                if lbl:
                    ljust = t_el.attrib.get("LabelJustification", "Center")
                    extra_w = len(lbl) * 6.5
                    if ljust == "Left": xs.append(x + extra_w)
                    elif ljust == "Right": xs.append(x - extra_w)
    for c in pg.findall("curve"):
        if c.attrib.get("Closed") == "yes": continue
        vals = list(map(float, c.attrib["CurvePoints"].split()))
        if skip_legend and vals and vals[0] > W - 95 and vals[1] < 48: continue
        xs.extend(vals[0::2]); ys.extend(vals[1::2])
    for t in pg.findall("t"):
        if "p" in t.attrib:
            s_el = t.find("s"); txt = s_el.text if (s_el is not None and s_el.text) else ""
            sz = float(s_el.attrib.get("size", "8")) if s_el is not None else 8.0
            bold = (s_el is not None and s_el.attrib.get("face") == "1")
            if skip_legend and txt in ("COSY", "HMBC"): continue
            if skip_title and txt == title_text and bold and sz >= 9.5: continue
            x, y = map(float, t.attrib["p"].split()); xs.append(x); ys.append(y)
    if xs and ys:
        return min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad, has_wh
    return 10.0, 260.0, 22.0, 220.0, False


def _cdxml_tight_wh(cdxml_path: Path, default_w: float = 280.0, default_h: float = 240.0) -> tuple[float, float]:
    root = ET.parse(cdxml_path).getroot()
    pg = root.find("page")
    if "Width" in pg.attrib and "Height" in pg.attrib:
        return float(pg.attrib["Width"]), float(pg.attrib["Height"])
    x0, x1, y0, y1, _ = _cdxml_content_bounds(cdxml_path, pad=20.0)
    return max(80.0, x1 - x0), max(80.0, y1 - y0)


def _cascade_rename_spec_labels(spec: dict, rename_map: dict[str, str]) -> dict:
    """Atomically cascade carbon-number renames (handling swaps like 14<->15 safely) across all spec fields."""
    import copy
    new_spec = copy.deepcopy(spec)
    # Normalize keys with straight apostrophe for consistent lookup; preserve display primes
    norm = lambda s: str(s).strip().replace("′", "'").replace("’", "'")
    rmap = {norm(k): norm(v) for k, v in rename_map.items() if norm(k) != norm(v)}
    if not rmap:
        return new_spec

    def _map_atom_lbl(lbl: str) -> str:
        s = norm(lbl)
        if s in rmap:
            return rmap[s]
        # Diastereotopic CH2 suffixes: 2a, 2b, 2α, 2β, 2'a, 2'b
        m_ab = re.match(r"^(\d+'?)([abαβ])$", s)
        if m_ab and m_ab.group(1) in rmap:
            return f"{rmap[m_ab.group(1)]}{m_ab.group(2)}"
        # Heteroatom derivative forms: O-14, 14-OH, 14-OMe, 14-OCH3, 14-NH2, NH-14
        m_pre = re.match(r"^(O|N|S|NH|OH|H[23]?)-(.+)$", s)
        if m_pre:
            base = m_pre.group(2)
            if base in rmap:
                return f"{m_pre.group(1)}-{rmap[base]}"
            m_bab = re.match(r"^(\d+'?)([abαβ])$", base)
            if m_bab and m_bab.group(1) in rmap:
                return f"{m_pre.group(1)}-{rmap[m_bab.group(1)]}{m_bab.group(2)}"
        m_suf = re.match(r"^(.+?)-(OH|OMe|OCH3|NH2|NH|SH|OAc|Me)$", s)
        if m_suf and m_suf.group(1) in rmap:
            return f"{rmap[m_suf.group(1)]}-{m_suf.group(2)}"
        return lbl

    def _map_h_lbl(hlbl: str) -> str:
        s = norm(hlbl)
        m = re.match(r"^(H[23]?-)(\d+'?)([abαβ]?)$", s)
        if m and m.group(2) in rmap:
            return f"{m.group(1)}{rmap[m.group(2)]}{m.group(3)}"
        return _map_atom_lbl(hlbl)

    keys_sorted = sorted(rmap.keys(), key=lambda x: (-len(x), x))
    key_pat = "|".join(re.escape(k).replace("'", "['′’]") for k in keys_sorted)
    # Simultaneous regex for string NMR correlation lists ('C-2, C-4, H-5a, 8-OH' or bare locants '2, 4, 5')
    corr_pref_re = re.compile(rf"(?<![A-Za-z0-9])(C-|H3-|H2-|H-|Me-|O-|N-|S-|OH-|NH-)({key_pat})([abαβ]?)(?![0-9'′’])")
    corr_bare_re = re.compile(rf"(?<![A-Za-z0-9.\-])({key_pat})([abαβ]?)(?![0-9'′’])")
    corr_suf_re = re.compile(rf"(?<![A-Za-z0-9])({key_pat})(-(OH|OMe|OCH3|NH2|NH|SH|OAc|Me))\b")

    def _remap_corr_str(txt: str) -> str:
        if not txt or txt.strip() in ("—", "-", "none", "None"):
            return txt
        def _r_pref(m):
            pref, raw_k, sub = m.group(1), m.group(2), m.group(3)
            use_p = "′" in raw_k
            nk = rmap[norm(raw_k)]
            return pref + (nk.replace("'", "′") if use_p else nk) + sub
        def _r_suf(m):
            raw_k, suf = m.group(1), m.group(2)
            use_p = "′" in raw_k
            nk = rmap[norm(raw_k)]
            return (nk.replace("'", "′") if use_p else nk) + suf
        # Process comma/semicolon-separated items cleanly so bare numbers in '2, 4, 5' also remap safely
        parts_out = []
        for seg in re.split(r"([,;])", txt):
            if seg in (",", ";"):
                parts_out.append(seg)
                continue
            s_out = corr_pref_re.sub(_r_pref, seg)
            s_out = corr_suf_re.sub(_r_suf, s_out)
            # Only apply bare-token remap when segment had no C-/H-/suffix prefix (e.g. bare '2' or '5a')
            if s_out == seg and re.match(r"^\s*\d+['′’]?[abαβ]?(?:\s*\([^)]*\))?\s*$", seg):
                s_out = corr_bare_re.sub(
                    lambda m: (rmap[norm(m.group(1))].replace("'", "′") if "′" in m.group(1) else rmap[norm(m.group(1))]) + m.group(2),
                    seg,
                )
            parts_out.append(s_out)
        return "".join(parts_out)

    def _remap_pos_field(pos_val: str) -> str:
        if "/" in str(pos_val):
            return "/".join(_map_atom_lbl(p.strip()) for p in str(pos_val).split("/"))
        return _map_atom_lbl(pos_val)

    if isinstance(new_spec.get("atom_map_to_label"), dict):
        new_spec["atom_map_to_label"] = {k: _map_atom_lbl(v) for k, v in new_spec["atom_map_to_label"].items()}

    if isinstance(new_spec.get("ring_labels"), dict):
        new_spec["ring_labels"] = {
            rk: [_map_atom_lbl(x) for x in rvals] if isinstance(rvals, list) else rvals
            for rk, rvals in new_spec["ring_labels"].items()
        }

    for row in new_spec.get("rows", []):
        if row.get("pos") is not None:
            row["pos"] = _remap_pos_field(row["pos"])
        for fld in ("hmbc_all", "cosy", "noesy_all"):
            val = row.get(fld)
            if isinstance(val, list):
                row[fld] = [_map_atom_lbl(x) for x in val]
            elif isinstance(val, str):
                row[fld] = _remap_corr_str(val)

    for fld in ("fig1a_cosy", "fig1a_hmbc", "hmbc_must_include", "hmbc_must_exclude"):
        if isinstance(new_spec.get(fld), list):
            updated = []
            for item in new_spec[fld]:
                if isinstance(item, list) and len(item) >= 2:
                    updated.append([_map_atom_lbl(item[0]), _map_atom_lbl(item[1])] + item[2:])
                elif isinstance(item, dict):
                    d2 = dict(item)
                    for k in ("from", "to", "h", "c", "a", "b"):
                        if k in d2 and isinstance(d2[k], str):
                            d2[k] = _map_atom_lbl(d2[k])
                    updated.append(d2)
                else:
                    updated.append(item)
            new_spec[fld] = updated

    for item in new_spec.get("fig1b_noesy", []):
        if isinstance(item, dict):
            for k in ("atom1", "atom2"):
                if k in item and isinstance(item[k], str):
                    item[k] = _map_atom_lbl(item[k])
            for k in ("h1", "h2"):
                if k in item and isinstance(item[k], str):
                    item[k] = _map_h_lbl(item[k])

    # Remap stereo descriptor locants inside qc_results (e.g. '(1R*,3R*,4S*)-1a') if present
    if isinstance(new_spec.get("qc_results"), dict):
        st_loc_re = re.compile(rf"(?<=[(,])({key_pat})([RSrs]\*?)")
        def _remap_st_desc(desc_s: str) -> str:
            return st_loc_re.sub(
                lambda m: (rmap[norm(m.group(1))].replace("'", "′") if "′" in m.group(1) else rmap[norm(m.group(1))]) + m.group(2),
                desc_s,
            )
        for qk, fk in (("dp4", "winner_stereo_descriptor"), ("ecd", "assigned_stereo_descriptor")):
            blk = new_spec["qc_results"].get(qk)
            if isinstance(blk, dict) and isinstance(blk.get(fk), str):
                blk[fk] = _remap_st_desc(blk[fk])

    # Simultaneous regex update in elucidation_paragraphs (longest-first keys prevent '1' clobbering '14')
    if isinstance(new_spec.get("elucidation_paragraphs"), list):
        para_re = re.compile(rf"(?<![A-Za-z0-9])(C-|H3-|H2-|H-)({key_pat})(?![0-9'′’])")
        def _repl(m):
            pref, raw_k = m.group(1), m.group(2)
            use_prime = "′" in raw_k
            new_k = rmap[norm(raw_k)]
            return pref + (new_k.replace("'", "′") if use_prime else new_k)
        new_spec["elucidation_paragraphs"] = [para_re.sub(_repl, p) for p in new_spec["elucidation_paragraphs"]]

    return new_spec


def _stamp_carbon_numbers_on_cdxml(
    src_cdxml: Path,
    dst_cdxml: Path,
    heavy_xy: dict[int, tuple[float, float]],
    heavy_nbrs: dict[int, list[tuple[float, float]]],
    cdx_idx_to_label: dict[int, str],
    med_bond_len: float = 14.4,
) -> Path:
    """Clone user's exact ChemDraw XML (0.000 pt drift) and stamp clean outward-bisector editable carbon numbers."""
    import xml.etree.ElementTree as ET

    raw = src_cdxml.read_text(encoding="utf-8", errors="replace")
    # Preserve DOCTYPE if present
    doctype_m = re.search(r"<!DOCTYPE[^>]+>", raw)
    doctype_s = doctype_m.group(0) if doctype_m else '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >'

    root = ET.fromstring(raw)
    page = root.find("page")
    if page is None:
        raise SystemExit(f"ERROR: No <page> found in CDXML: {src_cdxml}")

    # Collect max numeric id and Z so newly appended <t> elements never collide
    max_id, max_z = 5000, 100
    for el in root.iter():
        for attr, cur in (("id", max_id), ("Z", max_z)):
            v = el.attrib.get(attr)
            if v and v.isdigit():
                iv = int(v)
                if attr == "id" and iv > max_id:
                    max_id = iv
                elif attr == "Z" and iv > max_z:
                    max_z = iv

    # Ensure Arial font and dark-grey color exist in fonttable/colortable
    ft = root.find("fonttable")
    if ft is None:
        ft = ET.Element("fonttable")
        root.insert(0, ft)
    arial_id = None
    max_fid = 2
    for f_el in ft.findall("font"):
        fid_s = f_el.attrib.get("id", "")
        if fid_s.isdigit():
            max_fid = max(max_fid, int(fid_s))
        if f_el.attrib.get("name", "").lower() == "arial":
            arial_id = fid_s
    if not arial_id:
        arial_id = str(max_fid + 1)
        ET.SubElement(ft, "font", {"id": arial_id, "charset": "iso-8859-1", "name": "Arial"})

    ct = root.find("colortable")
    if ct is None:
        ct = ET.Element("colortable")
        root.insert(0, ct)
        ET.SubElement(ct, "color", {"r": "1.00", "g": "1.00", "b": "1.00"})
        ET.SubElement(ct, "color", {"r": "0.00", "g": "0.00", "b": "0.00"})
    # ChemDraw color indices: 0=bg, 1=fg, 2=first <color>, 3=second <color>, ...
    colors = ct.findall("color")
    grey_idx = None
    for ci, c_el in enumerate(colors):
        try:
            rr, gg, bb = float(c_el.attrib.get("r", 0)), float(c_el.attrib.get("g", 0)), float(c_el.attrib.get("b", 0))
            if abs(rr - 0.27) < 0.08 and abs(gg - 0.27) < 0.08 and abs(bb - 0.27) < 0.08:
                grey_idx = str(ci + 2)
                break
        except Exception:
            pass
    if grey_idx is None:
        ET.SubElement(ct, "color", {"r": "0.27", "g": "0.27", "b": "0.27"})
        grey_idx = str(len(colors) + 2)

    scale = max(0.75, min(2.2, med_bond_len / 14.4))
    offset_pt = 7.2 * scale
    font_sz = f"{6.0 * scale:.1f}"

    for ci, lbl in sorted(cdx_idx_to_label.items()):
        if ci not in heavy_xy:
            continue
        hx, hy = heavy_xy[ci]
        nbrs = heavy_nbrs.get(ci, [])
        if nbrs:
            vx, vy = 0.0, 0.0
            for nx, ny in nbrs:
                dx, dy = nx - hx, ny - hy
                ln = math.hypot(dx, dy)
                if ln > 1e-6:
                    vx += dx / ln
                    vy += dy / ln
            vn = math.hypot(vx, vy)
            if vn > 0.15:
                ox, oy = -vx / vn, -vy / vn
            else:
                dx0, dy0 = nbrs[0][0] - hx, nbrs[0][1] - hy
                ln0 = max(math.hypot(dx0, dy0), 1e-6)
                ox, oy = -dy0 / ln0, dx0 / ln0
        else:
            ox, oy = 0.0, -1.0
        lx = hx + offset_pt * ox
        ly = hy + offset_pt * oy + 2.0 * scale
        max_id += 1
        max_z += 1
        t_el = ET.SubElement(
            page,
            "t",
            {
                "id": str(max_id),
                "p": f"{lx:.2f} {ly:.2f}",
                "Z": str(max_z),
                "IgnoreWarnings": "yes",
                "CaptionJustification": "Center",
                "Justification": "Center",
                "LineHeight": "auto",
            },
        )
        s_el = ET.SubElement(t_el, "s", {"font": arial_id, "size": font_sz, "color": grey_idx})
        s_el.text = str(lbl).replace("'", "′")

    body_xml = ET.tostring(root, encoding="unicode")
    out_xml = f'<?xml version="1.0" encoding="UTF-8" ?>\n{doctype_s}\n{body_xml}\n'
    dst_cdxml.parent.mkdir(parents=True, exist_ok=True)
    dst_cdxml.write_text(out_xml, encoding="utf-8")
    return dst_cdxml


def _strip_carbon_numbers_from_cdxml(src_cdxml: Path, dst_cdxml: Path) -> Path:
    """Copy a user CDXML while removing loose page-level carbon-number <t> labels so plain <id>_Structure.cdxml stays clean."""
    import xml.etree.ElementTree as ET

    raw = src_cdxml.read_text(encoding="utf-8", errors="replace")
    doctype_m = re.search(r"<!DOCTYPE[^>]+>", raw)
    doctype_s = doctype_m.group(0) if doctype_m else '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >'
    root = ET.fromstring(raw)
    page = root.find("page")
    if page is not None:
        num_re = re.compile(r"^(?:C-?|c-?)?\d+['′]?(?:-OCH3|-OMe|-OH)?$")
        for t_el in list(page.findall("t")):
            txt = _norm_nmr_lbl("".join(t_el.itertext()).strip())
            if txt and len(txt) <= 11 and num_re.match(txt):
                page.remove(t_el)
    body_xml = ET.tostring(root, encoding="unicode")
    dst_cdxml.parent.mkdir(parents=True, exist_ok=True)
    dst_cdxml.write_text(f'<?xml version="1.0" encoding="UTF-8" ?>\n{doctype_s}\n{body_xml}\n', encoding="utf-8")
    return dst_cdxml


def _render_cdxml_preview(cdxml_path: Path, png_path: Path, title_text: str = "", dpi: int = 600) -> str:
    """Render any .cdxml to PNG via ChemDraw COM (preferred) or Matplotlib fallback."""
    if _render_cdxml_via_chemdraw_com(cdxml_path, png_path, dpi=dpi, transparent=False, pad_px=40):
        return "ChemDraw-COM"
    cw, ch = _cdxml_tight_wh(cdxml_path)
    fig = plt.figure(figsize=(cw / 72.0, ch / 72.0), dpi=min(dpi, 450))
    ax = fig.add_axes([0, 0, 1, 1])
    render_cdxml_on_ax(ax, cdxml_path, title_text=title_text, auto_crop=True)
    fig.savefig(png_path, format="png", dpi=min(dpi, 450), bbox_inches="tight", pad_inches=0.06, facecolor="white")
    plt.close(fig)
    return "Matplotlib"


def sync_spec_labels_from_cdxml(
    spec: dict,
    spec_path: Path | None,
    cdxml_path: Path,
    out_dir: Path | None = None,
    strict_gate: bool = True,
    emit_numbered_preview: bool = False,
) -> tuple[dict, Path | None, Path | None, Path | None]:
    """Strict Stage-2 Numbering Lock Gate between user's finalized ChemDraw (.cdxml) and spec.json.

    Handles both clean paths with ZERO silent corruption:
      - Path A (Unnumbered CDXML: 0 numeric labels on page):
          Locks user's exact 2D coordinates (0.000 pt drift), keeps original spec.json numbering,
          and optionally stamps clean outward-bisector carbon numbers onto <id>_2D_Numbered.cdxml/.png.
      - Path B (User-Numbered CDXML: >=1 numeric label on page):
          Enforces 5 strict hard-stop checks BEFORE allowing publication or QC calculations:
            1) Single target structure on page (blocks multi-structure canvases);
            2) Exact skeletal connectivity match vs spec['smiles'] (Structure-Diff);
            3) Zero floating / Clean-Up-displaced labels (> capture_radius from any carbon);
            4) Zero overcrowded carbons (2 labels on same carbon) & zero duplicate numbers;
            5) 100% carbon coverage (every carbon atom numbered; blocks half-deleted partial labels).
          Only when ALL 5 checks pass does it cascade renames into a new versioned *_spec_v2.json!

    Returns: (effective_spec, saved_spec_path_or_None, numbered_cdxml_or_None, numbered_png_or_None).
    """
    m_cdx, hint_by_cdx_idx, diag = _mol_from_cdxml_with_stereo(cdxml_path, return_diagnostics=True)

    # Gate 0a: Multi-structure canvas hard block
    if diag.get("large_fragment_count", 1) >= 2:
        raise SystemExit(
            f"ERROR [Numbering-Gate / Multi-Structure]: Detected {diag['large_fragment_count']} chemical structures "
            f"on page in '{cdxml_path.name}'.\n"
            f"  Please keep ONLY the single target molecule on the ChemDraw canvas and re-run."
        )

    mol_ref = Chem.MolFromSmiles(spec["smiles"])
    if mol_ref is None:
        raise SystemExit("ERROR [Numbering-Gate]: Invalid 'smiles' in spec.json.")
    amap = spec.get("atom_map_to_label", {})
    ref_jnp: dict[int, str] = {}
    for at in mol_ref.GetAtoms():
        am = at.GetAtomMapNum()
        if am and str(am) in amap:
            ref_jnp[at.GetIdx()] = _norm_nmr_lbl(str(amap[str(am)]))
        at.SetAtomMapNum(0)
    # CRITICAL: clear AtomMapNum BEFORE AssignStereochemistry / CIP labeling (atom maps perturb RDKit CIP priority!)
    Chem.AssignStereochemistry(mol_ref, cleanIt=True, force=True)

    # Gate 0b: Structure-Diff skeletal connectivity check
    matches = m_cdx.GetSubstructMatches(mol_ref, uniquify=False, maxMatches=512)
    if not matches or m_cdx.GetNumAtoms() != mol_ref.GetNumAtoms():
        raise SystemExit(
            f"ERROR [Structure-Diff]: User CDXML '{cdxml_path.name}' ({m_cdx.GetNumAtoms()} heavy atoms) "
            f"does not match spec['smiles'] ({mol_ref.GetNumAtoms()} heavy atoms / connectivity mismatch)!\n"
            f"  Fix the structure drawing (or update spec['smiles'] if the elucidated structure changed) before locking numbering."
        )

    total_numeric = int(diag.get("total_numeric_labels", 0))
    floating = diag.get("floating_labels", [])
    overcrowded = diag.get("overcrowded_carbons", [])
    heavy_xy = diag.get("heavy_xy", {})
    heavy_nbrs = diag.get("heavy_nbrs", {})
    med_bl = float(diag.get("median_bond_len", 14.4))

    try:
        ref_cip = dict(Chem.FindMolChiralCenters(mol_ref, includeUnassigned=False, useLegacyImplementation=False))
        cdx_cip = dict(Chem.FindMolChiralCenters(m_cdx, includeUnassigned=False, useLegacyImplementation=False))
    except Exception:
        ref_cip = {a.GetIdx(): a.GetProp("_CIPCode") for a in mol_ref.GetAtoms() if a.HasProp("_CIPCode")}
        cdx_cip = {a.GetIdx(): a.GetProp("_CIPCode") for a in m_cdx.GetAtoms() if a.HasProp("_CIPCode")}
    scored = []
    for mi, mt in enumerate(matches):
        ch_ok = sum(1 for ri, ci in enumerate(mt) if ri in ref_cip and ci in cdx_cip and ref_cip[ri] == cdx_cip[ci])
        ch_bad = sum(1 for ri, ci in enumerate(mt) if ri in ref_cip and ci in cdx_cip and ref_cip[ri] != cdx_cip[ci])
        unchanged_hits = sum(1 for ri, ci in enumerate(mt) if ci in hint_by_cdx_idx and ref_jnp.get(ri) == hint_by_cdx_idx[ci])
        scored.append((100 * (ch_ok - ch_bad) + 10 * unchanged_hits, ch_ok, unchanged_hits, -mi, mt, ch_bad))
    scored.sort(reverse=True)
    best_match = scored[0][4]
    best_unchanged = scored[0][2]
    best_ch_bad = scored[0][5]
    if best_ch_bad > 0:
        bad_centers = [
            f"C-{ref_jnp.get(ri, ri+1)}(spec={ref_cip[ri]}, cdxml={cdx_cip[ci]})"
            for ri, ci in enumerate(best_match)
            if ri in ref_cip and ci in cdx_cip and ref_cip[ri] != cdx_cip[ci]
        ]
        # Allow pure exact enantiomer only as explicit advisory; block inverted diastereomer wedges in strict_gate!
        n_both = sum(1 for ri, ci in enumerate(best_match) if ri in ref_cip and ci in cdx_cip)
        if n_both >= 2 and best_ch_bad == n_both:
            print(
                f"[Stereo-Diff ADVISORY]: '{cdxml_path.name}' encodes the exact enantiomer of spec['smiles'] "
                f"({best_ch_bad}/{n_both} centers inverted: {', '.join(bad_centers[:6])})."
            )
        else:
            err_st = (
                f"ERROR [Stereo-Diff]: User CDXML '{cdxml_path.name}' has {best_ch_bad} inverted stereocenter(s) "
                f"vs spec['smiles']: {', '.join(bad_centers[:8])}!\n"
                f"  Fix the wedge/dash bond(s) in ChemDraw (or update spec['smiles']) before locking structure."
            )
            if strict_gate:
                raise SystemExit(err_st)
            print(err_st)

    cid = str(spec.get("compound_id", "compound"))
    sid = safe_id(cid)
    num_cdx_out: Path | None = None
    num_png_out: Path | None = None

    # ---------- Path A: Unnumbered CDXML -> Auto-number onto user's locked 2D structure ----------
    if total_numeric == 0:
        print(
            f"[Numbering-Gate] Mode A (Auto-Numbering): '{cdxml_path.name}' has 0 manual labels "
            f"(structure match 100% OK, {m_cdx.GetNumAtoms()} heavy atoms). Locking 2D coords & keeping spec.json numbering."
        )
        if emit_numbered_preview and out_dir is not None:
            cdx_idx_to_lbl = {
                ci: ref_jnp[ri]
                for ri, ci in enumerate(best_match)
                if mol_ref.GetAtomWithIdx(ri).GetAtomicNum() == 6 and ri in ref_jnp
            }
            num_cdx_out = out_dir / f"{sid}_2D_Numbered.cdxml"
            num_png_out = out_dir / f"{sid}_2D_Numbered.png"
            _stamp_carbon_numbers_on_cdxml(cdxml_path, num_cdx_out, heavy_xy, heavy_nbrs, cdx_idx_to_lbl, med_bond_len=med_bl)
            rtag = _render_cdxml_preview(num_cdx_out, num_png_out, title_text=cid, dpi=600)
            print(f"[Numbering-Gate] Auto-numbered preview saved ({rtag}, 0.000 pt drift) -> {num_cdx_out} & {num_png_out}")
        return spec, None, num_cdx_out, num_png_out

    # ---------- Path B: User-Numbered CDXML -> Strict 5-Rule Verification Gate ----------
    gate_errors: list[str] = []

    if floating:
        flt_s = ", ".join(f"'{lbl}' ({dist:.1f} pt)" for lbl, dist in floating[:8])
        gate_errors.append(
            f"[Floating-Labels] Found {len(floating)} carbon-number textbox(es) floating far from any carbon "
            f"(>{diag.get('capture_radius', 13.5):.1f} pt): {flt_s}.\n"
            f"    -> Likely caused by ChemDraw 'Clean Up Structure', dragging the skeleton, or a stray compound number.\n"
            f"    -> Fix: Move labels right next to their carbons, OR delete all numbers so Mode A auto-numbers cleanly."
        )

    if overcrowded:
        oc_s = "; ".join(f"labels {lbls} on same carbon" for _, lbls in overcrowded[:6])
        gate_errors.append(
            f"[Overcrowded-Carbons] Multiple labels landed on the same carbon atom: {oc_s}."
        )

    rename_map: dict[str, str] = {}
    target_seen: dict[str, str] = {}
    dup_errs: list[str] = []
    missing_orig_carbons: list[str] = []
    total_carbons = 0
    for ri, ci in enumerate(best_match):
        if mol_ref.GetAtomWithIdx(ri).GetAtomicNum() != 6:
            continue
        total_carbons += 1
        old_l = ref_jnp.get(ri, f"atom#{ri+1}")
        if ci not in hint_by_cdx_idx:
            missing_orig_carbons.append(old_l)
            continue
        new_l = hint_by_cdx_idx[ci]
        if new_l in target_seen and target_seen[new_l] != old_l:
            dup_errs.append(f"'{new_l}' assigned to both orig C-{target_seen[new_l]} and orig C-{old_l}")
        else:
            target_seen[new_l] = old_l
        if ri in ref_jnp and new_l != old_l:
            rename_map[old_l] = new_l

    if dup_errs:
        gate_errors.append(
            f"[Duplicate-Numbers] Duplicate carbon number(s) detected: {'; '.join(dup_errs[:8])}."
        )

    if missing_orig_carbons:
        miss_s = ", ".join(f"C-{x}" for x in missing_orig_carbons[:12])
        if len(missing_orig_carbons) > 12:
            miss_s += f" ... (+{len(missing_orig_carbons)-12} more)"
        gate_errors.append(
            f"[Incomplete-Numbering] Only {total_carbons - len(missing_orig_carbons)}/{total_carbons} carbons are numbered "
            f"(missing {len(missing_orig_carbons)}: {miss_s}).\n"
            f"    -> If you deleted/redrew part of the structure, either finish numbering ALL {total_carbons} carbons "
            f"OR delete all number textboxes so Mode A auto-numbers your redrawn structure cleanly."
        )

    # Guard against partial rename colliding with untouched carbons (defense in depth)
    if not gate_errors and rename_map:
        existing_carbons = {ref_jnp[ri] for ri in ref_jnp if mol_ref.GetAtomWithIdx(ri).GetAtomicNum() == 6}
        untouched = existing_carbons - set(rename_map.keys())
        collisions = set(rename_map.values()) & untouched
        if collisions:
            gate_errors.append(
                f"[Label-Collision] New carbon label(s) {sorted(collisions)} collide with unrenamed carbon(s)."
            )

    if gate_errors:
        msg = [
            f"ERROR [Numbering-Gate BLOCKED]: Manual numbering in '{cdxml_path.name}' failed validation ({len(gate_errors)} issue(s)):",
        ]
        for idx_e, ge in enumerate(gate_errors, 1):
            msg.append(f"  {idx_e}. {ge}")
        msg.append("  -> Downstream publication & ECD/DP4+ calculation blocked until numbering is 100% valid.")
        if strict_gate:
            raise SystemExit("\n".join(msg))
        print("\n".join(msg))
        return spec, None, None, None

    # All 5 strict checks PASSED!
    # Check if molecule has topological symmetry & user renumbered from scratch (advisory table for 5-second visual verify)
    if len(matches) > 1 and rename_map and best_unchanged == 0:
        row_shift = {}
        for r in spec.get("rows", []):
            p_k = _norm_nmr_lbl(str(r.get("pos", "")))
            if p_k and p_k not in row_shift:
                row_shift[p_k] = f"dC={r.get('dC', '-')}, dH={r.get('dH', '-')}"
        print(
            f"[Numbering-Gate ADVISORY / Symmetry]: Molecule has {len(matches)} topologically equivalent automorphisms "
            f"and all labels were newly numbered from scratch. Please double-check symmetric branch shift mapping:"
        )
        for old_k, new_k in sorted(rename_map.items()):
            print(f"    orig C-{old_k} ({row_shift.get(old_k, '')})  ==>  new C-{new_k}")

    if not rename_map:
        print(
            f"[Numbering-Gate] PASS (Mode B): All {total_carbons}/{total_carbons} manual carbon numbers verified "
            f"(0 floating, 0 duplicates, 0 renamed). Locking 2D coords & keeping original spec.json."
        )
        if emit_numbered_preview and out_dir is not None:
            out_dir.mkdir(parents=True, exist_ok=True)
            num_cdx_out = out_dir / f"{sid}_2D_Numbered.cdxml"
            num_png_out = out_dir / f"{sid}_2D_Numbered.png"
            if cdxml_path.resolve() != num_cdx_out.resolve():
                shutil.copy2(cdxml_path, num_cdx_out)
            _render_cdxml_preview(num_cdx_out, num_png_out, title_text=cid, dpi=600)
        return spec, None, num_cdx_out, num_png_out

    new_spec = _cascade_rename_spec_labels(spec, rename_map)
    # Validate cascaded spec BEFORE persisting *_spec_v2.json to disk (zero broken spec writes!)
    val_tmp_dir = out_dir if out_dir is not None else Path(tempfile.gettempdir()) / "antigravity_nmr_cache" / "validate"
    cmd_validate(new_spec, val_tmp_dir, strict_exit=strict_gate)
    # Save new versioned spec (never overwrite source!)
    save_root = spec_path.parent if spec_path and spec_path.parent.is_dir() else (out_dir or cdxml_path.parent)
    base_stem = re.sub(r"_v\d+$", "", spec_path.stem) if spec_path else f"{sid}_spec"
    ver = 2
    saved_p = save_root / f"{base_stem}_v{ver}.json"
    while saved_p.exists():
        ver += 1
        saved_p = save_root / f"{base_stem}_v{ver}.json"
    saved_p.write_text(json.dumps(new_spec, indent=2, ensure_ascii=False), encoding="utf-8")
    diff_str = ", ".join(f"{k}->{v}" for k, v in sorted(rename_map.items()))
    print(
        f"[Numbering-Gate] PASS (Mode B): Verified {total_carbons}/{total_carbons} manual carbon numbers "
        f"(0 floating, 0 duplicates, {len(rename_map)} renamed): {diff_str}"
    )
    print(f"[Numbering-Gate] Saved versioned spec (original preserved) -> {saved_p}")
    if emit_numbered_preview and out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        num_cdx_out = out_dir / f"{sid}_2D_Numbered.cdxml"
        num_png_out = out_dir / f"{sid}_2D_Numbered.png"
        if cdxml_path.resolve() != num_cdx_out.resolve():
            shutil.copy2(cdxml_path, num_cdx_out)
        _render_cdxml_preview(num_cdx_out, num_png_out, title_text=cid, dpi=600)
    return new_spec, saved_p, num_cdx_out, num_png_out


def cmd_draft_2d(spec: dict, out_dir: Path, with_numbers: bool = False) -> tuple[Path, Path]:
    """Stage-1 Human-in-the-Loop Gate: emit a CLEAN UNNUMBERED ACS 1996 2D structure (.cdxml + .png)
    by default so chemists can freely Clean Up, redraw, or replace the drawing without any floating labels.
    Pass with_numbers=True only when explicitly requesting pre-annotated numbers."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cid = str(spec["compound_id"])
    sid = safe_id(cid)
    cdxml_out = out_dir / f"{sid}_2D_Draft.cdxml"
    png_out = out_dir / f"{sid}_2D_Draft.png"
    src_cdx = spec.get("structure_2d_cdxml")
    if src_cdx and os.path.isfile(src_cdx) and not with_numbers:
        _strip_carbon_numbers_from_cdxml(Path(src_cdx), cdxml_out)
        _render_cdxml_preview(cdxml_out, png_out, title_text=cid, dpi=600)
        print(f"[draft-2d] Existing 2D structure copied (unnumbered) for editing -> {cdxml_out} & {png_out}")
        return cdxml_out, png_out
    tmp_cdx, tmp_png = cmd_build_structure(
        spec["smiles"], cid, out_dir, spec=spec, show_numbers=with_numbers, include_caption=False
    )
    if tmp_cdx != cdxml_out:
        shutil.move(str(tmp_cdx), str(cdxml_out))
    if tmp_png != png_out:
        shutil.move(str(tmp_png), str(png_out))
    print(f"[draft-2d] Clean 2D structure ready (numbering={'ON' if with_numbers else 'OFF'}) -> {cdxml_out} & {png_out}")
    return cdxml_out, png_out


def cmd_export_plain_structure(spec: dict, out_dir: Path) -> tuple[Path, Path]:
    """Always deliver a standalone full-stereochemistry plain 2D structure (.cdxml + 600-dpi .png)
    alongside Fig1A_COSY_HMBC so chemists never lose wedges/hashes for Figure 1 / TOC / Structure charts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cid = str(spec["compound_id"])
    sid = safe_id(cid)
    cdxml_out = out_dir / f"{sid}_Structure.cdxml"
    png_out = out_dir / f"{sid}_Structure.png"
    src_cdx = spec.get("structure_2d_cdxml")
    if src_cdx and os.path.isfile(src_cdx):
        if Path(src_cdx).resolve() != cdxml_out.resolve():
            # Strip any loose carbon-number labels from user-numbered CDXML so plain Structure stays publication-clean
            _strip_carbon_numbers_from_cdxml(Path(src_cdx), cdxml_out)
        rtag = _render_cdxml_preview(cdxml_out, png_out, title_text=cid, dpi=600)
        print(f"[structure] Full-stereo plain 2D structure saved ({rtag}) -> {cdxml_out} & {png_out}")
        # Point downstream Fig1A/Kabsch to this clean unnumbered 0.000-pt clone so manual labels never double up with MILP labels
        spec["structure_2d_cdxml"] = str(cdxml_out)
        return cdxml_out, png_out
    cdxml_out, png_out = cmd_build_structure(spec["smiles"], cid, out_dir, spec=spec)
    # Feed this exact clean stereo template downstream so Fig1A and 3D Kabsch share 100% identical 2D geometry
    spec["structure_2d_cdxml"] = str(cdxml_out)
    return cdxml_out, png_out


def cmd_build_fig1a(
    spec: dict,
    out_dir: Path,
    style_name: str,
    preset: dict,
    overrides: dict,
    hmbc_mode: str | None = None,
    lock_structure: bool | None = None,
    preserve_user_style: bool | None = None,
    allow_h_nudge: bool = False,
    legacy_fig1a: bool = False,
    cegar: str = "auto",
) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    bd = bdir(out_dir)
    cid = spec["compound_id"]; sid = safe_id(cid)
    cdxml_out = out_dir / f"{sid}_Fig1A_COSY_HMBC.cdxml"
    prebuilt = spec.get("fig1a_prebuilt_cdxml")
    if prebuilt and os.path.isfile(prebuilt):
        shutil.copy2(prebuilt, cdxml_out)
        cw_p, ch_p = _cdxml_tight_wh(cdxml_out)
        fig = plt.figure(figsize=(cw_p / 72.0, ch_p / 72.0), dpi=600)
        ax = fig.add_axes([0, 0, 1, 1])
        render_cdxml_on_ax(ax, cdxml_out, title_text=cid)
        for ext in ("svg", "pdf", "png"):
            fig.savefig(bd / f"Fig1A_{sid}.{ext}", format=ext, dpi=600, bbox_inches="tight", pad_inches=0.04)
        plt.close(fig)
        print(f"[build-fig1a] Prebuilt CDXML copied -> {cdxml_out}")
        return cdxml_out

    pa = preset["panel_a"]

    # v1.0 Default Engine: Joint MILP (exact pinning + min-cross + locked user CDXML!)
    eff_mode = str(hmbc_mode or spec.get("hmbc_selection_mode") or "auto_aesthetic")
    eff_lock = bool(spec.get("lock_2d_cdxml", False)) if lock_structure is None else bool(lock_structure)
    eff_preserve = bool(spec.get("preserve_user_style", False)) if preserve_user_style is None else bool(preserve_user_style)

    if HAS_HMBC_MILP_ENGINE and not legacy_fig1a:
        src_cdx = spec.get("structure_2d_cdxml")
        if src_cdx and os.path.isfile(src_cdx):
            cdx_in = Path(src_cdx)
            # If user supplied a real CDXML and didn't explicitly opt in to nudging, lock structure by default!
            if lock_structure is None and not allow_h_nudge:
                eff_lock = True
        else:
            # No 2D CDXML on disk yet: auto-generate clean ACS 1996 2D template first!
            auto_dir = bd / "_auto_2d"
            auto_cdx, _ = cmd_build_structure(spec["smiles"], str(cid), auto_dir, spec=spec)
            cdx_in = auto_cdx
            spec["structure_2d_cdxml"] = str(auto_cdx)

        try:
            md = milp_load_molecule(
                spec_path=None,
                cdxml_path=cdx_in,
                bond_len=float(pa["bond_length_pt"]),
                lock_structure=eff_lock,
                preserve_user_style=eff_preserve,
                selection_mode=eff_mode,
                spec_dict=spec,
            )
        except StructureMismatchError as sme:
            raise SystemExit(
                f"ERROR [Structure-Diff]: User CDXML connectivity does not match spec['smiles']!\n"
                f"  {sme}\n  Diff: {json.dumps(sme.diff_report, ensure_ascii=False)}"
            ) from sme

        if md.raw_hmbc:
            pm = build_pinning_model(md)
            cegar_mode = str(cegar or spec.get("cegar_mode") or "auto").lower()
            lsd_exe, _ = find_lsd_binaries() if HAS_LSD_CEGAR_ENGINE else (None, None)
            use_cegar = False
            if eff_mode != "fixed_manual" and cegar_mode != "off" and HAS_LSD_CEGAR_ENGINE:
                if lsd_exe:
                    use_cegar = True
                elif cegar_mode == "on":
                    raise SystemExit(
                        "ERROR [--cegar on]: Official LSD 3.5.3 binary ('lsd'/'lsd.exe') not found.\n"
                        "  Install LSD 3.5.3 (https://eos.univ-reims.fr/LSD/) and set LSD_BIN_DIR or add to PATH,\n"
                        "  or re-run with --cegar auto / --no-cegar to use Local Joint MILP."
                    )
                else:
                    print(
                        "[build-fig1a] NOTE: LSD 3.5.3 not found (install LSD 3.5.3 & set LSD_BIN_DIR to unlock "
                        "global CASE certification); gracefully falling back to Local Joint MILP."
                    )

            uncov_bonds_fmt = sorted(
                "-".join(sorted(list(b))) for b in getattr(pm, "uncoverable_internal_bonds", set())
            )
            cegar_summary = {
                "enabled": False,
                "mode_requested": cegar_mode,
                "lsd_exe": str(lsd_exe) if lsd_exe else None,
                "uncoverable_bonds": uncov_bonds_fmt,
            }

            if eff_mode == "fixed_manual" and md.baseline_hmbc:
                # Ensure all user-specified baseline edges exist in candidate list
                fixed_valid = [e for e in md.baseline_hmbc if e in md.raw_hmbc_meta]
                for fe in fixed_valid:
                    if fe not in pm.candidate_edges:
                        pm.candidate_edges.append(fe)
                        pm.edge_chem_cost.setdefault(fe, 0.0)
                        pm.edge_direction_cost.setdefault(fe, 0.0)
                sg = build_scene_geometry(
                    md, pm.candidate_edges,
                    allow_explicit_h_adjust=(allow_h_nudge and not eff_lock),
                    max_curve_cands=14, max_label_cands=8,
                    show_ring_labels=(bool(pa.get("show_ring_labels", True)) and not (eff_preserve and bool(src_cdx))),
                )
                _, cfg_use = make_dual_configs(n_min_strict=len(fixed_valid), delta_n=0)
                cfg_use.fixed_edges = fixed_valid
                sol = solve_joint_milp(pm, sg, cfg_use, verbose=False)
                engine_tag = "JointMILP-v1.1(fixed_manual)"
            elif use_cegar:
                sg = build_scene_geometry(
                    md, pm.candidate_edges,
                    allow_explicit_h_adjust=(allow_h_nudge and not eff_lock),
                    max_curve_cands=14, max_label_cands=8,
                    show_ring_labels=(bool(pa.get("show_ring_labels", True)) and not (eff_preserve and bool(src_cdx))),
                )
                cegar_res = solve_joint_milp_cegar(
                    pm,
                    sg,
                    mode=("sol1_compact" if eff_mode == "auto_compact" else "sol2_aesthetic"),
                    regime="L2_hetero_silent_fixed",
                    delta_n=4,
                    max_rounds=6,
                    warm_start_pure_cegar=True,
                    verbose=False,
                )
                sol = cegar_res.solution
                cegar_summary.update({
                    "enabled": True,
                    "certified_equivalent": bool(cegar_res.certified_equivalent),
                    "lsd_full_isomers": int(cegar_res.lsd_full.n_solutions),
                    "lsd_full_capped": bool(cegar_res.lsd_full.capped),
                    "lsd_full_timed_out": bool(cegar_res.lsd_full.timed_out),
                    "lsd_final_isomers": int(cegar_res.lsd_final.n_solutions),
                    "lsd_final_capped": bool(cegar_res.lsd_final.capped),
                    "n_rounds": int(cegar_res.n_rounds),
                    "total_cegar_cuts": int(cegar_res.total_cegar_cuts),
                    "total_wall_s": float(cegar_res.total_wall_s),
                    "skipped_reason": str(cegar_res.skipped_reason or ""),
                })
                engine_tag = "LSD-CEGAR-v1.1"
            else:
                pin_strict = solve_pure_pinning(pm, strict=True)
                sg = build_scene_geometry(
                    md, pm.candidate_edges,
                    allow_explicit_h_adjust=(allow_h_nudge and not eff_lock),
                    max_curve_cands=14, max_label_cands=8,
                    show_ring_labels=(bool(pa.get("show_ring_labels", True)) and not (eff_preserve and bool(src_cdx))),
                )
                cfg1, cfg2 = make_dual_configs(n_min_strict=pin_strict["n_edges"], delta_n=4)
                cfg_use = cfg1 if eff_mode == "auto_compact" else cfg2
                sol = solve_joint_milp(pm, sg, cfg_use, verbose=False)
                engine_tag = "JointMILP-v1.1"

            if eff_preserve and src_cdx and os.path.isfile(src_cdx):
                export_overlay_cdxml(cdx_in, sg, sol, cdxml_out, pa=pa, highlight_cosy=True, add_carbon_labels=True)
            else:
                export_styled_cdxml(sg, sol, cdxml_out, pa=pa, display_cid=str(cid))

            # Single-source sync: propagate MILP/CEGAR-resolved key HMBC edges & audit back to in-memory spec for Excel/Word!
            spec["fig1a_hmbc"] = [list(e) for e in sol.selected_edges]
            spec["_cegar_audit"] = cegar_summary
            audit_payload = {
                "engine": engine_tag,
                "mode": eff_mode,
                "style": style_name,
                "lock_structure": eff_lock,
                "preserve_user_style": eff_preserve,
                "match_audit": md.match_audit,
                "pinning": sol.pinning_audit,
                "cegar": cegar_summary,
                "geom": sol.geom_metrics,
                "explicit_h_moved": sol.explicit_h_moved,
                "selected_edges": [list(e) for e in sol.selected_edges],
                "physical_takeoffs": sorted(f"{c.start_anchor_lbl}->C-{c.edge[1]}" for c in sol.curves),
                "solve_time_s": cegar_summary.get("total_wall_s", sol.solve_time_s),
            }
            (bd / f"Fig1A_{sid}_milp_audit.json").write_text(
                json.dumps(audit_payload, indent=2, ensure_ascii=False), encoding="utf-8"
            )

            cw, ch = _cdxml_tight_wh(cdxml_out)
            fig = plt.figure(figsize=(cw / 72.0, ch / 72.0), dpi=600)
            ax = fig.add_axes([0, 0, 1, 1])
            render_cdxml_on_ax(ax, cdxml_out, title_text=str(cid), auto_crop=(eff_preserve and bool(src_cdx)))
            for ext in ("svg", "pdf"):
                fig.savefig(bd / f"Fig1A_{sid}.{ext}", format=ext, dpi=600, bbox_inches="tight", pad_inches=0.04, facecolor="white")
            if not _render_cdxml_via_chemdraw_com(cdxml_out, bd / f"Fig1A_{sid}.png", dpi=600, transparent=False, pad_px=36):
                fig.savefig(bd / f"Fig1A_{sid}.png", format="png", dpi=600, bbox_inches="tight", pad_inches=0.04, facecolor="white")
            plt.close(fig)
            gm, pm_a = sol.geom_metrics, sol.pinning_audit
            cegar_str = ""
            if cegar_summary.get("enabled"):
                cegar_str = (
                    f" | LSD={cegar_summary['lsd_final_isomers']}/{cegar_summary['lsd_full_isomers']} "
                    f"(cert={cegar_summary['certified_equivalent']}, r={cegar_summary['n_rounds']}, "
                    f"cuts=+{cegar_summary['total_cegar_cuts']})"
                )
                if uncov_bonds_fmt:
                    cegar_str += f" | BlindBonds={len(uncov_bonds_fmt)}"
            print(
                f"[build-fig1a] {engine_tag}({eff_mode}) | Style={style_name} | lock={eff_lock} | overlay={eff_preserve} | "
                f"{gm['n_edges']} HMBC | Pin={pm_a['bonds_covered']}/{pm_a['bonds_total']}b,{pm_a['isomers_falsified']}/{pm_a['isomers_total']}iso"
                f"{cegar_str} | Cross={gm['shaft_crossings']} Head={gm['head_head_clashes']+gm['head_shaft_clashes']} "
                f"HeadBond={gm['head_bond_hits']} BondX={gm['bond_crossings']} Lbl={gm['label_hits']} | "
                f"{cegar_summary.get('total_wall_s', sol.solve_time_s)}s -> {cdxml_out}"
            )
            return cdxml_out
    elif not HAS_HMBC_MILP_ENGINE and not legacy_fig1a:
        print(f"[build-fig1a] NOTE: Joint MILP engine unavailable ({_HMBC_MILP_IMPORT_ERR}); falling back to legacy heuristic router.")

    pts, bonds, elems, nhyds = get_2d_geometry(spec, bond_len=pa["bond_length_pt"])

    # Normalize origin with generous outer-perimeter margin
    all_xy = np.array(list(pts.values()))
    mn = all_xy.min(axis=0)
    OX, OY = 46.0, 42.0
    for k in pts: pts[k] = pts[k] - mn + np.array([OX, OY])
    max_x = max(p[0] for p in pts.values()); max_y = max(p[1] for p in pts.values())
    mol_ctr = np.mean(list(pts.values()), axis=0)
    CANVAS_W = max_x + 74.0; CANVAS_H = max_y + 44.0

    # Precompute molecular obstacles so HMBC curves avoid crossing bonds, heteroatoms, and ring interiors!
    obs_bonds = [(pts[a], pts[b], a, b) for a, b, _, _ in bonds]
    mol_top, _ = build_labeled_mol(spec)
    ring_centers = []
    for r_atoms in mol_top.GetRingInfo().AtomRings():
        r_lbls = [mol_top.GetAtomWithIdx(idx).GetProp("jnp") for idx in r_atoms]
        r_pts = [pts[l] for l in r_lbls if l in pts]
        if len(r_pts) >= 3:
            ring_centers.append(np.mean(r_pts, axis=0))
    if spec.get("ring_labels"):
        for _, members in spec["ring_labels"].items():
            valid = [pts[m] for m in members if m in pts]
            if valid:
                ring_centers.append(np.mean(valid, axis=0))
    het_obs = [(k, pts[k], 5.6 if elems[k] != 1 else 4.2) for k in pts if elems[k] != 6]
    all_atom_obs = [(k, pts[k]) for k in pts]

    def _pt_seg_dist(p, a, b):
        v = b - a; l2 = float(np.dot(v, v))
        t = 0.0 if l2 < 1e-6 else max(0.0, min(1.0, float(np.dot(p - a, v)) / l2))
        return float(np.linalg.norm(p - (a + t * v)))

    # Auto compact initial bulges + full-obstacle Bezier deconflictor + 2-opt crossing untangler!
    hmbc_list = [tuple(x) for x in spec["fig1a_hmbc"]]
    ov_bulges = overrides.get("fig1a_hmbc_bulges", {})
    b_opt: dict[tuple[str, str], float] = {}
    for src, dst in hmbc_list:
        k_str = f"{src}->{dst}"
        if k_str in ov_bulges:
            b_opt[(src, dst)] = float(ov_bulges[k_str])
        else:
            p0, p3 = pts[src], pts[dst]
            dv = p3 - p0; L = np.linalg.norm(dv)
            n = np.array([dv[1], -dv[0]]) / (L + 1e-9)
            mid = 0.5 * (p0 + p3)
            sgn = 1.0 if np.dot(mid - mol_ctr, n) >= 0 else -1.0
            b_opt[(src, dst)] = sgn * min(8.5, max(3.6, 0.24 * L))

    def _make_one_curve(src, dst, bulge_val):
        p0, p3 = pts[src], pts[dst]; L = np.linalg.norm(p3 - p0)
        ts = 5.6 if elems[src] != 6 else (3.1 if L > 14 else 2.2)
        te = 5.2 if elems[dst] != 6 else (3.3 if L > 14 else 2.4)
        s0, c1, c2, s3, arr = bezier_pts(p0, p3, bulge_val, ts, te, n=19)
        bbox = (float(arr[:, 0].min()), float(arr[:, 0].max()), float(arr[:, 1].min()), float(arr[:, 1].max()))
        return (src, dst, s0, c1, c2, s3, arr, bbox)

    def _compact_cost(b_val, L):
        ab = abs(b_val)
        return 0.38 * ab + 0.045 * (ab * ab) / max(L, 12.0)

    def _curves_cross(item_i, item_j):
        bi, bj = item_i[7], item_j[7]
        if bi[1] < bj[0] or bj[1] < bi[0] or bi[3] < bj[2] or bj[3] < bi[2]:
            return False
        a_i, a_j = item_i[6], item_j[6]
        for m1 in range(len(a_i) - 1):
            p1, p2 = a_i[m1], a_i[m1 + 1]
            x1_lo, x1_hi = (p1[0], p2[0]) if p1[0] <= p2[0] else (p2[0], p1[0])
            y1_lo, y1_hi = (p1[1], p2[1]) if p1[1] <= p2[1] else (p2[1], p1[1])
            if x1_hi < bj[0] or x1_lo > bj[1] or y1_hi < bj[2] or y1_lo > bj[3]:
                continue
            for m2 in range(len(a_j) - 1):
                q1, q2 = a_j[m2], a_j[m2 + 1]
                if max(q1[0], q2[0]) < x1_lo or min(q1[0], q2[0]) > x1_hi or max(q1[1], q2[1]) < y1_lo or min(q1[1], q2[1]) > y1_hi:
                    continue
                if _segments_intersect(p1, p2, q1, q2):
                    return True
        return False

    def _shared_dst_braided(item_i, item_j):
        if item_i[1] != item_j[1]:
            return False
        pd = pts[item_i[1]]
        vi_s = pts[item_i[0]] - pd; vj_s = pts[item_j[0]] - pd
        phi_i = math.atan2(vi_s[1], vi_s[0]); phi_j = math.atan2(vj_s[1], vj_s[0])
        dphi = math.atan2(math.sin(phi_j - phi_i), math.cos(phi_j - phi_i))
        if abs(dphi) < 0.08 or abs(dphi) > 2.1:
            return False
        vi_a = item_i[4] - pd; vj_a = item_j[4] - pd
        psi_i = math.atan2(vi_a[1], vi_a[0]); psi_j = math.atan2(vj_a[1], vj_a[0])
        dpsi = math.atan2(math.sin(psi_j - psi_i), math.cos(psi_j - psi_i))
        return (dphi * dpsi) < -0.02

    def _curve_obstacle_cost(item):
        src, dst, s0, c1, c2, s3, arr, _ = item
        inner = arr[2:-2]
        cost = 0.0
        # 1. Penalize crossing or hugging chemical bonds
        for ba, bb, ka, kb in obs_bonds:
            incident = (ka in (src, dst) or kb in (src, dst))
            if not incident:
                for m_i in range(len(arr) - 1):
                    if _segments_intersect(arr[m_i], arr[m_i + 1], ba, bb):
                        cost += 14.0
                        break
                dmin = min(_pt_seg_dist(q, ba, bb) for q in inner)
                if dmin < 2.5:
                    cost += (2.5 - dmin) * 3.0
            else:
                mid_sub = arr[5:-5]
                dmin_m = min(_pt_seg_dist(q, ba, bb) for q in mid_sub)
                if dmin_m < 2.0:
                    cost += (2.0 - dmin_m) * 4.2
        # 2. Penalize crossing heteroatom labels & non-endpoint atom vertices
        for kh, ph, rad_h in het_obs:
            if kh in (src, dst):
                continue
            dmin = float(np.min(np.linalg.norm(inner - ph, axis=1)))
            if dmin < rad_h:
                cost += (rad_h - dmin) * 4.0
        for ka, pa_xy in all_atom_obs:
            if ka in (src, dst):
                continue
            dmin = float(np.min(np.linalg.norm(inner - pa_xy, axis=1)))
            if dmin < 3.4:
                cost += (3.4 - dmin) * 2.4
        # 3. Gently penalize cutting straight across ring interiors / ring labels
        mid_pt = arr[len(arr) // 2]
        for rc in ring_centers:
            dr = float(np.linalg.norm(mid_pt - rc))
            if dr < 7.0:
                cost += (7.0 - dr) * 1.0
        return cost

    def _pair_cost(item_i, item_j):
        bi, bj = item_i[7], item_j[7]
        if bi[1] + 3.2 < bj[0] or bj[1] + 3.2 < bi[0] or bi[3] + 3.2 < bj[2] or bj[3] + 3.2 < bi[2]:
            return 0.0
        pi, pj = item_i[6][2:-2], item_j[6][2:-2]
        D = np.linalg.norm(pi[:, None, :] - pj[None, :, :], axis=2)
        pen = 0.0
        dmin = float(D.min())
        if dmin < 2.6:
            cf = float(np.mean(D.min(axis=1) < 2.4))
            pen += cf * 20.0 + (2.6 - dmin) * 3.0
        # Full-segment curve-curve crossing detection (high penalty prevents X-crossings!)
        if _curves_cross(item_i, item_j):
            pen += 32.0
        # Shared-target cyclic fan-order check (prevents braiding when multiple arrows converge on one carbon)
        if _shared_dst_braided(item_i, item_j):
            pen += 18.0
        if item_i[1] == item_j[1]:
            td = float(np.linalg.norm(item_i[5] - item_j[5]))
            if td < 3.0:
                pen += (3.0 - td) * 5.0
        return pen

    # Coordinate-descent global optimization across ALL unpinned HMBC arrows (compact arcs first!)
    cd = [_make_one_curve(s, d, b_opt[(s, d)]) for s, d in hmbc_list]
    cand_bulges = [-12.2, -9.8, -7.8, -6.2, -4.8, -3.6, -2.6, 2.6, 3.6, 4.8, 6.2, 7.8, 9.8, 12.2]
    for _ in range(3):
        changed = False
        for idx_i, (src, dst) in enumerate(hmbc_list):
            if f"{src}->{dst}" in ov_bulges:
                continue
            L = float(np.linalg.norm(pts[dst] - pts[src]))
            cur_b = b_opt[(src, dst)]
            best_b = cur_b
            best_c = _curve_obstacle_cost(cd[idx_i]) + sum(_pair_cost(cd[idx_i], cd[j]) for j in range(len(cd)) if j != idx_i) + _compact_cost(cur_b, L)
            max_b = max(6.5, min(12.5, 0.50 * L))
            for cand in cand_bulges:
                if abs(cand) > max_b:
                    continue
                trial = _make_one_curve(src, dst, cand)
                c_val = _curve_obstacle_cost(trial) + sum(_pair_cost(trial, cd[j]) for j in range(len(cd)) if j != idx_i) + _compact_cost(cand, L)
                if c_val < best_c - 0.12:
                    best_c, best_b, cd[idx_i] = c_val, cand, trial
            if best_b != cur_b:
                b_opt[(src, dst)] = best_b
                changed = True
        if not changed:
            break

    # 2-opt crossing/braid pair untangler (escapes swapped-side local minima such as C-20/C-23 -> C-5!)
    pair_grid = (-11.0, -8.2, -6.0, -4.2, -2.8, 2.8, 4.2, 6.0, 8.2, 11.0)
    for _ in range(2):
        swapped_any = False
        n_c = len(cd)
        for i in range(n_c):
            si, di = hmbc_list[i]
            if f"{si}->{di}" in ov_bulges:
                continue
            for j in range(i + 1, n_c):
                sj, dj = hmbc_list[j]
                if f"{sj}->{dj}" in ov_bulges:
                    continue
                if not (_curves_cross(cd[i], cd[j]) or _shared_dst_braided(cd[i], cd[j])):
                    continue
                Li = float(np.linalg.norm(pts[di] - pts[si]))
                Lj = float(np.linalg.norm(pts[dj] - pts[sj]))
                max_bi = max(6.5, min(12.5, 0.50 * Li))
                max_bj = max(6.5, min(12.5, 0.50 * Lj))
                bi0, bj0 = b_opt[(si, di)], b_opt[(sj, dj)]
                others = [k for k in range(n_c) if k != i and k != j]
                # Precompute single + other-pair costs for candidate bulges of i and j
                ci_list = []
                for bi in pair_grid:
                    if abs(bi) > max_bi: continue
                    ti = _make_one_curve(si, di, bi)
                    sc_i = _curve_obstacle_cost(ti) + _compact_cost(bi, Li) + sum(_pair_cost(ti, cd[k]) for k in others)
                    ci_list.append((bi, ti, sc_i))
                cj_list = []
                for bj in pair_grid:
                    if abs(bj) > max_bj: continue
                    tj = _make_one_curve(sj, dj, bj)
                    sc_j = _curve_obstacle_cost(tj) + _compact_cost(bj, Lj) + sum(_pair_cost(tj, cd[k]) for k in others)
                    cj_list.append((bj, tj, sc_j))
                cur_tot = (_curve_obstacle_cost(cd[i]) + _compact_cost(bi0, Li)
                           + _curve_obstacle_cost(cd[j]) + _compact_cost(bj0, Lj)
                           + _pair_cost(cd[i], cd[j])
                           + sum(_pair_cost(cd[i], cd[k]) + _pair_cost(cd[j], cd[k]) for k in others))
                best_tot, best_pair = cur_tot, None
                for bi, ti, sc_i in ci_list:
                    for bj, tj, sc_j in cj_list:
                        tot = sc_i + sc_j + _pair_cost(ti, tj)
                        if tot < best_tot - 0.5:
                            best_tot = tot
                            best_pair = (bi, ti, bj, tj)
                if best_pair is not None:
                    bi_n, ti_n, bj_n, tj_n = best_pair
                    b_opt[(si, di)] = bi_n; cd[i] = ti_n
                    b_opt[(sj, dj)] = bj_n; cd[j] = tj_n
                    swapped_any = True
        if not swapped_any:
            break
    cd_final = [_make_one_curve(s, d, b_opt[(s, d)]) for s, d in hmbc_list]

    # Assemble CDXML
    c_hmbc = hex_to_rgb01(pa["hmbc_color"])
    c_cosy = hex_to_rgb01(pa["cosy_color"])
    c_num  = hex_to_rgb01(pa["carbon_num_color"])
    c_ring = hex_to_rgb01(pa["ring_label_color"])
    cosy_set = {frozenset(x) for x in spec["fig1a_cosy"]}
    uid, zid = [200], [1]
    nid_next = lambda: (uid.__setitem__(0, uid[0] + 1) or uid[0])
    z_next = lambda: (zid.__setitem__(0, zid[0] + 1) or zid[0])
    els = []

    # Optional ring labels
    ring_pts = []
    if pa.get("show_ring_labels", True) and spec.get("ring_labels"):
        for rlbl, members in spec["ring_labels"].items():
            valid = [pts[m] for m in members if m in pts]
            if not valid: continue
            ctr = np.mean(valid, axis=0)
            ring_pts.append(ctr)
            els.append(f'  <t id="{nid_next()}" p="{ctr[0]:.2f} {ctr[1]+3.5:.2f}" Z="{z_next()}" IgnoreWarnings="yes" CaptionJustification="Center" Justification="Center" LineHeight="auto"><s font="3" size="{pa["ring_label_size_pt"]:.1f}" color="7" face="1">{rlbl}</s></t>')

    # Fragment
    fid = nid_next(); node_ids = {}; flines = [f'  <fragment id="{fid}">']
    pt_el_sym = {1:"H", 7:"N", 8:"O", 9:"F", 15:"P", 16:"S", 17:"Cl", 35:"Br", 53:"I"}
    adj_pts: dict[str, list[np.ndarray]] = {k: [] for k in pts}
    for j1, j2, _, _ in bonds:
        adj_pts[j1].append(pts[j2]); adj_pts[j2].append(pts[j1])
    for k, xy in pts.items():
        nid = nid_next(); node_ids[k] = nid; z = z_next(); el = elems[k]
        if el == 6:
            flines.append(f'    <n id="{nid}" p="{xy[0]:.2f} {xy[1]:.2f}" Z="{z}"/>')
        else:
            sym = pt_el_sym.get(el, "X")
            nh = nhyds.get(k, 0)
            txt_lbl = sym if nh == 0 else (f"{sym}H" if nh == 1 else f"{sym}H{nh}")
            # Left/Right justification based on neighbor direction
            js = "Center"
            if adj_pts[k]:
                dx_n = float(np.mean([p[0] for p in adj_pts[k]]) - xy[0])
                js = "Right" if dx_n > 3.0 else ("Left" if dx_n < -3.0 else "Center")
            if js == "Right" and nh >= 1:
                txt_lbl = f"H{sym}" if nh == 1 else f"H{nh}{sym}"
            face_attr = ' face="1"' if (pa["heteroatom_bold"] or el == 1) else ""
            sz_lbl = pa["explicit_h_size_pt"] if el == 1 else pa["heteroatom_size_pt"]
            nh_attr = f' NumHydrogens="{nh}"' if nh > 0 else ""
            flines.append(
                f'    <n id="{nid}" p="{xy[0]:.2f} {xy[1]:.2f}" Z="{z}" Element="{el}"{nh_attr}>'
                f'<t id="{nid_next()}" p="{xy[0]:.2f} {xy[1]:.2f}" LabelJustification="{js}" Justification="{js}">'
                f'<s font="3" size="{sz_lbl:.1f}" color="3"{face_attr}>{txt_lbl}</s></t></n>'
            )
    for j1, j2, ord_s, disp in bonds:
        is_c = frozenset((j1, j2)) in cosy_set
        oa = f' Order="{ord_s}"' if ord_s != "1" else ""
        # JACS/JNP convention: COSY bonds ALWAYS render as solid Bold lines (overriding stereo wedges/hashes)
        da = ' Display="Bold" color="5"' if is_c else (f' Display="{disp}"' if disp else "")
        flines.append(f'    <b id="{nid_next()}" Z="{z_next()}" B="{node_ids[j1]}" E="{node_ids[j2]}"{oa}{da}/>')
    flines.append("  </fragment>")
    els.append("\n".join(flines))

    # HMBC arrows
    arrow_samples = []
    arrow_heads = []
    hs = int(pa["hmbc_head_size"]); lw_h = float(pa["hmbc_line_width_pt"])
    for _, _, s0, c1, c2, s3, arr, _ in cd_final:
        arrow_samples.extend(arr)
        te_v = s3 - c2; nt_v = float(np.linalg.norm(te_v))
        u_tip = (te_v / nt_v) if nt_v > 1e-6 else np.array([1.0, 0.0])
        arrow_heads.append(s3)
        arrow_heads.append(s3 - u_tip * 1.6)
        ps = f"{s0[0]:.2f} {s0[1]:.2f} {s0[0]:.2f} {s0[1]:.2f} {c1[0]:.2f} {c1[1]:.2f} {c2[0]:.2f} {c2[1]:.2f} {s3[0]:.2f} {s3[1]:.2f} {s3[0]:.2f} {s3[1]:.2f}"
        els.append(f'  <curve id="{nid_next()}" Z="{z_next()}" CurvePoints="{ps}" FillType="None" LineWidth="{lw_h:.2f}" color="4" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="{hs}" ArrowheadCenterSize="{int(hs*0.86)}" ArrowheadWidth="{int(hs*0.30)}"/>')

    # Snug, arrow-avoiding vertex-hugging atom numbering (rectangular bbox check vs HMBC shafts, arrowheads, and bonds!)
    bond_segs = [(pts[a], pts[b], 1.25 if ord_s in ("2", "3") else 0.0) for a, b, ord_s, _ in bonds]
    het_pts = [pts[k] for k in pts if elems[k] != 6]
    all_heavy_map = {k: pts[k] for k in pts if elems[k] != 1}
    arr_np = np.array(arrow_samples) if arrow_samples else np.zeros((0, 2))
    head_np = np.array(arrow_heads) if arrow_heads else np.zeros((0, 2))
    ov_lbls = overrides.get("fig1a_label_offsets", {})
    num_sz = float(pa["carbon_num_size_pt"])
    placed = []  # (cx, cy, hw, hh)
    def pt_seg(p, a, b):
        v = b - a; l2 = np.dot(v, v)
        t = 0.0 if l2 < 1e-6 else max(0.0, min(1.0, np.dot(p - a, v) / l2))
        return float(np.linalg.norm(p - (a + t * v)))

    # Number all carbons, plus any ring heteroatom explicitly assigned a pure-numeric position label (e.g. '1', "2'")
    num_targets = [
        k for k in pts
        if elems[k] == 6 or (elems[k] not in (1, 6) and bool(re.match(r"^\d+['′]?$", k)))
    ]
    for ck in num_targets:
        p = pts[ck]
        disp_ck = ck.replace("'", "′")
        hw_b = max(1.9, len(disp_ck) * num_sz * 0.29)
        hh_b = num_sz * 0.44
        if ck in ov_lbls:
            best_xy = p + np.array(ov_lbls[ck], float)
        else:
            # Exterior bisector direction away from incident bonds (natural ChemDraw vertex corner!)
            nbs_xy = adj_pts.get(ck, [])
            ext_dir = None
            if nbs_xy:
                u_sum = np.zeros(2, float)
                for q in nbs_xy:
                    dv = q - p; ln = float(np.linalg.norm(dv))
                    if ln > 1e-4:
                        u_sum += dv / ln
                un = float(np.linalg.norm(u_sum))
                if un > 0.15:
                    ext_dir = -u_sum / un
            other_pts = [v for ok, v in all_heavy_map.items() if ok != ck]
            # Multi-char labels (e.g. '6-OCH3') sit slightly farther than short digits ('1', '14')
            extra_r = 2.6 if len(ck) >= 4 else (0.9 if elems[ck] != 6 else 0.0)
            rad_grid = (4.2 + extra_r, 5.1 + extra_r, 6.1 + extra_r, 7.2 + extra_r, 8.2 + extra_r)
            best_sc, best_xy = -1e9, p + np.array([4.8, -3.2])
            for rad in rad_grid:
                for ang in range(0, 360, 12):
                    th = math.radians(ang)
                    u_dir = np.array([math.cos(th), math.sin(th)])
                    # Account for wide multi-digit labels horizontally so text edge clears vertex cleanly
                    eff_r = rad + abs(u_dir[0]) * max(0.0, hw_b - 2.2) * 0.55
                    cand = p + eff_r * u_dir
                    cx, cy = float(cand[0]), float(cand[1])
                    # 1. Clearance from chemical bonds (check center + left/right corners of text box; extra margin for double/triple bonds)
                    db = min(
                        min(pt_seg(cand, s1, s2),
                            pt_seg(np.array([cx - hw_b * 0.7, cy]), s1, s2),
                            pt_seg(np.array([cx + hw_b * 0.7, cy]), s1, s2)) - b_extra
                        for s1, s2, b_extra in bond_segs
                    )
                    # 2. Exact rectangular text-box clearance from HMBC curve shafts AND arrowheads!
                    if len(arr_np):
                        dx_a = np.maximum(0.0, np.abs(arr_np[:, 0] - cx) - hw_b)
                        dy_a = np.maximum(0.0, np.abs(arr_np[:, 1] - cy) - hh_b)
                        da_box = float(np.min(np.hypot(dx_a, dy_a)))
                    else:
                        da_box = 99.0
                    if len(head_np):
                        dx_h = np.maximum(0.0, np.abs(head_np[:, 0] - cx) - hw_b)
                        dy_h = np.maximum(0.0, np.abs(head_np[:, 1] - cy) - hh_b)
                        dh_tip = float(np.min(np.hypot(dx_h, dy_h)))
                    else:
                        dh_tip = 99.0
                    arr_pen = max(0.0, 1.8 - da_box) * 4.5 + max(0.0, 2.6 - dh_tip) * 5.8
                    # 3. Clearance from heteroatoms, ring labels, and other placed numbers
                    dh = min((np.linalg.norm(cand - q) for q in het_pts if np.linalg.norm(q - p) > 1e-3), default=99.0) - (3.2 + hw_b * 0.35)
                    dr = min((np.linalg.norm(cand - q) for q in ring_pts), default=99.0) - (2.6 + hw_b * 0.30)
                    lbl_pen = 0.0
                    for px_l, py_l, phw, phh in placed:
                        ov_x = (hw_b + phw + 1.0) - abs(cx - px_l)
                        ov_y = (hh_b + phh + 0.8) - abs(cy - py_l)
                        if ov_x > 0 and ov_y > 0:
                            lbl_pen += 8.0 + min(ov_x, ov_y) * 3.0
                    # 4. Hard ownership guard: label MUST stay closer to its own atom than to any other heavy atom!
                    d_other = min((float(np.linalg.norm(cand - q)) for q in other_pts), default=99.0)
                    own_pen = 0.0 if eff_r < 0.88 * d_other else (eff_r - 0.88 * d_other) * 4.5 + 4.0
                    bis_bonus = (0.75 * float(np.dot(u_dir, ext_dir))) if ext_dir is not None else 0.0
                    # Strong proximity preference + explicit arrow/arrowhead avoidance!
                    clear_sc = min(db, dh, dr, da_box + 1.4)
                    sc = min(clear_sc, 3.8) + 0.16 * max(0.0, clear_sc - 3.8) + bis_bonus - 0.72 * (rad - rad_grid[0]) - arr_pen - lbl_pen - own_pen
                    if sc > best_sc:
                        best_sc, best_xy = sc, cand
        placed.append((float(best_xy[0]), float(best_xy[1]), hw_b, hh_b))
        els.append(f'  <t id="{nid_next()}" p="{best_xy[0]:.2f} {best_xy[1] + num_sz * 0.34:.2f}" Z="{z_next()}" IgnoreWarnings="yes" CaptionJustification="Center" Justification="Center" LineHeight="auto"><s font="3" size="{num_sz:.1f}" color="6">{disp_ck}</s></t>')

    # Legend + Title
    lx, ly = CANVAS_W - 64.0, 20.0
    ps_l = f"{lx:.2f} {ly:.2f} {lx:.2f} {ly:.2f} {lx:.2f} {ly:.2f} {lx+18:.2f} {ly:.2f} {lx+18:.2f} {ly:.2f} {lx+18:.2f} {ly:.2f}"
    els.append(f'  <curve id="{nid_next()}" Z="{z_next()}" CurvePoints="{ps_l}" FillType="None" LineWidth="{pa["bold_width_pt"]:.2f}" color="5"/>')
    els.append(f'  <t id="{nid_next()}" p="{lx+23:.2f} {ly+3:.2f}" Z="{z_next()}" IgnoreWarnings="yes" CaptionJustification="Left" Justification="Left" LineHeight="auto"><s font="3" size="9.0" color="3" face="1">COSY</s></t>')
    s0l, c1l, c2l, s3l, _ = bezier_pts(np.array([lx, ly + 16.0]), np.array([lx + 18.0, ly + 16.0]), 4.2, 0.0, 0.0)
    ps_h = f"{s0l[0]:.2f} {s0l[1]:.2f} {s0l[0]:.2f} {s0l[1]:.2f} {c1l[0]:.2f} {c1l[1]:.2f} {c2l[0]:.2f} {c2l[1]:.2f} {s3l[0]:.2f} {s3l[1]:.2f} {s3l[0]:.2f} {s3l[1]:.2f}"
    els.append(f'  <curve id="{nid_next()}" Z="{z_next()}" CurvePoints="{ps_h}" FillType="None" LineWidth="{lw_h:.2f}" color="4" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="{hs}" ArrowheadCenterSize="{int(hs*0.86)}" ArrowheadWidth="{int(hs*0.30)}"/>')
    els.append(f'  <t id="{nid_next()}" p="{lx+23:.2f} {ly+19:.2f}" Z="{z_next()}" IgnoreWarnings="yes" CaptionJustification="Left" Justification="Left" LineHeight="auto"><s font="3" size="9.0" color="3" face="1">HMBC</s></t>')
    els.append(f'  <t id="{nid_next()}" p="{0.5*(OX+max_x):.2f} {max_y+28:.2f}" Z="{z_next()}" IgnoreWarnings="yes" CaptionJustification="Center" Justification="Center" LineHeight="auto"><s font="3" size="10.5" color="3" face="1">{cid}</s></t>')

    xml = f'''<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >
<CDXML CreationProgram="np-nmr-pub-kit-v1.0"
 BondLength="{pa["bond_length_pt"]:.1f}" BondSpacing="18" ChainAngle="120"
 LineWidth="{pa["line_width_pt"]:.2f}" BoldWidth="{pa["bold_width_pt"]:.1f}" MarginWidth="1.6" HashSpacing="2.5"
 LabelFont="3" LabelSize="10" CaptionFont="3" CaptionSize="10"
 BoundingBox="0 0 {CANVAS_W:.0f} {CANVAS_H:.0f}">
<colortable>
  <color r="1.00" g="1.00" b="1.00"/>
  <color r="0.00" g="0.00" b="0.00"/>
  <color r="{c_hmbc[0]:.3f}" g="{c_hmbc[1]:.3f}" b="{c_hmbc[2]:.3f}"/>
  <color r="{c_cosy[0]:.3f}" g="{c_cosy[1]:.3f}" b="{c_cosy[2]:.3f}"/>
  <color r="{c_num[0]:.3f}" g="{c_num[1]:.3f}" b="{c_num[2]:.3f}"/>
  <color r="{c_ring[0]:.3f}" g="{c_ring[1]:.3f}" b="{c_ring[2]:.3f}"/>
</colortable>
<fonttable>
  <font id="3" charset="iso-8859-1" name="Arial"/>
  <font id="4" charset="iso-8859-1" name="Times New Roman"/>
</fonttable>
<page id="1" BoundingBox="0 0 {CANVAS_W:.0f} {CANVAS_H:.0f}" Width="{CANVAS_W:.0f}" Height="{CANVAS_H:.0f}" HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1">
''' + "\n".join(els) + "\n</page>\n</CDXML>\n"

    cdxml_out = out_dir / f"{sid}_Fig1A_COSY_HMBC.cdxml"
    cdxml_out.write_text(xml, encoding="utf-8")

    # Export pure-vector SVG, PDF, and 600-dpi PNG into _build/
    fig = plt.figure(figsize=(CANVAS_W / 72.0, CANVAS_H / 72.0), dpi=600)
    ax = fig.add_axes([0, 0, 1, 1])
    render_cdxml_on_ax(ax, cdxml_out, title_text=cid)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(bd / f"Fig1A_{sid}.{ext}", format=ext, dpi=600, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print(f"[build-fig1a] Style={style_name} -> {cdxml_out}")
    return cdxml_out


# ==============================================================================
# SUBCOMMAND 4: RENDER-3D (PYMOL 600 DPI + AUTOMATIC PURE-PYTHON FALLBACK!)
# ==============================================================================
def fallback_python_3d_render(mol_h, atom_names, keep_hs, R_cam, pymol_colors, png_out: Path, coords_out: Path, width=2400, height=2100):
    """Zero-PyMOL pure-Python shaded 3D ball-and-stick fallback renderer."""
    conf = mol_h.GetConformer()
    coords = {atom_names[i]: np.array([conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]) for i in range(mol_h.GetNumAtoms())}
    all_pts = np.array(list(coords.values()))
    ctr = 0.5 * (all_pts.min(axis=0) + all_pts.max(axis=0))
    proj_c = {k: R_cam @ (v - ctr) for k, v in coords.items()}
    max_x = max(abs(p[0]) for p in proj_c.values()) + 2.1
    max_y = max(abs(p[1]) for p in proj_c.values()) + 2.1
    half_h = max(max_y, max_x / (width / height))
    cam_dist = half_h / math.tan(math.radians(10.0))
    vdw = {"C": 1.70, "H": 1.20, "O": 1.52, "N": 1.55, "Br": 1.85, "Cl": 1.75, "F": 1.47, "S": 1.80, "P": 1.80}
    keep_set = set(keep_hs)
    atom_2d = {}
    for i, at in enumerate(mol_h.GetAtoms()):
        nm = atom_names[i]; pc = proj_c[nm]; zc = pc[2] - cam_dist
        hh = (-zc) * math.tan(math.radians(10.0))
        px = width * 0.5 + (pc[0] / hh) * (height * 0.5)
        py = height * 0.5 - (pc[1] / hh) * (height * 0.5)
        rpx = (vdw.get(at.GetSymbol(), 1.5) * 0.22 / hh) * (height * 0.5)
        atom_2d[nm] = {"elem": at.GetSymbol(), "px": round(float(px), 2), "py": round(float(py), 2), "z_cam": round(float(zc), 4), "r_px": round(float(rpx), 2)}

    fig = plt.figure(figsize=(width / 600.0, height / 600.0), dpi=600, facecolor="none")
    ax = fig.add_axes([0, 0, 1, 1], facecolor="none")
    vis = [at.GetAtomicNum() != 1 or atom_names[i] in keep_set for i, at in enumerate(mol_h.GetAtoms())]
    items = []
    for b in mol_h.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if vis[i] and vis[j]:
            a1, a2 = atom_2d[atom_names[i]], atom_2d[atom_names[j]]
            items.append(("b", 0.5 * (a1["z_cam"] + a2["z_cam"]), a1, a2, max(1, int(round(b.GetBondTypeAsDouble())))))
    for i, at in enumerate(mol_h.GetAtoms()):
        if vis[i]:
            a1 = atom_2d[atom_names[i]]
            items.append(("a", a1["z_cam"], a1, None, 0))
    items.sort(key=lambda x: x[1])
    for tp, _, a1, a2, bo in items:
        if tp == "b":
            c1 = pymol_colors.get(a1["elem"], [0.65, 0.65, 0.65]); c2 = pymol_colors.get(a2["elem"], [0.65, 0.65, 0.65])
            lw = 2.0 if "H" in (a1["elem"], a2["elem"]) else 3.0
            xm, ym = 0.5 * (a1["px"] + a2["px"]), 0.5 * (a1["py"] + a2["py"])
            ax.plot([a1["px"], a2["px"]], [a1["py"], a2["py"]], color="#2A2A2A", lw=lw + 1.0, solid_capstyle="round")
            ax.plot([a1["px"], xm], [a1["py"], ym], color=c1, lw=lw, solid_capstyle="round")
            ax.plot([xm, a2["px"]], [ym, a2["py"]], color=c2, lw=lw, solid_capstyle="round")
        else:
            c1 = pymol_colors.get(a1["elem"], [0.65, 0.65, 0.65])
            ax.add_patch(mpatches.Circle((a1["px"], a1["py"]), a1["r_px"], facecolor=c1, edgecolor="#2A2A2A", lw=0.6))
            hi = [min(1.0, v + 0.35) for v in c1]
            ax.add_patch(mpatches.Circle((a1["px"] - 0.28 * a1["r_px"], a1["py"] - 0.28 * a1["r_px"]), 0.38 * a1["r_px"], facecolor=hi, edgecolor="none", alpha=0.8))
    ax.set_xlim(0, width); ax.set_ylim(height, 0); ax.set_aspect("equal"); ax.axis("off")
    fig.savefig(png_out, dpi=600, transparent=True)
    plt.close(fig)
    coords_out.write_text(json.dumps({"renderer": "python-fallback", "width": width, "height": height, "dpi": 600, "R_cam": R_cam.tolist(), "origin": ctr.tolist(), "atoms": atom_2d}, indent=2), encoding="utf-8")


def resolve_noesy_3d_atoms(spec: dict, mol_h: Chem.Mol, atom_names: list[str], jnp_to_3d_heavy: dict[str, int], n_beta: np.ndarray) -> tuple[list[dict], list[str]]:
    """Map every fig1b_noesy entry to concrete MOL2 H atom names + selective keep_hs list.

    Enforces consistent 1-to-1 bijection for diastereotopic CH2 pairs (e.g. H-10a / H-10b)
    when h1_face/h2_face are omitted, preventing duplicate arrows on the same 3D H atom.
    """
    conf = mol_h.GetConformer()
    pos3 = lambda i: np.array([conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z])
    name_to_idx = {nm: i for i, nm in enumerate(atom_names)}

    def h_candidates(atom_lbl: str, face: str | None) -> list[int]:
        # Allow explicit CIF H name directly
        safe_nm = atom_lbl.replace("'", "p")
        if safe_nm in name_to_idx and mol_h.GetAtomWithIdx(name_to_idx[safe_nm]).GetAtomicNum() == 1:
            return [name_to_idx[safe_nm]]
        hvy_idx = jnp_to_3d_heavy.get(atom_lbl)
        if hvy_idx is None:
            raise SystemExit(f"ERROR: NOESY atom '{atom_lbl}' not found in molecule!")
        hs = [nb.GetIdx() for nb in mol_h.GetAtomWithIdx(hvy_idx).GetNeighbors() if nb.GetAtomicNum() == 1]
        if not hs:
            return [hvy_idx]
        if len(hs) == 2 and face:
            p_c = pos3(hvy_idx)
            projs = [(float(np.dot(pos3(hi) - p_c, n_beta)), hi) for hi in hs]
            projs.sort()
            if face.lower() in ("alpha", "down"): return [projs[0][1]]
            if face.lower() in ("beta", "up"): return [projs[-1][1]]
        return hs

    # Pre-pass: globally resolve 1-to-1 bijection for any CH2 (2 H atoms) carrying 2 distinct H labels (e.g. H-10a, H-10b)
    ch2_labels: dict[str, list[str]] = {}
    ch2_face_lock: dict[tuple[str, str], int] = {}
    for item in spec["fig1b_noesy"]:
        for a_key, h_key, f_key in (("atom1", "h1", "h1_face"), ("atom2", "h2", "h2_face")):
            albl = item[a_key]
            hlbl = item[h_key]
            face = item.get(f_key)
            all_hs = h_candidates(albl, None)
            if len(all_hs) == 2:
                lbls = ch2_labels.setdefault(albl, [])
                if hlbl not in lbls:
                    lbls.append(hlbl)
                if face:
                    fc = h_candidates(albl, face)
                    if len(fc) == 1:
                        ch2_face_lock[(albl, hlbl)] = fc[0]

    ch2_resolved: dict[tuple[str, str], int] = dict(ch2_face_lock)
    for albl, lbls in ch2_labels.items():
        if len(lbls) != 2:
            continue
        hs = h_candidates(albl, None)
        l0, l1 = lbls[0], lbls[1]
        # If one of the two labels is face-locked, assign the remaining H to the sibling label
        if (albl, l0) in ch2_resolved and (albl, l1) not in ch2_resolved:
            other_h = hs[1] if ch2_resolved[(albl, l0)] == hs[0] else hs[0]
            ch2_resolved[(albl, l1)] = other_h
            continue
        if (albl, l1) in ch2_resolved and (albl, l0) not in ch2_resolved:
            other_h = hs[1] if ch2_resolved[(albl, l1)] == hs[0] else hs[0]
            ch2_resolved[(albl, l0)] = other_h
            continue
        if (albl, l0) in ch2_resolved and (albl, l1) in ch2_resolved:
            continue

        # Neither label face-locked: evaluate both 1-to-1 bijections by total 3D distance across all entries touching l0/l1
        def _bijection_cost(h_for_l0: int, h_for_l1: int) -> float:
            total = 0.0
            for it in spec["fig1b_noesy"]:
                if it["atom1"] == albl and it["h1"] in (l0, l1):
                    hi = h_for_l0 if it["h1"] == l0 else h_for_l1
                    oc = [ch2_resolved[(it["atom2"], it["h2"])]] if (it["atom2"], it["h2"]) in ch2_resolved else h_candidates(it["atom2"], it.get("h2_face"))
                    total += min(float(np.linalg.norm(pos3(hi) - pos3(j))) for j in oc)
                if it["atom2"] == albl and it["h2"] in (l0, l1):
                    hi = h_for_l0 if it["h2"] == l0 else h_for_l1
                    oc = [ch2_resolved[(it["atom1"], it["h1"])]] if (it["atom1"], it["h1"]) in ch2_resolved else h_candidates(it["atom1"], it.get("h1_face"))
                    total += min(float(np.linalg.norm(pos3(hi) - pos3(j))) for j in oc)
            return total

        cost_a = _bijection_cost(hs[0], hs[1])
        cost_b = _bijection_cost(hs[1], hs[0])
        if cost_a <= cost_b:
            ch2_resolved[(albl, l0)] = hs[0]
            ch2_resolved[(albl, l1)] = hs[1]
        else:
            ch2_resolved[(albl, l0)] = hs[1]
            ch2_resolved[(albl, l1)] = hs[0]

    resolved = []
    keep_hs = set()
    seen_pairs: set[frozenset[int]] = set()
    for item in spec["fig1b_noesy"]:
        k1 = (item["atom1"], item["h1"])
        k2 = (item["atom2"], item["h2"])
        c1 = [ch2_resolved[k1]] if k1 in ch2_resolved else h_candidates(item["atom1"], item.get("h1_face"))
        c2 = [ch2_resolved[k2]] if k2 in ch2_resolved else h_candidates(item["atom2"], item.get("h2_face"))
        # Pick shortest 3D pair (especially for methyl CH3 groups!)
        best_pair = min(((np.linalg.norm(pos3(i) - pos3(j)), i, j) for i in c1 for j in c2), key=lambda x: x[0])
        d_calc, i1, i2 = best_pair
        pair_key = frozenset((i1, i2))
        if pair_key in seen_pairs:
            print(f"[render-3d] Note: skipped duplicate 3D NOESY arrow on identical atom pair {item['h1']}<->{item['h2']} ({atom_names[i1]}<->{atom_names[i2]})")
            continue
        seen_pairs.add(pair_key)
        # Keep all 3 H's of a participating methyl so CH3 looks chemically natural!
        for hi in (c1 if len(c1) == 3 else [i1]): keep_hs.add(atom_names[hi])
        for hi in (c2 if len(c2) == 3 else [i2]): keep_hs.add(atom_names[hi])
        resolved.append({
            "h1": item["h1"], "h2": item["h2"],
            "name1": atom_names[i1], "name2": atom_names[i2],
            "idx1": i1, "idx2": i2,
            "dist_angstrom": item.get("dist_angstrom") or round(float(d_calc), 2),
            "category": item["category"],
        })
    return resolved, sorted(keep_hs)


def _pymol_cache_file() -> Path:
    import tempfile
    d = Path(tempfile.gettempdir()) / "antigravity_nmr_cache"
    d.mkdir(parents=True, exist_ok=True)
    return d / "pymol_availability.json"


def _get_cached_pymol_status() -> bool | None:
    import platform, time
    p = _pymol_cache_file()
    if not p.is_file():
        return None
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
        key = f"{platform.system()}_{platform.machine()}"
        rec = d.get(key)
        if rec and (time.time() - float(rec.get("ts", 0))) < 7 * 86400:
            return bool(rec.get("ok"))
    except Exception:
        pass
    return None


def _set_cached_pymol_status(ok: bool, note: str = "") -> None:
    import platform, time
    p = _pymol_cache_file()
    d = {}
    try:
        if p.is_file():
            d = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        d = {}
    key = f"{platform.system()}_{platform.machine()}"
    d[key] = {"ok": bool(ok), "ts": time.time(), "note": note[:200]}
    try:
        p.write_text(json.dumps(d, indent=2), encoding="utf-8")
    except Exception:
        pass


def cmd_render_3d(spec: dict, out_dir: Path, style_name: str, preset: dict, overrides: dict, no_pymol: bool = False, fast_3d: bool = False) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    cid = spec["compound_id"]; sid = safe_id(cid)
    mol_h, atom_names, jnp_to_3d_heavy, prov = build_3d_mol(spec, fast_3d=fast_3d)
    conf = mol_h.GetConformer()
    coords = {atom_names[i]: np.array([conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]) for i in range(mol_h.GetNumAtoms())}

    # Principal plane PCA for oblique 25-35 deg view
    heavy_xyz = np.array([coords[atom_names[i]] for i, a in enumerate(mol_h.GetAtoms()) if a.GetAtomicNum() != 1])
    ctr = heavy_xyz.mean(axis=0)
    _, _, Vt = np.linalg.svd(heavy_xyz - ctr)
    ex, ey_p, n_beta = Vt[0], Vt[1], Vt[2]
    # Orient n_beta so beta NOESY H's point toward +n_beta
    beta_vecs = []
    for n_item in spec["fig1b_noesy"]:
        if n_item["category"] == "beta":
            for ak in (n_item["atom1"], n_item["atom2"]):
                if ak in jnp_to_3d_heavy:
                    hi = jnp_to_3d_heavy[ak]
                    for nb in mol_h.GetAtomWithIdx(hi).GetNeighbors():
                        if nb.GetAtomicNum() == 1:
                            beta_vecs.append(coords[atom_names[nb.GetIdx()]] - coords[atom_names[hi]])
    if beta_vecs and float(np.dot(np.sum(beta_vecs, axis=0), n_beta)) < 0:
        n_beta = -n_beta
    ey_p = np.cross(n_beta, ex); ey_p /= (np.linalg.norm(ey_p) + 1e-9)
    R0 = np.vstack([ex, n_beta, -ey_p])
    if np.linalg.det(R0) < 0: R0[2] = -R0[2]

    resolved_noesy, keep_hs = resolve_noesy_3d_atoms(spec, mol_h, atom_names, jnp_to_3d_heavy, n_beta)
    # Channel 2 Studio overrides: honor user-edited keep_hs & custom_noesy from 3D_NOESY_Studio.html!
    name_to_idx = {nm: i for i, nm in enumerate(atom_names)}
    if overrides.get("custom_noesy"):
        new_resolved = []
        for cn in overrides["custom_noesy"]:
            n1, n2 = cn["name1"], cn["name2"]
            if n1 in name_to_idx and n2 in name_to_idx:
                i1, i2 = name_to_idx[n1], name_to_idx[n2]
                d_calc = float(np.linalg.norm(coords[n1] - coords[n2]))
                new_resolved.append({
                    "h1": cn.get("h1", n1), "h2": cn.get("h2", n2),
                    "name1": n1, "name2": n2, "idx1": i1, "idx2": i2,
                    "dist_angstrom": round(d_calc, 2),
                    "category": cn.get("category", "beta"),
                    "bulge_studio": cn.get("bulge_studio"),
                })
        if new_resolved:
            resolved_noesy = new_resolved
    if overrides.get("keep_hs") is not None:
        valid_kh = [nm for nm in overrides["keep_hs"] if nm in name_to_idx]
        if valid_kh:
            keep_hs = sorted(set(valid_kh))
    key_single = sorted({r["name1"] for r in resolved_noesy} | {r["name2"] for r in resolved_noesy})

    # Choose camera matrix: explicit pymol_R_T from 3D_NOESY_Studio.html > tilt/azim/roll override > auto zero-eclipse search!
    def rx(d): t=math.radians(d); return np.array([[1,0,0],[0,math.cos(t),-math.sin(t)],[0,math.sin(t),math.cos(t)]])
    def ry(d): t=math.radians(d); return np.array([[math.cos(t),0,math.sin(t)],[0,1,0],[-math.sin(t),0,math.cos(t)]])
    def rz(d): t=math.radians(d); return np.array([[math.cos(t),-math.sin(t),0],[math.sin(t),math.cos(t),0],[0,0,1]])

    if "pymol_R_T" in overrides:
        R_cam = np.array(overrides["pymol_R_T"], float).reshape(3, 3).T
    elif all(k in overrides for k in ("tilt", "azim", "roll")):
        R_cam = rz(overrides["roll"]) @ rx(overrides["tilt"]) @ ry(overrides["azim"]) @ R0
    else:
        # Deterministic Kabsch 2D-to-3D orientation alignment so Panel (B) matches Panel (A) without LLM guessing!
        heavy_nms = [atom_names[i] for i, a in enumerate(mol_h.GetAtoms()) if a.GetAtomicNum() != 1]
        R_align = None
        P2_target = None
        shared_nms = []
        try:
            pts_2d, _, elems_2d, _ = get_2d_geometry(spec, bond_len=14.4, quiet=True)
            p2_list, p3_list = [], []
            for lbl, h_idx in jnp_to_3d_heavy.items():
                if lbl in pts_2d and elems_2d.get(lbl, 6) != 1:
                    nm_h = atom_names[h_idx]
                    p2_list.append([pts_2d[lbl][0], -pts_2d[lbl][1], 0.0])  # Flip CDXML Y-down to 3D Y-up
                    p3_list.append(coords[nm_h] - ctr)
                    shared_nms.append(nm_h)
            if len(p2_list) >= 4:
                P2 = np.array(p2_list, float)
                P2 -= P2.mean(axis=0)
                P2_scale = float(np.linalg.norm(P2)) + 1e-9
                P2 /= P2_scale
                P3 = np.array(p3_list, float)
                P3 -= P3.mean(axis=0)
                P3 /= (float(np.linalg.norm(P3)) + 1e-9)
                P2_target = P2[:, :2]
                # Kabsch SVD for proper 3D rotation aligning 3D XY projection onto Panel (A) 2D XY
                H_cov = P3.T @ P2
                U_k, _, Vt_k = np.linalg.svd(H_cov)
                # Test both front/back proper rotations (det = +1) since P2 has z=0 (rank 2)
                R_cands = []
                for sgn_z in (1.0, -1.0):
                    D_k = np.diag([1.0, 1.0, sgn_z])
                    Rc = Vt_k.T @ D_k @ U_k.T
                    if np.linalg.det(Rc) < 0:
                        D_k[2, 2] *= -1.0
                        Rc = Vt_k.T @ D_k @ U_k.T
                    # Prefer orientation where beta-face NOESY hydrogens face viewer (+z) or upward (+y)
                    b_score = 0.0
                    if beta_vecs:
                        bv_rot = Rc @ np.sum(beta_vecs, axis=0)
                        b_score = float(bv_rot[2]) * 1.2 + float(bv_rot[1]) * 0.4
                    xy_err = float(np.sum((P3 @ Rc.T)[:, :2] * P2_target))
                    R_cands.append((xy_err * 3.0 + b_score * 0.3, Rc))
                R_cands.sort(key=lambda x: -x[0])
                R_align = R_cands[0][1]
        except Exception:
            R_align = None

        if R_align is not None:
            # Oblique 26-34 deg stereo-reveal tilt around the Panel-(A)-aligned frame (never flat face-on!)
            best_sc, R_cam, best_ty = -1e9, rx(28.0) @ ry(-12.0) @ R_align, (28, -12)
            for tilt in (-34, -26, 26, 34):
                for yaw in (-24, -16, -8, 0, 8, 16, 24):
                    R = rx(tilt) @ ry(yaw) @ R_align
                    P3_all = {k: R @ (coords[k] - ctr) for k in set(key_single + heavy_nms)}
                    min_hh = min(
                        (np.linalg.norm(P3_all[key_single[i]][:2] - P3_all[key_single[j]][:2])
                         for i in range(len(key_single)) for j in range(i + 1, len(key_single))),
                        default=2.0,
                    )
                    occ = sum(
                        1 for h in key_single for a in heavy_nms
                        if P3_all[a][2] > P3_all[h][2] + 0.45 and np.linalg.norm(P3_all[a][:2] - P3_all[h][:2]) < 0.65
                    )
                    # Measure 2D orientation fidelity against Panel (A)
                    proj_s = np.array([P3_all[nm][:2] for nm in shared_nms], float)
                    proj_s -= proj_s.mean(axis=0)
                    proj_s /= (float(np.linalg.norm(proj_s)) + 1e-9)
                    align_corr = float(np.sum(proj_s * P2_target))
                    # Reward beta-face hydrogens pointing upward (+y) and forward (+z) for intuitive chair/cage reading
                    beta_bonus = 0.0
                    if beta_vecs:
                        bv_r = R @ np.sum(beta_vecs, axis=0)
                        bn = float(np.linalg.norm(bv_r)) + 1e-9
                        beta_bonus = (float(bv_r[1]) / bn) * 0.6 + (float(bv_r[2]) / bn) * 0.4
                    h_xy = np.array([P3_all[nm][:2] for nm in heavy_nms], float)
                    area_bonus = float(np.std(h_xy[:, 0]) * np.std(h_xy[:, 1])) * 0.10
                    sc = min_hh * 1.8 - occ * 0.55 + align_corr * 2.2 + beta_bonus + area_bonus
                    if sc > best_sc:
                        best_sc, R_cam, best_ty = sc, R, (tilt, yaw)
            print(f"[render-3d] Kabsch 2D-aligned camera selected (tilt={best_ty[0]}deg, yaw={best_ty[1]}deg)")
        else:
            best_sc, R_cam = -1e9, rx(30.0) @ ry(-35.0) @ R0
            for tilt in (26, 30, 34):
                for azim in range(-60, 65, 10):
                    R = rx(tilt) @ ry(azim) @ R0
                    P3 = {k: R @ (coords[k] - ctr) for k in set(key_single + heavy_nms)}
                    min_hh = min((np.linalg.norm(P3[key_single[i]][:2] - P3[key_single[j]][:2]) for i in range(len(key_single)) for j in range(i + 1, len(key_single))), default=2.0)
                    occ = sum(1 for h in key_single for a in heavy_nms if P3[a][2] > P3[h][2] + 0.45 and np.linalg.norm(P3[a][:2] - P3[h][:2]) < 0.65)
                    sc = min_hh * 2.0 - occ * 0.45
                    if sc > best_sc: best_sc, R_cam = sc, R

    bd = bdir(out_dir)
    mol2_path = bd / f"{sid}_3d.mol2"
    write_mol2(mol_h, atom_names, mol2_path, cid)
    png_out = bd / f"Fig1B_{sid}_PyMOL.png"
    pse_out = bd / f"Fig1B_{sid}_PyMOL.pse"
    coords_out = bd / f"{sid}_pymol_coords.json"
    job_path = bd / f"{sid}_pymol_job.json"

    pb = preset["panel_b"]
    rw, rh, rdpi = (1400, 1225, 300) if fast_3d else (2400, 2100, 600)
    job = {
        "mol2_path": str(mol2_path), "keep_hs": keep_hs, "pymol_colors": pb["pymol_colors"],
        "stick_radius": pb["stick_radius"], "sphere_scale": pb["sphere_scale"],
        "R_cam": R_cam.tolist(), "zoom": float(overrides.get("zoom", 1.0)),
        "width": rw, "height": rh, "dpi": rdpi,
        "png_out": str(png_out), "pse_out": str(pse_out), "coords_out": str(coords_out),
    }
    job_path.write_text(json.dumps(job, indent=2), encoding="utf-8")

    used_pymol = False
    cached_pymol = _get_cached_pymol_status()
    if not no_pymol and cached_pymol is not False:
        # Layer 0: Discover an already-provisioned PyMOL Python executable directly!
        # Bypasses uv version mismatches (e.g. DSH Next bundled uv 0.12 vs system uv 0.13) & sandbox locks in ~2 s.
        direct_pythons: list[tuple[str, str]] = []
        if os.environ.get("PYMOL_PYTHON") and os.path.isfile(os.environ["PYMOL_PYTHON"]):
            direct_pythons.append(("env-PYMOL_PYTHON", os.environ["PYMOL_PYTHON"]))
        uv_cache_roots = []
        for cr in (
            os.environ.get("UV_CACHE_DIR"),
            str(Path(os.environ.get("LOCALAPPDATA", "")) / "uv" / "cache") if os.environ.get("LOCALAPPDATA") else None,
            str(Path.home() / "AppData" / "Local" / "uv" / "cache"),
            str(Path.home() / ".cache" / "uv"),
            str(Path.home() / "Library" / "Caches" / "uv"),
        ):
            if cr and os.path.isdir(cr) and cr not in uv_cache_roots:
                uv_cache_roots.append(cr)
        found_venvs: list[tuple[float, str]] = []
        for cr in uv_cache_roots:
            ev2 = Path(cr) / "environments-v2"
            if not ev2.is_dir():
                continue
            for sub in ev2.glob("pymol-render-worker*"):
                cand_py = (sub / "Scripts" / "python.exe") if os.name == "nt" else (sub / "bin" / "python")
                if cand_py.is_file():
                    try:
                        found_venvs.append((cand_py.stat().st_mtime, str(cand_py)))
                    except Exception:
                        found_venvs.append((0.0, str(cand_py)))
        for _, py_exe in sorted(found_venvs, reverse=True)[:2]:
            direct_pythons.append(("direct-cached-venv", py_exe))

        # Resolve uv candidates (prefer newer system uv on PATH before host-bundled older uv!)
        uv_cands: list[str] = []
        for cand_uv in (
            shutil.which("uv"),
            str(Path.home() / ".local" / "bin" / ("uv.exe" if os.name == "nt" else "uv")),
            os.environ.get("UV"),
            str(Path.home() / "AppData" / "Local" / "Programs" / "DSH NEXT" / "resources" / "app.asar.unpacked" / "node_modules" / "@dataiku" / "uv-win32-x64" / "bin" / "uv.exe"),
        ):
            if cand_uv and os.path.isfile(cand_uv):
                norm_u = os.path.normcase(os.path.abspath(cand_uv))
                if all(os.path.normcase(os.path.abspath(x)) != norm_u for x in uv_cands):
                    uv_cands.append(cand_uv)

        attempts: list[tuple[str, list[str], dict[str, str], Path | None]] = []
        base_env = os.environ.copy()
        for lbl_d, py_exe in direct_pythons:
            attempts.append((lbl_d, [py_exe, str(PYMOL_WORKER), "--job", str(job_path)], base_env, None))
        if uv_cands:
            uv_primary = uv_cands[0]
            # 1) Offline cached-env fast path
            attempts.append(("uv-offline", [uv_primary, "run", "--offline", str(PYMOL_WORKER), "--job", str(job_path)], base_env, None))
            # 2) Standard uv run (warms cache on brand-new machines)
            attempts.append(("uv-online", [uv_primary, "run", str(PYMOL_WORKER), "--job", str(job_path)], base_env, None))
            # 3) Sandbox-writable self-cleaning cache inside _build/ (for hosts blocking AppData\Local\uv\cache)
            tmp_uv_cache = bd / "_tmp_uv_cache"
            env_sb = base_env.copy()
            env_sb["UV_CACHE_DIR"] = str(tmp_uv_cache)
            env_sb["UV_LINK_MODE"] = "copy"
            attempts.append(("uv-sandbox-cache", [uv_primary, "run", str(PYMOL_WORKER), "--job", str(job_path)], env_sb, tmp_uv_cache))
        else:
            attempts.append(("python-direct", [sys.executable, str(PYMOL_WORKER), "--job", str(job_path)], base_env, None))

        last_err = ""
        for mode_lbl, worker_cmd, run_env, cleanup_dir in attempts:
            try:
                if cleanup_dir is not None:
                    cleanup_dir.mkdir(parents=True, exist_ok=True)
                res = subprocess.run(worker_cmd, capture_output=True, text=True, timeout=150, env=run_env)
                if res.returncode == 0 and png_out.is_file():
                    used_pymol = True
                    _set_cached_pymol_status(True, f"ok:{mode_lbl}")
                    print(f"[render-3d] PyMOL {rdpi}-dpi OK ({mode_lbl}) -> {png_out} (+ .pse)")
                    break
                last_err = (res.stderr or res.stdout).strip()[:240]
                low_err = last_err.lower()
                # Only cache negative platform status for genuine OS/CPU wheel incompatibility (never transient offline/sandbox errors!)
                if any(k in low_err for k in ("has no wheels with a matching", "no matching distribution")) and mode_lbl not in ("uv-offline", "direct-cached-venv"):
                    _set_cached_pymol_status(False, last_err)
                    break
            except Exception as e:
                last_err = str(e)[:240]
            finally:
                if cleanup_dir is not None and cleanup_dir.exists():
                    shutil.rmtree(cleanup_dir, ignore_errors=True)
        if not used_pymol:
            print(f"[render-3d] WARNING: PyMOL worker fallback triggered ({last_err}); switching to pure-Python 3D renderer")
    elif not no_pymol and cached_pymol is False:
        print("[render-3d] PyMOL wheel cached unavailable on this platform; using instant pure-Python 3D renderer")

    if not used_pymol:
        fallback_python_3d_render(mol_h, atom_names, keep_hs, R_cam, pb["pymol_colors"], png_out, coords_out, width=rw, height=rh)
        print(f"[render-3d] Pure-Python 3D fallback ({rw}x{rh}) OK -> {png_out}")

    # Persist resolved NOESY + provenance + mol2 metadata + renderer type for build-combined & build-word
    meta_3d = json.loads(coords_out.read_text(encoding="utf-8"))
    meta_3d["renderer"] = "pymol" if used_pymol else "fallback_python_3d"
    meta_3d["conformer_source"] = prov
    meta_3d["resolved_noesy"] = resolved_noesy
    meta_3d["keep_hs"] = keep_hs
    meta_3d["mol2_path"] = str(mol2_path)
    meta_3d["jnp_heavy_names"] = {k: atom_names[v] for k, v in jnp_to_3d_heavy.items()}
    coords_out.write_text(json.dumps(meta_3d, ensure_ascii=False, indent=2), encoding="utf-8")
    return meta_3d


# ==============================================================================
# SUBCOMMAND 5: BUILD-COMBINED (PDF + LAYERED SVG + PNG + EDITABLE PPTX + 3D HTML)
# ==============================================================================
def cmd_build_combined(spec: dict, out_dir: Path, style_name: str, preset: dict, overrides: dict):
    from pptx import Presentation
    from pptx.util import Inches, Pt
    from pptx.dml.color import RGBColor
    from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
    from lxml import etree

    cid = spec["compound_id"]; sid = safe_id(cid)
    bd = bdir(out_dir)
    pa = preset["panel_a"]; pb = preset["panel_b"]
    nst = pb["noesy_styles"]
    cdxml_a = out_dir / f"{sid}_Fig1A_COSY_HMBC.cdxml"
    pymol_png = bd / f"Fig1B_{sid}_PyMOL.png"
    coords_json = bd / f"{sid}_pymol_coords.json"
    if not cdxml_a.is_file(): cmd_build_fig1a(spec, out_dir, style_name, preset, overrides)
    if not coords_json.is_file(): cmd_render_3d(spec, out_dir, style_name, preset, overrides)

    meta = json.loads(coords_json.read_text(encoding="utf-8"))
    atoms = meta["atoms"]; resolved_noesy = meta["resolved_noesy"]
    im_raw = np.array(Image.open(pymol_png))
    ya, xa = np.where(im_raw[:, :, 3] > 10)
    x0 = max(0, int(xa.min()) - 185); x1 = min(im_raw.shape[1], int(xa.max()) + 245)
    y0 = max(0, int(ya.min()) - 140); y1 = min(im_raw.shape[0], int(ya.max()) + 175)
    im_crop = im_raw[y0:y1, x0:x1]; CW, CH = x1 - x0, y1 - y0
    crop_png = bd / f"_tmp_{sid}_PyMOL_cropped.png"
    Image.fromarray(im_crop).save(crop_png, dpi=(600, 600))

    def pt_px(nm):
        a = atoms[nm]
        return np.array([a["px"] - x0, a["py"] - y0], float), float(a["r_px"])

    # Compute NOESY Beziers with automatic multi-objective deconflictor (avoids arrow overlaps & heavy spheres!)
    ov_nb = overrides.get("fig1b_noesy_bulges", {})
    mol_ctr_px = np.mean([pt_px(k)[0] for k in atoms], axis=0)
    heavy_spheres_px = [(k, pt_px(k)[0], pt_px(k)[1]) for k in atoms if not k.upper().startswith("H")]

    def _build_noesy_geom(n_item, bulge_val):
        p0, r0 = pt_px(n_item["name1"]); p3, r3 = pt_px(n_item["name2"])
        dv = p3 - p0; L = float(np.linalg.norm(dv))
        u = dv / (L + 1e-9); norm = np.array([u[1], -u[0]]); mid = 0.5 * (p0 + p3)
        Q = mid + (1.35 * bulge_val) * norm
        t0 = Q - p0; t0 /= (np.linalg.norm(t0) + 1e-9); t3 = Q - p3; t3 /= (np.linalg.norm(t3) + 1e-9)
        s0 = p0 + t0 * (r0 + 13.0); s3 = p3 + t3 * (r3 + 13.0)
        c1 = s0 + 0.58 * (Q - s0); c2 = s3 + 0.58 * (Q - s3)
        ts = np.linspace(0.0, 1.0, 15)
        pts_arr = np.array([((1 - t) ** 3) * s0 + 3 * ((1 - t) ** 2) * t * c1 + 3 * (1 - t) * (t ** 2) * c2 + (t ** 3) * s3 for t in ts])
        return {**n_item, "s0": s0, "c1": c1, "c2": c2, "s3": s3, "bulge": round(float(bulge_val), 1), "_arr": pts_arr, "_L": L, "_norm": norm}

    noesy_geoms = []
    pinned_idx = set()
    pref_sgn = []
    for n in resolved_noesy:
        p0, _ = pt_px(n["name1"]); p3, _ = pt_px(n["name2"])
        dv = p3 - p0; L = float(np.linalg.norm(dv))
        if L < 1e-3:
            continue
        u = dv / L; norm = np.array([u[1], -u[0]]); mid = 0.5 * (p0 + p3)
        k_ov = f"{n['h1']}<->{n['h2']}"
        if n["category"] == "beta":
            ps = -1.0 if norm[1] > 0 else 1.0
        elif n["category"] == "alpha":
            ps = 1.0 if norm[1] > 0 else -1.0
        else:
            ps = 1.0 if np.dot(mid - mol_ctr_px, norm) >= 0 else -1.0
        pref_sgn.append(ps)
        if n.get("bulge_studio") is not None:
            b0 = float(n["bulge_studio"]) * (min(CW, CH) / 600.0)
            pinned_idx.add(len(noesy_geoms))
        elif k_ov in ov_nb:
            b0 = float(ov_nb[k_ov])
            pinned_idx.add(len(noesy_geoms))
        else:
            b0 = ps * min(120.0, max(62.0, 0.34 * L))
        noesy_geoms.append(_build_noesy_geom(n, b0))

    def _noesy_single_cost(g, p_sgn):
        arr = g["_arr"]; inner = arr[2:-2]
        cost = 0.0
        # Stay cleanly inside cropped canvas
        for q in arr:
            if q[0] < 32 or q[0] > CW - 32 or q[1] < 32 or q[1] > CH - 32:
                cost += 28.0
        # Avoid cutting through heavy-atom spheres (makes 3D skeleton cleaner!)
        for _, sp_xy, sp_r in heavy_spheres_px:
            dmin = float(np.min(np.linalg.norm(inner - sp_xy, axis=1)))
            rad_lim = sp_r * 1.15
            if dmin < rad_lim:
                cost += ((rad_lim - dmin) / max(rad_lim, 1.0)) * 7.5
        # Mild preference for canonical face arch direction
        if (g["bulge"] * p_sgn) < 0:
            cost += 5.5
        return cost

    def _noesy_pair_cost(g1, g2):
        a1, a2 = g1["_arr"][2:-2], g2["_arr"][2:-2]
        D = np.linalg.norm(a1[:, None, :] - a2[None, :, :], axis=2)
        dmin = float(D.min())
        pen = 0.0
        if dmin < 34.0:
            cf = float(np.mean(D.min(axis=1) < 30.0))
            pen += cf * 24.0 + (34.0 - dmin) * 0.45
        # Direct crossing penalty
        p1, p2 = g1["_arr"], g2["_arr"]
        crossed = False
        for m1 in range(1, len(p1) - 2, 2):
            for m2 in range(1, len(p2) - 2, 2):
                if _segments_intersect(p1[m1], p1[m1 + 2], p2[m2], p2[m2 + 2]):
                    pen += 12.0
                    crossed = True
                    break
            if crossed:
                break
        return pen

    for _ in range(3):
        changed = False
        for idx_i, g in enumerate(noesy_geoms):
            if idx_i in pinned_idx:
                continue
            L = g["_L"]; ps = pref_sgn[idx_i]
            cur_b = g["bulge"]
            best_g = g
            best_c = _noesy_single_cost(g, ps) + sum(_noesy_pair_cost(g, noesy_geoms[j]) for j in range(len(noesy_geoms)) if j != idx_i)
            mags = [max(45.0, f * L) for f in (0.20, 0.28, 0.36, 0.45, 0.56)]
            cand_bs = [ps * min(175.0, m) for m in mags] + [-ps * min(145.0, m) for m in mags[:3]]
            for cb in cand_bs:
                tr = _build_noesy_geom(g, cb)
                cv = _noesy_single_cost(tr, ps) + sum(_noesy_pair_cost(tr, noesy_geoms[j]) for j in range(len(noesy_geoms)) if j != idx_i)
                if cv < best_c - 0.3:
                    best_c, best_g = cv, tr
            if best_g["bulge"] != cur_b:
                noesy_geoms[idx_i] = best_g
                changed = True
        if not changed:
            break

    arrow_pts_all = []
    for g in noesy_geoms:
        arrow_pts_all.extend(g.pop("_arr"))
        g.pop("_L", None); g.pop("_norm", None)

    # Pixel-level alpha-mask skeleton avoidance + C-H bond-aligned snug label placement (overridable via fig1b_label_offsets!)
    ov_hl = overrides.get("fig1b_label_offsets", {})
    h_entries = {}
    for n in resolved_noesy:
        h_entries[n["h1"]] = n["name1"]; h_entries[n["h2"]] = n["name2"]
    # Parse each H's covalently bonded parent heavy atom from mol2 so labels naturally extend along C-H / O-H vectors
    h_parent_map = {}
    try:
        m2_lines = Path(meta["mol2_path"]).read_text(encoding="utf-8").splitlines()
        m2_idx2name, m2_mode = {}, None
        for ln in m2_lines:
            s_ln = ln.strip()
            if s_ln == "@<TRIPOS>ATOM": m2_mode = "A"; continue
            if s_ln == "@<TRIPOS>BOND": m2_mode = "B"; continue
            if s_ln.startswith("@<TRIPOS>"): m2_mode = None; continue
            if m2_mode == "A" and s_ln:
                ps_m = s_ln.split()
                if len(ps_m) >= 6: m2_idx2name[int(ps_m[0])] = (ps_m[1], ps_m[5])
            elif m2_mode == "B" and s_ln:
                ps_m = s_ln.split()
                if len(ps_m) >= 3:
                    a1_i = m2_idx2name.get(int(ps_m[1])); a2_i = m2_idx2name.get(int(ps_m[2]))
                    if a1_i and a2_i:
                        if a1_i[1] == "H" and a2_i[1] != "H": h_parent_map[a1_i[0]] = a2_i[0]
                        elif a2_i[1] == "H" and a1_i[1] != "H": h_parent_map[a2_i[0]] = a1_i[0]
    except Exception:
        h_parent_map = {}

    alpha_occ = (im_crop[:, :, 3] > 25).astype(np.float32)
    px_per_pt_est = CH / (2.95 * 72.0)
    lbl_pt = float(pb["label_font_pt"])
    lbl_h_px = max(12.0, lbl_pt * 1.05 * px_per_pt_est)
    all_h_map = {hl: pt_px(nm)[0] for hl, nm in h_entries.items()}
    arr_np = np.array(arrow_pts_all) if arrow_pts_all else np.zeros((0, 2))
    placed_boxes = []  # (cx, cy, half_w, half_h)
    h_labels_placed = []

    # Place outer/peripheral hydrogens first so crowded interior labels find remaining clean pockets
    ordered_h = sorted(
        h_entries.items(),
        key=lambda kv: -float(np.linalg.norm(pt_px(kv[1])[0] - mol_ctr_px)),
    )
    for h_lbl, nm in ordered_h:
        p, r = pt_px(nm)
        disp = h_lbl.replace("'", "′")
        bw = max(22.0, len(disp) * lbl_pt * 0.62 * px_per_pt_est * 0.50)
        bh = lbl_h_px * 0.52
        if h_lbl in ov_hl:
            dx, dy = ov_hl[h_lbl]
            pos = p + np.array([dx, dy], float)
        else:
            out_v = p - mol_ctr_px
            out_n = float(np.linalg.norm(out_v))
            out_vec = (out_v / out_n) if out_n > 1e-3 else np.array([0.0, -1.0])
            # Natural C-H / O-H extension vector pointing away from bonded heavy atom
            p_nm = h_parent_map.get(nm)
            if p_nm and p_nm in atoms:
                bv = p - pt_px(p_nm)[0]
                bn = float(np.linalg.norm(bv))
                bond_vec = (bv / bn) if bn > 10.0 else out_vec
            else:
                bond_vec = out_vec
            other_h_pts = [q for ok, q in all_h_map.items() if ok != h_lbl]
            # Tight edge-clearance gap grid outside this hydrogen's rendered white sphere
            gap_grid = (8.0, 16.0, 26.0, 38.0)
            best_sc, pos = -1e9, p + bond_vec * (r + 12.0 + max(bw, bh) * 0.7)
            for gap in gap_grid:
                for ang in range(0, 360, 12):
                    th = math.radians(ang)
                    u_dir = np.array([math.cos(th), math.sin(th)])
                    # True anisotropic center offset so text box edge clears the white sphere by `gap`
                    eff_r = r + gap + abs(u_dir[0]) * (bw * 0.84) + abs(u_dir[1]) * (bh * 0.84)
                    cand = p + eff_r * u_dir
                    cx, cy = float(cand[0]), float(cand[1])
                    if not (bw + 14 <= cx <= CW - bw - 14 and bh + 12 <= cy <= CH - bh - 12):
                        continue
                    # 1. Exact pixel-level 3D skeleton overlap fraction from PyMOL alpha mask!
                    x1_b = max(0, int(cx - bw)); x2_b = min(CW, int(cx + bw) + 1)
                    y1_b = max(0, int(cy - bh)); y2_b = min(CH, int(cy + bh) + 1)
                    occ_frac = float(np.mean(alpha_occ[y1_b:y2_b, x1_b:x2_b])) if (x2_b > x1_b and y2_b > y1_b) else 1.0
                    # 2. Exact rectangular box-to-NOESY-curve clearance
                    if len(arr_np):
                        dx_a = np.maximum(0.0, np.abs(arr_np[:, 0] - cx) - bw)
                        dy_a = np.maximum(0.0, np.abs(arr_np[:, 1] - cy) - bh)
                        dar = float(np.min(np.hypot(dx_a, dy_a)))
                        arr_pen = max(0.0, 16.0 - dar) * 2.1
                    else:
                        arr_pen = 0.0
                    # 3. Rectangular box-vs-box separation from already placed H- labels
                    lbl_pen = 0.0
                    for px_b, py_b, pbw, pbh in placed_boxes:
                        ov_x = (bw + pbw + 14.0) - abs(cx - px_b)
                        ov_y = (bh + pbh + 10.0) - abs(cy - py_b)
                        if ov_x > 0 and ov_y > 0:
                            lbl_pen += 75.0 + min(ov_x, ov_y) * 1.5
                    # 4. Hard hydrogen ownership guard: must stay unambiguously closer to own H than other NOESY Hs
                    d_other_h = min((float(np.linalg.norm(cand - q)) for q in other_h_pts), default=999.0)
                    own_pen = 0.0 if eff_r < 0.84 * d_other_h else (eff_r - 0.84 * d_other_h) * 1.0 + 18.0
                    # 5. Reward C-H bond extension + gentle outward fan + tight proximity to own H sphere
                    bond_bonus = 9.5 * float(np.dot(u_dir, bond_vec)) + 4.5 * float(np.dot(u_dir, out_vec))
                    dist_pen = 0.55 * (gap - gap_grid[0])
                    sc = -72.0 * occ_frac - arr_pen - lbl_pen - own_pen - dist_pen + bond_bonus
                    if sc > best_sc:
                        best_sc, pos = sc, cand
        placed_boxes.append((float(pos[0]), float(pos[1]), bw, bh))
        tex = f"H$_3${disp[2:]}" if disp.startswith("H3-") else disp
        h_labels_placed.append((tex, disp, nm, float(pos[0] - p[0]), float(pos[1] - p[1])))

    # Save layout_overrides_snapshot.json so users/AI can tweak ANY bulge/label/angle cleanly!
    ov_snap = {
        "style": style_name,
        "pymol_R_T": np.array(meta["R_cam"]).T.flatten().round(5).tolist(),
        "zoom": float(overrides.get("zoom", 1.0)),
        "fig1b_noesy_bulges": {f"{g['h1']}<->{g['h2']}": g["bulge"] for g in noesy_geoms},
        "fig1b_label_offsets": {disp: [round(dx, 1), round(dy, 1)] for _, disp, _, dx, dy in h_labels_placed},
    }
    (bd / f"{sid}_layout_overrides.json").write_text(json.dumps(ov_snap, ensure_ascii=False, indent=2), encoding="utf-8")

    # 1. Combined PDF / Layered SVG / 600-dpi PNG (ChemDraw COM 1200-dpi supersampled native preferred; Matplotlib ACS 1996 fallback)
    panelA_com_raw = bd / f"_tmp_{sid}_Fig1A_chemdraw_raw.png"
    CD_COM_DPI = 1200
    use_cd_com = _render_cdxml_via_chemdraw_com(
        cdxml_a, panelA_com_raw, dpi=CD_COM_DPI, transparent=False,
        skip_legend=True, skip_title=True, title_text=cid, pad_px=48,
    )
    if use_cd_com:
        imA_cd = Image.open(panelA_com_raw).convert("RGB")
        aw_px, ah_px = imA_cd.size
        nat_wA = aw_px / float(CD_COM_DPI)
        nat_hA = ah_px / float(CD_COM_DPI)
        in_h = min(2.95, max(2.25, nat_hA * 1.45))
        disp_scale_a = min(1.45, in_h / max(0.2, nat_hA))
        in_wA = nat_wA * disp_scale_a
        disp_hA = nat_hA * disp_scale_a
        in_wB = in_h * (CW / CH)
        GAP_IN = 0.22; ML, MR, MT, MB = 0.16, 0.16, 0.28, 0.56
        FIG_W = max(7.2, ML + in_wA + GAP_IN + in_wB + MR)
        FIG_H = MT + in_h + MB
        px_per_pt = CH / (in_h * 72.0)

        fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=600, facecolor="white")
        xA_off = 0.5 * (FIG_W - (in_wA + GAP_IN + in_wB))
        yA_off = MB + 0.5 * (in_h - disp_hA)
        axA = fig.add_axes([xA_off / FIG_W, yA_off / FIG_H, in_wA / FIG_W, disp_hA / FIG_H])
        axA.set_gid("Panel_A_ChemDraw_Native")
        axA.imshow(imA_cd, interpolation="antialiased", zorder=2)
        axA.axis("off")
    else:
        A_X0, A_X1, A_Y0, A_Y1, has_wh_a = _cdxml_content_bounds(
            cdxml_a, pad=12.0, skip_legend=True, skip_title=True, title_text=cid
        )
        raw_wA = max(40.0, A_X1 - A_X0)
        raw_hA = max(40.0, A_Y1 - A_Y0)
        in_h = min(2.95, max(2.25, (raw_hA * 1.45) / 72.0))
        pt_scale_a = min(1.45, (in_h * 72.0) / raw_hA)
        target_data_h = (in_h * 72.0) / pt_scale_a
        if target_data_h > raw_hA:
            extra_y = 0.5 * (target_data_h - raw_hA)
            A_Y0 -= extra_y
            A_Y1 += extra_y
        in_wA = (raw_wA * pt_scale_a) / 72.0
        in_wB = in_h * (CW / CH)
        GAP_IN = 0.22; ML, MR, MT, MB = 0.16, 0.16, 0.28, 0.56
        FIG_W = max(7.2, ML + in_wA + GAP_IN + in_wB + MR)
        FIG_H = MT + in_h + MB
        px_per_pt = CH / (in_h * 72.0)

        fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=600, facecolor="white")
        xA_off = 0.5 * (FIG_W - (in_wA + GAP_IN + in_wB))
        axA = fig.add_axes([xA_off / FIG_W, MB / FIG_H, in_wA / FIG_W, in_h / FIG_H])
        axA.set_gid("Panel_A_Vector")
        render_cdxml_on_ax(axA, cdxml_a, skip_legend=True, skip_title=True, title_text=cid, auto_crop=not has_wh_a, pt_scale=pt_scale_a)
        axA.set_xlim(A_X0, A_X1); axA.set_ylim(A_Y1, A_Y0)

    axB = fig.add_axes([(xA_off + in_wA + GAP_IN) / FIG_W, MB / FIG_H, in_wB / FIG_W, in_h / FIG_H])
    axB.set_gid("Panel_B_3D_NOESY")
    im_o = axB.imshow(im_crop, interpolation="lanczos", zorder=1); im_o.set_gid("PyMOL_3D_Base")

    lw_n = float(pb["arrow_lw_pt"])
    for g in noesy_geoms:
        st = nst[g["category"]]; col = st["color"]
        ls = "-" if st["mpl_ls"] == "-" else (0, tuple(st["mpl_ls"]))
        s0, c1, c2, s3 = g["s0"], g["c1"], g["c2"], g["s3"]
        hl = 4.1 * px_per_pt; hw = hl * 0.34
        u0 = s0 - c1; u0 /= (np.linalg.norm(u0) + 1e-9); u3 = s3 - c2; u3 /= (np.linalg.norm(u3) + 1e-9)
        sh0 = s0 - u0 * (hl * 0.72); sh3 = s3 - u3 * (hl * 0.72)
        path = mpath.Path([sh0, c1, c2, sh3], [mpath.Path.MOVETO, mpath.Path.CURVE4, mpath.Path.CURVE4, mpath.Path.CURVE4])
        p_arc = mpatches.PathPatch(path, facecolor="none", edgecolor=col, lw=lw_n, linestyle=ls, capstyle="round",
                                   path_effects=[pe.withStroke(linewidth=lw_n + 0.95, foreground="white", alpha=0.82)], zorder=6)
        p_arc.set_gid(f"NOESY_{g['category']}"); axB.add_patch(p_arc)
        for tip, ud in ((s0, u0), (s3, u3)):
            perp = np.array([-ud[1], ud[0]]); bc = tip - ud * hl; nt = tip - ud * (hl * 0.72)
            ph = mpatches.Polygon(np.array([tip, bc + perp * hw, nt, bc - perp * hw]), closed=True, facecolor=col, edgecolor=col, lw=0.15, zorder=8)
            ph.set_gid(f"NOESY_{g['category']}_head"); axB.add_patch(ph)

    for tex, disp, nm, dx, dy in h_labels_placed:
        p, _ = pt_px(nm)
        t_o = axB.text(p[0] + dx, p[1] + dy, tex, fontsize=pb["label_font_pt"], fontweight="bold", color=pb["label_color"],
                       ha="center", va="center", path_effects=[pe.withStroke(linewidth=1.30, foreground="white", alpha=0.92)], zorder=10)
        t_o.set_gid(f"H_Label_{nm}")
    axB.set_xlim(0, CW); axB.set_ylim(CH, 0); axB.set_aspect("equal"); axB.axis("off")

    axO = fig.add_axes([0, 0, 1, 1], facecolor="none"); axO.set_gid("Legend_And_Titles")
    axO.set_xlim(0, FIG_W); axO.set_ylim(0, FIG_H); axO.axis("off")
    axO.text(xA_off + 0.02, FIG_H - 0.16, "(A)", fontsize=11.5, fontweight="bold", ha="left", va="center")
    axO.text(xA_off + in_wA + GAP_IN + 0.02, FIG_H - 0.16, "(B)", fontsize=11.5, fontweight="bold", ha="left", va="center")
    axO.text(xA_off + 0.48 * in_wA, 0.44, cid, fontsize=10.5, fontweight="bold", ha="center", va="center")
    axO.text(xA_off + in_wA + GAP_IN + 0.50 * in_wB, 0.44, cid, fontsize=10.5, fontweight="bold", ha="center", va="center")

    y_leg = 0.16
    axO.plot([0.24, FIG_W - 0.24], [y_leg + 0.145, y_leg + 0.145], color="#D8D8D8", lw=0.6)
    def leg_arr(x0l, col, lw, ls_spec, dbl=False):
        p0 = np.array([x0l, y_leg - 0.01]); p3 = np.array([x0l + 0.30, y_leg - 0.01])
        Q = np.array([x0l + 0.15, y_leg + 0.042]); c1 = p0 + 0.6 * (Q - p0); c2 = p3 + 0.6 * (Q - p3)
        hl, hw = 0.060, 0.023
        u3 = p3 - c2; u3 /= np.linalg.norm(u3); u0 = p0 - c1; u0 /= np.linalg.norm(u0)
        s0 = p0 - u0 * (hl * 0.7) if dbl else p0; s3 = p3 - u3 * (hl * 0.7)
        ls = "-" if ls_spec == "-" else (0, tuple(ls_spec))
        axO.add_patch(mpatches.PathPatch(mpath.Path([s0, c1, c2, s3], [mpath.Path.MOVETO, mpath.Path.CURVE4, mpath.Path.CURVE4, mpath.Path.CURVE4]), facecolor="none", edgecolor=col, lw=lw, linestyle=ls, capstyle="round"))
        for tip, ud in ([(p0, u0), (p3, u3)] if dbl else [(p3, u3)]):
            perp = np.array([-ud[1], ud[0]]); bc = tip - ud * hl; nt = tip - ud * (hl * 0.72)
            axO.add_patch(mpatches.Polygon(np.array([tip, bc + perp * hw, nt, bc - perp * hw]), closed=True, facecolor=col, edgecolor=col, lw=0.1))

    # Dynamic legend slots (only include active NOESY categories!)
    active_cats = [c for c in ("beta", "alpha", "interdomain") if any(g["category"] == c for g in noesy_geoms)]
    leg_items = [("cosy", "COSY"), ("hmbc", "HMBC")] + [(c, nst[c]["legend"]) for c in active_cats]
    span = FIG_W - 0.70
    step = span / len(leg_items)
    for idx_l, (kind, ltxt) in enumerate(leg_items):
        xl = 0.35 + idx_l * step
        if kind == "cosy":
            axO.plot([xl, xl + 0.26], [y_leg, y_leg], color=pa["cosy_color"], lw=2.0, solid_capstyle="round")
            axO.text(xl + 0.32, y_leg, ltxt, fontsize=8.5, fontweight="bold", ha="left", va="center")
        elif kind == "hmbc":
            leg_arr(xl, pa["hmbc_color"], 0.70, "-", dbl=False)
            axO.text(xl + 0.35, y_leg, ltxt, fontsize=8.5, fontweight="bold", ha="left", va="center")
        else:
            leg_arr(xl, nst[kind]["color"], lw_n, nst[kind]["mpl_ls"], dbl=True)
            axO.text(xl + 0.35, y_leg, ltxt, fontsize=8.5, fontweight="bold", ha="left", va="center")

    fig.savefig(out_dir / f"{sid}_Fig1_Combined.pdf", format="pdf", dpi=600, facecolor="white")
    fig.savefig(out_dir / f"{sid}_Fig1_Combined.png", format="png", dpi=600, facecolor="white")
    fig.savefig(bd / f"Fig1_Combined_{sid}.svg", format="svg", dpi=600, facecolor="white")
    plt.close(fig)

    # Cropped Panel A PNG for PPTX & Studio HTML PPTX export
    panelA_crop = bd / f"_tmp_{sid}_Fig1A_cropped.png"
    if use_cd_com:
        target_h_px = max(ah_px, int(round(aw_px * (in_h / max(1e-6, in_wA)))))
        pad_top = (target_h_px - ah_px) // 2
        canv_a = Image.new("RGB", (aw_px, target_h_px), (255, 255, 255))
        canv_a.paste(imA_cd, (0, pad_top))
        # Downsample cleanly to crisp 600 dpi for compact PPTX/HTML embedding
        out_w_px = max(300, int(round(in_wA * 600)))
        out_h_px = max(300, int(round(in_h * 600)))
        canv_a.resize((out_w_px, out_h_px), Image.Resampling.LANCZOS).save(panelA_crop, format="PNG", dpi=(600, 600))
        try:
            if panelA_com_raw.exists():
                panelA_com_raw.unlink()
        except Exception:
            pass
    else:
        figA = plt.figure(figsize=(in_wA, in_h), dpi=600, facecolor="none")
        axAc = figA.add_axes([0, 0, 1, 1], facecolor="none")
        render_cdxml_on_ax(axAc, cdxml_a, skip_legend=True, skip_title=True, title_text=cid, auto_crop=not has_wh_a, pt_scale=pt_scale_a)
        axAc.set_xlim(A_X0, A_X1); axAc.set_ylim(A_Y1, A_Y0)
        figA.savefig(panelA_crop, dpi=600, transparent=True); plt.close(figA)

    # 2. Native Editable Layered PowerPoint (.pptx)
    NS_P = "http://schemas.openxmlformats.org/presentationml/2006/main"
    NS_A = "http://schemas.openxmlformats.org/drawingml/2006/main"
    EMU_IN, EMU_PT = 914400, 12700
    suid = [5000]
    nsid = lambda: (suid.__setitem__(0, suid[0] + 1) or str(suid[0]))

    def ppt_bez(slide, pts_in, col_hex, lw_pt=1.3, dash="solid", dbl=True, name="Arrow"):
        xs = [p[0] for p in pts_in]; ys = [p[1] for p in pts_in]
        mx0, mx1 = min(xs) - 0.02, max(xs) + 0.02; my0, my1 = min(ys) - 0.02, max(ys) + 0.02
        bw, bh = max(mx1 - mx0, 0.05), max(my1 - my0, 0.05)
        loc = [(int(round((p[0] - mx0) / bw * 10000)), int(round((p[1] - my0) / bh * 10000))) for p in pts_in]
        he = '<a:headEnd type="triangle" w="med" len="med"/>' if dbl else '<a:headEnd type="none"/>'
        xml = f'''<p:sp xmlns:p="{NS_P}" xmlns:a="{NS_A}"><p:nvSpPr><p:cNvPr id="{nsid()}" name="{name}"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr><a:xfrm><a:off x="{int(mx0*EMU_IN)}" y="{int(my0*EMU_IN)}"/><a:ext cx="{int(bw*EMU_IN)}" cy="{int(bh*EMU_IN)}"/></a:xfrm><a:custGeom><a:avLst/><a:gdLst/><a:ahLst/><a:cxnLst/><a:rect l="0" t="0" r="10000" b="10000"/><a:pathLst><a:path w="10000" h="10000" fill="none"><a:moveTo><a:pt x="{loc[0][0]}" y="{loc[0][1]}"/></a:moveTo><a:cubicBezTo><a:pt x="{loc[1][0]}" y="{loc[1][1]}"/><a:pt x="{loc[2][0]}" y="{loc[2][1]}"/><a:pt x="{loc[3][0]}" y="{loc[3][1]}"/></a:cubicBezTo></a:path></a:pathLst></a:custGeom><a:noFill/><a:ln w="{int(lw_pt*EMU_PT)}" cap="rnd"><a:solidFill><a:srgbClr val="{col_hex.lstrip('#')}"/></a:solidFill><a:prstDash val="{dash}"/>{he}<a:tailEnd type="triangle" w="med" len="med"/></a:ln></p:spPr></p:sp>'''
        slide.shapes._spTree.append(etree.fromstring(xml))

    def ppt_tb(slide, cx, cy, txt, fpt=9.0, align=PP_ALIGN.CENTER, w=0.68, h=0.22):
        tb = slide.shapes.add_textbox(Inches(cx - 0.5 * w), Inches(cy - 0.5 * h), Inches(w), Inches(h))
        tf = tb.text_frame; tf.word_wrap = False; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0)
        p = tf.paragraphs[0]; p.alignment = align
        if txt.startswith("H3-"):
            for part, sub in [("H", False), ("3", True), (txt[2:], False)]:
                r = p.add_run(); r.text = part; r.font.name = "Arial"; r.font.size = Pt(fpt); r.font.bold = True
                r.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)
                if sub: r._r.get_or_add_rPr().set("baseline", "-25000")
        else:
            r = p.add_run(); r.text = txt; r.font.name = "Arial"; r.font.size = Pt(fpt); r.font.bold = True
            r.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)

    def fill_ppt_b(slide, bx, by, bw, bh, fpt=9.0, lw=1.35):
        slide.shapes.add_picture(str(crop_png), Inches(bx), Inches(by), width=Inches(bw), height=Inches(bh))
        sx, sy = bw / CW, bh / CH
        for g in noesy_geoms:
            st = nst[g["category"]]
            pts_i = [(bx + p[0] * sx, by + p[1] * sy) for p in (g["s0"], g["c1"], g["c2"], g["s3"])]
            ppt_bez(slide, pts_i, st["color"], lw_pt=lw, dash=st["ppt_dash"], dbl=True, name=f"NOESY_{g['category']}_{g['h1']}_{g['h2']}")
        for _, disp, nm, dx, dy in h_labels_placed:
            p, _ = pt_px(nm)
            ppt_tb(slide, bx + (p[0] + dx) * sx, by + (p[1] + dy) * sy, disp, fpt=fpt)

    prs = Presentation(); prs.slide_width = Inches(10.0); prs.slide_height = Inches(5.0)
    s1 = prs.slides.add_slide(prs.slide_layouts[6])
    sc1 = min(1.12, 9.2 / (in_wA + GAP_IN + in_wB))
    wA1, hA1, wB1, hB1 = in_wA * sc1, in_h * sc1, in_wB * sc1, in_h * sc1
    xA1 = 0.5 * (10.0 - (wA1 + 0.25 + wB1)); xB1 = xA1 + wA1 + 0.25; y1_p = 0.52
    s1.shapes.add_picture(str(panelA_crop), Inches(xA1), Inches(y1_p), width=Inches(wA1), height=Inches(hA1))
    fill_ppt_b(s1, xB1, y1_p, wB1, hB1, fpt=round(lbl_pt * sc1, 1), lw=round(lw_n * sc1 * 1.15, 2))
    ppt_tb(s1, xA1 + 0.18, 0.30, "(A)", fpt=12.5, w=0.4); ppt_tb(s1, xB1 + 0.18, 0.30, "(B)", fpt=12.5, w=0.4)
    ppt_tb(s1, xA1 + 0.5 * wA1, y1_p + hA1 + 0.16, cid, fpt=11.0, w=1.0)
    ppt_tb(s1, xB1 + 0.5 * wB1, y1_p + hB1 + 0.16, cid, fpt=11.0, w=1.0)
    # Editable bottom legend bar on Slide 1
    y_pl = 4.62
    ppt_bez(s1, [(0.35, y_pl - 0.18), (3.5, y_pl - 0.18), (6.5, y_pl - 0.18), (9.65, y_pl - 0.18)], "#D8D8D8", lw_pt=0.7, dash="solid", dbl=False, name="Legend_Divider")
    # Remove arrowhead on divider via replacing tailEnd on last appended shape
    s1.shapes._spTree[-1].find(f".//{{{NS_A}}}tailEnd").set("type", "none")
    span_p = 9.10; step_p = span_p / len(leg_items)
    for idx_l, (kind, ltxt) in enumerate(leg_items):
        xl = 0.45 + idx_l * step_p
        if kind == "cosy":
            ppt_bez(s1, [(xl, y_pl), (xl + 0.11, y_pl), (xl + 0.22, y_pl), (xl + 0.32, y_pl)], pa["cosy_color"], lw_pt=2.2, dash="solid", dbl=False, name="Legend_COSY")
            s1.shapes._spTree[-1].find(f".//{{{NS_A}}}tailEnd").set("type", "none")
            ppt_tb(s1, xl + 0.85, y_pl, ltxt, fpt=8.5, align=PP_ALIGN.LEFT, w=1.0)
        elif kind == "hmbc":
            ppt_bez(s1, [(xl, y_pl + 0.02), (xl + 0.11, y_pl - 0.06), (xl + 0.23, y_pl - 0.06), (xl + 0.34, y_pl + 0.02)], pa["hmbc_color"], lw_pt=1.0, dash="solid", dbl=False, name="Legend_HMBC")
            ppt_tb(s1, xl + 0.88, y_pl, ltxt, fpt=8.5, align=PP_ALIGN.LEFT, w=1.0)
        else:
            st_l = nst[kind]
            ppt_bez(s1, [(xl, y_pl + 0.02), (xl + 0.11, y_pl - 0.06), (xl + 0.23, y_pl - 0.06), (xl + 0.34, y_pl + 0.02)], st_l["color"], lw_pt=1.25, dash=st_l["ppt_dash"], dbl=True, name=f"Legend_NOESY_{kind}")
            ppt_tb(s1, xl + 1.15, y_pl, ltxt, fpt=8.5, align=PP_ALIGN.LEFT, w=1.55)

    s2 = prs.slides.add_slide(prs.slide_layouts[6])
    hB2 = 4.05; wB2 = min(8.8, hB2 * (CW / CH)); hB2 = wB2 * (CH / CW)
    fill_ppt_b(s2, 0.5 * (10.0 - wB2), 0.35, wB2, hB2, fpt=round(lbl_pt * (hB2 / in_h), 1), lw=round(lw_n * (hB2 / in_h) * 1.15, 2))
    tb_tip = s2.shapes.add_textbox(Inches(0.35), Inches(4.55), Inches(9.3), Inches(0.35))
    rn = tb_tip.text_frame.paragraphs[0].add_run()
    rn.text = f"编辑提示：本页全部 NOESY 箭头与 H- 标注均为原生可编辑矢量对象（可直接拖拽、改色、右键“编辑顶点”）；如需增删氢、增删连线或换 3D 视角并一键导出 PPT，用浏览器打开 {sid}_3D_NOESY_Studio.html 即可。"
    rn.font.name = "SimSun"; rn.font.size = Pt(8.5); rn.font.color.rgb = RGBColor(0x55, 0x55, 0x55)

    pptx_out = out_dir / f"{sid}_Fig1_Editable.pptx"
    prs.save(pptx_out)

    # 3. Interactive Offline 3D NOESY Studio (.html) with built-in PNG/SVG/PPTX export & PyMOL JSON round-trip
    mol2_lines = Path(meta["mol2_path"]).read_text(encoding="utf-8").splitlines()
    v_atoms, v_bonds, mode = [], [], None
    keep_set = set(meta["keep_hs"]); idx_map = {}
    jnp_by_mol2 = {v: k for k, v in meta.get("jnp_heavy_names", {}).items()}
    h_lbl_by_mol2 = {nm: disp for _, disp, nm, _, _ in h_labels_placed}
    for ln in mol2_lines:
        s = ln.strip()
        if s == "@<TRIPOS>ATOM": mode = "A"; continue
        if s == "@<TRIPOS>BOND": mode = "B"; continue
        if s.startswith("@<TRIPOS>"): mode = None; continue
        if mode == "A" and s:
            ps = s.split(); nm = ps[1]; el = ps[5]
            lbl_d = h_lbl_by_mol2.get(nm, jnp_by_mol2.get(nm, nm))
            idx_map[nm] = len(v_atoms)
            v_atoms.append({"name": nm, "jnp": lbl_d, "el": el, "xyz": [float(ps[2]), float(ps[3]), float(ps[4])], "keyH": nm in keep_set, "parent": None, "h_lbl": None})
        elif mode == "B" and s:
            ps = s.split(); bo_v = 1 if ps[3].lower() == "ar" else int(float(ps[3])); v_bonds.append([int(ps[1]) - 1, int(ps[2]) - 1, bo_v])
    # Assign smart parent JNP label + smart H label for EVERY H in the molecule (so user can toggle ANY H!)
    parent_hs: dict[int, list[int]] = {}
    for bi, bj, _ in v_bonds:
        if v_atoms[bi]["el"] == "H" and v_atoms[bj]["el"] != "H":
            parent_hs.setdefault(bj, []).append(bi)
        elif v_atoms[bj]["el"] == "H" and v_atoms[bi]["el"] != "H":
            parent_hs.setdefault(bi, []).append(bj)
    for pi, h_idxs in parent_hs.items():
        pa_el = v_atoms[pi]["el"]; pa_jnp = v_atoms[pi]["jnp"].replace("'", "′")
        p_disp = f"C-{pa_jnp}" if pa_el == "C" else pa_jnp
        for rank, hi in enumerate(h_idxs):
            v_atoms[hi]["parent"] = p_disp
            nm_h = v_atoms[hi]["name"]
            if nm_h in h_lbl_by_mol2:
                v_atoms[hi]["h_lbl"] = h_lbl_by_mol2[nm_h]
            elif pa_el != "C":
                v_atoms[hi]["h_lbl"] = pa_jnp
            elif len(h_idxs) == 1:
                v_atoms[hi]["h_lbl"] = f"H-{pa_jnp}"
            elif len(h_idxs) == 2:
                v_atoms[hi]["h_lbl"] = f"H-{pa_jnp}{'ab'[rank]}"
            else:
                v_atoms[hi]["h_lbl"] = f"H3-{pa_jnp}"
    arr3 = np.array([a["xyz"] for a in v_atoms]); c3 = 0.5 * (arr3.min(axis=0) + arr3.max(axis=0))
    for a in v_atoms: a["xyz"] = [round(a["xyz"][i] - float(c3[i]), 4) for i in range(3)]
    studio_scale = 600.0 / max(1.0, float(min(CW, CH)))
    v_noesy = [
        {"i": idx_map[g["name1"]], "j": idx_map[g["name2"]], "cat": g["category"], "bulge": round(float(g["bulge"]) * studio_scale, 1)}
        for g in noesy_geoms if g["name1"] in idx_map and g["name2"] in idx_map
    ]
    v_label_offsets = {
        str(idx_map[nm]): [round(dx * studio_scale, 1), round(dy * studio_scale, 1)]
        for _, _, nm, dx, dy in h_labels_placed if nm in idx_map
    }
    all_presets = json.loads(PRESETS_PATH.read_text(encoding="utf-8"))
    vdata = {
        "compound": cid, "safe_id": sid, "style": style_name, "presets": all_presets,
        "R_init": meta["R_cam"], "zoom_init": float(overrides.get("zoom", 1.0)),
        "atoms": v_atoms, "bonds": v_bonds, "noesy": v_noesy, "label_offsets": v_label_offsets,
    }
    html_str = render_studio_html(vdata, f"{cid} — 3D NOESY Interactive Studio ({style_name})", standalone=False)
    html_out = out_dir / f"{sid}_3D_NOESY_Studio.html"
    html_out.write_text(html_str, encoding="utf-8")

    # Clean temp cropped files
    for tmp in (crop_png, panelA_crop):
        if tmp.is_file(): tmp.unlink()

    pa_rtag = "ChemDraw-COM-1200dpi" if use_cd_com else "Matplotlib-ACS1996"
    print(f"[build-combined] Style={style_name} | PanelA={pa_rtag} -> {sid}_Fig1_Combined.pdf/.png + {pptx_out.name} + {html_out.name}")
    print(f"  💡 编辑提示：如需开关任意氢、增删/修改 α/β NOESY 箭头或换 3D 视角并一键导出高清图/可编辑 PPT，直接用浏览器打开 {html_out.name}；也可直接用 PowerPoint/WPS 打开 {pptx_out.name} 拖拽微调。")
    if style_name == "JACS风":
        print("  🎨 风格提示：当前默认按【JACS风】输出；如需经典黑粗 COSY / 蓝箭头 HMBC / 紫箭头 NOESY，可一键切换为【JNP风】（--style JNP风 或在 HTML 右上角一键切换）。")


# ==============================================================================
# SUBCOMMAND 6: BUILD-WORD (JOURNAL MANUSCRIPT .DOCX WITH SYNCED TABLE & FIG)
# ==============================================================================
_CHEM_RICH_RE = re.compile(
    r"(?P<adduct>\[M[^\]]*\][+−-])"
    r"|(?P<optrot>\[α\]\d+_[A-Za-z])"
    r"|(?P<conc_c>\(c(?=\s+(?:\[|\d)))"
    r"|(?P<lmax>λmax)"
    r"|(?P<nmax>νmax)"
    r"|(?P<logeps>log\s+ε)"
    r"|(?P<cminv>cm[−-]1)"
    r"|(?P<mz>(?<![A-Za-z])m/z(?![A-Za-z]))"
    r"|(?P<rpow>(?<![A-Za-z])r[−-]\d+)"
    r"|(?P<sphyb>(?<![A-Za-z0-9])sp[23](?![A-Za-z0-9]))"
    r"|(?P<nJ>(?<![A-Za-z0-9′'])[1-4]J(?:HH|CH|CC|[0-9]+[′']?[ab]?(?:,[0-9]+[′']?[ab]?)+)?(?![A-Za-z0-9]))"
    r"|(?P<Jsub>(?<![A-Za-z0-9′'])J[0-9]+[′']?[ab]?(?:,[0-9]+[′']?[ab]?)+(?![A-Za-z0-9]))"
    r"|(?P<Jbare>(?<![A-Za-z0-9′'])J(?=\s*(?:=|in\b)))"
    r"|(?P<dsub>δ[HC](?![A-Za-z0-9]))"
    r"|(?P<dbare>δ)"
    r"|(?P<nuc>(?<![A-Za-z0-9])(?:13C|15N|19F|31P|79Br|81Br|35Cl|37Cl|1H)(?![A-Za-z0-9]))"
    r"|(?P<dsolv>\b(?:DMSO|acetone|Me2CO|pyridine|MeOH|THF)-d\d+\b)"
    r"|(?P<ssolv>(?<![A-Za-z0-9])(?:CDCl3|CHCl3|CD3OD|CD3CN|CD2Cl2|C6D6|C5D5N|D2O|H2O)(?![A-Za-z0-9]))"
    r"|(?P<formula>(?<![A-Za-z0-9′'\-])C\d+H\d+(?:[A-Z][a-z]?\d*)*[+−]?(?![A-Za-z0-9]))"
    r"|(?P<hgrp>(?<![A-Za-z0-9])H[23](?=-\d))"
    r"|(?P<chgrp>(?<![A-Za-z0-9])CH[23](?![A-Za-z0-9]))"
    r"|(?P<cistrans>(?<![A-Za-z0-9])(?:cis|trans)(?=[-\s]))"
)


def cmd_build_word(
    spec: dict,
    out_dir: Path,
    style_name: str,
    preset: dict,
    track_blue: bool = False,
    table_layout: str = "auto",
    word_out: str | None = None,
) -> Path:
    import docx
    from docx.shared import Inches, Pt, Cm, RGBColor as DocRGB
    from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX
    from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn

    cid = spec["compound_id"]; sid = safe_id(cid)
    pa = preset["panel_a"]; pb = preset["panel_b"]; nst = pb["noesy_styles"]
    coords_json = bdir(out_dir) / f"{sid}_pymol_coords.json"
    prov = (
        json.loads(coords_json.read_text(encoding="utf-8")).get("conformer_source", "3D conformer")
        if coords_json.is_file()
        else (spec.get("conformer_source_note") or "3D conformer")
    )
    comb_png = out_dir / f"{sid}_Fig1_Combined.png"

    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = sec.bottom_margin = Cm(2.0); sec.left_margin = sec.right_margin = Cm(2.2)
    sn = doc.styles["Normal"]; sn.font.name = "Times New Roman"; sn.font.size = Pt(10.5)
    sn._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun"); sn.paragraph_format.line_spacing = 1.22

    BLUE = DocRGB(0x00, 0x00, 0xFF) if track_blue else None
    BLACK = DocRGB(0x00, 0x00, 0x00)

    def ar(p, text, b=False, it=False, sup=False, sub=False, sz=10.5, col=None, highlight=None):
        if not text:
            return
        r = p.add_run(text); r.bold = b; r.italic = it
        if sup:
            r.font.superscript = True
        if sub:
            r.font.subscript = True
        r.font.size = Pt(sz); r.font.name = "Times New Roman"
        r._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
        r.font.color.rgb = col if col is not None else BLACK
        if highlight is not None:
            r.font.highlight_color = highlight

    def _emit_digits_sub(p, token, b, it, sz, col):
        for seg in re.split(r"(\d+)", token):
            if not seg:
                continue
            ar(p, seg, b=b, it=it, sub=seg.isdigit(), sz=sz, col=col)

    def ar_chem(p, text, b=False, it=False, sz=10.5, col=None):
        """Render chemical prose with publication-grade sub/superscripts and italics."""
        if not text:
            return
        pos = 0
        for m in _CHEM_RICH_RE.finditer(text):
            if m.start() > pos:
                ar(p, text[pos:m.start()], b=b, it=it, sz=sz, col=col)
            kind = m.lastgroup
            tok = m.group(0)
            if kind == "adduct":
                body, chg = tok[:-1], ("−" if tok[-1] == "-" else tok[-1])
                ar_chem(p, body, b=b, it=it, sz=sz, col=col)
                ar(p, chg, b=b, it=it, sup=True, sz=sz, col=col)
            elif kind == "optrot":
                deg, line = tok[3:].split("_", 1)
                ar(p, "[α]", b=b, it=it, sz=sz, col=col)
                ar(p, deg, b=b, it=it, sup=True, sz=sz, col=col)
                ar(p, line, b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "conc_c":
                ar(p, "(", b=b, it=it, sz=sz, col=col)
                ar(p, "c", b=b, it=True, sz=sz, col=col)
            elif kind == "lmax":
                ar(p, "λ", b=b, it=True, sz=sz, col=col)
                ar(p, "max", b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "nmax":
                ar(p, "ν", b=b, it=True, sz=sz, col=col)
                ar(p, "max", b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "logeps":
                ar(p, tok[:-1], b=b, it=it, sz=sz, col=col)
                ar(p, "ε", b=b, it=True, sz=sz, col=col)
            elif kind == "cminv":
                ar(p, "cm", b=b, it=it, sz=sz, col=col)
                ar(p, "−1", b=b, it=it, sup=True, sz=sz, col=col)
            elif kind == "mz":
                ar(p, "m", b=b, it=True, sz=sz, col=col)
                ar(p, "/", b=b, it=it, sz=sz, col=col)
                ar(p, "z", b=b, it=True, sz=sz, col=col)
            elif kind == "rpow":
                ar(p, "r", b=b, it=True, sz=sz, col=col)
                ar(p, tok[1:].replace("-", "−"), b=b, it=it, sup=True, sz=sz, col=col)
            elif kind == "sphyb":
                ar(p, "sp", b=b, it=True, sz=sz, col=col)
                ar(p, tok[2:], b=b, it=it, sup=True, sz=sz, col=col)
            elif kind == "nJ":
                ar(p, tok[0], b=b, it=it, sup=True, sz=sz, col=col)
                ar(p, "J", b=b, it=True, sz=sz, col=col)
                if len(tok) > 2:
                    ar(p, tok[2:].replace("'", "′"), b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "Jsub":
                ar(p, "J", b=b, it=True, sz=sz, col=col)
                ar(p, tok[1:].replace("'", "′"), b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "Jbare":
                ar(p, "J", b=b, it=True, sz=sz, col=col)
            elif kind == "dsub":
                ar(p, "δ", b=b, it=True, sz=sz, col=col)
                ar(p, tok[1], b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "dbare":
                ar(p, "δ", b=b, it=True, sz=sz, col=col)
            elif kind == "nuc":
                m_n = re.match(r"(\d+)([A-Za-z]+)", tok)
                ar(p, m_n.group(1), b=b, it=it, sup=True, sz=sz, col=col)
                ar(p, m_n.group(2), b=b, it=it, sz=sz, col=col)
            elif kind == "dsolv":
                base, dnum = tok.split("-d", 1)
                _emit_digits_sub(p, base, b, it, sz, col)
                ar(p, "-", b=b, it=it, sz=sz, col=col)
                ar(p, "d", b=b, it=True, sz=sz, col=col)
                ar(p, dnum, b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "ssolv":
                _emit_digits_sub(p, tok, b, it, sz, col)
            elif kind == "formula":
                chg = tok[-1] if tok[-1] in ("+", "−") else ""
                core = tok[:-1] if chg else tok
                _emit_digits_sub(p, core, b, it, sz, col)
                if chg:
                    ar(p, chg, b=b, it=it, sup=True, sz=sz, col=col)
            elif kind == "hgrp":
                ar(p, "H", b=b, it=it, sz=sz, col=col)
                ar(p, tok[1], b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "chgrp":
                ar(p, "CH", b=b, it=it, sz=sz, col=col)
                ar(p, tok[2], b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "cistrans":
                ar(p, tok, b=b, it=True, sz=sz, col=col)
            pos = m.end()
        if pos < len(text):
            ar(p, text[pos:], b=b, it=it, sz=sz, col=col)

    # --- Title & Results and Discussion ---
    p_t = doc.add_paragraph(); p_t.paragraph_format.space_after = Pt(6)
    ar(p_t, f"Structure Elucidation of Compound {cid} ({style_name})", b=True, sz=13)
    p_h = doc.add_paragraph(); p_h.paragraph_format.space_before = Pt(3); p_h.paragraph_format.space_after = Pt(3)
    ar(p_h, "Results and Discussion — Structure Elucidation", b=True, sz=11)

    _MISSING_PH_RE = re.compile(
        r"(\[\.{3}\]|\[pending[^\]]*\]|\[x{2,}[^\]]*\]|\[±x+[^\]]*\]|\[appearance\]|\[0\.10\]|\[FILL:[^\]]*\]|\[TBD[^\]]*\]|\[x\])",
        re.IGNORECASE,
    )

    def _ar_chem_smart_blue(p, text, b=False, it=False, sz=10, col=None):
        """Render chemical prose via ar_chem; mark strict missing-data placeholders with pure BLACK text on YELLOW highlight."""
        s = str(text)
        pos = 0
        for m in _MISSING_PH_RE.finditer(s):
            if m.start() > pos:
                ar_chem(p, s[pos:m.start()], b=b, it=it, sz=sz, col=col)
            ar(p, m.group(0), b=b, it=it, sz=sz, col=col, highlight=WD_COLOR_INDEX.YELLOW)
            pos = m.end()
        if pos < len(s):
            ar_chem(p, s[pos:], b=b, it=it, sz=sz, col=col)

    if spec.get("elucidation_paragraphs"):
        for para_txt in spec["elucidation_paragraphs"]:
            p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY; p.paragraph_format.first_line_indent = Cm(0.75)
            _ar_chem_smart_blue(p, para_txt, col=BLUE)
    else:
        # Auto-generate crisp journal scaffold strictly from validated single-source data (ZERO fabricated numbers!)
        hr = spec.get("hresims") or {}
        c_rows = [r for r in spec["rows"] if r.get("dC") is not None]
        n_c = sum(1 for r in c_rows if r.get("ctype") == "C")
        n_ch = sum(1 for r in c_rows if r.get("ctype") == "CH")
        n_ch2 = sum(1 for r in c_rows if r.get("ctype") == "CH2")
        n_ch3 = sum(1 for r in c_rows if r.get("ctype") == "CH3")
        p1 = doc.add_paragraph(); p1.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY; p1.paragraph_format.first_line_indent = Cm(0.75)
        app_str = (spec.get("physical_data") or {}).get("appearance", "[appearance]")
        _ar_chem_smart_blue(p1, f"Compound {cid} was obtained as {app_str}. Its molecular formula was established as {spec['formula']} ", col=BLUE)
        if hr.get("obs"):
            _ar_chem_smart_blue(p1, f"by HRESIMS (m/z {hr['obs']} {hr.get('adduct','[M + H]+')}, calcd for {hr.get('formula_ion','')}, {hr.get('calc','')}), ", col=BLUE)
        _ar_chem_smart_blue(p1, f"corresponding to {spec.get('ihd','[x]')} indices of hydrogen deficiency and {spec.get('rings','[x]')} ring(s). ", col=BLUE)
        _ar_chem_smart_blue(p1, f"Analysis of the 1D and 2D NMR data (Table 1, {spec['solvent']}) revealed {len(c_rows)} carbon resonances comprising {n_c} nonprotonated carbons, {n_ch} methines, {n_ch2} methylenes, and {n_ch3} methyl groups. ", col=BLUE)
        noesy_tail = (
            f"while the relative configuration was established from {len(spec['fig1b_noesy'])} diagnostic NOESY correlations mapped onto the {prov} (Figure 1B)."
            if spec.get("fig1b_noesy")
            else f"and its 3D geometry is depicted using the {prov} (Figure 1B)."
        )
        _ar_chem_smart_blue(p1, f"The planar connectivity was unambiguously assembled from {len(spec['fig1a_cosy'])} 1H–1H COSY spin-system bonds and {len(spec['fig1a_hmbc'])} key HMBC correlations (Figure 1A), {noesy_tail}", col=BLUE)

    # Auto-append deterministic Quantum-Chemistry Configuration Summary paragraph when spec_v2 qc_results is present
    qc_res = spec.get("qc_results") if isinstance(spec.get("qc_results"), dict) else None
    dp4_q = qc_res.get("dp4") if (qc_res and isinstance(qc_res.get("dp4"), dict) and qc_res["dp4"].get("completed")) else None
    ecd_q = qc_res.get("ecd") if (qc_res and isinstance(qc_res.get("ecd"), dict) and qc_res["ecd"].get("completed")) else None
    existing_prose_blob = " ".join(spec.get("elucidation_paragraphs") or [])
    has_completed_dp4_prose = bool(
        re.search(r"DP4\+.{0,100}\d+(?:\.\d+)?\s*%", existing_prose_blob, re.IGNORECASE)
    )
    has_completed_ecd_prose = bool(
        re.search(r"(?:TD-DFT\s+)?ECD.{0,120}(?:was\s+assigned|were\s+assigned|confirmed|established|cosine\s+similarity\s*=)", existing_prose_blob, re.IGNORECASE)
        and not re.search(r"(?:pending|will\s+be|to\s+be\s+determined|planned|future).{0,40}(?:TD-DFT\s+)?ECD", existing_prose_blob, re.IGNORECASE)
    )

    def _fmt_qc_level(raw_lvl: object) -> str:
        s_l = str(raw_lvl or "").strip()
        if not s_l:
            return "mPW1PW91/6-31+G(d,p) (PCM)"
        if "/" in s_l:
            return s_l
        pts = s_l.split(".")
        if len(pts) == 3:
            fn = "ωB97X-D" if pts[0].lower() in ("wb97xd", "wb97x-d") else pts[0]
            return f"{fn}/{pts[1]} ({pts[2]})"
        if len(pts) == 2:
            fn = "ωB97X-D" if pts[0].lower() in ("wb97xd", "wb97x-d") else pts[0]
            return f"{fn}/{pts[1]}"
        return s_l

    if dp4_q or ecd_q:
        qc_sents: list[str] = []
        if dp4_q and not has_completed_dp4_prose:
            w_desc = dp4_q.get("winner_stereo_descriptor") or dp4_q.get("winner_label") or dp4_q.get("winner_isomer_id")
            w_prob = dp4_q.get("winner_full_prob_pct")
            e_sch = dp4_q.get("energy_scheme") or "Boltzmann"
            lvl = _fmt_qc_level(dp4_q.get("level"))
            opt_m = dp4_q.get("opt_method") or "B3LYP/6-31G(d)"
            halo_tag = " (HALO-DP4+ MSTD)" if dp4_q.get("halo_dp4_used") else ""
            prob_s = f"{float(w_prob):.2f}%" if w_prob is not None else "[xx.xx]%"
            n_hi = int(dp4_q.get("high_severity_warnings") or 0)
            warn_s = f" ({n_hi} diagnostic warning(s) noted in the SI)" if n_hi > 0 else ""
            qc_sents.append(
                f"To corroborate the relative configuration, GIAO 1H and 13C NMR chemical shifts were calculated at the "
                f"{lvl}//{opt_m} level ({e_sch} weighting){halo_tag}; DP4+ probability analysis supported {w_desc} "
                f"with an overall probability of {prob_s}{warn_s} (Supporting Information)."
            )
        if ecd_q and not has_completed_ecd_prose:
            a_ent = ecd_q.get("assigned_enantiomer") or "unassigned"
            a_desc = ecd_q.get("assigned_stereo_descriptor") or cid
            td_m = ecd_q.get("tddft_method") or "CAM-B3LYP/def2-TZVP"
            opt_m = ecd_q.get("opt_method") or "B3LYP-D3BJ/6-31G(d)"
            solv_e = ecd_q.get("solvent") or "MeOH"
            cos_v = ecd_q.get("cosine_similarity")
            de_v = ecd_q.get("energy_shift_ev")
            sig_v = ecd_q.get("sigma_ev")
            fit_bits = []
            if cos_v is not None:
                fit_bits.append(f"cosine similarity = {abs(float(cos_v)):.3f}")
            if de_v is not None:
                fit_bits.append(f"ΔE = {float(de_v):+.2f} eV")
            if sig_v is not None:
                fit_bits.append(f"σ = {float(sig_v):.2f} eV")
            fit_s = f" ({', '.join(fit_bits)})" if fit_bits else ""
            if a_ent in ("primary", "enantiomer"):
                qc_sents.append(
                    f"The absolute configuration of {cid} was assigned as {a_desc} by comparison of its experimental "
                    f"and Boltzmann-weighted TD-DFT ECD spectra calculated at the {td_m}//{opt_m} level in {solv_e}{fit_s} "
                    f"(Supporting Information)."
                )
            else:
                qc_sents.append(
                    f"Boltzmann-weighted TD-DFT ECD spectra of {cid} were calculated at the {td_m}//{opt_m} level in {solv_e} "
                    f"(experimental ECD comparison [pending experimental spectrum], Supporting Information)."
                )
        if qc_sents:
            p_qc = doc.add_paragraph(); p_qc.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY; p_qc.paragraph_format.first_line_indent = Cm(0.75)
            _ar_chem_smart_blue(p_qc, " ".join(qc_sents), col=BLUE)

    if comb_png.is_file():
        p_im = doc.add_paragraph(); p_im.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_im.paragraph_format.space_before = Pt(4); p_im.paragraph_format.space_after = Pt(2)
        p_im.add_run().add_picture(str(comb_png), width=Inches(6.45))
        p_cap = doc.add_paragraph(); p_cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p_cap.paragraph_format.space_after = Pt(8)
        ar(p_cap, "Figure 1. ", b=True, sz=9.0)
        active_cats = [c for c in ("beta", "alpha", "interdomain") if any(n["category"] == c for n in spec["fig1b_noesy"])]
        cat_desc = "; ".join(nst[c]["caption"] for c in active_cats)
        ar_chem(p_cap, f"(A) Key 1H–1H COSY ({pa['caption_cosy_desc']}) and HMBC ({pa['caption_hmbc_desc']}, H → C) correlations of ", sz=9.0, col=BLUE)
        ar(p_cap, cid, b=True, sz=9.0, col=BLUE)
        ar_chem(p_cap, ". (B) Key NOESY correlations of ", sz=9.0, col=BLUE)
        ar(p_cap, cid, b=True, sz=9.0, col=BLUE)
        ar_chem(p_cap, f" mapped onto the {prov} ({cat_desc}; non-participating aliphatic protons omitted for clarity).", sz=9.0, col=BLUE)

    # --- Publication-Grade Three-Line Table 1 (7-col side-by-side for >16 rows; 3-col for <=16 rows) ---
    doc.add_page_break()
    p_tc = doc.add_paragraph()
    p_tc.paragraph_format.space_before = Pt(2); p_tc.paragraph_format.space_after = Pt(4)
    p_tc.paragraph_format.keep_with_next = True
    ar_chem(
        p_tc,
        f"Table 1. 1H ({spec['freq_h_mhz']} MHz) and 13C ({spec['freq_c_mhz']} MHz) NMR Spectroscopic Data for {cid} in {spec['solvent']} (δ in ppm, J in Hz)",
        b=True, sz=10.0,
    )

    rows = spec["rows"]
    footnotes = spec.get("footnotes", {}) or {}
    has_fn_a = "a" in footnotes
    eff_layout = table_layout if table_layout != "auto" else spec.get("word_table_layout", "auto")
    use_double = (eff_layout == "double") or (eff_layout == "auto" and len(rows) > 16)

    if use_double:
        custom_split = spec.get("word_table_split_index")
        if isinstance(custom_split, int) and 1 <= custom_split < len(rows):
            mid = custom_split
        else:
            mid = (len(rows) + 1) // 2
            # Never split a diastereotopic CH2 (a/b) pair across left and right halves
            if mid < len(rows) and rows[mid].get("dC") is None and rows[mid].get("ctype") is None and mid > 0 and rows[mid - 1].get("ctype") == "CH2":
                mid += 1
        left_rows = rows[:mid]
        right_rows = rows[mid:]
        n_data_rows = max(len(left_rows), len(right_rows))
        col_widths = [850, 1304, 2324, 283, 850, 1304, 2324]  # Total 9239 dxa (~16.30 cm)
        spacer_col = 3
    else:
        left_rows = rows
        right_rows = []
        n_data_rows = len(rows)
        col_widths = [1200, 1800, 3800]  # Total 6800 dxa (~12.00 cm)
        spacer_col = -1

    n_cols = len(col_widths)
    tbl = doc.add_table(rows=n_data_rows + 2, cols=n_cols)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False

    # Configure <w:tblPr> in strict OOXML schema order
    tblPr = tbl._tbl.tblPr
    for tag in ("w:tblW", "w:jc", "w:tblBorders", "w:tblLayout", "w:tblCellMar"):
        for old in tblPr.findall(qn(tag)):
            tblPr.remove(old)
    tblW = OxmlElement("w:tblW"); tblW.set(qn("w:w"), str(sum(col_widths))); tblW.set(qn("w:type"), "dxa")
    jc = OxmlElement("w:jc"); jc.set(qn("w:val"), "center")
    tblBorders = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        b_el = OxmlElement(f"w:{edge}"); b_el.set(qn("w:val"), "nil"); tblBorders.append(b_el)
    tblLayout = OxmlElement("w:tblLayout"); tblLayout.set(qn("w:type"), "fixed")
    tblCellMar = OxmlElement("w:tblCellMar")
    for side, val in (("top", "0"), ("left", "72"), ("bottom", "0"), ("right", "72")):
        m_el = OxmlElement(f"w:{side}"); m_el.set(qn("w:w"), val); m_el.set(qn("w:type"), "dxa"); tblCellMar.append(m_el)
    # Insert before w:tblLook if present so schema order is preserved
    look_el = tblPr.find(qn("w:tblLook"))
    for el in (tblW, jc, tblBorders, tblLayout, tblCellMar):
        if look_el is not None:
            look_el.addprevious(el)
        else:
            tblPr.append(el)

    # Configure <w:tblGrid> exact column widths
    tblGrid = tbl._tbl.tblGrid
    for old_gc in list(tblGrid):
        tblGrid.remove(old_gc)
    for w_dxa in col_widths:
        gc = OxmlElement("w:gridCol"); gc.set(qn("w:w"), str(w_dxa)); tblGrid.append(gc)

    # Merge header cells BEFORE per-tc XML styling
    tbl.cell(0, 0).merge(tbl.cell(1, 0))
    tbl.cell(0, 1).merge(tbl.cell(0, 2))
    if use_double:
        tbl.cell(0, 4).merge(tbl.cell(1, 4))
        tbl.cell(0, 5).merge(tbl.cell(0, 6))

    # Helpers acting directly on raw <w:tc> elements (safe across vMerge/gridSpan)
    def _set_tc_props(tc, width_dxa, top=None, bottom=None, shd_hex=None, v_align=None):
        tcPr = tc.get_or_add_tcPr()
        for tag in ("w:tcW", "w:tcBorders", "w:shd", "w:vAlign"):
            for old in tcPr.findall(qn(tag)):
                tcPr.remove(old)
        # Preserve strict OOXML <w:tcPr> order: tcW -> gridSpan/vMerge -> tcBorders -> shd -> vAlign
        tcW = OxmlElement("w:tcW"); tcW.set(qn("w:w"), str(width_dxa)); tcW.set(qn("w:type"), "dxa")
        first_child = tcPr[0] if len(tcPr) else None
        if first_child is not None:
            first_child.addprevious(tcW)
        else:
            tcPr.append(tcW)
        tb = OxmlElement("w:tcBorders")
        for edge, sz in (("top", top), ("left", None), ("bottom", bottom), ("right", None)):
            el = OxmlElement(f"w:{edge}")
            if sz is None:
                el.set(qn("w:val"), "nil")
            else:
                el.set(qn("w:val"), "single"); el.set(qn("w:sz"), str(sz))
                el.set(qn("w:space"), "0"); el.set(qn("w:color"), "000000")
            tb.append(el)
        tcPr.append(tb)
        if shd_hex:
            shd = OxmlElement("w:shd")
            shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), shd_hex)
            tcPr.append(shd)
        if v_align:
            va = OxmlElement("w:vAlign"); va.set(qn("w:val"), v_align)
            tcPr.append(va)

    def _tc_span(tc) -> int:
        tcPr = tc.tcPr
        if tcPr is not None:
            gs = tcPr.find(qn("w:gridSpan"))
            if gs is not None:
                return int(gs.get(qn("w:val"), "1"))
        return 1

    # Apply row properties (tblHeader on header rows 0-1, cantSplit on every row) & exact <w:tc> geometry/borders/shading
    for r_idx, row_obj in enumerate(tbl.rows):
        tr = row_obj._tr
        trPr = tr.get_or_add_trPr()
        if r_idx in (0, 1):
            trPr.append(OxmlElement("w:tblHeader"))
        trPr.append(OxmlElement("w:cantSplit"))

        is_last = (r_idx == n_data_rows + 1)
        c_idx = 0
        for tc in tr.tc_lst:
            span = _tc_span(tc)
            w_sum = sum(col_widths[c_idx:c_idx + span])
            if c_idx == spacer_col:
                _set_tc_props(tc, w_sum, top=None, bottom=None, shd_hex=None, v_align=None)
            elif r_idx == 0:
                bot_sz = 4 if span == 2 else None  # Thin 0.5 pt rule under compound ID; vMerge col gets bottom on row 1
                _set_tc_props(tc, w_sum, top=10, bottom=bot_sz, shd_hex="F2F2F2", v_align="center")
            elif r_idx == 1:
                _set_tc_props(tc, w_sum, top=None, bottom=6, shd_hex="F2F2F2", v_align="center")
            else:
                _set_tc_props(tc, w_sum, top=None, bottom=(10 if is_last else None), shd_hex=None, v_align="center")
            c_idx += span

    def _fmt_cell_p(cell, align=WD_ALIGN_PARAGRAPH.CENTER):
        p = cell.paragraphs[0]
        p.alignment = align
        p.paragraph_format.space_before = Pt(1.5)
        p.paragraph_format.space_after = Pt(1.5)
        p.paragraph_format.line_spacing = 1.05
        return p

    # Populate 2-row header(s)
    header_blocks = [0, 4] if use_double else [0]
    for base_c in header_blocks:
        p_pos = _fmt_cell_p(tbl.cell(0, base_c), WD_ALIGN_PARAGRAPH.CENTER)
        ar(p_pos, "position", b=True, sz=9.0)

        p_cid = _fmt_cell_p(tbl.cell(0, base_c + 1), WD_ALIGN_PARAGRAPH.CENTER)
        ar(p_cid, cid, b=True, sz=9.0)
        if has_fn_a:
            ar(p_cid, "a", it=True, sup=True, sz=9.0)

        p_dc = _fmt_cell_p(tbl.cell(1, base_c + 1), WD_ALIGN_PARAGRAPH.CENTER)
        ar(p_dc, "δ", it=True, sz=9.0); ar(p_dc, "C", sub=True, sz=9.0); ar(p_dc, ", type", sz=9.0)

        p_dh = _fmt_cell_p(tbl.cell(1, base_c + 2), WD_ALIGN_PARAGRAPH.CENTER)
        ar(p_dh, "δ", it=True, sz=9.0); ar(p_dh, "H", sub=True, sz=9.0)
        ar(p_dh, " (", sz=9.0); ar(p_dh, "J", it=True, sz=9.0); ar(p_dh, " in Hz)", sz=9.0)

    if use_double:
        for r_i in range(n_data_rows + 2):
            _fmt_cell_p(tbl.cell(r_i, spacer_col), WD_ALIGN_PARAGRAPH.CENTER)

    def _fill_data_block(r_idx: int, base_c: int, item: dict | None):
        p0 = _fmt_cell_p(tbl.cell(r_idx, base_c), WD_ALIGN_PARAGRAPH.CENTER)
        p1 = _fmt_cell_p(tbl.cell(r_idx, base_c + 1), WD_ALIGN_PARAGRAPH.CENTER)
        p2 = _fmt_cell_p(tbl.cell(r_idx, base_c + 2), WD_ALIGN_PARAGRAPH.LEFT)
        if item is None:
            return
        ar(p0, str(item["pos"]).replace("'", "′"), sz=9.0, col=BLUE)
        if item.get("dC") is not None:
            ar(p1, f"{float(item['dC']):.1f}, ", sz=9.0, col=BLUE)
            ctype = str(item.get("ctype") or "")
            if ctype in ("CH2", "CH3"):
                ar(p1, "CH", sz=9.0, col=BLUE)
                ar(p1, ctype[2], sub=True, sz=9.0, col=BLUE)
            else:
                ar(p1, ctype, sz=9.0, col=BLUE)
            if item.get("c_footnote"):
                ar(p1, str(item["c_footnote"]), it=True, sup=True, sz=9.0, col=BLUE)
        dh_str = str(item.get("dH") or "—").replace("'", "′")
        ar(p2, dh_str, sz=9.0, col=BLUE)
        if item.get("h_footnote") and dh_str != "—":
            ar(p2, str(item["h_footnote"]), it=True, sup=True, sz=9.0, col=BLUE)

    for i_r in range(n_data_rows):
        _fill_data_block(i_r + 2, 0, left_rows[i_r] if i_r < len(left_rows) else None)
        if use_double:
            _fill_data_block(i_r + 2, 4, right_rows[i_r] if i_r < len(right_rows) else None)

    # Rich-text Table 1 Footnotes immediately below table
    if footnotes:
        p_fn = doc.add_paragraph()
        p_fn.paragraph_format.space_before = Pt(3)
        p_fn.paragraph_format.space_after = Pt(8)
        p_fn.paragraph_format.line_spacing = 1.10
        for idx_f, fk in enumerate(sorted(footnotes.keys())):
            if idx_f > 0:
                ar(p_fn, " ", sz=8.5, col=BLUE)
            ar(p_fn, str(fk), it=True, sup=True, sz=8.5, col=BLUE)
            ar_chem(p_fn, str(footnotes[fk]), sz=8.5, col=BLUE)

    # --- Experimental Section (with safe placeholders for unmeasured physical constants) ---
    p_eh = doc.add_paragraph(); p_eh.paragraph_format.space_before = Pt(4); p_eh.paragraph_format.space_after = Pt(3)
    exp_title = "Experimental Section — Spectroscopic & Crystallographic Data" if spec.get("xray_data") else "Experimental Section — Spectroscopic Data"
    ar(p_eh, exp_title, b=True, sz=11)
    p_ex = doc.add_paragraph(); p_ex.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY; p_ex.paragraph_format.first_line_indent = Cm(0.75)
    pd = spec.get("physical_data") or {}
    ar(p_ex, f"Compound {cid}: ", b=True, it=True, sz=10)
    _ar_chem_smart_blue(
        p_ex,
        f"{pd.get('appearance','[appearance]')}; mp {pd.get('mp','[xxx–xxx]')} °C; [α]25_D {pd.get('opt_rot','[±xx.x] (c [0.10], MeOH)')}; UV (MeOH) λmax (log ε) {pd.get('uv','[xxx (x.xx)]')} nm; IR νmax {pd.get('ir','[xxxx, xxxx]')} cm−1; 1H NMR ({spec['freq_h_mhz']} MHz, {spec['solvent']}) and 13C NMR ({spec['freq_c_mhz']} MHz, {spec['solvent']}) data, see Table 1",
        sz=10, col=BLUE,
    )
    hr = spec.get("hresims") or {}
    if hr.get("obs"):
        iso_note = f" and {hr['isotope_peak']}" if hr.get("isotope_peak") else ""
        _ar_chem_smart_blue(p_ex, f"; HRESIMS m/z {hr['obs']} {hr.get('adduct','[M + H]+')} (calcd for {hr.get('formula_ion','')}, {hr.get('calc','')}){iso_note}.", sz=10, col=BLUE)
    else:
        _ar_chem_smart_blue(p_ex, "; HRESIMS m/z [xxx.xxxx].", sz=10, col=BLUE)
    if spec.get("xray_data"):
        p_xr = doc.add_paragraph(); p_xr.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY; p_xr.paragraph_format.first_line_indent = Cm(0.75)
        ar(p_xr, f"X-ray Crystallographic Data for {cid}: ", b=True, it=True, sz=10)
        _ar_chem_smart_blue(p_xr, spec["xray_data"], sz=10, col=BLUE)

    # --- Supporting Information — Quantum-Chemical Calculations (auto-appended for spec_v2 with native SEQ TableS/FigureS) ---
    if dp4_q or ecd_q:
        settings_el = doc.settings.element
        if settings_el.find(qn("w:updateFields")) is None:
            uf_el = OxmlElement("w:updateFields")
            uf_el.set(qn("w:val"), "true")
            settings_el.append(uf_el)

        seq_counts: dict[str, int] = {}

        def _add_word_seq(p_obj, seq_name: str, sz_pt: float = 9.5) -> None:
            seq_counts[seq_name] = seq_counts.get(seq_name, 0) + 1
            cached_num = str(seq_counts[seq_name])
            for kind, val in (("begin", None), ("instr", f" SEQ {seq_name} \\* ARABIC \\* CHARFORMAT "), ("separate", None), ("text", cached_num), ("end", None)):
                r_seq = p_obj.add_run()
                r_seq.font.name = "Times New Roman"
                r_seq.font.size = Pt(sz_pt)
                r_seq.bold = True
                r_seq.font.color.rgb = BLACK
                if kind == "instr":
                    it_el = OxmlElement("w:instrText")
                    it_el.set(qn("xml:space"), "preserve")
                    it_el.text = val
                    r_seq._r.append(it_el)
                elif kind == "text":
                    r_seq.text = val
                else:
                    fc_el = OxmlElement("w:fldChar")
                    fc_el.set(qn("w:fldCharType"), kind)
                    r_seq._r.append(fc_el)

        def _add_3line_qc_table(headers: list[str], data_rows: list[list[str]], col_ws: list[int]) -> None:
            qt = doc.add_table(rows=1 + len(data_rows), cols=len(headers))
            qt.alignment = WD_TABLE_ALIGNMENT.CENTER
            qt.autofit = False
            qt_pr = qt._tbl.tblPr
            for tag_rm in ("w:tblW", "w:jc", "w:tblBorders", "w:tblLayout", "w:tblCellMar"):
                for old_el in qt_pr.findall(qn(tag_rm)):
                    qt_pr.remove(old_el)
            q_w = OxmlElement("w:tblW"); q_w.set(qn("w:w"), str(sum(col_ws))); q_w.set(qn("w:type"), "dxa")
            q_jc = OxmlElement("w:jc"); q_jc.set(qn("w:val"), "center")
            qt_borders = OxmlElement("w:tblBorders")
            for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
                be = OxmlElement(f"w:{edge}")
                be.set(qn("w:val"), "nil")
                qt_borders.append(be)
            q_lay = OxmlElement("w:tblLayout"); q_lay.set(qn("w:type"), "fixed")
            q_mar = OxmlElement("w:tblCellMar")
            for sd_k, sd_v in (("top", "0"), ("left", "72"), ("bottom", "0"), ("right", "72")):
                me = OxmlElement(f"w:{sd_k}"); me.set(qn("w:w"), sd_v); me.set(qn("w:type"), "dxa"); q_mar.append(me)
            q_look = qt_pr.find(qn("w:tblLook"))
            for ins_el in (q_w, q_jc, qt_borders, q_lay, q_mar):
                if q_look is not None:
                    q_look.addprevious(ins_el)
                else:
                    qt_pr.append(ins_el)
            q_grid = qt._tbl.tblGrid
            for old_gc in list(q_grid):
                q_grid.remove(old_gc)
            for w_d in col_ws:
                gc_el = OxmlElement("w:gridCol"); gc_el.set(qn("w:w"), str(w_d)); q_grid.append(gc_el)
            for r_i, row_obj in enumerate(qt.rows):
                tr_pr = row_obj._tr.get_or_add_trPr()
                if r_i == 0:
                    tr_pr.append(OxmlElement("w:tblHeader"))
                tr_pr.append(OxmlElement("w:cantSplit"))
                is_last_r = (r_i == len(data_rows))
                for c_i, cell_obj in enumerate(row_obj.cells):
                    _set_tc_props(
                        cell_obj._tc,
                        col_ws[c_i],
                        top=(10 if r_i == 0 else None),
                        bottom=(6 if r_i == 0 else (10 if is_last_r else None)),
                        shd_hex=("F2F2F2" if r_i == 0 else None),
                        v_align="center",
                    )
                    cp = _fmt_cell_p(cell_obj, WD_ALIGN_PARAGRAPH.CENTER)
                    txt_val = headers[c_i] if r_i == 0 else data_rows[r_i - 1][c_i]
                    ar(cp, str(txt_val), b=(r_i == 0), sz=8.5, col=(None if r_i == 0 else BLUE))

        doc.add_page_break()
        p_qh = doc.add_paragraph(); p_qh.paragraph_format.space_before = Pt(0); p_qh.paragraph_format.space_after = Pt(6)
        ar(p_qh, f"Supporting Information — Quantum-Chemical Calculations ({cid})", b=True, sz=12)

        # Computational details summary (pure black, zero fabricated values)
        meth_bits = []
        if dp4_q:
            dp4_lvl_disp = _fmt_qc_level(dp4_q.get("level"))
            meth_bits.append(
                f"DP4+ NMR calculations ({dp4_q.get('bank', 'QM')} parameter set): geometry optimization at "
                f"{dp4_q.get('opt_method', 'B3LYP/6-31G(d)')}, GIAO NMR shielding tensors at "
                f"{dp4_lvl_disp} in {dp4_q.get('solvent', 'chloroform')}, "
                f"Boltzmann-weighted with {dp4_q.get('energy_scheme', 'Boltzmann')}."
            )
        if ecd_q:
            meth_bits.append(
                f"TD-DFT ECD calculations: geometry optimization at {ecd_q.get('opt_method', 'B3LYP-D3BJ/6-31G(d)')}, "
                f"excited-state calculation at {ecd_q.get('tddft_method', 'CAM-B3LYP/def2-TZVP')} in "
                f"{ecd_q.get('solvent', 'methanol')} ({ecd_q.get('energy_scheme', 'Shermo qRRHO')} Boltzmann weighting)."
            )
        p_qm = doc.add_paragraph(); p_qm.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY; p_qm.paragraph_format.first_line_indent = Cm(0.75)
        ar_chem(p_qm, " ".join(meth_bits), sz=9.5, col=BLUE)

        # DP4+ summary table (SEQ TableS)
        if dp4_q:
            dp4_lvl_disp = _fmt_qc_level(dp4_q.get("level"))
            p_tcap = doc.add_paragraph(); p_tcap.paragraph_format.space_before = Pt(6); p_tcap.paragraph_format.space_after = Pt(3)
            p_tcap.paragraph_format.keep_with_next = True
            ar(p_tcap, "Table S", b=True, sz=9.5); _add_word_seq(p_tcap, "TableS", 9.5)
            ar_chem(p_tcap, f". Summary of DP4+ Probability Analysis for {cid} ({dp4_lvl_disp}, {dp4_q.get('energy_scheme', '')}).", b=True, sz=9.5)
            all_probs = dp4_q.get("all_isomers_prob_pct") or {}
            win_id_q = str(dp4_q.get("winner_isomer_id") or "")
            dp4_rows = []
            for k_iso, v_prob in all_probs.items():
                mark = " (winner)" if str(k_iso) == win_id_q else ""
                desc_c = (dp4_q.get("winner_stereo_descriptor") or dp4_q.get("winner_label") or str(k_iso)) if str(k_iso) == win_id_q else str(k_iso)
                p_txt = f"{float(v_prob):.2f}%" if (isinstance(v_prob, (int, float)) and not isinstance(v_prob, bool) and math.isfinite(float(v_prob))) else "—"
                dp4_rows.append([f"{k_iso}{mark}", desc_c, p_txt, str(dp4_q.get("energy_scheme") or "—")])
            if not dp4_rows:
                dp4_rows.append([
                    win_id_q or "—",
                    str(dp4_q.get("winner_stereo_descriptor") or "—"),
                    f"{float(dp4_q['winner_full_prob_pct']):.2f}%" if dp4_q.get("winner_full_prob_pct") is not None else "—",
                    str(dp4_q.get("energy_scheme") or "—"),
                ])
            _add_3line_qc_table(
                ["Candidate", "Configuration / Label", "Full DP4+ (%)", "Energy Weighting"],
                dp4_rows,
                [1900, 3400, 1600, 2400],
            )

        # ECD summary table (SEQ TableS)
        if ecd_q:
            p_tcap2 = doc.add_paragraph(); p_tcap2.paragraph_format.space_before = Pt(8); p_tcap2.paragraph_format.space_after = Pt(3)
            p_tcap2.paragraph_format.keep_with_next = True
            ar(p_tcap2, "Table S", b=True, sz=9.5); _add_word_seq(p_tcap2, "TableS", 9.5)
            ar_chem(p_tcap2, f". Summary of TD-DFT ECD Calculation Parameters and Match Metrics for {cid}.", b=True, sz=9.5)
            cos_raw = ecd_q.get("cosine_similarity")
            if cos_raw is not None and not isinstance(cos_raw, bool) and math.isfinite(float(cos_raw)):
                if str(ecd_q.get("assigned_enantiomer") or "") == "enantiomer" and float(cos_raw) < 0.0:
                    cos_disp = f"{abs(float(cos_raw)):.3f} (mirror)"
                else:
                    cos_disp = f"{float(cos_raw):.3f}"
            else:
                cos_disp = "—"
            ecd_rows = [[
                str(ecd_q.get("assigned_enantiomer") or "—"),
                str(ecd_q.get("assigned_stereo_descriptor") or "—"),
                cos_disp,
                f"{float(ecd_q['energy_shift_ev']):+.2f}" if ecd_q.get("energy_shift_ev") is not None else "—",
                f"{float(ecd_q['sigma_ev']):.2f}" if ecd_q.get("sigma_ev") is not None else "—",
                str(ecd_q.get("dft_lowest_conformer_id") or "—") + (f" ({ecd_q['dft_lowest_boltzmann_pct']}%)" if ecd_q.get("dft_lowest_boltzmann_pct") is not None else ""),
            ]]
            _add_3line_qc_table(
                ["Assignment", "Absolute Config.", "Cosine", "ΔE (eV)", "σ (eV)", "Lowest Conformer"],
                ecd_rows,
                [1300, 2800, 1000, 1100, 1000, 2100],
            )

        # Embed high-resolution QC PNG figures (SEQ FigureS — continues seamlessly into Experimental Spectra!)
        qc_fig_items: list[tuple[str, str]] = []
        if dp4_q:
            dp4_lvl_disp = _fmt_qc_level(dp4_q.get("level"))
            if dp4_q.get("fig_regression_png") and os.path.isfile(dp4_q["fig_regression_png"]):
                qc_fig_items.append((
                    dp4_q["fig_regression_png"],
                    f"DP4+ 13C linear regression and probability summary of candidate diastereomers of {cid} ({dp4_lvl_disp}, {dp4_q.get('energy_scheme', '')}).",
                ))
            if dp4_q.get("fig_si_errors_png") and os.path.isfile(dp4_q["fig_si_errors_png"]):
                qc_fig_items.append((
                    dp4_q["fig_si_errors_png"],
                    f"Per-atom 13C/1H DP4+ chemical shift error profile and multi-scheme energy robustness of {cid}.",
                ))
        if ecd_q and ecd_q.get("fig_mirror_png") and os.path.isfile(ecd_q["fig_mirror_png"]):
            qc_fig_items.append((
                ecd_q["fig_mirror_png"],
                f"Comparison of experimental and Boltzmann-weighted TD-DFT calculated ECD spectra of {cid} ({ecd_q.get('tddft_method', '')}//{ecd_q.get('opt_method', '')} in {ecd_q.get('solvent', '')}).",
            ))

        for fig_p, fig_cap in qc_fig_items:
            p_qi = doc.add_paragraph(); p_qi.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_qi.paragraph_format.space_before = Pt(8); p_qi.paragraph_format.space_after = Pt(2)
            p_qi.paragraph_format.keep_with_next = True
            with Image.open(fig_p) as _qim:
                _qw, _qh = _qim.size
            _asp = _qw / max(_qh, 1)
            _w_in = 6.0
            _h_in = _w_in / _asp
            if _h_in > 4.6:
                _h_in = 4.6
                _w_in = _h_in * _asp
            p_qi.add_run().add_picture(str(fig_p), width=Inches(_w_in))
            p_qcap = doc.add_paragraph(); p_qcap.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_qcap.paragraph_format.space_before = Pt(2); p_qcap.paragraph_format.space_after = Pt(8)
            ar(p_qcap, "Figure S", b=True, sz=9.0); _add_word_seq(p_qcap, "FigureS", 9.0)
            ar(p_qcap, ". ", b=True, sz=9.0)
            ar_chem(p_qcap, fig_cap, sz=9.0, col=BLUE)

        # Archival raw-data provenance note (points to clean standalone SI_Raw_Data files)
        raw_refs = []
        if dp4_q:
            for k_r in ("classic_2015_xlsx_path", "official_2023_xlsx_path", "audit_xlsx_path", "dft_lowest_xyz_path"):
                if dp4_q.get(k_r):
                    raw_refs.append(Path(dp4_q[k_r]).name)
        if ecd_q:
            for k_r in ("audit_xlsx_path", "dft_lowest_xyz_path"):
                if ecd_q.get(k_r):
                    raw_refs.append(Path(ecd_q[k_r]).name)
        if raw_refs:
            p_ar = doc.add_paragraph(); p_ar.paragraph_format.space_before = Pt(4); p_ar.paragraph_format.space_after = Pt(4)
            ar(p_ar, "Archived QC Raw Data Files: ", b=True, sz=8.5, col=BLUE)
            ar(p_ar, ", ".join(dict.fromkeys(raw_refs)) + ".", sz=8.5, col=BLUE)

    # Final page appendix: Chemist NMR Elucidation Review & Uncertainties Memo (for internal verification, remove before submission)
    doc.add_page_break()
    p_ah = doc.add_paragraph(); p_ah.paragraph_format.space_before = Pt(4); p_ah.paragraph_format.space_after = Pt(4)
    ar(p_ah, f"附：{cid} 解谱关键依据、疑难重叠区与待复查备忘（内部复查用，投稿前删除）", b=True, sz=10.5, col=BLUE)
    custom_notes = spec.get("elucidation_review_notes")
    if custom_notes:
        for item_n in custom_notes:
            p_n = doc.add_paragraph(); p_n.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p_n.paragraph_format.space_before = Pt(2); p_n.paragraph_format.space_after = Pt(3)
            if isinstance(item_n, dict):
                ar(p_n, item_n.get("title", ""), b=True, sz=9.5, col=BLUE)
                ar_chem(p_n, item_n.get("detail", ""), sz=9.5, col=BLUE)
            else:
                ar_chem(p_n, str(item_n), sz=9.5, col=BLUE)
    else:
        # Auto-detect closely spaced 13C resonances, multiplet/overlapped 1H signals, long NOESY pairs, and pending placeholders
        c_list = [(r["pos"].replace("'", "′"), float(r["dC"])) for r in rows if r.get("dC") is not None]
        c_list.sort(key=lambda x: x[1])
        close_c = [f"C-{c_list[i][0]} ({c_list[i][1]:.1f}) / C-{c_list[i+1][0]} ({c_list[i+1][1]:.1f})"
                   for i in range(len(c_list) - 1) if abs(c_list[i+1][1] - c_list[i][1]) <= 0.5]
        ov_h = [f"H-{r['pos'].replace(chr(39), '′')} ({r['dH']})" for r in rows if any(k in r.get("dH", "") for k in ("m", "overlap"))]
        long_noesy = []
        if coords_json.is_file():
            for rn in json.loads(coords_json.read_text(encoding="utf-8")).get("resolved_noesy", []):
                if rn.get("dist_angstrom") and float(rn["dist_angstrom"]) > 4.0:
                    long_noesy.append(f"{rn['h1']}↔{rn['h2']} ({rn['dist_angstrom']:.2f} Å)")
        miss_pd = [k for k in ("mp", "opt_rot", "uv", "ir") if not spec.get("physical_data", {}).get(k)]
        auto_items = [
            ("1. 关键结构定死点：", f"全分子共 {len(c_list)} 个碳信号、{len(spec['fig1a_cosy'])} 条 COSY 键与 {len(spec['fig1a_hmbc'])} 条关键 HMBC（3D 构象来源：{prov}），复查时请优先核对季碳与杂原子邻位 HMBC 交叉峰的信噪比。"),
            ("2. 潜在重叠与近邻信号区（复查原谱重点）：",
             (f"近邻 13C（Δδ ≤ 0.5 ppm）：{', '.join(close_c[:8])}；" if close_c else "13C 信号间距均 > 0.5 ppm；") +
             (f"1H 多重峰/疑似重叠位点：{', '.join(ov_h[:10])}（请结合 HSQC/COSY 精细放大核对裂分与积分）。" if ov_h else "1H 信号无显著多重峰重叠。")),
            ("3. 3D 立体化学与异常距离预警：",
             f"发现以下 NOESY 对在当前 3D 构象中距离 > 4.0 Å，请重点复查归属、柔顺构象或手性：{', '.join(long_noesy)}。" if long_noesy else "当前全部关键 NOESY 关联的 3D H···H 距离均 ≤ 4.0 Å，与所给相对构型一致；若存在近似共面/等距甲基或柔性侧链，建议额外结合 Karplus 偶合或 ECD/计算核磁复核。"),
            ("4. 投稿前待补测与核验空项：",
             f"Experimental Section 中尚缺实测理化常数：{', '.join(miss_pd)}（已以 [...] 占位，投稿前务必实测补全）。" if miss_pd else "Experimental Section 理化常数已填写，请最后核对 HRMS 实测误差（ppm）与溶剂基准峰。"),
        ]
        for hd, bd_txt in auto_items:
            p_n = doc.add_paragraph(); p_n.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p_n.paragraph_format.space_before = Pt(2); p_n.paragraph_format.space_after = Pt(3)
            ar(p_n, hd, b=True, sz=9.5, col=BLUE); ar_chem(p_n, bd_txt, sz=9.5, col=BLUE)

    # Append deterministic LSD-CEGAR global audit & blind-zone note if available
    cegar_aud = spec.get("_cegar_audit")
    if not cegar_aud:
        milp_json_p = (out_dir / "_build") / f"Fig1A_{sid}_milp_audit.json"
        if milp_json_p.is_file():
            try:
                cegar_aud = json.loads(milp_json_p.read_text(encoding="utf-8")).get("cegar")
            except Exception:
                cegar_aud = None
    if isinstance(cegar_aud, dict) and (cegar_aud.get("enabled") or cegar_aud.get("uncoverable_bonds")):
        uncov_b = cegar_aud.get("uncoverable_bonds") or []
        if cegar_aud.get("enabled"):
            if cegar_aud.get("certified_equivalent"):
                c_txt = (
                    f"已启用双向 LSD-CEGAR 全局认证：成图精选 HMBC 子集与实测全表在固定 1D/HSQC/COSY 约束下完全等价"
                    f"（LSD 候选异构体数 Drawn = {cegar_aud.get('lsd_final_isomers')} == Full = {cegar_aud.get('lsd_full_isomers')}，"
                    f"共 {cegar_aud.get('n_rounds')} 轮 / +{cegar_aud.get('total_cegar_cuts')} 条全局反例割，耗时 {cegar_aud.get('total_wall_s')} s）。"
                )
            else:
                reason = cegar_aud.get("skipped_reason") or "未在轮次上限内完全收敛或全表达到 LSD 上限"
                c_txt = (
                    f"双向 LSD-CEGAR 审计提示：{reason}"
                    f"（Drawn = {cegar_aud.get('lsd_final_isomers')} vs Full = {cegar_aud.get('lsd_full_isomers')}）。"
                )
        else:
            c_txt = "当前使用局部联合 MILP 引擎（未检测到本地 LSD 3.5.3 二进制，未执行全局 CASE 枚举）。"
        if uncov_b:
            c_txt += f" 检测到 {len(uncov_b)} 条缺乏直接 2J/3J HMBC 覆盖的内部骨架/杂原子桥键（贫氢盲区，请结合高分辨质谱、化学位移或单晶/计算复核）：{', '.join(uncov_b)}。"
        p_cg = doc.add_paragraph(); p_cg.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p_cg.paragraph_format.space_before = Pt(2); p_cg.paragraph_format.space_after = Pt(3)
        ar(p_cg, "CASE / LSD-CEGAR 全局证据审计：", b=True, sz=9.5, col=BLUE)
        ar_chem(p_cg, c_txt, sz=9.5, col=BLUE)

    out_docx = Path(word_out).resolve() if word_out else (out_dir / f"{sid}_Structure_Elucidation.docx")
    out_docx.parent.mkdir(parents=True, exist_ok=True)
    doc.save(out_docx)
    layout_tag = f"7-col side-by-side ({len(left_rows)}+{len(right_rows)} rows)" if use_double else f"3-col single ({len(rows)} rows)"
    print(f"[build-word] Saved {out_docx} ({out_docx.stat().st_size} B, Table 1: {layout_tag})")
    return out_docx


# ==============================================================================
# SUBCOMMAND 7: BUILD-SERIES-TABLES (JNP MULTI-COMPOUND / KNOWN-COMPOUND TABLES)
# ==============================================================================
def _norm_pos(pos: str) -> str:
    return str(pos).strip().replace("'", "′").replace("″", "″")


def _pos_sort_key(pos: str, first_seen: dict[str, int]) -> tuple:
    p = _norm_pos(pos)
    m = re.match(r"^(\d+)(′*)$", p)
    if m:
        return (len(m.group(2)), int(m.group(1)), first_seen.get(p, 9999), p)
    return (10, 0, first_seen.get(p, 9999), p)


def _format_compound_range(ids: list[str]) -> str:
    if not ids:
        return ""
    if len(ids) == 1:
        return ids[0]
    if all(x.isdigit() for x in ids):
        nums = [int(x) for x in ids]
        if nums == list(range(nums[0], nums[0] + len(nums))):
            return f"{ids[0]}–{ids[-1]}"
    if len(ids) == 2:
        return f"{ids[0]} and {ids[1]}"
    return f"{ids[0]}–{ids[-1]}"


def _normalize_series_spec(
    series_spec: dict | None,
    single_specs: list[dict] | None,
    series_id_override: str | None = None,
) -> dict:
    """Accept either a lightweight series_spec.json OR a list of existing single-compound *_spec.json dicts."""
    if series_spec is not None:
        data = dict(series_spec)
        compounds = [dict(c) for c in data.get("compounds", [])]
    else:
        compounds = [dict(s) for s in (single_specs or [])]
        ids = [str(c["compound_id"]) for c in compounds]
        solvs = {str(c.get("solvent", "")) for c in compounds if c.get("solvent")}
        data = {
            "series_id": series_id_override or f"Compounds_{_format_compound_range(ids)}",
            "solvent": next(iter(solvs)) if len(solvs) == 1 else "",
            "compounds": compounds,
        }
    if series_id_override:
        data["series_id"] = series_id_override
    if not compounds:
        raise SystemExit("ERROR: build-series-tables requires at least 1 compound.")

    # Resolve shared vs per-compound solvent
    default_solv = str(data.get("solvent") or "")
    for c in compounds:
        if not c.get("solvent") and default_solv:
            c["solvent"] = default_solv
    all_solvs = [str(c.get("solvent") or "") for c in compounds if c.get("solvent")]
    shared_solv = all_solvs[0] if (all_solvs and len(set(all_solvs)) == 1) else ""
    data["shared_solvent"] = shared_solv

    # Canonical master position list
    first_seen: dict[str, int] = {}
    idx_counter = 0
    for c in compounds:
        for r in c.get("rows", []):
            p = _norm_pos(r["pos"])
            if p not in first_seen:
                first_seen[p] = idx_counter
                idx_counter += 1
    if data.get("positions"):
        positions = [_norm_pos(p) for p in data["positions"]]
    else:
        positions = sorted(first_seen.keys(), key=lambda p: _pos_sort_key(p, first_seen))
    data["positions"] = positions
    data["compounds"] = compounds
    return data


def _prepare_nucleus_matrix(data: dict, nuc: str) -> dict:
    """Build aligned position x compound cell matrix + automatic superscript footnotes for '13C' or '1H'."""
    is_13c = (nuc == "13C")
    compounds = data["compounds"]
    positions = data["positions"]
    shared_solv = data["shared_solvent"]

    explicit_fn = dict(data.get("footnotes_13c" if is_13c else "footnotes_1h") or {})
    freq_key = "freq_c_mhz" if is_13c else "freq_h_mhz"
    hdr_fn_key = "header_footnote_13c" if is_13c else "header_footnote_1h"
    cell_fn_key = "c_footnote" if is_13c else "h_footnote"

    letters = [chr(ord("a") + i) for i in range(26)]
    fn_map: dict[str, str] = {}
    used_letters: set[str] = set()

    def alloc_letter(preferred: str | None = None) -> str:
        if preferred and preferred not in used_letters:
            used_letters.add(preferred)
            return preferred
        for ch in letters:
            if ch not in used_letters:
                used_letters.add(ch)
                return ch
        raise ValueError("Exceeded 26 table footnotes")

    # 1. Header footnotes (by frequency + optional solvent if not shared)
    hdr_letters: list[str] = []
    if explicit_fn and all(c.get(hdr_fn_key) for c in compounds):
        for k, v in explicit_fn.items():
            fn_map[k] = v
            used_letters.add(k)
        hdr_letters = [str(c.get(hdr_fn_key, "")) for c in compounds]
    else:
        sig_to_letter: dict[tuple, str] = {}
        for c in compounds:
            pref = c.get(hdr_fn_key)
            freq = c.get(freq_key)
            solv = "" if shared_solv else str(c.get("solvent") or "")
            if pref and pref in explicit_fn:
                if pref not in fn_map:
                    fn_map[pref] = explicit_fn[pref]
                    used_letters.add(pref)
                hdr_letters.append(pref)
                continue
            if freq is None and not solv:
                hdr_letters.append("")
                continue
            sig = (freq, solv)
            if sig not in sig_to_letter:
                lt = alloc_letter(pref)
                sig_to_letter[sig] = lt
                if pref and pref in explicit_fn:
                    fn_map[lt] = explicit_fn[pref]
                elif freq is not None and solv:
                    fn_map[lt] = f"{freq} MHz for {nuc} NMR in {solv}."
                elif freq is not None:
                    fn_map[lt] = f"{freq} MHz for {nuc} NMR."
                else:
                    fn_map[lt] = f"Recorded in {solv}."
            hdr_letters.append(sig_to_letter[sig])

    # Reserve any remaining explicit footnotes
    for k, v in explicit_fn.items():
        if k not in fn_map:
            fn_map[k] = v
            used_letters.add(k)

    # 2. Merge cell-level footnotes without colliding with header footnote letters
    note_text_to_letter: dict[str, str] = {v.strip(): k for k, v in fn_map.items()}

    def resolve_cell_fn(comp: dict, raw_key: str | None) -> str | None:
        if not raw_key:
            return None
        rk = str(raw_key).strip()
        if rk in explicit_fn:
            return rk
        comp_fns = comp.get("footnotes") or {}
        if rk in comp_fns:
            txt = str(comp_fns[rk]).strip()
            if txt in note_text_to_letter:
                return note_text_to_letter[txt]
            lt = alloc_letter()
            fn_map[lt] = txt
            note_text_to_letter[txt] = lt
            return lt
        if rk in fn_map:
            return rk
        # Treat raw string itself as note text if > 2 chars
        if len(rk) > 2:
            if rk in note_text_to_letter:
                return note_text_to_letter[rk]
            lt = alloc_letter()
            fn_map[lt] = rk
            note_text_to_letter[rk] = lt
            return lt
        return rk

    # 3. Assemble matrix[pos_idx][comp_idx]
    comp_maps: list[dict[str, list[dict]]] = []
    for c in compounds:
        mp: dict[str, list[dict]] = {}
        for r in c.get("rows", []):
            mp.setdefault(_norm_pos(r["pos"]), []).append(r)
        comp_maps.append(mp)

    matrix: list[list[dict | None]] = []
    has_any_data = False
    for p in positions:
        row_cells: list[dict | None] = []
        for ci, c in enumerate(compounds):
            entries = comp_maps[ci].get(p, [])
            if is_13c:
                hit = next((e for e in entries if e.get("dC") is not None), None)
                if hit is None:
                    row_cells.append(None)
                else:
                    has_any_data = True
                    row_cells.append({
                        "dC": float(hit["dC"]),
                        "ctype": str(hit.get("ctype") or ""),
                        "fn": resolve_cell_fn(c, hit.get(cell_fn_key)),
                    })
            else:
                h_vals = []
                for e in entries:
                    dh = str(e.get("dH") or "").strip()
                    if dh and dh not in ("—", "-"):
                        h_vals.append((dh.replace("'", "′"), resolve_cell_fn(c, e.get(cell_fn_key))))
                if not h_vals:
                    row_cells.append(None)
                else:
                    has_any_data = True
                    row_cells.append({"items": h_vals})
        matrix.append(row_cells)

    return {
        "nuc": nuc,
        "positions": positions,
        "compound_ids": [str(c["compound_id"]) for c in compounds],
        "hdr_letters": hdr_letters,
        "matrix": matrix,
        "footnotes": fn_map,
        "has_any_data": has_any_data,
        "shared_solvent": shared_solv,
    }


def cmd_build_series_tables(
    series_spec: dict | None,
    single_specs: list[dict] | None,
    out_dir: Path,
    which: str = "both",
    table_num_1h: int = 1,
    table_num_13c: int = 2,
    series_id_override: str | None = None,
    track_blue: bool = False,
    word_out: str | None = None,
    excel_out: str | None = None,
) -> tuple[Path, Path]:
    """Generate JNP-style multi-compound / known-compound 13C and 1H NMR comparison tables (Word + Excel)."""
    import docx
    from docx.shared import Pt, Cm, RGBColor as DocRGB
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.enum.section import WD_ORIENT, WD_SECTION
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    import openpyxl
    from openpyxl.styles import Font, Alignment, Border, Side, PatternFill
    from openpyxl.cell.rich_text import CellRichText, TextBlock
    from openpyxl.cell.text import InlineFont

    data = _normalize_series_spec(series_spec, single_specs, series_id_override=series_id_override)
    out_dir.mkdir(parents=True, exist_ok=True)
    sid = safe_id(data["series_id"])
    c_ids = [str(c["compound_id"]) for c in data["compounds"]]
    c_range = _format_compound_range(c_ids)
    c_word = "Compound" if len(c_ids) == 1 else "Compounds"
    shared_solv = data["shared_solvent"]

    tables_to_build: list[tuple[str, dict, str]] = []
    if which in ("both", "1h"):
        m1h = _prepare_nucleus_matrix(data, "1H")
        if m1h["has_any_data"] or which == "1h":
            solv_part = f" in {shared_solv}" if shared_solv else ""
            cap_1h = data.get("title_1h") or f"Table {table_num_1h}. 1H NMR Data for {c_word} {c_range} (δ in ppm, J in Hz){solv_part}"
            tables_to_build.append(("1H", m1h, cap_1h))
    if which in ("both", "13c"):
        m13c = _prepare_nucleus_matrix(data, "13C")
        if m13c["has_any_data"] or which == "13c":
            solv_part = f" in {shared_solv}" if shared_solv else ""
            cap_13c = data.get("title_13c") or f"Table {table_num_13c}. 13C NMR Data for {c_word} {c_range} (δ in ppm){solv_part}"
            tables_to_build.append(("13C", m13c, cap_13c))

    if not tables_to_build:
        raise SystemExit("ERROR: No 13C or 1H NMR data found across provided compounds.")

    # ---------- WORD (.docx) ----------
    doc = docx.Document()
    sn = doc.styles["Normal"]
    sn.font.name = "Times New Roman"
    sn.font.size = Pt(9.5)
    sn._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
    BLUE = DocRGB(0x00, 0x00, 0xFF) if track_blue else None

    def ar(p, text, b=False, it=False, sup=False, sub=False, sz=9.0, col=None):
        if not text:
            return
        r = p.add_run(text)
        r.bold = b; r.italic = it
        if sup:
            r.font.superscript = True
        if sub:
            r.font.subscript = True
        r.font.size = Pt(sz); r.font.name = "Times New Roman"
        r._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
        if col is not None:
            r.font.color.rgb = col

    def _emit_digits_sub(p, token, b, it, sz, col):
        for seg in re.split(r"(\d+)", token):
            if seg:
                ar(p, seg, b=b, it=it, sub=seg.isdigit(), sz=sz, col=col)

    def ar_chem(p, text, b=False, it=False, sz=9.0, col=None):
        if not text:
            return
        pos = 0
        for m in _CHEM_RICH_RE.finditer(text):
            if m.start() > pos:
                ar(p, text[pos:m.start()], b=b, it=it, sz=sz, col=col)
            kind, tok = m.lastgroup, m.group(0)
            if kind == "nuc":
                mn = re.match(r"(\d+)([A-Za-z]+)", tok)
                ar(p, mn.group(1), b=b, it=it, sup=True, sz=sz, col=col)
                ar(p, mn.group(2), b=b, it=it, sz=sz, col=col)
            elif kind == "dsolv":
                base, dnum = tok.split("-d", 1)
                _emit_digits_sub(p, base, b, it, sz, col)
                ar(p, "-", b=b, it=it, sz=sz, col=col)
                ar(p, "d", b=b, it=True, sz=sz, col=col)
                ar(p, dnum, b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "ssolv":
                _emit_digits_sub(p, tok, b, it, sz, col)
            elif kind == "dbare":
                ar(p, "δ", b=b, it=True, sz=sz, col=col)
            elif kind == "dsub":
                ar(p, "δ", b=b, it=True, sz=sz, col=col)
                ar(p, tok[1], b=b, it=it, sub=True, sz=sz, col=col)
            elif kind == "Jbare":
                ar(p, "J", b=b, it=True, sz=sz, col=col)
            elif kind == "chgrp":
                ar(p, "CH", b=b, it=it, sz=sz, col=col)
                ar(p, tok[2], b=b, it=it, sub=True, sz=sz, col=col)
            else:
                ar(p, tok, b=b, it=it, sz=sz, col=col)
            pos = m.end()
        if pos < len(text):
            ar(p, text[pos:], b=b, it=it, sz=sz, col=col)

    def ar_pos(p, pos_str, sz=8.5, col=None):
        """Render position labels like '1', '1′', '19-OCH3', '4′-OH' with real chemical subscripts."""
        s = _norm_pos(pos_str)
        # Subscript digits attached to chemical group letters (OCH3, CH3, CH2, NH2, etc.)
        parts = re.split(r"((?:O?CH|NH|N?CH|CH)[23])", s)
        for seg in parts:
            if not seg:
                continue
            m_g = re.match(r"^([A-Za-z]+)([23])$", seg)
            if m_g:
                ar(p, m_g.group(1), sz=sz, col=col)
                ar(p, m_g.group(2), sub=True, sz=sz, col=col)
            else:
                ar(p, seg, sz=sz, col=col)

    def _set_tc_jnp(tc, width_dxa, bottom_sz=None, shd_hex=None):
        tcPr = tc.get_or_add_tcPr()
        for tag in ("w:tcW", "w:tcBorders", "w:shd", "w:vAlign"):
            for old in tcPr.findall(qn(tag)):
                tcPr.remove(old)
        tcW = OxmlElement("w:tcW"); tcW.set(qn("w:w"), str(width_dxa)); tcW.set(qn("w:type"), "dxa")
        tcPr.append(tcW)
        tb = OxmlElement("w:tcBorders")
        for edge in ("top", "left", "bottom", "right"):
            el = OxmlElement(f"w:{edge}")
            if edge == "bottom" and bottom_sz is not None:
                el.set(qn("w:val"), "single"); el.set(qn("w:sz"), str(bottom_sz))
                el.set(qn("w:space"), "0"); el.set(qn("w:color"), "000000")
            else:
                el.set(qn("w:val"), "nil")
            tb.append(el)
        tcPr.append(tb)
        if shd_hex:
            shd = OxmlElement("w:shd")
            shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), shd_hex)
            tcPr.append(shd)
        va = OxmlElement("w:vAlign"); va.set(qn("w:val"), "center")
        tcPr.append(va)

    for t_idx, (nuc, tbl_data, caption) in enumerate(tables_to_build):
        n_comp = len(tbl_data["compound_ids"])
        use_landscape = (nuc == "13C" and n_comp >= 9) or (nuc == "1H" and n_comp >= 5)
        if t_idx == 0:
            sec = doc.sections[0]
        else:
            sec = doc.add_section(WD_SECTION.NEW_PAGE)
        if use_landscape:
            sec.orientation = WD_ORIENT.LANDSCAPE
            sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
            sec.left_margin = sec.right_margin = Cm(1.4)
            sec.top_margin = sec.bottom_margin = Cm(1.6)
            avail_dxa = 15250  # ~26.9 cm
        else:
            sec.orientation = WD_ORIENT.PORTRAIT
            sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
            sec.left_margin = sec.right_margin = Cm(1.4)
            sec.top_margin = sec.bottom_margin = Cm(1.6)
            avail_dxa = 10318  # ~18.2 cm

        body_sz = 8.5 if (n_comp >= 7 or nuc == "1H") else 9.0
        max_pos_len = max((len(p) for p in tbl_data["positions"]), default=2)
        pos_w = max(560, min(1100, 420 + 85 * max_pos_len))
        comp_w = max(900, (avail_dxa - pos_w) // max(1, n_comp))
        col_widths = [pos_w] + [comp_w] * n_comp

        # Caption (bold, exact JNP style)
        p_cap = doc.add_paragraph()
        p_cap.paragraph_format.space_before = Pt(2)
        p_cap.paragraph_format.space_after = Pt(4)
        p_cap.paragraph_format.keep_with_next = True
        ar_chem(p_cap, caption, b=True, sz=10.0)

        n_rows = len(tbl_data["positions"])
        tbl = doc.add_table(rows=n_rows + 1, cols=n_comp + 1)
        tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        tbl.autofit = False

        tblPr = tbl._tbl.tblPr
        for tag in ("w:tblW", "w:jc", "w:tblBorders", "w:tblLayout", "w:tblCellMar"):
            for old in tblPr.findall(qn(tag)):
                tblPr.remove(old)
        tblW = OxmlElement("w:tblW"); tblW.set(qn("w:w"), str(sum(col_widths))); tblW.set(qn("w:type"), "dxa")
        jc = OxmlElement("w:jc"); jc.set(qn("w:val"), "center")
        tblBorders = OxmlElement("w:tblBorders")
        for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
            b_el = OxmlElement(f"w:{edge}"); b_el.set(qn("w:val"), "nil"); tblBorders.append(b_el)
        tblLayout = OxmlElement("w:tblLayout"); tblLayout.set(qn("w:type"), "fixed")
        tblCellMar = OxmlElement("w:tblCellMar")
        for side, val in (("top", "15"), ("left", "55"), ("bottom", "15"), ("right", "55")):
            m_el = OxmlElement(f"w:{side}"); m_el.set(qn("w:w"), val); m_el.set(qn("w:type"), "dxa"); tblCellMar.append(m_el)
        look_el = tblPr.find(qn("w:tblLook"))
        for el in (tblW, jc, tblBorders, tblLayout, tblCellMar):
            if look_el is not None:
                look_el.addprevious(el)
            else:
                tblPr.append(el)

        tblGrid = tbl._tbl.tblGrid
        for old_gc in list(tblGrid):
            tblGrid.remove(old_gc)
        for w_dxa in col_widths:
            gc = OxmlElement("w:gridCol"); gc.set(qn("w:w"), str(w_dxa)); tblGrid.append(gc)

        def _fmt_p(cell, align=WD_ALIGN_PARAGRAPH.CENTER):
            p = cell.paragraphs[0]
            p.alignment = align
            p.paragraph_format.space_before = Pt(1.0)
            p.paragraph_format.space_after = Pt(1.0)
            p.paragraph_format.line_spacing = 1.04
            return p

        # Row 0: Shaded light-gray header bar (#E6E6E6), exact JNP screenshot look
        tr0 = tbl.rows[0]._tr
        trPr0 = tr0.get_or_add_trPr()
        trPr0.append(OxmlElement("w:tblHeader"))
        trPr0.append(OxmlElement("w:cantSplit"))
        _set_tc_jnp(tbl.cell(0, 0)._tc, col_widths[0], bottom_sz=None, shd_hex="E6E6E6")
        p_no = _fmt_p(tbl.cell(0, 0), WD_ALIGN_PARAGRAPH.CENTER)
        ar(p_no, "no.", b=False, sz=body_sz)

        for ci, cid_s in enumerate(tbl_data["compound_ids"]):
            _set_tc_jnp(tbl.cell(0, ci + 1)._tc, col_widths[ci + 1], bottom_sz=None, shd_hex="E6E6E6")
            p_h = _fmt_p(tbl.cell(0, ci + 1), WD_ALIGN_PARAGRAPH.CENTER)
            ar(p_h, cid_s, b=True, sz=body_sz)
            hl = tbl_data["hdr_letters"][ci]
            if hl:
                ar(p_h, hl, b=False, it=True, sup=True, sz=body_sz)

        # Data rows (bottom rule ONLY on final row, matching screenshot)
        for ri, pos_lbl in enumerate(tbl_data["positions"]):
            r_obj = tbl.rows[ri + 1]
            r_obj._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
            is_last = (ri == n_rows - 1)
            bot_sz = 6 if is_last else None

            _set_tc_jnp(tbl.cell(ri + 1, 0)._tc, col_widths[0], bottom_sz=bot_sz, shd_hex=None)
            p_p = _fmt_p(tbl.cell(ri + 1, 0), WD_ALIGN_PARAGRAPH.LEFT)
            ar_pos(p_p, pos_lbl, sz=body_sz, col=BLUE)

            for ci in range(n_comp):
                _set_tc_jnp(tbl.cell(ri + 1, ci + 1)._tc, col_widths[ci + 1], bottom_sz=bot_sz, shd_hex=None)
                p_c = _fmt_p(tbl.cell(ri + 1, ci + 1), WD_ALIGN_PARAGRAPH.CENTER)
                cell_val = tbl_data["matrix"][ri][ci]
                if cell_val is None:
                    continue
                if nuc == "13C":
                    ar(p_c, f"{cell_val['dC']:.1f}, ", sz=body_sz, col=BLUE)
                    ct = cell_val["ctype"]
                    if ct in ("CH2", "CH3"):
                        ar(p_c, "CH", sz=body_sz, col=BLUE)
                        ar(p_c, ct[2], sub=True, sz=body_sz, col=BLUE)
                    else:
                        ar(p_c, ct, sz=body_sz, col=BLUE)
                    if cell_val.get("fn"):
                        ar(p_c, cell_val["fn"], it=True, sup=True, sz=body_sz, col=BLUE)
                else:
                    items = cell_val["items"]
                    for hi, (dh_txt, h_fn) in enumerate(items):
                        if hi > 0:
                            p_c.add_run().add_break()
                        prefix = f"{chr(ord('a') + hi)}: " if len(items) > 1 and not re.match(r"^[ab]:", dh_txt) else ""
                        ar(p_c, prefix + dh_txt, sz=body_sz, col=BLUE)
                        if h_fn:
                            ar(p_c, h_fn, it=True, sup=True, sz=body_sz, col=BLUE)

        # Flowing rich-text footnotes directly below the bottom border
        fns = tbl_data["footnotes"]
        if fns:
            p_fn = doc.add_paragraph()
            p_fn.paragraph_format.space_before = Pt(3)
            p_fn.paragraph_format.space_after = Pt(6)
            p_fn.paragraph_format.line_spacing = 1.08
            for fi, fk in enumerate(sorted(fns.keys())):
                if fi > 0:
                    ar(p_fn, " ", sz=8.5, col=BLUE)
                ar(p_fn, fk, it=True, sup=True, sz=8.5, col=BLUE)
                ar_chem(p_fn, fns[fk], sz=8.5, col=BLUE)

    out_docx = Path(word_out).resolve() if word_out else (out_dir / f"{sid}_NMR_Series_Tables.docx")
    out_docx.parent.mkdir(parents=True, exist_ok=True)
    doc.save(out_docx)

    # ---------- EXCEL (.xlsx) ----------
    def xrt(*parts):
        blocks = []
        for p in parts:
            if isinstance(p, str):
                blocks.append(TextBlock(InlineFont(rFont="Times New Roman", sz=9.5), p))
            else:
                txt = p[0]; b = p[1] if len(p) > 1 else False; it = p[2] if len(p) > 2 else False
                va = p[3] if len(p) > 3 else None; sz = p[4] if len(p) > 4 else 9.5
                blocks.append(TextBlock(InlineFont(rFont="Times New Roman", sz=sz, b=b, i=it, vertAlign=va), txt))
        return CellRichText(*blocks)

    def xrt_pos(pos_str: str):
        s = _norm_pos(pos_str)
        parts = re.split(r"((?:O?CH|NH|N?CH|CH)[23])", s)
        out_p = []
        for seg in parts:
            if not seg:
                continue
            mg = re.match(r"^([A-Za-z]+)([23])$", seg)
            if mg:
                out_p.extend([mg.group(1), (mg.group(2), False, False, "subscript")])
            else:
                out_p.append(seg)
        return xrt(*out_p) if any(isinstance(x, tuple) for x in out_p) else s

    def xrt_dc(val: float, ct: str, fn: str | None):
        parts: list = [f"{val:.1f}, "]
        if ct in ("CH2", "CH3"):
            parts += ["CH", (ct[2], False, False, "subscript")]
        else:
            parts += [ct]
        if fn:
            parts += [(fn, False, True, "superscript")]
        return xrt(*parts)

    def xrt_chem(text: str, b: bool = False, sz: float = 9.5):
        parts: list = []
        pos = 0
        for m in _CHEM_RICH_RE.finditer(text):
            if m.start() > pos:
                parts.append((text[pos:m.start()], b, False, None, sz))
            kind, tok = m.lastgroup, m.group(0)
            if kind == "nuc":
                mn = re.match(r"(\d+)([A-Za-z]+)", tok)
                parts.append((mn.group(1), b, False, "superscript", sz))
                parts.append((mn.group(2), b, False, None, sz))
            elif kind == "dsolv":
                base, dnum = tok.split("-d", 1)
                for seg in re.split(r"(\d+)", base):
                    if seg:
                        parts.append((seg, b, False, "subscript" if seg.isdigit() else None, sz))
                parts.append(("-", b, False, None, sz))
                parts.append(("d", b, True, None, sz))
                parts.append((dnum, b, False, "subscript", sz))
            elif kind == "ssolv":
                for seg in re.split(r"(\d+)", tok):
                    if seg:
                        parts.append((seg, b, False, "subscript" if seg.isdigit() else None, sz))
            elif kind == "dbare":
                parts.append(("δ", b, True, None, sz))
            elif kind == "Jbare":
                parts.append(("J", b, True, None, sz))
            elif kind == "chgrp":
                parts.append(("CH", b, False, None, sz))
                parts.append((tok[2], b, False, "subscript", sz))
            else:
                parts.append((tok, b, False, None, sz))
            pos = m.end()
        if pos < len(text):
            parts.append((text[pos:], b, False, None, sz))
        return xrt(*parts) if parts else text

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    thin = Side(style="thin", color="000000")
    fill_hdr = PatternFill(start_color="E6E6E6", end_color="E6E6E6", fill_type="solid")
    font_reg = Font(name="Times New Roman", size=9.5)

    for nuc, tbl_data, caption in tables_to_build:
        ws = wb.create_sheet(title=f"{nuc}_Series_Table")
        ws.sheet_view.showGridLines = False
        n_comp = len(tbl_data["compound_ids"])
        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=n_comp + 1)
        ws.cell(1, 1).value = xrt_chem(caption, b=True, sz=10.5)
        ws.cell(1, 1).alignment = Alignment(horizontal="left", vertical="center")
        ws.row_dimensions[1].height = 22

        c_no = ws.cell(2, 1, "no.")
        c_no.font = font_reg; c_no.fill = fill_hdr; c_no.alignment = Alignment(horizontal="center", vertical="center")
        for ci, cid_s in enumerate(tbl_data["compound_ids"]):
            hl = tbl_data["hdr_letters"][ci]
            ch = ws.cell(2, ci + 2)
            ch.value = xrt((cid_s, True, False), (hl, False, True, "superscript")) if hl else xrt((cid_s, True, False))
            ch.fill = fill_hdr; ch.alignment = Alignment(horizontal="center", vertical="center")
        ws.row_dimensions[2].height = 19

        n_rows = len(tbl_data["positions"])
        for ri, pos_lbl in enumerate(tbl_data["positions"]):
            er = ri + 3
            is_last = (ri == n_rows - 1)
            cp = ws.cell(er, 1)
            cp.value = xrt_pos(pos_lbl)
            if isinstance(cp.value, str):
                cp.font = font_reg
            cp.alignment = Alignment(horizontal="left", vertical="center")
            if is_last:
                cp.border = Border(bottom=thin)
            for ci in range(n_comp):
                cc = ws.cell(er, ci + 2)
                cv = tbl_data["matrix"][ri][ci]
                if cv is not None:
                    if nuc == "13C":
                        cc.value = xrt_dc(cv["dC"], cv["ctype"], cv.get("fn"))
                    else:
                        lines = []
                        for hi, (dh_t, h_fn) in enumerate(cv["items"]):
                            pref = f"{chr(ord('a') + hi)}: " if len(cv["items"]) > 1 and not re.match(r"^[ab]:", dh_t) else ""
                            lines.append(f"{pref}{dh_t}" + (f"[{h_fn}]" if h_fn else ""))
                        cc.value = "\n".join(lines)
                        cc.font = font_reg
                cc.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
                if is_last:
                    cc.border = Border(bottom=thin)
            ws.row_dimensions[er].height = 16.5 if nuc == "13C" else 20

        fns = tbl_data["footnotes"]
        if fns:
            fr = n_rows + 3
            ws.merge_cells(start_row=fr, start_column=1, end_row=fr, end_column=n_comp + 1)
            fn_parts = []
            for fi, fk in enumerate(sorted(fns.keys())):
                if fi > 0:
                    fn_parts.append((" ", False, False, None, 8.5))
                fn_parts.append((fk, False, True, "superscript", 8.5))
                fn_rt = xrt_chem(fns[fk], b=False, sz=8.5)
                if isinstance(fn_rt, CellRichText):
                    fn_parts.extend(fn_rt)
                else:
                    fn_parts.append((str(fn_rt), False, False, None, 8.5))
            blocks = []
            for item_p in fn_parts:
                if isinstance(item_p, TextBlock):
                    blocks.append(item_p)
                else:
                    txt, b, it, va, sz = item_p
                    blocks.append(TextBlock(InlineFont(rFont="Times New Roman", sz=sz, b=b, i=it, vertAlign=va), txt))
            ws.cell(fr, 1).value = CellRichText(*blocks)
            ws.cell(fr, 1).alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
            ws.row_dimensions[fr].height = 18

        ws.column_dimensions["A"].width = 10
        col_w = 13.5 if nuc == "13C" else 19.0
        for ci in range(n_comp):
            ws.column_dimensions[openpyxl.utils.get_column_letter(ci + 2)].width = col_w
        ws.freeze_panes = "B3"

    out_xlsx = Path(excel_out).resolve() if excel_out else (out_dir / f"{sid}_NMR_Series_Tables.xlsx")
    out_xlsx.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out_xlsx)

    built_tags = ", ".join(t[0] for t in tables_to_build)
    print(f"[build-series-tables] Saved {out_docx} & {out_xlsx} ({len(data['compounds'])} compounds, {len(data['positions'])} positions, tables: {built_tags})")
    return out_docx, out_xlsx


def cmd_build_structure(
    smiles: str,
    compound_id: str,
    out_dir: Path,
    spec: dict | None = None,
    show_numbers: bool = False,
    include_caption: bool = True,
) -> tuple[Path, Path]:
    """Pure-Python ACS Document 1996 plain 2D structure (.cdxml + 600-dpi .png) fallback.

    Ideal for known compounds when desktop ChemDraw / chemdraw skill is unavailable.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    sid = safe_id(compound_id)
    mini_spec = dict(spec) if spec else {"compound_id": compound_id, "smiles": smiles}
    if smiles:
        mini_spec["smiles"] = smiles
    pts, bonds, elems, nhyds = get_2d_geometry(mini_spec, bond_len=14.4)

    all_xy = np.array(list(pts.values()))
    mn = all_xy.min(axis=0)
    OX, OY = 34.0, 28.0
    for k in pts:
        pts[k] = pts[k] - mn + np.array([OX, OY])
    max_x = max(p[0] for p in pts.values())
    max_y = max(p[1] for p in pts.values())
    CANVAS_W = max_x + 34.0
    CANVAS_H = max_y + 40.0

    uid, zid = [200], [1]
    nid_next = lambda: (uid.__setitem__(0, uid[0] + 1) or uid[0])
    z_next = lambda: (zid.__setitem__(0, zid[0] + 1) or zid[0])

    fid = nid_next()
    node_ids: dict[str, int] = {}
    flines = [f'  <fragment id="{fid}">']
    pt_el_sym = {1: "H", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}
    adj_pts: dict[str, list[np.ndarray]] = {k: [] for k in pts}
    for j1, j2, _, _ in bonds:
        adj_pts[j1].append(pts[j2])
        adj_pts[j2].append(pts[j1])
    for k, xy in pts.items():
        nid = nid_next()
        node_ids[k] = nid
        z = z_next()
        el = elems[k]
        if el == 6:
            flines.append(f'    <n id="{nid}" p="{xy[0]:.2f} {xy[1]:.2f}" Z="{z}"/>')
        else:
            sym = pt_el_sym.get(el, "X")
            nh = nhyds.get(k, 0)
            txt_lbl = sym if nh == 0 else (f"{sym}H" if nh == 1 else f"{sym}H{nh}")
            js = "Center"
            if adj_pts[k]:
                dx_n = float(np.mean([p[0] for p in adj_pts[k]]) - xy[0])
                js = "Right" if dx_n > 3.0 else ("Left" if dx_n < -3.0 else "Center")
            if js == "Right" and nh >= 1:
                txt_lbl = f"H{sym}" if nh == 1 else f"H{nh}{sym}"
            nh_attr = f' NumHydrogens="{nh}"' if nh > 0 else ""
            flines.append(
                f'    <n id="{nid}" p="{xy[0]:.2f} {xy[1]:.2f}" Z="{z}" Element="{el}"{nh_attr}>'
                f'<t id="{nid_next()}" p="{xy[0]:.2f} {xy[1]:.2f}" LabelJustification="{js}" Justification="{js}">'
                f'<s font="3" size="10.0" color="3">{txt_lbl}</s></t></n>'
            )
    for j1, j2, ord_s, disp in bonds:
        oa = f' Order="{ord_s}"' if ord_s != "1" else ""
        da = f' Display="{disp}"' if disp else ""
        flines.append(f'    <b id="{nid_next()}" Z="{z_next()}" B="{node_ids[j1]}" E="{node_ids[j2]}"{oa}{da}/>')
    flines.append("  </fragment>")

    els = [
        "\n".join(flines),
    ]
    if show_numbers:
        # Place clean editable carbon-number <t> labels on open outward bisector of each carbon atom
        for k, xy in pts.items():
            if elems.get(k) != 6 or str(k).startswith("H-"):
                continue
            disp_num = str(k).replace("'", "′")
            nbrs = adj_pts.get(k, [])
            if nbrs:
                vsum = np.zeros(2, dtype=float)
                for p_n in nbrs:
                    dv = p_n - xy
                    ln = float(np.hypot(dv[0], dv[1]))
                    if ln > 1e-6:
                        vsum += dv / ln
                vn = float(np.hypot(vsum[0], vsum[1]))
                if vn > 0.15:
                    out_dir_v = -vsum / vn
                else:
                    # Collinear neighbors (e.g. sp2 linear or opposite bonds): pick perpendicular
                    dv0 = nbrs[0] - xy
                    ln0 = max(float(np.hypot(dv0[0], dv0[1])), 1e-6)
                    out_dir_v = np.array([-dv0[1] / ln0, dv0[0] / ln0])
            else:
                out_dir_v = np.array([0.0, -1.0])
            lx, ly = float(xy[0] + 7.2 * out_dir_v[0]), float(xy[1] + 7.2 * out_dir_v[1] + 2.0)
            els.append(
                f'  <t id="{nid_next()}" p="{lx:.2f} {ly:.2f}" Z="{z_next()}" IgnoreWarnings="yes" '
                f'CaptionJustification="Center" Justification="Center" LineHeight="auto">'
                f'<s font="3" size="6.0" color="4">{disp_num}</s></t>'
            )
    if include_caption:
        els.append(
            f'  <t id="{nid_next()}" p="{0.5 * (OX + max_x):.2f} {max_y + 24:.2f}" Z="{z_next()}" IgnoreWarnings="yes" CaptionJustification="Center" Justification="Center" LineHeight="auto"><s font="3" size="10.0" color="3" face="1">{compound_id}</s></t>'
        )
    xml = f'''<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >
<CDXML CreationProgram="np-nmr-suite-v1.3.0"
 BondLength="14.4" BondSpacing="18" ChainAngle="120"
 LineWidth="0.68" BoldWidth="1.85" MarginWidth="1.6" HashSpacing="2.5"
 LabelFont="3" LabelSize="10" CaptionFont="3" CaptionSize="10"
 BoundingBox="0 0 {CANVAS_W:.0f} {CANVAS_H:.0f}">
<colortable>
  <color r="1.00" g="1.00" b="1.00"/>
  <color r="0.00" g="0.00" b="0.00"/>
  <color r="0.27" g="0.27" b="0.27"/>
</colortable>
<fonttable>
  <font id="3" charset="iso-8859-1" name="Arial"/>
  <font id="4" charset="iso-8859-1" name="Times New Roman"/>
</fonttable>
<page id="1" BoundingBox="0 0 {CANVAS_W:.0f} {CANVAS_H:.0f}" Width="{CANVAS_W:.0f}" Height="{CANVAS_H:.0f}" HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1">
''' + "\n".join(els) + "\n</page>\n</CDXML>\n"

    cdxml_out = out_dir / f"{sid}_Structure.cdxml"
    cdxml_out.write_text(xml, encoding="utf-8")

    png_out = out_dir / f"{sid}_Structure.png"
    cd_ok = _render_cdxml_via_chemdraw_com(cdxml_out, png_out, dpi=600, transparent=False, pad_px=40)
    if not cd_ok:
        fig = plt.figure(figsize=(CANVAS_W / 72.0, CANVAS_H / 72.0), dpi=600)
        ax = fig.add_axes([0, 0, 1, 1])
        render_cdxml_on_ax(ax, cdxml_out, title_text=compound_id)
        fig.savefig(png_out, format="png", dpi=600, bbox_inches="tight", pad_inches=0.05)
        plt.close(fig)
    rtag = "ChemDraw-COM" if cd_ok else "Matplotlib"
    print(f"[build-structure] ACS 1996 CDXML ({rtag}) -> {cdxml_out} & {png_out}")
    return cdxml_out, png_out


def _mol_from_cdxml_with_stereo(
    cdxml_path: Path,
    return_diagnostics: bool = False,
):
    """Parse a ChemDraw .cdxml file into a sanitized heavy-atom RDKit Mol preserving 2D wedge/hash chirality
    (including explicit wedged/hashed C-H bonds and abbreviated Fragment superatoms) plus nearby carbon number labels.

    When return_diagnostics=True, returns (m_heavy, hint_by_idx, diag) with dynamic bond-length capture radius,
    nearest-first assignment, floating-label detection, overcrowded-carbon detection, and multi-fragment counts.
    """
    import xml.etree.ElementTree as ET

    root = ET.parse(cdxml_path).getroot()
    page = root.find("page")
    if page is None:
        raise SystemExit(f"ERROR: No <page> found in CDXML: {cdxml_path}")
    frags = page.findall("fragment")
    if not frags:
        raise SystemExit(f"ERROR: No <fragment> found in CDXML: {cdxml_path}")
    large_frags = [f for f in frags if len(f.findall("n")) >= 5]
    src_frag = max(frags, key=lambda f: len(f.findall("n")))

    rw = Chem.RWMol()
    id_to_idx: dict[str, int] = {}
    node_xy: dict[str, tuple[float, float]] = {}
    superatom_ext_map: dict[str, str] = {}

    for n in src_frag.findall("n"):
        nid = n.attrib["id"]
        ntype = n.attrib.get("NodeType", "")
        el = int(n.attrib.get("Element", "6"))
        x, y = map(float, n.attrib.get("p", "0 0").split())

        sub_frag = n.find("fragment")
        if ntype == "Fragment" and sub_frag is not None:
            sub_nodes = sub_frag.findall("n")
            ext_pts = {sn.attrib["id"] for sn in sub_nodes if sn.attrib.get("NodeType") == "ExternalConnectionPoint"}
            sub_ids: list[str] = []
            for sn in sub_nodes:
                if sn.attrib["id"] in ext_pts:
                    continue
                snid = f"{nid}__sub_{sn.attrib['id']}"
                sel = int(sn.attrib.get("Element", "6"))
                sx, sy = map(float, sn.attrib.get("p", f"{x} {y}").split())
                node_xy[snid] = (sx, sy)
                id_to_idx[snid] = rw.AddAtom(Chem.Atom(sel))
                sub_ids.append(snid)
            attach_snid = None
            for sb in sub_frag.findall("b"):
                b1, b2 = sb.attrib["B"], sb.attrib["E"]
                if b1 in ext_pts and b2 not in ext_pts:
                    attach_snid = f"{nid}__sub_{b2}"; continue
                if b2 in ext_pts and b1 not in ext_pts:
                    attach_snid = f"{nid}__sub_{b1}"; continue
                sb1, sb2 = f"{nid}__sub_{b1}", f"{nid}__sub_{b2}"
                if sb1 in id_to_idx and sb2 in id_to_idx:
                    bt = {"1": Chem.BondType.SINGLE, "2": Chem.BondType.DOUBLE, "3": Chem.BondType.TRIPLE}.get(
                        sb.attrib.get("Order", "1"), Chem.BondType.SINGLE
                    )
                    rw.AddBond(id_to_idx[sb1], id_to_idx[sb2], bt)
            if attach_snid is None and sub_ids:
                attach_snid = sub_ids[0]
            if attach_snid is not None:
                superatom_ext_map[nid] = attach_snid
            continue

        node_xy[nid] = (x, y)
        at_obj = Chem.Atom(el)
        if "Charge" in n.attrib:
            try:
                at_obj.SetFormalCharge(int(n.attrib["Charge"]))
            except Exception:
                pass
        id_to_idx[nid] = rw.AddAtom(at_obj)

    wedges: list[tuple[int, int, str]] = []
    bond_lengths: list[float] = []
    for b in src_frag.findall("b"):
        b1 = superatom_ext_map.get(b.attrib["B"], b.attrib["B"])
        b2 = superatom_ext_map.get(b.attrib["E"], b.attrib["E"])
        if b1 not in id_to_idx or b2 not in id_to_idx:
            continue
        if b1 in node_xy and b2 in node_xy:
            bl_v = math.hypot(node_xy[b1][0] - node_xy[b2][0], node_xy[b1][1] - node_xy[b2][1])
            if 3.0 <= bl_v <= 100.0:
                bond_lengths.append(bl_v)
        ord_s = b.attrib.get("Order", "1")
        disp_s = b.attrib.get("Display", "")
        bt = {"1": Chem.BondType.SINGLE, "2": Chem.BondType.DOUBLE, "3": Chem.BondType.TRIPLE}.get(ord_s, Chem.BondType.SINGLE)
        if disp_s in ("WedgeEnd", "WedgedHashEnd"):
            rw.AddBond(id_to_idx[b2], id_to_idx[b1], bt)
            wedges.append((id_to_idx[b2], id_to_idx[b1], "WedgeBegin" if disp_s == "WedgeEnd" else "WedgedHashBegin"))
        else:
            rw.AddBond(id_to_idx[b1], id_to_idx[b2], bt)
            if disp_s in ("WedgeBegin", "WedgedHashBegin"):
                wedges.append((id_to_idx[b1], id_to_idx[b2], disp_s))

    m_full = rw.GetMol()
    Chem.SanitizeMol(m_full)
    conf = Chem.Conformer(m_full.GetNumAtoms())
    for nid, aidx in id_to_idx.items():
        px, py = node_xy[nid]
        conf.SetAtomPosition(aidx, (float(px), float(-py), 0.0))
    m_full.AddConformer(conf, assignId=True)
    for bi, ei, ds in wedges:
        b_obj = m_full.GetBondBetweenAtoms(bi, ei)
        if b_obj is not None:
            if b_obj.GetBeginAtomIdx() == bi:
                b_obj.SetBondDir(Chem.BondDir.BEGINWEDGE if ds == "WedgeBegin" else Chem.BondDir.BEGINDASH)
    try:
        Chem.AssignChiralTypesFromBondDirs(m_full, confId=0)
        Chem.AssignStereochemistry(m_full, cleanIt=True, force=True)
    except Exception:
        pass

    idx_to_nid = {v: k for k, v in id_to_idx.items()}
    for a in m_full.GetAtoms():
        if a.GetAtomicNum() != 1 and a.GetIdx() in idx_to_nid:
            px, py = node_xy[idx_to_nid[a.GetIdx()]]
            a.SetProp("_cdx_xy", f"{px:.3f},{py:.3f}")

    m_heavy = Chem.RemoveHs(m_full)
    Chem.AssignStereochemistry(m_heavy, cleanIt=True, force=True)

    heavy_xy: dict[int, tuple[float, float]] = {}
    carbon_xy: dict[int, tuple[float, float]] = {}
    for a in m_heavy.GetAtoms():
        if a.HasProp("_cdx_xy"):
            sx, sy = map(float, a.GetProp("_cdx_xy").split(","))
            heavy_xy[a.GetIdx()] = (sx, sy)
            if a.GetAtomicNum() == 6:
                carbon_xy[a.GetIdx()] = (sx, sy)
            a.ClearProp("_cdx_xy")
    heavy_nbrs: dict[int, list[tuple[float, float]]] = {i: [] for i in heavy_xy}
    for bd in m_heavy.GetBonds():
        u, v = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        if u in heavy_xy and v in heavy_xy:
            heavy_nbrs[u].append(heavy_xy[v])
            heavy_nbrs[v].append(heavy_xy[u])

    med_bl = float(np.median(bond_lengths)) if bond_lengths else 14.4
    capture_radius = max(12.5, min(28.0, 0.95 * med_bl))
    lbl_re = re.compile(r"^(?:C-?|c-?)?(\d+['′]?(?:-OCH3|-OMe|-OH)?)$")

    # Gather all page-level numeric carbon labels (supporting 1, 1', C-1, C1), assign closest-first!
    raw_candidates: list[tuple[float, int | None, str]] = []
    floating_labels: list[tuple[str, float]] = []
    for t_el in page.findall("t"):
        if "p" not in t_el.attrib:
            continue
        raw_txt = "".join(t_el.itertext()).strip()
        txt_n = _norm_nmr_lbl(raw_txt)
        if not txt_n or len(txt_n) > 11:
            continue
        m_lbl = lbl_re.match(txt_n)
        if not m_lbl:
            continue
        clean_lbl = _norm_nmr_lbl(m_lbl.group(1))
        tx, ty = map(float, t_el.attrib["p"].split())
        best_i, best_d = None, 1e9
        for ai, (hx, hy) in carbon_xy.items():
            d = math.hypot(tx - hx, (ty - 2.0) - hy)
            if d < best_d:
                best_d, best_i = d, ai
        # Ignore standalone bold compound-number caption placed far below the structure (e.g. '1' at bottom center)
        s_children = t_el.findall("s")
        is_bold_caption = bool(s_children) and all(sc.attrib.get("face") == "1" for sc in s_children)
        if is_bold_caption and best_d > capture_radius * 1.15:
            continue
        if best_i is not None and best_d <= capture_radius:
            raw_candidates.append((best_d, best_i, clean_lbl))
        else:
            floating_labels.append((clean_lbl, best_d))

    raw_candidates.sort(key=lambda t: t[0])
    hint_by_idx: dict[int, str] = {}
    overcrowded_map: dict[int, list[str]] = {}
    for _, ai, clbl in raw_candidates:
        if ai is None:
            continue
        if ai not in hint_by_idx:
            hint_by_idx[ai] = clbl
        else:
            overcrowded_map.setdefault(ai, [hint_by_idx[ai]]).append(clbl)

    if return_diagnostics:
        diag = {
            "large_fragment_count": len(large_frags),
            "median_bond_len": med_bl,
            "capture_radius": capture_radius,
            "total_numeric_labels": len(raw_candidates) + len(floating_labels),
            "floating_labels": floating_labels,
            "overcrowded_carbons": list(overcrowded_map.items()),
            "heavy_xy": heavy_xy,
            "heavy_nbrs": heavy_nbrs,
        }
        return m_heavy, hint_by_idx, diag
    return m_heavy, hint_by_idx


def cmd_inspect_smiles(
    smiles: str | None = None,
    cdxml: str | None = None,
    mol_path: str | None = None,
    as_json: bool = False,
) -> dict:
    """Zero-guessing heavy-atom topology inspector for building error-free atom_map_to_label from SMILES/CDXML/MOL.
    Outputs mapped SMILES (:1..:N), formula, IHD, rings, IUPAC CIP stereocenters, and a readable per-atom table.
    """
    hints: dict[int, str] = {}
    src_kind = "smiles"
    if cdxml:
        src_kind = f"cdxml:{Path(cdxml).name}"
        mol_clean, hints = _mol_from_cdxml_with_stereo(Path(cdxml))
    elif mol_path:
        src_kind = f"mol:{Path(mol_path).name}"
        raw = Path(mol_path).read_text(encoding="utf-8", errors="ignore")
        m_tmp = Chem.MolFromMolBlock(raw, removeHs=True)
        if m_tmp is None:
            raise SystemExit(f"ERROR: RDKit failed to parse MOL/SDF file: {mol_path}")
        mol_clean = m_tmp
    elif smiles:
        mol_clean = Chem.MolFromSmiles(smiles)
        if mol_clean is None:
            raise SystemExit(f"ERROR: Invalid SMILES: {smiles}")
        for a in mol_clean.GetAtoms():
            a.SetAtomMapNum(0)
    else:
        raise SystemExit("ERROR: Provide one of --smiles, --cdxml, or --mol.")

    from rdkit.Chem import rdCIPLabeler

    Chem.AssignStereochemistry(mol_clean, cleanIt=True, force=True)
    mol_cip_ins = Chem.Mol(mol_clean)
    rdCIPLabeler.AssignCIPLabels(mol_cip_ins)
    cip_map = dict(Chem.FindMolChiralCenters(mol_clean, includeUnassigned=True, useLegacyImplementation=False))
    double_bonds_ins: list[dict] = []
    for b in mol_cip_ins.GetBonds():
        if b.GetBondType() == Chem.BondType.DOUBLE and not b.GetIsAromatic():
            a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
            if a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 6:
                cip_ez = b.GetProp("_CIPCode") if b.HasProp("_CIPCode") else "none"
                double_bonds_ins.append({
                    "bond": f"{a1.GetIdx()+1}={a2.GetIdx()+1}",
                    "iupac_2013_ez": cip_ez,
                })
    canon_smi = Chem.MolToSmiles(mol_clean, isomericSmiles=True)
    formula = rdMolDescriptors.CalcMolFormula(mol_clean)
    rings_euler = mol_clean.GetNumBonds() - mol_clean.GetNumAtoms() + len(Chem.GetMolFrags(mol_clean))

    # Compute exact IHD from formula
    mc = sum(1 for a in mol_clean.GetAtoms() if a.GetAtomicNum() == 6)
    mn = sum(1 for a in mol_clean.GetAtoms() if a.GetAtomicNum() == 7)
    mhal = sum(1 for a in mol_clean.GetAtoms() if a.GetAtomicNum() in (9, 17, 35, 53))
    mh = sum(a.GetTotalNumHs() for a in mol_clean.GetAtoms())
    ihd = int(round(mc - (mh + mhal) / 2.0 + mn / 2.0 + 1.0))

    ri = mol_clean.GetRingInfo()
    atom_rings = ri.AtomRings()

    mol_mapped = Chem.Mol(mol_clean)
    for a in mol_mapped.GetAtoms():
        a.SetAtomMapNum(a.GetIdx() + 1)
    mapped_smi = Chem.MolToSmiles(mol_mapped, isomericSmiles=True, canonical=False)

    atoms_info = []
    for a in mol_clean.GetAtoms():
        idx = a.GetIdx()
        mnum = idx + 1
        sym = a.GetSymbol()
        nh = a.GetTotalNumHs()
        ctype = (f"CH{nh}" if nh >= 2 else ("CH" if nh == 1 else "C")) if sym == "C" else (
            f"{sym}H{nh}" if nh >= 2 else (f"{sym}H" if nh == 1 else sym)
        )
        r_sizes = sorted({len(ring) for ring in atom_rings if idx in ring})
        nbs = a.GetNeighbors()
        nb_strs = [f"{nb.GetIdx()+1}({nb.GetSymbol()})" for nb in nbs]

        # Human-readable chemical environment tag
        o_nbs = [nb for nb in nbs if nb.GetAtomicNum() == 8]
        n_nbs = [nb for nb in nbs if nb.GetAtomicNum() == 7]
        dbl_o = any(b.GetBondTypeAsDouble() >= 2.0 and b.GetOtherAtom(a).GetAtomicNum() == 8 for b in a.GetBonds())
        dbl_c = any(b.GetBondTypeAsDouble() >= 2.0 and b.GetOtherAtom(a).GetAtomicNum() == 6 for b in a.GetBonds())
        if sym == "C":
            if a.GetIsAromatic():
                env = "Ar-O" if o_nbs else ("Ar-N" if n_nbs else ("Ar-C" if nh == 0 else "Ar-CH"))
            elif dbl_o:
                if nh == 1:
                    env = "CHO(aldehyde)"
                elif n_nbs:
                    env = "C=O(amide/imide)"
                elif len(o_nbs) >= 2:
                    env = "C=O(ester/lactone/acid)"
                else:
                    env = "C=O(ketone)"
            elif dbl_c:
                env = "C=C-O(enol/ether)" if o_nbs else "C=C(alkene)"
            elif len(o_nbs) >= 2:
                env = "sp3-O2(acetal/ketal)"
            elif len(o_nbs) == 1:
                env = "sp3-OH" if o_nbs[0].GetTotalNumHs() >= 1 else "sp3-O(ether/ester)"
            elif n_nbs:
                env = "sp3-N"
            else:
                env = "sp3"
        elif sym == "O":
            if nh >= 1:
                env = "OH"
            elif any(b.GetBondTypeAsDouble() >= 2.0 for b in a.GetBonds()):
                env = "=O"
            else:
                env = "-O-(ether/ester)"
        elif sym == "N":
            env = f"N({ctype})"
        else:
            env = sym

        rec = {
            "map": mnum,
            "elem": sym,
            "ctype": ctype,
            "cip": cip_map.get(idx, ""),
            "env": env,
            "rings": r_sizes,
            "neighbors": nb_strs,
        }
        if idx in hints:
            rec["cdxml_hint"] = hints[idx]
        atoms_info.append(rec)

    payload = {
        "source": src_kind,
        "formula": formula,
        "ihd": ihd,
        "rings_euler": rings_euler,
        "heavy_atoms": mol_clean.GetNumAtoms(),
        "canonical_smiles": canon_smi,
        "mapped_smiles": mapped_smi,
        "chiral_centers": {str(k + 1): v for k, v in sorted(cip_map.items())},
        "double_bonds_iupac2013": double_bonds_ins,
        "atoms": atoms_info,
    }
    if as_json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
        return payload

    print(f"=== Inspect Structure ({src_kind}) ===")
    print(f"Formula       : {formula} | IHD={ihd} | Rings={rings_euler} | HeavyAtoms={mol_clean.GetNumAtoms()}")
    print(f"Chiral (map)  : " + (", ".join(f"{k}:{v}" for k, v in payload["chiral_centers"].items()) or "none"))
    print(f"C=C (IUPAC E/Z): " + (", ".join(f"{d['bond']}:{d['iupac_2013_ez']}" for d in double_bonds_ins) or "none"))
    print(f"Mapped SMILES : {mapped_smi}")
    print("\n map | elem | ctype | CIP | env                      | rings  | neighbors" + (" | cdxml_hint" if hints else ""))
    print("-" * (82 + (13 if hints else 0)))
    for a in atoms_info:
        rs = ",".join(map(str, a["rings"])) if a["rings"] else "-"
        nb = ", ".join(a["neighbors"])
        h_col = f" | {a.get('cdxml_hint', '')}" if hints else ""
        print(f" {a['map']:3d} | {a['elem']:<4s} | {a['ctype']:<5s} | {a['cip']:<3s} | {a['env']:<24s} | {rs:<6s} | {nb}{h_col}")
    print("\nTIP: Put 'Mapped SMILES' into spec['smiles'] and map string keys '1'..'N' into spec['atom_map_to_label'], then run 'validate'!")
    return payload


def cmd_doctor(check_pymol: bool = False, as_json: bool = False) -> None:
    """Fast cross-platform environment health check (Python, SciPy HiGHS, RDKit, fonts, uv, PyMOL)."""
    import importlib.metadata, platform, time

    pkgs = {}
    for dist_name, mod_name in (
        ("numpy", "numpy"), ("scipy", "scipy"), ("networkx", "networkx"),
        ("rdkit", "rdkit"), ("matplotlib", "matplotlib"), ("pillow", "PIL"),
        ("openpyxl", "openpyxl"), ("python-docx", "docx"), ("python-pptx", "pptx"), ("lxml", "lxml"),
    ):
        try:
            __import__(mod_name)
            try:
                pkgs[dist_name] = importlib.metadata.version(dist_name)
            except Exception:
                pkgs[dist_name] = "installed"
        except Exception as e:
            pkgs[dist_name] = f"MISSING ({e})"

    # Live HiGHS MILP 2-variable sanity check
    highs_ok, highs_ms, highs_msg = False, 0.0, ""
    try:
        from scipy.optimize import Bounds, LinearConstraint, milp
        t0 = time.perf_counter()
        r = milp(
            c=np.array([-1.0, -2.0]),
            integrality=np.array([1, 1]),
            bounds=Bounds([0.0, 0.0], [5.0, 5.0]),
            constraints=LinearConstraint(np.array([[1.0, 1.0]]), -np.inf, [5.0]),
            options={"presolve": True},
        )
        highs_ms = round((time.perf_counter() - t0) * 1000.0, 1)
        highs_ok = bool(r.success)
        highs_msg = str(r.message)
    except Exception as e:
        highs_msg = str(e)

    uv_path = shutil.which("uv")
    pymol_status = "cached_ok" if _get_cached_pymol_status() is True else (
        "cached_fallback_only" if _get_cached_pymol_status() is False else "untested"
    )
    if check_pymol:
        try:
            cmd_p = ([uv_path, "run", "--with", "pymol-open-source-whl>=3.0,<4", "python", "-c", "import pymol; print('PYMOL_OK')"]
                     if uv_path else [sys.executable, "-c", "import pymol; print('PYMOL_OK')"])
            rp = subprocess.run(cmd_p, capture_output=True, text=True, timeout=90)
            ok_p = (rp.returncode == 0 and "PYMOL_OK" in rp.stdout)
            _set_cached_pymol_status(ok_p, "doctor")
            pymol_status = "ok" if ok_p else "fallback_pure_python"
        except Exception as e:
            pymol_status = f"fallback_pure_python ({e})"

    lsd_exe, outlsd_exe = find_lsd_binaries() if HAS_LSD_CEGAR_ENGINE else (None, None)
    report = {
        "cli_version": CLI_VERSION,
        "os": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "python": platform.python_version(),
        "uv": uv_path or "not_found",
        "hmbc_milp_engine": HAS_HMBC_MILP_ENGINE,
        "lsd_cegar_engine": bool(HAS_LSD_CEGAR_ENGINE and lsd_exe),
        "lsd_exe": str(lsd_exe) if lsd_exe else None,
        "outlsd_exe": str(outlsd_exe) if outlsd_exe else None,
        "scipy_highs_ok": highs_ok,
        "scipy_highs_ms": highs_ms,
        "sans_font_selected": _SANS_FONT,
        "pymol_3d": pymol_status,
        "packages": pkgs,
    }
    if as_json:
        print(json.dumps(report, ensure_ascii=False, indent=2))
        return
    print(f"=== NP NMR Suite v{CLI_VERSION} Environment Doctor ===")
    print(f"  OS / Arch       : {report['os']}")
    print(f"  Python / uv     : {report['python']} | uv={report['uv']}")
    print(f"  MILP Engine     : {'OK' if HAS_HMBC_MILP_ENGINE else 'MISSING'} | SciPy HiGHS={'OK' if highs_ok else 'FAIL'} ({highs_ms} ms)")
    if lsd_exe:
        print(f"  LSD-CEGAR       : OK ({lsd_exe}) [Bidirectional global CASE certification active]")
    else:
        print("  LSD-CEGAR       : not installed (optional; graceful fallback to Local Joint MILP)")
    print(f"  Sans Font       : {_SANS_FONT} (fallback chain active)")
    print(f"  PyMOL 600-dpi   : {pymol_status} (pure-Python 3D fallback always ready)")
    miss = [k for k, v in pkgs.items() if str(v).startswith("MISSING")]
    print(f"  Packages ({len(pkgs)-len(miss)}/{len(pkgs)}) : " + ("ALL OK" if not miss else f"MISSING {miss}"))
    if not highs_ok or not HAS_HMBC_MILP_ENGINE or miss:
        raise SystemExit(1)


def cmd_export_nmr_bundle(spec: dict, spec_path: Path, out_dir: Path, dpi: int = 300) -> None:
    """Auto-export SI-ready processed 1D+2D .mnova + clean 1D .txt + 300 dpi PNGs into <out_dir>/NMR/.

    Gracefully skips without failing `run-all` if nmr_source_path is missing, MestReNova is not installed,
    or MestReNova GUI is currently open.
    """
    nmr_src_raw = str(spec.get("nmr_source_path") or "").strip()
    if not nmr_src_raw:
        print("[INFO] Skipped NMR/ bundle export (spec.json has no 'nmr_source_path').")
        return
    nmr_src = Path(nmr_src_raw)
    if not nmr_src.is_absolute():
        cand_rel = (spec_path.parent / nmr_src).resolve()
        if cand_rel.exists():
            nmr_src = cand_rel
    if not nmr_src.exists():
        print(f"[INFO] Skipped NMR/ bundle export (nmr_source_path not found on disk: {nmr_src_raw}).")
        return

    bridge_py = SKILL_DIR.parent / "local-nmr-bridge" / "scripts" / "nmr_bridge.py"
    if not bridge_py.is_file():
        print("[INFO] Skipped NMR/ bundle export (sibling local-nmr-bridge/scripts/nmr_bridge.py not found).")
        return

    uv_exe = shutil.which("uv")
    if not uv_exe:
        for cand_uv in (
            Path.home() / ".local" / "bin" / ("uv.exe" if os.name == "nt" else "uv"),
            Path.home() / ".cargo" / "bin" / ("uv.exe" if os.name == "nt" else "uv"),
        ):
            if cand_uv.is_file():
                uv_exe = str(cand_uv)
                break

    nmr_out_dir = out_dir / "NMR"
    cmd = (
        [uv_exe, "run", str(bridge_py)] if uv_exe else [sys.executable, str(bridge_py)]
    ) + [
        "analyze-1d",
        str(nmr_src),
        "--spec", str(spec_path.resolve()),
        "--out-dir", str(nmr_out_dir),
        "--file-tag", "NMR",
        "--png",
        "--dpi", str(dpi),
        "--force",
    ]
    print(f"Exporting SI-ready 1D+2D NMR bundle to {nmr_out_dir} ...")
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=240)
    except Exception as exc:
        print(f"[INFO] Skipped NMR/ bundle export ({exc}). Publication figures/tables/Word remain complete.")
        return

    raw_out = (proc.stdout or "").strip()
    parsed = None
    for line in reversed(raw_out.splitlines()):
        line_s = line.strip()
        if line_s.startswith("{") and line_s.endswith("}"):
            try:
                parsed = json.loads(line_s)
                break
            except Exception:
                pass

    if proc.returncode != 0 or (isinstance(parsed, dict) and parsed.get("status") == "ERROR"):
        err_msg = (parsed.get("error") if isinstance(parsed, dict) else None) or (proc.stderr or raw_out or "unknown error").strip()
        if "MNOVA_GUI_RUNNING" in err_msg:
            print("[INFO] Skipped NMR/ bundle export (MestReNova GUI is currently open; close Mnova and re-run analyze-1d if needed).")
        elif "MestReNova" in err_msg or "not found" in err_msg.lower():
            print(f"[INFO] Skipped NMR/ bundle export (MestReNova unavailable on this machine: {err_msg}).")
        else:
            print(f"[INFO] Skipped NMR/ bundle export ({err_msg}). Publication figures/tables/Word remain complete.")
        return

    if isinstance(parsed, dict):
        saved = parsed.get("saved") or {}
        n_png = len(saved.get("pngs") or [])
        spectra_1d = parsed.get("spectra") or []
        n_1d = len(spectra_1d)
        n_2d = len(parsed.get("spectra_2d") or [])
        extra_notes: list[str] = []
        warns: list[str] = []
        if parsed.get("removed_duplicate_pages"):
            extra_notes.append(f"dedup=-{parsed['removed_duplicate_pages']}p")
        for sp in spectra_1d:
            if sp.get("nuc") == "13C":
                if sp.get("ref_shift_applied_ppm") is not None:
                    extra_notes.append(f"13C_ref={sp['ref_shift_applied_ppm']:+.2f}ppm")
                aud = sp.get("carbon_spec_audit")
                if isinstance(aud, dict) and aud.get("expected_signals"):
                    m_sig, e_sig = aud.get("matched_signals", 0), aud.get("expected_signals", 0)
                    extra_notes.append(f"13C={m_sig}/{e_sig}")
                    if e_sig >= 4 and m_sig < e_sig * 0.60:
                        miss_pos = [str(x.get("pos", "?")) for x in (aud.get("missing") or [])[:8]]
                        warns.append(f"13C spec coverage low ({m_sig}/{e_sig}; missing: {', '.join(miss_pos)})")
                if sp.get("spec_13c_warning"):
                    warns.append(str(sp["spec_13c_warning"]))
        suffix = f" | {', '.join(extra_notes)}" if extra_notes else ""
        print(
            f"  [OK] NMR/ bundle ready ({n_1d} 1D + {n_2d} 2D): "
            f"mnova={Path(saved['mnova']).name if saved.get('mnova') else 'none'}, "
            f"txt={Path(saved['nmr_txt']).name if saved.get('nmr_txt') else 'none'}, "
            f"{n_png} PNGs ({parsed.get('png_dpi', dpi)} dpi){suffix}"
        )
        for w in warns:
            print(f"  [WARN] NMR/ audit: {w}")
        _append_si_spectra_to_word(out_dir, spec_path, parsed)
    else:
        print(f"  [OK] NMR/ bundle exported to {nmr_out_dir}")


def _append_si_spectra_to_word(out_dir: Path, spec_path: Path, parsed: dict[str, Any]) -> None:
    """Append Rule 9 SI Experimental Spectra section (JMC house order) to <id>_Structure_Elucidation.docx."""
    try:
        from docx import Document as _Doc
        from docx.shared import Inches as _In, Pt as _Pt, RGBColor as _RGB
        from docx.enum.text import WD_ALIGN_PARAGRAPH as _WDA
        from docx.oxml import OxmlElement as _OE
        from docx.oxml.ns import qn as _qn
        from PIL import Image as _PILImage
    except Exception as exc:
        print(f"  [INFO] Skipped auto-appending SI spectra to Word ({exc}).")
        return

    try:
        spec = json.loads(spec_path.read_text(encoding="utf-8-sig"))
    except Exception:
        return
    cid = str(spec.get("compound_id") or "").strip()
    if not cid:
        return
    sid = safe_id(cid)
    docx_path = out_dir / f"{sid}_Structure_Elucidation.docx"
    if not docx_path.is_file():
        return

    png_list = [Path(p) for p in ((parsed.get("saved") or {}).get("pngs") or []) if p and Path(p).is_file()]
    if not png_list:
        return

    # Classify PNGs strictly by JMC house order: 1H -> 13C -> HSQC -> COSY -> HMBC -> TOCSY -> NOESY/ROESY
    _ORDER = [
        ("1H", 0), ("13C", 1), ("HSQC", 2), ("COSY", 3),
        ("HMBC", 4), ("TOCSY", 5), ("NOESY", 6), ("ROESY", 7),
    ]
    def _classify(p: Path) -> tuple[int, str] | None:
        up = p.stem.upper()
        for key, rank in _ORDER:
            if re.search(rf"(?:^|[_\-p0-9]){re.escape(key)}(?:$|[_\-])", up) or up.endswith(f"_{key}"):
                return (rank, key)
        return None

    ordered: list[tuple[int, str, Path]] = []
    for p in png_list:
        cl = _classify(p)
        if cl is not None:
            ordered.append((cl[0], cl[1], p))
    if not ordered:
        return
    ordered.sort(key=lambda x: (x[0], x[2].name))

    solv_raw = str(spec.get("solvent") or "").strip()
    solv_disp = (
        solv_raw.replace("D2O", "D\u2082O")
        .replace("DMSO-d6", "DMSO-d\u2086")
        .replace("CDCl3", "CDCl\u2083")
        .replace("CD3OD", "CD\u2083OD")
        .replace("MeOD", "CD\u2083OD")
    )
    fh = spec.get("freq_h_mhz")
    fc = spec.get("freq_c_mhz")

    def _cap_parts(kind: str) -> list[tuple[str, bool]]:
        s_tag = f" ({solv_disp})" if solv_disp else ""
        if kind == "1H":
            meta = f" ({fh} MHz, {solv_disp})" if (fh and solv_disp) else s_tag
            return [("\u00b9H NMR spectrum of ", False), (cid, True), (f"{meta}.", False)]
        if kind == "13C":
            meta = f" ({fc} MHz, {solv_disp})" if (fc and solv_disp) else s_tag
            return [("\u00b9\u00b3C NMR spectrum of ", False), (cid, True), (f"{meta}.", False)]
        if kind in ("HSQC", "HMBC"):
            # Rule 9: omit single-nucleus frequency on HSQC/HMBC
            return [(f"{kind} spectrum of ", False), (cid, True), (f"{s_tag}.", False)]
        if kind == "COSY":
            return [("\u00b9H\u2013\u00b9H COSY spectrum of ", False), (cid, True), (f"{s_tag}.", False)]
        return [(f"{kind} spectrum of ", False), (cid, True), (f"{s_tag}.", False)]

    def _set_run(run, size_pt=9.5, bold=False, color=(0, 0, 0)):
        run.font.name = "Times New Roman"
        rpr = run._r.get_or_add_rPr()
        rfonts = rpr.get_or_add_rFonts()
        rfonts.set(_qn("w:ascii"), "Times New Roman")
        rfonts.set(_qn("w:hAnsi"), "Times New Roman")
        rfonts.set(_qn("w:cs"), "Times New Roman")
        run.font.size = _Pt(size_pt)
        run.bold = bold
        run.font.color.rgb = _RGB(*color)

    seq_cache: dict[str, int] = {}

    def _add_seq(p, seq_name="FigureS"):
        seq_cache[seq_name] = seq_cache.get(seq_name, 0) + 1
        cached_val = str(seq_cache[seq_name])
        for kind, val in (("begin", None), ("instr", f" SEQ {seq_name} \\* ARABIC \\* CHARFORMAT "), ("separate", None), ("text", cached_val), ("end", None)):
            r = p.add_run()
            _set_run(r, size_pt=9.5, bold=True)
            if kind == "instr":
                it = _OE("w:instrText")
                it.set(_qn("xml:space"), "preserve")
                it.text = val
                r._r.append(it)
            elif kind == "text":
                r.text = val
            else:
                fc_el = _OE("w:fldChar")
                fc_el.set(_qn("w:fldCharType"), kind)
                r._r.append(fc_el)

    try:
        doc = _Doc(str(docx_path))
        if any("Supporting Information — Experimental Spectra" in (p.text or "") for p in doc.paragraphs):
            return
        # Continue cached SEQ FigureS numbering cleanly after any existing QC SI figures (via w:instrText)!
        existing_fig_seqs = sum(
            1
            for it_node in doc.element.iter(_qn("w:instrText"))
            if re.search(r"\bSEQ\s+FigureS\b", it_node.text or "")
        )
        if existing_fig_seqs > 0:
            seq_cache["FigureS"] = existing_fig_seqs
        settings = doc.settings.element
        if settings.find(_qn("w:updateFields")) is None:
            uf = _OE("w:updateFields")
            uf.set(_qn("w:val"), "true")
            settings.append(uf)

        doc.add_page_break()
        hdr = doc.add_paragraph()
        hdr.alignment = _WDA.LEFT
        hdr.paragraph_format.space_before = _Pt(0)
        hdr.paragraph_format.space_after = _Pt(8)
        rh = hdr.add_run(f"Supporting Information — Experimental Spectra ({cid})")
        _set_run(rh, size_pt=12, bold=True)

        MAX_W_IN, MAX_H_IN = 6.15, 3.85
        for idx, (_rk, kind, img_path) in enumerate(ordered):
            if idx > 0 and idx % 2 == 0:
                doc.add_page_break()
            with _PILImage.open(img_path) as im:
                w_px, h_px = im.size
            aspect = w_px / max(h_px, 1)
            w_in = MAX_W_IN
            h_in = w_in / aspect
            if h_in > MAX_H_IN:
                h_in = MAX_H_IN
                w_in = h_in * aspect

            p_img = doc.add_paragraph()
            p_img.alignment = _WDA.CENTER
            p_img.paragraph_format.space_before = _Pt(4 if idx % 2 == 0 else 10)
            p_img.paragraph_format.space_after = _Pt(2)
            p_img.paragraph_format.keep_with_next = True
            p_img.add_run().add_picture(str(img_path), width=_In(w_in))

            p_cap = doc.add_paragraph()
            p_cap.alignment = _WDA.CENTER
            p_cap.paragraph_format.space_before = _Pt(2)
            p_cap.paragraph_format.space_after = _Pt(8)
            rp = p_cap.add_run("Figure S")
            _set_run(rp, size_pt=9.5, bold=True)
            _add_seq(p_cap, "FigureS")
            rd = p_cap.add_run(". ")
            _set_run(rd, size_pt=9.5, bold=True)
            for txt, is_bold in _cap_parts(kind):
                rr = p_cap.add_run(txt)
                _set_run(rr, size_pt=9.5, bold=is_bold)

        hres = spec.get("hresims")
        if not (isinstance(hres, dict) and str(hres.get("obs") or "").strip()):
            from docx.enum.text import WD_COLOR_INDEX as _WDC
            p_pend = doc.add_paragraph()
            p_pend.alignment = _WDA.LEFT
            p_pend.paragraph_format.space_before = _Pt(10)
            p_pend.paragraph_format.space_after = _Pt(4)
            r1 = p_pend.add_run("Figure S")
            _set_run(r1, size_pt=9.5, bold=True, color=(0, 0, 0))
            _add_seq(p_pend, "FigureS")
            r2 = p_pend.add_run(f". HR-ESI-MS spectrum of {cid} ")
            _set_run(r2, size_pt=9.5, color=(0, 0, 0))
            r3 = p_pend.add_run("[pending follow-up]")
            _set_run(r3, size_pt=9.5, color=(0, 0, 0))
            r3.font.highlight_color = _WDC.YELLOW
            r4 = p_pend.add_run(".")
            _set_run(r4, size_pt=9.5, color=(0, 0, 0))

        doc.save(str(docx_path))
        print(f"  [OK] Appended SI Experimental Spectra ({len(ordered)} figures, Rule 9) -> {docx_path.name}")
    except Exception as exc:
        print(f"  [WARN] Could not auto-append SI spectra to Word ({exc}).")


def _recommend_qc_pathway(
    spec: dict,
    spec_path_eff: Path,
    coords_json: Path | None = None,
) -> dict:
    """Deterministic 5-branch stereochemistry & quantum-chemistry pathway advisor (0 LLM tokens).

    Avoids pushing DP4+ on rigid NOESY-locked polycycles, X-ray crystals, achiral molecules,
    or single-stereocenter compounds; warns when >210 nm UV/ECD chromophores are absent; and
    surfaces an explicit A/B choice when macrocycles, acyclic stereocenters, uncovered centers,
    or >4.0 A NOESY alerts exist.
    """
    cid_s = str(spec.get("compound_id", "compound"))
    solv_s = str(spec.get("solvent", "CDCl3") or "CDCl3")
    qc_cur = spec.get("qc_results") if isinstance(spec.get("qc_results"), dict) else {}
    has_dp4_done = bool(isinstance(qc_cur.get("dp4"), dict) and qc_cur["dp4"].get("completed"))
    has_ecd_done = bool(isinstance(qc_cur.get("ecd"), dict) and qc_cur["ecd"].get("completed"))
    p3d_str = str(spec.get("structure_3d_path") or "").strip()
    has_cif = bool((p3d_str.lower().endswith(".cif") and os.path.isfile(p3d_str)) or str(spec.get("xray_data") or "").strip())

    mol, lbl_to_idx = build_labeled_mol(spec)
    idx_to_lbl = {v: k.replace("'", "′") for k, v in lbl_to_idx.items()}
    mol_c = Chem.Mol(mol)
    for _a in mol_c.GetAtoms():
        _a.SetAtomMapNum(0)
    Chem.AssignStereochemistry(mol_c, cleanIt=True, force=True)

    chiral_all = Chem.FindMolChiralCenters(mol_c, includeUnassigned=True, useLegacyImplementation=False)
    n_chiral = len(chiral_all)
    n_unassigned = sum(1 for _, c in chiral_all if c == "?")

    # Detect >210 nm UV/ECD chromophores & secondary alcohols (Mosher ester option)
    chrom_tags: list[str] = []
    if any(a.GetIsAromatic() for a in mol_c.GetAtoms()):
        chrom_tags.append("芳环")
    # Restrict double-bond chromophores to genuine >210 nm C=O, C=S, C=N, N=N, N=O (exclude UV-transparent -C#N, S=O, P=O)
    _CHROMO_DB_PAIRS = {frozenset((6, 8)), frozenset((6, 16)), frozenset((6, 7)), frozenset((7, 7)), frozenset((7, 8))}
    has_carbonyl_like = any(
        b.GetBondType() == Chem.BondType.DOUBLE
        and frozenset((b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum())) in _CHROMO_DB_PAIRS
        for b in mol_c.GetBonds()
    )
    if has_carbonyl_like:
        chrom_tags.append("羰基/亚胺/偶氮")
    unsat_atoms = {
        a.GetIdx()
        for a in mol_c.GetAtoms()
        if a.GetIsAromatic() or any(b.GetBondTypeAsDouble() >= 2.0 for b in a.GetBonds())
    }
    has_conj = any(
        b.GetBondType() == Chem.BondType.SINGLE
        and (not b.GetIsAromatic())
        and b.GetBeginAtomIdx() in unsat_atoms
        and b.GetEndAtomIdx() in unsat_atoms
        for b in mol_c.GetBonds()
    )
    if has_conj:
        chrom_tags.append("共轭不饱和体系")
    has_disulfide = any(
        b.GetBeginAtom().GetAtomicNum() == 16 and b.GetEndAtom().GetAtomicNum() == 16
        for b in mol_c.GetBonds()
    )
    if has_disulfide:
        chrom_tags.append("二硫键")
    has_chromophore = bool(chrom_tags)

    has_sec_oh = any(
        a.GetAtomicNum() == 6
        and a.GetTotalNumHs() == 1
        and a.GetHybridization() == Chem.HybridizationType.SP3
        and any(nb.GetAtomicNum() == 8 and nb.GetTotalNumHs() == 1 for nb in a.GetNeighbors())
        for a in mol_c.GetAtoms()
    )

    # Relative-configuration risk assessment
    atom_rings = list(mol_c.GetRingInfo().AtomRings())
    max_ring = max((len(r) for r in atom_rings), default=0)
    is_macro = max_ring >= 10
    acyclic_chiral = [
        idx_to_lbl.get(idx, str(idx + 1))
        for idx, _ in chiral_all
        if not mol_c.GetAtomWithIdx(idx).IsInRing()
    ]

    noesy_list = spec.get("fig1b_noesy") or []
    uncovered_chiral: list[str] = []
    disconnected_stereo = False
    if n_chiral >= 2:
        norm_map = {_norm_nmr_lbl(k): v for k, v in lbl_to_idx.items()}
        touched: set[int] = set()
        # Only propagate NOESY coverage to 1-bond neighbor when neighbor is a non-protonated (quaternary) chiral center!
        noesy_adj: dict[int, set[int]] = {idx: set() for idx, _ in chiral_all}
        chiral_set = {idx for idx, _ in chiral_all}
        for item in noesy_list:
            end_chirals: list[set[int]] = []
            for fk in ("atom1", "atom2"):
                lk = _norm_nmr_lbl(item.get(fk, ""))
                c_hit: set[int] = set()
                if lk in norm_map:
                    ai = norm_map[lk]
                    touched.add(ai)
                    if ai in chiral_set:
                        c_hit.add(ai)
                    for nb in mol_c.GetAtomWithIdx(ai).GetNeighbors():
                        if nb.GetIdx() in chiral_set and nb.GetTotalNumHs() == 0:
                            touched.add(nb.GetIdx())
                            c_hit.add(nb.GetIdx())
                end_chirals.append(c_hit)
            if len(end_chirals) == 2:
                for c1 in end_chirals[0]:
                    for c2 in end_chirals[1]:
                        if c1 != c2:
                            noesy_adj[c1].add(c2)
                            noesy_adj[c2].add(c1)
        for idx, _ in chiral_all:
            if idx not in touched:
                uncovered_chiral.append(idx_to_lbl.get(idx, str(idx + 1)))
        # Check whether chiral centers sit in disconnected ring-systems with no inter-domain NOESY bridge
        if not uncovered_chiral and atom_rings:
            # Build fused/spiro ring-system components
            ring_sets = [set(r) for r in atom_rings]
            ch_adj: dict[int, set[int]] = {c: set(noesy_adj[c]) for c in chiral_set}
            for rs in ring_sets:
                in_r = [c for c in chiral_set if c in rs]
                for c1 in in_r:
                    for c2 in in_r:
                        if c1 != c2:
                            ch_adj[c1].add(c2)
            start_c = next(iter(chiral_set))
            vis_c = {start_c}
            dq_c = deque([start_c])
            while dq_c:
                cur_c = dq_c.popleft()
                for nb_c in ch_adj[cur_c]:
                    if nb_c not in vis_c:
                        vis_c.add(nb_c)
                        dq_c.append(nb_c)
            if len(vis_c) < len(chiral_set):
                disconnected_stereo = True

    long_noesy: list[str] = []
    if coords_json and coords_json.is_file():
        try:
            for rn in json.loads(coords_json.read_text(encoding="utf-8")).get("resolved_noesy", []):
                if rn.get("dist_angstrom") and float(rn["dist_angstrom"]) > 4.0:
                    long_noesy.append(f"{rn['h1']}↔{rn['h2']}({float(rn['dist_angstrom']):.1f}Å)")
        except Exception:
            pass

    risk_notes: list[str] = []
    if is_macro and n_chiral >= 2:
        risk_notes.append(f"{max_ring} 元柔性大环")
    if acyclic_chiral and n_chiral >= 2:
        risk_notes.append(f"链状柔性手性中心 C-{','.join(acyclic_chiral[:5])}")
    if uncovered_chiral:
        risk_notes.append(f"无 NOESY 覆盖的手性中心 C-{','.join(uncovered_chiral[:5])}")
    if disconnected_stereo:
        risk_notes.append("多个独立环系手性域缺乏跨结构域 NOESY 桥连")
    if long_noesy:
        risk_notes.append(f"3D NOESY >4.0 Å 告警({', '.join(long_noesy[:3])})")

    chrom_warn = ""
    if not has_chromophore and n_chiral >= 1:
        alt_s = "Mosher 酯（检测到仲醇 OH）/ VCD / 培养单晶" if has_sec_oh else "VCD / 衍生化发色团 / 培养单晶"
        chrom_warn = f"注意：未检测到明显 >210 nm 发色团，常规 TD-DFT ECD 信号可能极弱，定绝对构型建议优先考虑 {alt_s}。"

    ecd_prompt = f'算 {cid_s} 的 ECD，spec 用 "{spec_path_eff}"，溶剂 methanol（若有实测 .dsx/.csv 一并附上路径）'
    dp4_prompt = f'算 {cid_s} 的 DP4+，spec 用 "{spec_path_eff}"，溶剂 {solv_s}'

    if has_ecd_done:
        return {
            "route": "qc_complete",
            "headline": "NMR + 量子化学（ECD/DP4+）全流程已闭环整合（已用 DFT 最低能构象绘制 3D NOESY 并合订连续编号 SI），肉眼复核 Fig1_Combined.png 与 Word 即可投稿。",
            "chromophore_note": "",
            "risk_notes": risk_notes,
            "options": [],
        }
    if has_dp4_done:
        opts = [("超算 ECD（定绝对构型）", ecd_prompt)] if has_chromophore else [("如仍需尝试超算 ECD", ecd_prompt)]
        return {
            "route": "dp4_done_need_ecd",
            "headline": "DP4+ 相对构型与 DFT 构象已整合进终版 NMR 发文包；如需确证绝对构型，可按下方建议决定是否补算 ECD。",
            "chromophore_note": chrom_warn,
            "risk_notes": [],
            "options": opts,
        }
    if has_cif:
        return {
            "route": "xray_available",
            "headline": "检测到单晶 X-ray (.cif / 晶体数据)：相对构型已由单晶锁定，无需 DP4+；若为 Cu Kα 且 Flack 达标则亦无需算 ECD（仅 Mo Kα 或轻原子 Flack 不稳时按需补 ECD）。",
            "chromophore_note": chrom_warn,
            "risk_notes": [],
            "options": [("仅当单晶 Flack 不稳时按需补算 ECD", ecd_prompt)],
        }
    if n_chiral == 0:
        return {
            "route": "achiral",
            "headline": "检测到 0 个常规手性中心：无需跑 DP4+ 或常规 ECD（若存在轴手性/阻转异构可单独算 ECD），核对图谱与 Word 黄色高亮项即可投稿。",
            "chromophore_note": "",
            "risk_notes": [],
            "options": [],
        }
    if n_chiral >= 2 and n_unassigned >= 1:
        return {
            "route": "dp4_required",
            "headline": f"检测到 {n_unassigned}/{n_chiral} 个未定死手性中心（存在非对映异构体）：建议先上超算跑 DP4+ 定相对构型（若后续需定绝对构型再补 ECD）。",
            "chromophore_note": chrom_warn,
            "risk_notes": risk_notes,
            "options": [("先跑超算 DP4+（定相对构型）", dp4_prompt)],
        }
    if n_chiral == 1 or not risk_notes:
        why = "仅 1 个手性中心（无非对映异构体）" if n_chiral == 1 else f"刚性骨架（max_ring={max_ring}）且全部 {n_chiral} 个手性中心已由 NOESY/结构锁定、无 >4 Å 冲突"
        if has_chromophore:
            return {
                "route": "rigid_direct_ecd",
                "headline": f"立体诊断：{why}，且含显色发色团（{'/'.join(chrom_tags)}）→ 建议【跳过 DP4+，直接算 TD-DFT ECD 定绝对构型】！",
                "chromophore_note": "",
                "risk_notes": [],
                "options": [("跳过 DP4+，直接上超算算 ECD", ecd_prompt)],
            }
        return {
            "route": "rigid_no_chromophore",
            "headline": f"立体诊断：{why} → 【无需跑 DP4+】。",
            "chromophore_note": chrom_warn,
            "risk_notes": [],
            "options": [("如已测得实测 ECD 需对照计算", ecd_prompt)],
        }

    # All stereocenters filled, but flexibility / coverage / >4 A NOESY risk exists -> transparent A/B choice!
    opts = [
        ("路径 A · 跳过 DP4+ 直通 ECD（若已由 NOESY/J 确信相对构型）", ecd_prompt),
        ("路径 B · 先跑 DP4+ 复核相对构型（需将存疑中心改未定或提供候选 .mol）", dp4_prompt),
    ]
    return {
        "route": "flexible_or_uncovered_choice",
        "headline": f"立体诊断：虽然 {n_chiral} 个手性中心均已画楔键，但检测到相对构型风险项【{'；'.join(risk_notes)}】→ 请按实验把握度 2 选 1：",
        "chromophore_note": chrom_warn,
        "risk_notes": risk_notes,
        "options": opts,
    }


def main():
    ap = argparse.ArgumentParser(description="NP NMR Suite CLI v1.3.0 (Bidirectional LSD-CEGAR + Joint MILP + Clean 3-Stage Gate + spec_v2 QC Integration)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_doc = sub.add_parser("doctor", help="Check Python, SciPy/HiGHS, RDKit, fonts, uv, and PyMOL environment health")
    p_doc.add_argument("--check-pymol", action="store_true", help="Actively test PyMOL wheel availability")
    p_doc.add_argument("--json", action="store_true", help="Output JSON report")

    p_ins = sub.add_parser("inspect-smiles", help="Extract mapped SMILES (:1..:N), CIP chirality, and heavy-atom topology table from --smiles, --cdxml, or --mol")
    p_ins.add_argument("--smiles", default=None, help="Isomeric SMILES string")
    p_ins.add_argument("--cdxml", default=None, help="ChemDraw .cdxml file to extract chiral SMILES and atom topology")
    p_ins.add_argument("--mol", default=None, help="MOL or SDF file to extract chiral SMILES and atom topology")
    p_ins.add_argument("--json", action="store_true", help="Output JSON instead of readable table")
    for name in ("draft-2d", "lock-numbering", "sync-labels", "validate", "build-excel", "build-fig1a", "render-3d", "build-combined", "build-word", "run-all"):
        p = sub.add_parser(name)
        p.add_argument("--spec", required=True, help="Path to single-source compound_spec.json")
        p.add_argument("--out-dir", required=True, help="Output directory")
        p.add_argument("--style", default="JACS风", help="Style preset: 'JACS风' (default: bold black COSY + preprint red HMBC) or 'JNP风'")
        p.add_argument("--overrides", default=None, help="Optional layout_overrides.json path")
        if name == "draft-2d":
            p.add_argument("--with-numbers", action="store_true", help="Optionally pre-annotate carbon numbers on 2D draft (default: clean unnumbered structure)")
            p.add_argument("--no-numbers", action="store_true", help="(Default) Emit clean unnumbered 2D structure")
            p.add_argument("--allow-invalid", action="store_true", help="Bypass strict validate gate before drawing 2D draft")
        if name in ("lock-numbering", "sync-labels", "build-excel", "build-fig1a", "render-3d", "build-combined", "build-word", "run-all"):
            p.add_argument("--user-cdxml", default=None, help="User-finalized ChemDraw .cdxml (locks 2D coords; 0 labels -> auto-number cleanly; manual labels -> strict 5-rule verification gate -> *_spec_v2.json)")
        if name in ("build-fig1a", "render-3d", "build-combined", "run-all"):
            p.add_argument("--lock-structure", action="store_true", help="Lock all 2D atom & explicit-H coordinates (0.000 pt drift)")
            p.add_argument("--allow-h-nudge", action="store_true", help="Allow micro-adjusting explicit stereo Hs for extra arrow clearance")
            p.add_argument("--preserve-user-style", action="store_true", help="In-place XML overlay preserving user's native ChemDraw fonts & line widths (default: apply JACS/JNP style)")
            p.add_argument("--hmbc-mode", choices=("auto_aesthetic", "auto_compact", "fixed_manual"), default=None,
                           help="HMBC selection mode: 'auto_aesthetic' (default Sol 2), 'auto_compact' (Sol 1), or 'fixed_manual'")
            p.add_argument("--cegar", choices=("auto", "on", "off"), default="auto",
                           help="Bidirectional LSD-CEGAR global CASE certification: 'auto' (default: enabled if LSD 3.5.3 found, else Local MILP), 'on', or 'off'")
            p.add_argument("--no-cegar", action="store_true", help="Shortcut for --cegar off (skip LSD global certification for faster preview)")
            p.add_argument("--legacy-fig1a", action="store_true", help="Use legacy heuristic Fig 1A router instead of Joint MILP")
        if name in ("render-3d", "run-all"):
            p.add_argument("--no-pymol", action="store_true", help="Force pure-Python 3D fallback renderer")
            p.add_argument("--fast-3d", action="store_true", help="Low-spec PC fast preview mode (12 conformers + 300 dpi 3D; HMBC MILP stays 100% lossless exact)")
        if name in ("build-word", "run-all"):
            p.add_argument("--track-blue", action="store_true", help="Color drafted/revised text in #0000FF blue")
            p.add_argument("--table-layout", choices=("auto", "double", "single"), default="auto",
                           help="Word Table 1 layout: 'auto' (7-col side-by-side if >16 rows, else 3-col), 'double', or 'single'")
            p.add_argument("--word-out", default=None, help="Optional custom output path for .docx (e.g. versioned _v2.docx)")
        if name == "run-all":
            p.add_argument("--no-nmr-export", action="store_true", help="Skip auto-exporting SI 1D+2D .mnova / .txt / PNG bundle into <out-dir>/NMR/")
            p.add_argument("--nmr-dpi", type=int, default=300, help="PNG DPI for auto-exported SI 1D+2D spectra in NMR/ (default: 300)")

    p_ser = sub.add_parser("build-series-tables", help="Build JNP multi-compound / known-compound 13C & 1H comparison tables (Word + Excel)")
    p_ser.add_argument("--series-spec", default=None, help="Lightweight series_spec.json path")
    p_ser.add_argument("--specs", nargs="+", default=None, help="Two or more single-compound *_spec.json paths")
    p_ser.add_argument("--out-dir", required=True, help="Output directory")
    p_ser.add_argument("--which", choices=("both", "13c", "1h"), default="both")
    p_ser.add_argument("--table-num-1h", type=int, default=1)
    p_ser.add_argument("--table-num-13c", type=int, default=2)
    p_ser.add_argument("--series-id", default=None, help="Optional output file prefix")
    p_ser.add_argument("--track-blue", action="store_true", help="Color drafted/revised table values in #0000FF blue")
    p_ser.add_argument("--word-out", default=None, help="Optional custom output path for .docx")
    p_ser.add_argument("--excel-out", default=None, help="Optional custom output path for .xlsx")

    p_str = sub.add_parser("build-structure", help="Build clean ACS Document 1996 plain 2D structure (.cdxml + .png) fallback without ChemDraw")
    p_str.add_argument("--smiles", default=None, help="Isomeric SMILES string")
    p_str.add_argument("--compound-id", default="1", help="Bold label below structure")
    p_str.add_argument("--spec", default=None, help="Optional compound_spec.json providing smiles and compound_id")
    p_str.add_argument("--out-dir", required=True, help="Output directory")

    args = ap.parse_args()
    if args.cmd == "doctor":
        cmd_doctor(check_pymol=args.check_pymol, as_json=args.json)
        return
    if args.cmd == "inspect-smiles":
        cmd_inspect_smiles(smiles=args.smiles, cdxml=args.cdxml, mol_path=args.mol, as_json=args.json)
        return
    out_dir = Path(args.out_dir).resolve()

    if args.cmd == "build-structure":
        sp_d = json.loads(Path(args.spec).read_text(encoding="utf-8")) if args.spec else None
        smi = args.smiles or (sp_d.get("smiles") if sp_d else None)
        cid = args.compound_id if args.smiles else (sp_d.get("compound_id", args.compound_id) if sp_d else args.compound_id)
        if not smi:
            raise SystemExit("ERROR: Provide --smiles or --spec containing 'smiles'.")
        cmd_build_structure(smi, str(cid), out_dir, spec=sp_d)
        return

    if args.cmd == "build-series-tables":
        if not args.series_spec and not args.specs:
            raise SystemExit("ERROR: Provide --series-spec JSON or --specs spec1.json spec2.json ...")
        ser_data = json.loads(Path(args.series_spec).read_text(encoding="utf-8")) if args.series_spec else None
        singles = [json.loads(Path(sp).read_text(encoding="utf-8")) for sp in (args.specs or [])] if args.specs else None
        cmd_build_series_tables(
            ser_data, singles, out_dir,
            which=args.which, table_num_1h=args.table_num_1h, table_num_13c=args.table_num_13c,
            series_id_override=args.series_id, track_blue=args.track_blue,
            word_out=args.word_out, excel_out=args.excel_out,
        )
        return

    spec = json.loads(Path(args.spec).read_text(encoding="utf-8-sig"))
    style_name, preset = load_preset(args.style)
    overrides = load_overrides(args.overrides)

    # Apply Stage-2 User-Finalized CDXML Numbering Gate (locks 2D coords; 0 labels -> auto-number; manual labels -> strict 5-rule gate!)
    user_cdx = getattr(args, "user_cdxml", None)
    spec_path_eff = Path(args.spec).resolve()
    num_cdx_preview: Path | None = None
    num_png_preview: Path | None = None
    if user_cdx:
        user_cdx_p = Path(user_cdx).resolve()
        want_preview = args.cmd in ("lock-numbering", "sync-labels")
        spec, synced_p, num_cdx_preview, num_png_preview = sync_spec_labels_from_cdxml(
            spec, spec_path_eff, user_cdx_p, out_dir=out_dir,
            strict_gate=True, emit_numbered_preview=want_preview,
        )
        if synced_p is not None:
            spec_path_eff = synced_p
        spec["structure_2d_cdxml"] = str(user_cdx_p)
        spec["lock_2d_cdxml"] = True
    lock_arg = True if (getattr(args, "lock_structure", False) or bool(user_cdx)) else None
    pres_arg = True if getattr(args, "preserve_user_style", False) else None
    hmbc_mode_arg = getattr(args, "hmbc_mode", None)
    cegar_arg = "off" if getattr(args, "no_cegar", False) else getattr(args, "cegar", "auto")
    allow_h_arg = bool(getattr(args, "allow_h_nudge", False))
    legacy_arg = bool(getattr(args, "legacy_fig1a", False))

    if args.cmd == "draft-2d":
        cmd_validate(spec, out_dir, strict_exit=not getattr(args, "allow_invalid", False))
        want_nums = bool(getattr(args, "with_numbers", False)) and not bool(getattr(args, "no_numbers", False))
        cdx_p, png_p = cmd_draft_2d(spec, out_dir, with_numbers=want_nums)
        cid_s = str(spec.get("compound_id", "compound"))
        print("\n" + "=" * 68)
        print(f"[NEXT-STEP HANDOFF] {cid_s} 无编号 2D 结构已就绪（请先定画法，再锁定碳号）")
        print("-" * 68)
        print(f"  * 无编号 2D 结构（可随意 Clean Up / 重画 / 替换为自己母版）：{cdx_p}")
        print(f"  * 结构预览图：{png_p}")
        print(f"  * 原始真源 JSON：{spec_path_eff}")
        print("  -> 下一步（2 选 1，画布里只保留 1 个目标分子即可，普通/省额度模型就能接力）：")
        print("     [方案 A · 推荐省心] 调完画法（或直接不改）不打任何碳号 → 让脚本基于你的画法自动贴齐准确碳号并锁定：")
        print(f'       给这个 ChemDraw "{cdx_p}" 结合 "{spec_path_eff}" 自动编号并确认')
        print("     [方案 B · 手动自编] 调完画法后，在 ChemDraw 中用文本框给全部碳原子打齐编号（支持 1 / 1' / C-1）→ 过严格验号门禁生成新版 JSON：")
        print(f'       校验我手动编号的 ChemDraw "{cdx_p}" 并同步 "{spec_path_eff}"')
        print("     [快捷直通] 若不需改编号，也可直接用定稿 ChemDraw 一步出发文全套（自动过门禁）：")
        print(f'       用这个 ChemDraw "{cdx_p}" 结合 "{spec_path_eff}" 整理发文级别数据')
        print("=" * 68)
    elif args.cmd in ("lock-numbering", "sync-labels"):
        cid_s = str(spec.get("compound_id", "compound"))
        if not user_cdx:
            # Auto-generate unnumbered draft first if user passed no --user-cdxml, then auto-number it cleanly!
            auto_cdx, _ = cmd_draft_2d(spec, out_dir, with_numbers=False)
            spec, synced_p, num_cdx_preview, num_png_preview = sync_spec_labels_from_cdxml(
                spec, spec_path_eff, auto_cdx, out_dir=out_dir,
                strict_gate=True, emit_numbered_preview=True,
            )
            if synced_p is not None:
                spec_path_eff = synced_p
            user_cdx_eff = auto_cdx
        else:
            user_cdx_eff = Path(user_cdx).resolve()
        cmd_validate(spec, out_dir, strict_exit=True)
        print("\n" + "=" * 68)
        print(f"[NEXT-STEP HANDOFF] {cid_s} 画法与碳编号已通过门禁锁定（可直接发文 / 超算）")
        print("-" * 68)
        print(f"  * 锁定画法 ChemDraw：{user_cdx_eff}")
        if num_cdx_preview:
            print(f"  * 带编号核对稿（仅想微调个别碳号可双击改数字后再验）：{num_cdx_preview}")
        if num_png_preview:
            print(f"  * 带编号预览图：{num_png_preview}")
        print(f"  * 锁定真源 JSON：{spec_path_eff}")
        print("  -> 可直接复制提示词（进入发文级全套整理）：")
        print(f'     用这个 ChemDraw "{user_cdx_eff}" 结合 "{spec_path_eff}" 整理发文级别数据')
        qc_adv_lock = _recommend_qc_pathway(spec, spec_path_eff, coords_json=None)
        print(f"  * 预判计算路线（{qc_adv_lock['route']}）：{qc_adv_lock['headline']}")
        if qc_adv_lock.get("chromophore_note"):
            print(f"    {qc_adv_lock['chromophore_note']}")
        print("=" * 68)
    elif args.cmd == "validate":
        cmd_validate(spec, out_dir, strict_exit=True)
    elif args.cmd == "build-excel":
        cmd_build_excel(spec, out_dir, style_name, preset)
    elif args.cmd == "build-fig1a":
        cmd_build_fig1a(
            spec, out_dir, style_name, preset, overrides,
            hmbc_mode=hmbc_mode_arg, lock_structure=lock_arg,
            preserve_user_style=pres_arg, allow_h_nudge=allow_h_arg, legacy_fig1a=legacy_arg,
            cegar=cegar_arg,
        )
    elif args.cmd == "render-3d":
        cmd_render_3d(spec, out_dir, style_name, preset, overrides, no_pymol=args.no_pymol, fast_3d=args.fast_3d)
    elif args.cmd == "build-combined":
        cmd_build_combined(spec, out_dir, style_name, preset, overrides)
    elif args.cmd == "build-word":
        cmd_build_word(spec, out_dir, style_name, preset, track_blue=args.track_blue,
                       table_layout=args.table_layout, word_out=args.word_out)
    elif args.cmd == "run-all":
        cmd_validate(spec, out_dir, strict_exit=True)
        # Always deliver standalone full-stereo plain structure (.cdxml + .png) alongside COSY/HMBC elucidation figure
        cmd_export_plain_structure(spec, out_dir)
        # Run Fig 1A before Excel/Word so MILP/CEGAR-selected key HMBCs sync automatically into Excel 2D Audit & Word prose!
        cmd_build_fig1a(
            spec, out_dir, style_name, preset, overrides,
            hmbc_mode=hmbc_mode_arg, lock_structure=lock_arg,
            preserve_user_style=pres_arg, allow_h_nudge=allow_h_arg, legacy_fig1a=legacy_arg,
            cegar=cegar_arg,
        )
        cmd_build_excel(spec, out_dir, style_name, preset)
        cmd_render_3d(spec, out_dir, style_name, preset, overrides, no_pymol=args.no_pymol, fast_3d=args.fast_3d)
        cmd_build_combined(spec, out_dir, style_name, preset, overrides)
        cmd_build_word(spec, out_dir, style_name, preset, track_blue=args.track_blue,
                       table_layout=args.table_layout, word_out=args.word_out)
        if not getattr(args, "no_nmr_export", False):
            cmd_export_nmr_bundle(spec, spec_path_eff, out_dir, dpi=getattr(args, "nmr_dpi", 300))
        cid_s = str(spec.get("compound_id", "compound"))
        coords_j = bdir(out_dir) / f"{safe_id(cid_s)}_pymol_coords.json"
        qc_adv = _recommend_qc_pathway(spec, spec_path_eff, coords_json=coords_j)
        print("\n" + "=" * 68)
        print(f"[NEXT-STEP HANDOFF] {cid_s} NMR 发文级全套已生成")
        print("-" * 68)
        print(f"  * 输出目录：{out_dir}")
        print(f"  * 真源 JSON（已同步碳号）：{spec_path_eff}")
        print(f"  * 立体与计算路径诊断（{qc_adv['route']}）：")
        print(f"     {qc_adv['headline']}")
        if qc_adv.get("chromophore_note"):
            print(f"     {qc_adv['chromophore_note']}")
        if qc_adv["options"]:
            print("  -> 可直接复制提示词（低级/普通模型即可继续）：")
            for opt_lbl, opt_cmd in qc_adv["options"]:
                print(f"     [{opt_lbl}]")
                print(f"       {opt_cmd}")
        print("=" * 68)


if __name__ == "__main__":
    main()
