"""Molecule, 2D CDXML geometry, and full HMBC/COSY loader for HMBC algorithm sandbox.

Strictly operates on local sandbox copies; never modifies external skills or source projects.
"""
from __future__ import annotations

import json
import os
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import networkx as nx
import numpy as np
from rdkit import Chem


def norm_label(s: str) -> str:
    """Normalize prime characters and strip whitespace."""
    return s.strip().replace("′", "'").replace("’", "'").replace("`", "'")


class StructureMismatchError(ValueError):
    """Structured Structure-Diff error when user-edited CDXML no longer matches spec['smiles']."""
    def __init__(self, message: str, diff_report: dict):
        super().__init__(message)
        self.diff_report = diff_report


@dataclass
class MoleculeData:
    compound_id: str
    formula: str
    spec_path: Path
    cdxml_path: Path
    spec: dict
    mol: Chem.Mol
    graph: nx.Graph  # Heavy-atom molecular graph keyed by normalized labels
    pts: Dict[str, np.ndarray]  # 2D coordinates in pt (incl. explicit H like 'H-7'), ACS 14.4 pt scaled
    bonds: List[Tuple[str, str, str, str]]  # (a, b, order_str, display_str)
    elems: Dict[str, int]  # atomic number for each node in pts
    nhyds: Dict[str, int]  # implicit/total H count for heteroatoms
    cosy_bonds: Set[frozenset]  # COSY-confirmed bonds (as frozenset({u, v}))
    raw_hmbc: List[Tuple[str, str]]  # Deduplicated observed (src_label, dst_label) from rows[*].hmbc_all
    raw_hmbc_meta: Dict[Tuple[str, str], dict]  # Metadata: dist, paths, is_active_h, is_methyl, etc.
    baseline_hmbc: List[Tuple[str, str]]  # Original spec['fig1a_hmbc']
    active_h_labels: Set[str]  # Heteroatoms carrying observed active H (e.g. '17-OH', 'NH')
    ring_labels: Dict[str, List[str]] = field(default_factory=dict)
    explicit_h_map: Dict[str, str] = field(default_factory=dict)  # 'H-7' -> '7'
    unparsed_tokens: List[Tuple[str, str]] = field(default_factory=list)
    superatom_boxes: Dict[str, dict] = field(default_factory=dict)  # label -> {'text', 'xy', 'hw', 'hh'}
    match_audit: dict = field(default_factory=dict)  # Chirality + user-anchor isomorphism audit
    cdx_transform: dict = field(default_factory=dict)  # Exact affine map back to user native CDXML coords
    must_include_hmbc: List[Tuple[str, str]] = field(default_factory=list)
    must_exclude_hmbc: List[Tuple[str, str]] = field(default_factory=list)
    lock_2d_cdxml: bool = False
    preserve_user_style: bool = False
    hmbc_selection_mode: str = "auto_aesthetic"


def build_labeled_mol(spec: dict) -> Tuple[Chem.Mol, Dict[str, int]]:
    mol = Chem.MolFromSmiles(spec["smiles"])
    if mol is None:
        raise ValueError(f"Invalid SMILES in {spec.get('compound_id')}")
    amap = {int(k): norm_label(v) for k, v in spec["atom_map_to_label"].items()}
    lbl_to_idx: Dict[str, int] = {}
    for at in mol.GetAtoms():
        am = at.GetAtomMapNum()
        lbl = amap.get(am, f"X{at.GetIdx()}")
        at.SetProp("jnp", lbl)
        at.SetAtomMapNum(0)
        lbl_to_idx[lbl] = at.GetIdx()
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol, lbl_to_idx


def _extract_t_text(t_el: Optional[ET.Element]) -> str:
    if t_el is None:
        return ""
    return "".join((s.text or "") for s in t_el.findall("s")).strip()


def _build_structure_diff(m_cdx: Chem.Mol, mol_ref: Chem.Mol, cdxml_path: Path) -> dict:
    from collections import Counter
    from rdkit.Chem import rdMolDescriptors
    c_cdx = Counter(a.GetSymbol() for a in m_cdx.GetAtoms() if a.GetAtomicNum() != 1)
    c_ref = Counter(a.GetSymbol() for a in mol_ref.GetAtoms() if a.GetAtomicNum() != 1)
    el_diff = {
        el: {"user_cdxml": c_cdx.get(el, 0), "spec_smiles": c_ref.get(el, 0)}
        for el in sorted(set(c_cdx) | set(c_ref))
        if c_cdx.get(el, 0) != c_ref.get(el, 0)
    }
    try:
        f_cdx = rdMolDescriptors.CalcMolFormula(m_cdx)
    except Exception:
        f_cdx = "?"
    try:
        f_ref = rdMolDescriptors.CalcMolFormula(mol_ref)
    except Exception:
        f_ref = "?"
    return {
        "cdxml_path": str(cdxml_path),
        "user_heavy_atoms": sum(c_cdx.values()),
        "spec_heavy_atoms": sum(c_ref.values()),
        "user_bonds": m_cdx.GetNumBonds(),
        "spec_bonds": mol_ref.GetNumBonds(),
        "user_rings": m_cdx.GetRingInfo().NumRings(),
        "spec_rings": mol_ref.GetRingInfo().NumRings(),
        "user_formula_est": f_cdx,
        "spec_formula": f_ref,
        "element_count_diff": el_diff,
        "hint": "User CDXML connectivity differs from spec['smiles']. Sync SMILES/spec.json upstream before Stage-3 layout.",
    }


def load_cdxml_2d(
    mol: Chem.Mol,
    cdxml_path: Path,
    bond_len: float = 14.4,
    frag_id: Optional[str] = None,
    lock_native_scale: bool = False,
) -> Tuple[
    Dict[str, np.ndarray],
    List[Tuple[str, str, str, str]],
    Dict[str, int],
    Dict[str, int],
    Dict[str, str],
    Dict[str, dict],
    dict,
    dict,
]:
    """Extract 2D coordinates & bonds from CDXML with:
    - ChemDraw Superatom / Abbreviated Group (NodeType='Fragment') expansion + obstacle box capture
    - Chirality-aware (Wedge/Hash 2D CIP) + user-drawn carbon-number anchor isomorphism matching
    - Structured Structure-Diff error if user altered chemical connectivity
    - Exact affine transform record for zero-drift in-place CDXML overlay export!
    """
    root = ET.parse(cdxml_path).getroot()
    page = root.find("page")
    frags = page.findall("fragment")
    src_frag = next((f for f in frags if frag_id and f.attrib.get("id") == frag_id), frags[0])

    rw = Chem.RWMol()
    id_to_idx: Dict[str, int] = {}
    node_info: Dict[str, dict] = {}
    superatom_ext_map: Dict[str, str] = {}  # parent superatom nid -> internal attach nid
    superatom_meta: Dict[str, dict] = {}     # attach nid -> {'text', 'xy', 'member_nids'}
    bond_records_raw: List[Tuple[str, str, str, str]] = []

    for n in src_frag.findall("n"):
        nid = n.attrib["id"]
        ntype = n.attrib.get("NodeType", "")
        el = int(n.attrib.get("Element", "6"))
        x, y = map(float, n.attrib["p"].split())
        xy_arr = np.array([x, y], float)

        # ChemDraw Abbreviated Group / Superatom (e.g. OMe, Me, AcO, OTBS, CO2Me)
        sub_frag = n.find("fragment")
        if ntype == "Fragment" and sub_frag is not None:
            disp_txt = _extract_t_text(n.find("t")) or "Grp"
            sub_nodes = sub_frag.findall("n")
            ext_pts = {sn.attrib["id"] for sn in sub_nodes if sn.attrib.get("NodeType") == "ExternalConnectionPoint"}
            sub_heavy_ids: List[str] = []
            for sn in sub_nodes:
                snid = f"{nid}__sub_{sn.attrib['id']}"
                if sn.attrib["id"] in ext_pts:
                    continue
                sel = int(sn.attrib.get("Element", "6"))
                sxy = np.array(list(map(float, sn.attrib.get("p", f"{x} {y}").split())), float)
                node_info[snid] = {"el": sel, "xy": xy_arr.copy(), "orig_xy": sxy, "is_superatom_member": True, "super_parent": nid}
                if sel != 1:
                    sat = Chem.Atom(sel)
                    schg = int(sn.attrib.get("Charge", "0") or 0)
                    if schg != 0:
                        sat.SetFormalCharge(schg)
                    id_to_idx[snid] = rw.AddAtom(sat)
                    sub_heavy_ids.append(snid)
            attach_snid: Optional[str] = None
            for sb in sub_frag.findall("b"):
                b1, b2 = sb.attrib["B"], sb.attrib["E"]
                if b1 in ext_pts and b2 not in ext_pts:
                    attach_snid = f"{nid}__sub_{b2}"
                    continue
                if b2 in ext_pts and b1 not in ext_pts:
                    attach_snid = f"{nid}__sub_{b1}"
                    continue
                sb1, sb2 = f"{nid}__sub_{b1}", f"{nid}__sub_{b2}"
                if sb1 in id_to_idx and sb2 in id_to_idx:
                    bt = {"1": Chem.BondType.SINGLE, "2": Chem.BondType.DOUBLE, "3": Chem.BondType.TRIPLE}.get(sb.attrib.get("Order", "1"), Chem.BondType.SINGLE)
                    rw.AddBond(id_to_idx[sb1], id_to_idx[sb2], bt)
                    bond_records_raw.append((sb1, sb2, sb.attrib.get("Order", "1"), ""))
            if attach_snid is None and sub_heavy_ids:
                attach_snid = sub_heavy_ids[0]
            if attach_snid is not None:
                superatom_ext_map[nid] = attach_snid
                superatom_meta[attach_snid] = {
                    "text": disp_txt,
                    "xy": xy_arr.copy(),
                    "member_nids": sub_heavy_ids,
                    "parent_nid": nid,
                }
            continue

        chg = int(n.attrib.get("Charge", "0") or 0)
        node_info[nid] = {"el": el, "xy": xy_arr, "charge": chg, "is_superatom_member": False}
        if el != 1:
            at_obj = Chem.Atom(el)
            if chg != 0:
                at_obj.SetFormalCharge(chg)
            id_to_idx[nid] = rw.AddAtom(at_obj)

    # Add bonds (rerouting external bonds that connect to a superatom to its attachment atom)
    wedge_bonds_for_stereo: List[Tuple[int, int, str]] = []
    for b in src_frag.findall("b"):
        b1_raw, b2_raw = b.attrib["B"], b.attrib["E"]
        b1 = superatom_ext_map.get(b1_raw, b1_raw)
        b2 = superatom_ext_map.get(b2_raw, b2_raw)
        ord_s = b.attrib.get("Order", "1")
        disp_s = b.attrib.get("Display", "")
        bond_records_raw.append((b1, b2, ord_s, disp_s))
        if b1 in id_to_idx and b2 in id_to_idx:
            bt = {
                "1": Chem.BondType.SINGLE,
                "2": Chem.BondType.DOUBLE,
                "3": Chem.BondType.TRIPLE,
            }.get(ord_s, Chem.BondType.SINGLE)
            rw.AddBond(id_to_idx[b1], id_to_idx[b2], bt)
            if disp_s in ("WedgeBegin", "WedgedHashBegin"):
                wedge_bonds_for_stereo.append((id_to_idx[b1], id_to_idx[b2], disp_s))
            elif disp_s == "WedgeEnd":
                wedge_bonds_for_stereo.append((id_to_idx[b2], id_to_idx[b1], "WedgeBegin"))
            elif disp_s == "WedgedHashEnd":
                wedge_bonds_for_stereo.append((id_to_idx[b2], id_to_idx[b1], "WedgedHashBegin"))

    m_cdx = rw.GetMol()
    try:
        Chem.SanitizeMol(m_cdx)
    except Exception as ex:
        raise StructureMismatchError(
            f"User CDXML chemical valence/sanitization failed in {cdxml_path}: {ex}",
            {"cdxml_path": str(cdxml_path), "sanitize_error": str(ex)},
        ) from ex

    # Attach 2D conformer (Y-flipped to Cartesian right-handed frame) & Wedge/Dash directions for CIP chirality matching!
    conf = Chem.Conformer(m_cdx.GetNumAtoms())
    for nid, aidx in id_to_idx.items():
        px, py = node_info[nid]["xy"]
        conf.SetAtomPosition(aidx, (float(px), float(-py), 0.0))
    m_cdx.AddConformer(conf, assignId=True)
    for bi, ei, ds in wedge_bonds_for_stereo:
        b_obj = m_cdx.GetBondBetweenAtoms(bi, ei)
        if b_obj is not None:
            # Ensure BondDir matches RDKit's begin->end orientation
            if b_obj.GetBeginAtomIdx() == bi:
                b_obj.SetBondDir(Chem.BondDir.BEGINWEDGE if ds == "WedgeBegin" else Chem.BondDir.BEGINDASH)
    try:
        Chem.AssignChiralTypesFromBondDirs(m_cdx, confId=0)
        Chem.AssignStereochemistry(m_cdx, cleanIt=True, force=True)
    except Exception:
        pass

    # Parse any optional page-level user carbon number <t> anchors (within 10 pt of a heavy atom)
    idx_to_id = {v: k for k, v in id_to_idx.items()}
    anchor_by_cdx_idx: Dict[int, Set[str]] = {}
    heavy_xy_list = [(aidx, node_info[idx_to_id[aidx]]["xy"]) for aidx in idx_to_id]
    for t_el in page.findall("t"):
        txt = norm_label(_extract_t_text(t_el))
        if not txt or len(txt) > 9 or not re.match(r"^\d+[']?(?:-OCH3|-OH)?$", txt):
            continue
        if "p" not in t_el.attrib:
            continue
        tx, ty = map(float, t_el.attrib["p"].split())
        # Shift baseline slightly upward to text center
        t_xy = np.array([tx, ty - 2.0], float)
        best_aidx, best_d = None, 1e9
        for aidx, axy in heavy_xy_list:
            d = float(np.hypot(axy[0] - t_xy[0], axy[1] - t_xy[1]))
            if d < best_d:
                best_d, best_aidx = d, aidx
        if best_aidx is not None and best_d <= 11.0:
            anchor_by_cdx_idx.setdefault(best_aidx, set()).add(txt)

    # Enumerate matches (up to 512) and rank by Chirality CIP Agreement + User Anchor Agreement!
    matches = m_cdx.GetSubstructMatches(mol, uniquify=False, maxMatches=512)
    if not matches or m_cdx.GetNumAtoms() != mol.GetNumAtoms():
        diff = _build_structure_diff(m_cdx, mol, cdxml_path)
        raise StructureMismatchError(
            f"CDXML topology in {cdxml_path} does not match spec['smiles']: "
            f"user={diff['user_heavy_atoms']} heavy atoms/{diff['user_bonds']} bonds vs "
            f"spec={diff['spec_heavy_atoms']} heavy atoms/{diff['spec_bonds']} bonds (diff={diff['element_count_diff']})",
            diff,
        )

    ref_cip = {
        at.GetIdx(): at.GetProp("_CIPCode")
        for at in mol.GetAtoms()
        if at.HasProp("_CIPCode")
    }
    cdx_cip = {
        at.GetIdx(): at.GetProp("_CIPCode")
        for at in m_cdx.GetAtoms()
        if at.HasProp("_CIPCode")
    }
    scored_matches: List[Tuple[int, int, int, int, Tuple[int, ...]]] = []
    for m_idx, m_tup in enumerate(matches):
        chiral_ok = 0
        chiral_bad = 0
        for ref_i, cdx_i in enumerate(m_tup):
            if ref_i in ref_cip and cdx_i in cdx_cip:
                if ref_cip[ref_i] == cdx_cip[cdx_i]:
                    chiral_ok += 1
                else:
                    chiral_bad += 1
        anchor_hits = 0
        for ref_i, cdx_i in enumerate(m_tup):
            if cdx_i in anchor_by_cdx_idx:
                lbl = mol.GetAtomWithIdx(ref_i).GetProp("jnp")
                if lbl in anchor_by_cdx_idx[cdx_i]:
                    anchor_hits += 1
        score = 100 * (chiral_ok - chiral_bad) + 50 * anchor_hits
        scored_matches.append((score, chiral_ok, anchor_hits, -m_idx, m_tup))

    scored_matches.sort(reverse=True)
    best_score, best_chiral, best_anchors, _, match = scored_matches[0]
    n_tied_top = sum(1 for item in scored_matches if item[0] == best_score)
    match_audit = {
        "n_automorphisms": len(matches),
        "n_tied_top": n_tied_top,
        "chiral_agreed": best_chiral,
        "chiral_total_cdx": len(cdx_cip),
        "anchor_hits": best_anchors,
        "anchors_detected": sum(len(v) for v in anchor_by_cdx_idx.values()),
        "is_symmetric_ambiguous": (n_tied_top > 1 and best_anchors == 0),
        "superatoms_expanded": [m["text"] for m in superatom_meta.values()],
    }

    id_to_lbl = {idx_to_id[cdx_i]: mol.GetAtomWithIdx(ref_i).GetProp("jnp") for ref_i, cdx_i in enumerate(match)}
    lbl_to_orig_nid = {lbl: (superatom_meta[nid]["parent_nid"] if nid in superatom_meta else nid) for nid, lbl in id_to_lbl.items()}

    explicit_h_map: Dict[str, str] = {}
    for b1, b2, _, _ in bond_records_raw:
        if b1 in node_info and b2 in node_info:
            if node_info[b1]["el"] == 1 and b2 in id_to_lbl:
                hlbl = "H-" + id_to_lbl[b2]
                id_to_lbl[b1] = hlbl
                explicit_h_map[hlbl] = id_to_lbl[b2]
                lbl_to_orig_nid[hlbl] = b1
            if node_info[b2]["el"] == 1 and b1 in id_to_lbl:
                hlbl = "H-" + id_to_lbl[b1]
                id_to_lbl[b2] = hlbl
                explicit_h_map[hlbl] = id_to_lbl[b1]
                lbl_to_orig_nid[hlbl] = b2

    pts_raw = {id_to_lbl[nid]: node_info[nid]["xy"].copy() for nid in id_to_lbl}
    # Filter out collapsed internal superatom bonds (same visual xy) from visible drawn bonds
    bonds = [
        (id_to_lbl[b1], id_to_lbl[b2], ord_s, disp_s)
        for b1, b2, ord_s, disp_s in bond_records_raw
        if b1 in id_to_lbl and b2 in id_to_lbl
        and float(np.linalg.norm(pts_raw[id_to_lbl[b1]] - pts_raw[id_to_lbl[b2]])) > 1e-3
    ]
    elems = {id_to_lbl[nid]: node_info[nid]["el"] for nid in id_to_lbl}
    nhyds: Dict[str, int] = {}
    for at in mol.GetAtoms():
        if at.GetAtomicNum() != 6:
            nhyds[at.GetProp("jnp")] = at.GetTotalNumHs()

    # Scale median heavy bond length to exact ACS 14.4 pt (unless preserving native user bond scale)
    hlens = [
        float(np.linalg.norm(pts_raw[a] - pts_raw[b]))
        for a, b, _, _ in bonds
        if elems[a] != 1 and elems[b] != 1
    ]
    med_raw_len = float(np.median(hlens)) if hlens else bond_len
    sc = 1.0 if lock_native_scale else (bond_len / med_raw_len if med_raw_len > 1e-4 else 1.0)
    pts_scaled = {k: v * sc for k, v in pts_raw.items()}

    # Normalize origin with generous outer-perimeter margin (identical convention to ACS Fig1A)
    all_xy = np.array(list(pts_scaled.values()))
    mn = all_xy.min(axis=0)
    OX, OY = 46.0, 42.0
    offset_xy = np.array([OX, OY], dtype=float) - mn
    pts = {k: v + offset_xy for k, v in pts_scaled.items()}

    # Build transformed superatom text boxes for obstacle avoidance
    superatom_boxes: Dict[str, dict] = {}
    for att_nid, sm in superatom_meta.items():
        if att_nid in id_to_lbl:
            lbl = id_to_lbl[att_nid]
            txt = sm["text"]
            superatom_boxes[lbl] = {
                "text": txt,
                "xy": sm["xy"] * sc + offset_xy,
                "hw": max(3.8, len(txt) * 9.8 * 0.34),
                "hh": 9.8 * 0.45,
            }

    cdx_transform = {
        "scale": float(sc),
        "med_raw_bond_len": float(med_raw_len),
        "offset_xy": offset_xy.tolist(),
        "lbl_to_orig_nid": lbl_to_orig_nid,
        "frag_id": src_frag.attrib.get("id"),
    }
    return pts, bonds, elems, nhyds, explicit_h_map, superatom_boxes, match_audit, cdx_transform


def _resolve_pos_to_label(raw_pos: str, valid_labels: Set[str]) -> Optional[str]:
    """Map row pos string (e.g. '9a', '3'b', '17-OH', 'NH', '6-OCH3') to heavy atom label."""
    s = norm_label(raw_pos)
    if not s or s in ("-", "—", "none", "None"):
        return None
    if s in valid_labels:
        return s
    # Strip trailing stereotopic a/b suffix on CH2 rows like '9a', '9b', "3'a", "3'b"
    m = re.match(r"^(\d+'?)[abAB]$", s)
    if m and m.group(1) in valid_labels:
        return m.group(1)
    # Strip leading C- / H- / H2- / H3-
    s2 = re.sub(r"^(?:C|H\d?)-", "", s)
    if s2 in valid_labels:
        return s2
    m2 = re.match(r"^(\d+'?)[abAB]$", s2)
    if m2 and m2.group(1) in valid_labels:
        return m2.group(1)
    return None


def _parse_hmbc_targets(hmbc_str: str, valid_labels: Set[str]) -> Tuple[List[Tuple[str, dict]], List[str]]:
    """Parse 'C-1, C-5, C-17 (weak)' -> [(target_label, flags), ...]."""
    if not hmbc_str:
        return [], []
    s = norm_label(str(hmbc_str))
    if s in ("", "-", "—", "none", "None"):
        return [], []
    results: List[Tuple[str, dict]] = []
    unparsed: List[str] = []
    for tok in re.split(r"[,;]+", s):
        tok = tok.strip()
        if not tok or tok in ("-", "—"):
            continue
        is_weak = bool(re.search(r"weak|w\b|4j", tok, re.I))
        is_overlap = bool(re.search(r"ov|overlap", tok, re.I))
        core = re.sub(r"\([^)]*\)", "", tok).strip()
        lbl = _resolve_pos_to_label(core, valid_labels)
        if lbl is not None:
            results.append((lbl, {"weak": is_weak, "overlap": is_overlap, "raw_tok": tok}))
        else:
            unparsed.append(tok)
    return results, unparsed


def load_molecule(
    spec_path: Optional[Path],
    cdxml_path: Path,
    bond_len: float = 14.4,
    lock_structure: Optional[bool] = None,
    preserve_user_style: Optional[bool] = None,
    must_include: Optional[List[Tuple[str, str]]] = None,
    must_exclude: Optional[List[Tuple[str, str]]] = None,
    selection_mode: Optional[str] = None,
    spec_dict: Optional[dict] = None,
) -> MoleculeData:
    spec = spec_dict if spec_dict is not None else json.loads(Path(spec_path).read_text(encoding="utf-8"))
    if spec_path is None:
        spec_path = Path(cdxml_path).with_suffix(".json")
    mol, lbl_to_idx = build_labeled_mol(spec)
    eff_lock = bool(spec.get("lock_2d_cdxml", False)) if lock_structure is None else bool(lock_structure)
    eff_preserve = bool(spec.get("preserve_user_style", False)) if preserve_user_style is None else bool(preserve_user_style)
    eff_mode = str(selection_mode or spec.get("hmbc_selection_mode") or "auto_aesthetic")

    pts, bonds, elems, nhyds, explicit_h_map, superatom_boxes, match_audit, cdx_transform = load_cdxml_2d(
        mol, cdxml_path, bond_len=bond_len, frag_id=spec.get("structure_2d_frag_id"), lock_native_scale=False
    )

    # Heavy atom molecular graph
    G = nx.Graph()
    for at in mol.GetAtoms():
        lbl = at.GetProp("jnp")
        G.add_node(
            lbl,
            atomic_num=at.GetAtomicNum(),
            total_hs=at.GetTotalNumHs(),
            degree=at.GetDegree(),
            is_ring=at.IsInRing(),
            hybridization=str(at.GetHybridization()),
        )
    for b in mol.GetBonds():
        u = mol.GetAtomWithIdx(b.GetBeginAtomIdx()).GetProp("jnp")
        v = mol.GetAtomWithIdx(b.GetEndAtomIdx()).GetProp("jnp")
        G.add_edge(u, v, order=int(round(b.GetBondTypeAsDouble())))

    valid_labels = set(G.nodes())

    # COSY bonds (from spec['fig1a_cosy'], normalized)
    cosy_bonds: Set[frozenset] = set()
    for pair in spec.get("fig1a_cosy", []):
        u, v = norm_label(pair[0]), norm_label(pair[1])
        if G.has_edge(u, v):
            cosy_bonds.add(frozenset((u, v)))

    # Parse ALL observed HMBC from rows[*].hmbc_all (keep active H / heteroatom sources!)
    raw_hmbc_dict: Dict[Tuple[str, str], dict] = {}
    active_h_labels: Set[str] = set()
    unparsed: List[Tuple[str, str]] = []

    row_ctype: Dict[str, str] = {}
    row_dh: Dict[str, str] = {}
    for r in spec.get("rows", []):
        pos_raw = str(r.get("pos", ""))
        src = _resolve_pos_to_label(pos_raw, valid_labels)
        if src is None:
            continue
        ct = str(r.get("ctype") or "").strip()
        if ct and src not in row_ctype:
            row_ctype[src] = ct
        dh = str(r.get("dH") or "").strip()
        if dh and src not in row_dh:
            row_dh[src] = dh

        targets, bad = _parse_hmbc_targets(r.get("hmbc_all", ""), valid_labels)
        for btok in bad:
            unparsed.append((pos_raw, btok))
        if targets and G.nodes[src]["atomic_num"] != 6:
            active_h_labels.add(src)
        for dst, flags in targets:
            if src == dst:
                continue
            key = (src, dst)
            if key not in raw_hmbc_dict:
                raw_hmbc_dict[key] = dict(flags)
            else:
                # Keep stronger observation if seen in both CH2a and CH2b
                raw_hmbc_dict[key]["weak"] = raw_hmbc_dict[key]["weak"] and flags["weak"]
                raw_hmbc_dict[key]["overlap"] = raw_hmbc_dict[key]["overlap"] and flags["overlap"]

    # Also ensure every baseline fig1a_hmbc edge is present in raw pool (flagging if only in baseline)
    baseline_hmbc: List[Tuple[str, str]] = []
    for pair in spec.get("fig1a_hmbc", []):
        u, v = norm_label(pair[0]), norm_label(pair[1])
        baseline_hmbc.append((u, v))
        if (u, v) not in raw_hmbc_dict and u in valid_labels and v in valid_labels and u != v:
            raw_hmbc_dict[(u, v)] = {"weak": False, "overlap": False, "raw_tok": "from_baseline"}
            if G.nodes[u]["atomic_num"] != 6:
                active_h_labels.add(u)

    # Manual white/black-list controls (from kwargs or spec.json)
    raw_mi = must_include if must_include is not None else spec.get("hmbc_must_include", [])
    raw_me = must_exclude if must_exclude is not None else spec.get("hmbc_must_exclude", [])
    mi_edges = [(norm_label(p[0]), norm_label(p[1])) for p in raw_mi if len(p) == 2]
    me_edges = [(norm_label(p[0]), norm_label(p[1])) for p in raw_me if len(p) == 2]
    # Ensure any explicitly must-included edge exists in raw_hmbc_dict if both endpoints are valid
    for u, v in mi_edges:
        if (u, v) not in raw_hmbc_dict and u in valid_labels and v in valid_labels and u != v:
            raw_hmbc_dict[(u, v)] = {"weak": False, "overlap": False, "raw_tok": "must_include"}
            if G.nodes[u]["atomic_num"] != 6:
                active_h_labels.add(u)

    # Enrich each observed HMBC with graph distance, shortest paths, and chemical attributes
    raw_hmbc: List[Tuple[str, str]] = []
    raw_hmbc_meta: Dict[Tuple[str, str], dict] = {}
    for (u, v), flags in raw_hmbc_dict.items():
        if not nx.has_path(G, u, v):
            continue
        paths = list(nx.all_shortest_paths(G, u, v))
        d_heavy = len(paths[0]) - 1
        # Chemical J-order: H is attached to u -> 1 bond (H-u) + d_heavy heavy bonds = (d_heavy + 1)J
        # Note: standard HMBC is 2J (d_heavy=1) and 3J (d_heavy=2), weak 4J (d_heavy=3)!
        # WAIT: verify standard HMBC bond count carefully!
        # H-C_a-C_b => 2J_CH (d_heavy = 1); H-C_a-C_b-C_c => 3J_CH (d_heavy = 2); H-C_a-C_b-C_c-C_d => 4J_CH (d_heavy = 3)!
        j_order = d_heavy + 1
        is_active_h = (G.nodes[u]["atomic_num"] != 6)
        is_methyl_src = (
            G.nodes[u]["atomic_num"] == 6
            and G.nodes[u]["total_hs"] == 3
            and G.nodes[u]["degree"] == 1
        )
        is_methyl_dst = (
            G.nodes[v]["atomic_num"] == 6
            and G.nodes[v]["total_hs"] == 3
            and G.nodes[v]["degree"] == 1
        )
        is_to_methyl = is_methyl_dst and (not is_methyl_src)
        has_reverse_obs = ((v, u) in raw_hmbc_dict)
        is_ch2_src = (G.nodes[u]["atomic_num"] == 6 and G.nodes[u]["total_hs"] == 2)
        is_quaternary_dst = (G.nodes[v]["atomic_num"] == 6 and G.nodes[v]["total_hs"] == 0)
        is_cosy_redundant = (d_heavy == 1 and frozenset((u, v)) in cosy_bonds)
        # Intersection of edges across all shortest paths (guaranteed witnessed bonds)
        edge_sets = [{frozenset((p[i], p[i + 1])) for i in range(len(p) - 1)} for p in paths]
        common_edges = set.intersection(*edge_sets) if edge_sets else set()
        union_edges = set.union(*edge_sets) if edge_sets else set()

        # Check overlap flag from dH text too
        dh_s = row_dh.get(u, "").lower()
        dh_overlap = ("ov" in dh_s) or ("m," in dh_s)

        raw_hmbc.append((u, v))
        raw_hmbc_meta[(u, v)] = {
            "d_heavy": d_heavy,
            "j_order": j_order,
            "paths": paths,
            "n_shortest_paths": len(paths),
            "common_edges": common_edges,
            "union_edges": union_edges,
            "is_active_h": is_active_h,
            "is_methyl": is_methyl_src,
            "is_methyl_src": is_methyl_src,
            "is_methyl_dst": is_methyl_dst,
            "is_to_methyl": is_to_methyl,
            "has_reverse_obs": has_reverse_obs,
            "is_ch2_src": is_ch2_src,
            "is_quaternary_dst": is_quaternary_dst,
            "is_cosy_redundant": is_cosy_redundant,
            "weak": flags.get("weak", False) or (j_order >= 4),
            "overlap": flags.get("overlap", False) or dh_overlap,
            "chord_len_pt": float(np.linalg.norm(pts[v] - pts[u])),
        }

    ring_labels = {
        k: [norm_label(x) for x in v]
        for k, v in (spec.get("ring_labels") or {}).items()
    }

    return MoleculeData(
        compound_id=spec.get("compound_id", spec_path.stem),
        formula=spec.get("formula", ""),
        spec_path=spec_path,
        cdxml_path=cdxml_path,
        spec=spec,
        mol=mol,
        graph=G,
        pts=pts,
        bonds=bonds,
        elems=elems,
        nhyds=nhyds,
        cosy_bonds=cosy_bonds,
        raw_hmbc=raw_hmbc,
        raw_hmbc_meta=raw_hmbc_meta,
        baseline_hmbc=baseline_hmbc,
        active_h_labels=active_h_labels,
        ring_labels=ring_labels,
        explicit_h_map=explicit_h_map,
        unparsed_tokens=unparsed,
        superatom_boxes=superatom_boxes,
        match_audit=match_audit,
        cdx_transform=cdx_transform,
        must_include_hmbc=mi_edges,
        must_exclude_hmbc=me_edges,
        lock_2d_cdxml=eff_lock,
        preserve_user_style=eff_preserve,
        hmbc_selection_mode=eff_mode,
    )

