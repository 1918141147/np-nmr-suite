"""Joint MILP Core: Joint Selection + Routing + Labeling + Explicit-H MILP Solver
with Exact Lazy-Constraint Cutting Planes (SciPy HiGHS) and Stage-2 Continuous Polishing.

Produces Dual Pareto Solutions from the full raw HMBC pool:
  - Solution 1 (Compact / Minimal-Shortest): Strict structural pinning at minimum cardinality
    N = N_min, minimizing total arc length and conflicts.
  - Solution 2 (Aesthetic-First / Min-Crossing): Strict structural pinning with edge budget
    N <= N_min + delta_n (default +4), aggressively prioritizing 0 head clashes, 0 label hits,
    0 bond crossings, 0 shaft crossings, anti-hub load balancing, ring-interior cleanliness,
    and uniform outward curvature.
"""
from __future__ import annotations

import math
import os
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

# Respect local CPU concurrency cap <= 4
for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "2")

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, lil_matrix

from .geometry_primitives import (
    HEAD_COMFORT_PAD,
    HEAD_HARD_PAD,
    CurveCandidate,
    ExplicitHCandidate,
    LabelCandidate,
    SceneGeometry,
    aabb_from_pts,
    aabb_overlap,
    angle_diff_abs,
    arrowhead_triangle,
    bezier_metrics,
    build_scene_geometry,
    convex_poly_dist,
    curve_pair_interaction,
    eval_cubic_bezier,
    is_clean_monotone_arch,
    make_wedge_trapezoid,
    poly_seg_dist,
    rect_poly,
    sat_convex_intersect,
    score_label_static,
    seg_seg_dist,
    segments_intersect,
    stretch_penalty,
)
from .graph_pinning import PinningModel, audit_subset_pinning, build_pinning_model, solve_pure_pinning
from .mol_loader import MoleculeData, load_molecule


@dataclass
class DualModeConfig:
    mode_name: str  # 'sol1_compact' or 'sol2_aesthetic'
    strict_pinning: bool = True
    max_edges: Optional[int] = None  # Hard cap on sum(x_e)
    w_edge_count: float = 100.0
    w_chem_pref: float = 8.0
    w_static_mode: str = "compact"  # 'compact' or 'aesthetic'
    w_head_clash: float = 950.0
    w_shaft_cross: float = 140.0
    w_prox: float = 1.8
    w_label_static: float = 1.0
    w_label_curve_hit: float = 360.0
    w_label_head_hit: float = 520.0
    w_label_label_hit: float = 450.0
    w_exph_move: float = 3.0
    w_exph_curve_hit: float = 280.0
    w_exph_label_hit: float = 320.0
    w_hub_in2: float = 22.0
    w_hub_in3: float = 75.0
    w_hub_out2: float = 10.0
    w_hub_out3: float = 35.0
    max_lazy_iters: int = 26
    time_limit_per_iter: float = 8.0
    coarse_to_fine: bool = True  # v1.5.1 lossless coarse-to-fine exact lazy cuts (False = v1.5.0 fixed-tight baseline)
    fixed_edges: Optional[List[Tuple[str, str]]] = None  # v9 fixed_manual mode: route ONLY user's exact HMBC list!


@dataclass
class SolvedCurve:
    edge: Tuple[str, str]
    p0: np.ndarray
    p1: np.ndarray
    p2: np.ndarray
    p3: np.ndarray
    arr: np.ndarray
    head_tri: np.ndarray
    arc_len: float
    chord_len: float
    in_angle: float
    side: int
    start_origin: np.ndarray = field(default_factory=lambda: np.zeros(2))
    start_anchor_lbl: str = ""
    anchor_h_lbl: Optional[str] = None


@dataclass
class LayoutSolution:
    mode_name: str
    compound_id: str
    selected_edges: List[Tuple[str, str]]
    curves: List[SolvedCurve]
    labels: Dict[str, Tuple[float, float, float, float]]  # atom_lbl -> (cx, cy, hw, hh)
    explicit_h_pos: Dict[str, np.ndarray]  # 'H-7' -> final xy
    explicit_h_moved: Dict[str, float]  # 'H-7' -> displacement in pt
    pinning_audit: dict
    geom_metrics: dict
    solve_time_s: float
    lazy_iters: int
    cert_gap: float


def _curve_label_clash(cc: CurveCandidate, lc: LabelCandidate) -> Tuple[bool, bool, float]:
    """Return (head_hits_label, shaft_hits_label, prox_penalty) between curve and label box."""
    if not aabb_overlap(cc.bbox, lc.bbox, pad=2.0) and not aabb_overlap(cc.head_bbox, lc.bbox, pad=2.0):
        return False, False, 0.0
    head_hit = False
    shaft_hit = False
    pen = 0.0
    if aabb_overlap(cc.head_bbox, lc.bbox, pad=1.6):
        d_hl = convex_poly_dist(cc.head_tri, lc.poly)
        if d_hl < 0.75:
            head_hit = True
        elif d_hl < 1.8:
            pen += (1.8 - d_hl) * 8.0
    if aabb_overlap(cc.bbox, lc.bbox, pad=1.6):
        d_sl = min(poly_seg_dist(lc.poly, cc.arr[k], cc.arr[k + 1]) for k in range(len(cc.arr) - 1))
        if d_sl < 0.55:
            shaft_hit = True
        elif d_sl < 1.6:
            pen += (1.6 - d_sl) * 5.0
    return head_hit, shaft_hit, pen


def _curve_exph_clash(cc: CurveCandidate, hc: ExplicitHCandidate) -> Tuple[bool, float]:
    """Return (hard_hit, prox_penalty) between curve (shaft + head) and explicit-H (bond + H text).

    v4: If hc.h_lbl is the curve's own takeoff explicit-H anchor (cc.anchor_h_lbl), exempt the
    initial departure segment arr[:3] from self-collision while still preventing mid-body/head hit.
    """
    is_own_anchor = (cc.anchor_h_lbl is not None and hc.h_lbl == cc.anchor_h_lbl)
    is_dst_parent = (hc.parent_lbl == cc.edge[1])
    hit = False
    pen = 0.0

    # 1. H text box
    if aabb_overlap(cc.head_bbox, hc.text_box.bbox, pad=1.8):
        d_ht = convex_poly_dist(cc.head_tri, hc.text_box.poly)
        if d_ht < 0.75:
            hit = True
        elif d_ht < 2.0:
            pen += (2.0 - d_ht) * 8.0
    if aabb_overlap(cc.bbox, hc.text_box.bbox, pad=1.8):
        sub_t = cc.arr[3:] if is_own_anchor else cc.arr
        if len(sub_t) >= 2:
            d_st = min(poly_seg_dist(hc.text_box.poly, sub_t[k], sub_t[k + 1]) for k in range(len(sub_t) - 1))
            if d_st < 0.65:
                hit = True
            elif d_st < 1.9:
                pen += (1.9 - d_st) * 6.5

    # 2. Explicit H wedge bond
    hb = hc.bond_seg
    if aabb_overlap(cc.head_bbox, hb.bbox, pad=1.6):
        if is_dst_parent:
            d_w = seg_seg_dist(cc.head_tri[1], cc.head_tri[2], hb.p1, hb.p2) - hb.radius
        else:
            d_w = poly_seg_dist(cc.head_tri, hb.p1, hb.p2) - hb.radius
        if d_w < 0.45:
            hit = True
        elif d_w < 1.6:
            pen += (1.6 - d_w) * 6.0
    if aabb_overlap(cc.bbox, hb.bbox, pad=1.6):
        if is_own_anchor:
            sub = cc.arr[3:]
        elif is_dst_parent:
            sub = cc.arr[:-3]
        elif cc.anchor_h_lbl is None and hc.parent_lbl == cc.edge[0]:
            sub = cc.arr[3:-3]
        else:
            sub = cc.arr
        if len(sub) >= 2:
            crossed = any(segments_intersect(sub[k], sub[k + 1], hb.p1, hb.p2) for k in range(len(sub) - 1))
            if crossed:
                hit = True
            else:
                d_sb = min(seg_seg_dist(sub[k], sub[k + 1], hb.p1, hb.p2) for k in range(len(sub) - 1)) - hb.radius
                if d_sb < 0.55:
                    hit = True
                elif d_sb < 1.7:
                    pen += (1.7 - d_sb) * 5.0
    return hit, pen


def _label_exph_clash(lc: LabelCandidate, hc: ExplicitHCandidate) -> bool:
    if aabb_overlap(lc.bbox, hc.text_box.bbox, pad=0.9):
        if convex_poly_dist(lc.poly, hc.text_box.poly) < 0.75:
            return True
    if aabb_overlap(lc.bbox, hc.bond_seg.bbox, pad=0.9):
        wtrap = make_wedge_trapezoid(hc.bond_seg.p1, hc.bond_seg.p2, w1=0.30, w2=1.45)
        d = convex_poly_dist(lc.poly, wtrap) if wtrap is not None else (poly_seg_dist(lc.poly, hc.bond_seg.p1, hc.bond_seg.p2) - 0.90)
        if d < 0.30:
            return True
    return False


def _greedy_cliques(adj: Dict[int, Set[int]]) -> List[List[int]]:
    """Cover an undirected conflict graph by maximal cliques to tighten MILP LP relaxation."""
    uncovered_edges: Set[Tuple[int, int]] = set()
    for u, nbs in adj.items():
        for v in nbs:
            if u < v:
                uncovered_edges.add((u, v))
    cliques: List[List[int]] = []
    while uncovered_edges:
        # Always seed with an actual uncovered edge (u0, v0) to guarantee strict monotonic progress!
        deg: Dict[int, int] = {}
        for u, v in uncovered_edges:
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
        u0, v0 = max(uncovered_edges, key=lambda e: deg[e[0]] + deg[e[1]])
        clique = [u0, v0]
        common_nbs = sorted(adj[u0] & adj[v0], key=lambda k: deg.get(k, 0), reverse=True)
        for c in common_nbs:
            if all(c in adj[m] for m in clique):
                clique.append(c)
        cliques.append(clique)
        for i in range(len(clique)):
            for j in range(i + 1, len(clique)):
                a, b = (clique[i], clique[j]) if clique[i] < clique[j] else (clique[j], clique[i])
                uncovered_edges.discard((a, b))
    return cliques


def _audit_solution_geometry(
    sg: SceneGeometry,
    curves: List[SolvedCurve],
    labels: Dict[str, Tuple[float, float, float, float]],
    exph_pos: Dict[str, np.ndarray],
) -> dict:
    """Exact post-hoc geometric quality audit (works identically for Baseline, Sol 1, and Sol 2!)."""
    md = sg.md
    # Build active explicit-H obstacles
    exph_segs: List[Tuple[str, str, np.ndarray, np.ndarray, float]] = []
    exph_boxes: List[Tuple[str, np.ndarray, Tuple[float, float, float, float]]] = []
    for h_lbl, parent_lbl in md.explicit_h_map.items():
        xy = exph_pos[h_lbl]
        pc = md.pts[parent_lbl]
        exph_segs.append((parent_lbl, h_lbl, pc, xy, 1.80))
        # Match text box size
        c0 = sg.explicit_h_cands[h_lbl][0].text_box
        poly_h = rect_poly(float(xy[0]), float(xy[1]), c0.hw, c0.hh)
        exph_boxes.append((h_lbl, poly_h, aabb_from_pts(poly_h)))

    n_head_head = 0
    n_head_shaft = 0
    n_shaft_cross = 0
    n_bond_cross = 0
    n_head_bond = 0
    n_het_hit = 0
    n_exph_hit = 0
    n_label_hit = 0
    n_label_overlap = 0
    total_arc_len = 0.0
    total_chord_len = 0.0
    ring_in_vals = []
    in_deg: Dict[str, int] = {}
    out_deg: Dict[str, int] = {}

    n_exph_required = 0
    n_exph_compliant = 0
    n_distorted_curves = 0

    # Pairwise curve checks
    for i in range(len(curves)):
        ci = curves[i]
        total_arc_len += ci.arc_len
        total_chord_len += ci.chord_len
        in_deg[ci.edge[1]] = in_deg.get(ci.edge[1], 0) + 1
        out_deg[ci.edge[0]] = out_deg.get(ci.edge[0], 0) + 1

        if not is_clean_monotone_arch(ci.p0, ci.p1, ci.p2, ci.p3, ci.arr):
            n_distorted_curves += 1

        # Explicit-H takeoff compliance audit:
        src_lbl, dst_lbl = ci.edge
        req_hl = sg.parent_to_exph.get(src_lbl)
        if req_hl is not None:
            n_exph_required += 1
            d_to_h = float(np.linalg.norm(ci.p0 - exph_pos[req_hl]))
            d_to_c = float(np.linalg.norm(ci.p0 - md.pts[src_lbl]))
            if d_to_h < d_to_c:
                n_exph_compliant += 1
        elif src_lbl in sg.het_h_subboxes:
            n_exph_required += 1
            hsub = sg.het_h_subboxes[src_lbl]
            hvsub = sg.het_heavy_subboxes[src_lbl]
            d_to_h = float(np.hypot(ci.p0[0] - hsub.cx, ci.p0[1] - hsub.cy))
            d_to_hv = float(np.hypot(ci.p0[0] - hvsub.cx, ci.p0[1] - hvsub.cy))
            # v6 strict compliance: p0 must be clearly closer to 'H' glyph than to adjacent 'N'/'O' glyph!
            if d_to_h <= 5.2 and d_to_h < d_to_hv - 1.0:
                n_exph_compliant += 1

        # Ring interior fraction
        samp = ci.arr[2:-2]
        in_cnt = sum(1 for q in samp if any(_pt_in_poly_fast(q, rp) for rp in sg.ring_polys))
        ring_in_vals.append(in_cnt / max(1, len(samp)))

        # Heavy bonds (when starting from explicit H-u, bonds on carbon u are NOT incident to p0!)
        bi_box = aabb_from_pts(ci.arr)
        hi_box = aabb_from_pts(ci.head_tri)
        start_heavy_inc = None if ci.anchor_h_lbl is not None else src_lbl
        for hb in sg.heavy_bonds:
            inc_dst = (hb.a_lbl == dst_lbl or hb.b_lbl == dst_lbl)
            inc_src = (start_heavy_inc is not None and (hb.a_lbl == start_heavy_inc or hb.b_lbl == start_heavy_inc))
            incident = inc_dst or inc_src
            if aabb_overlap(hi_box, hb.bbox, pad=1.0):
                if inc_dst:
                    wd = seg_seg_dist(ci.head_tri[1], ci.head_tri[2], hb.p1, hb.p2) - hb.radius
                    if wd < 0.25:
                        n_head_bond += 1
                else:
                    if poly_seg_dist(ci.head_tri, hb.p1, hb.p2) - hb.radius < 0.40:
                        n_head_bond += 1
            if aabb_overlap(bi_box, hb.bbox, pad=0.5):
                sub = ci.arr[3:-3] if incident else ci.arr
                if len(sub) >= 2 and any(segments_intersect(sub[k], sub[k + 1], hb.p1, hb.p2) for k in range(len(sub) - 1)):
                    n_bond_cross += 1

        # Heavy heteroatoms
        for hk, hbox in sg.het_boxes.items():
            if hk == dst_lbl:
                continue
            if hk == src_lbl:
                hvsub = sg.het_heavy_subboxes.get(src_lbl)
                if hvsub is not None and aabb_overlap(bi_box, hvsub.bbox, pad=1.2):
                    d_own = min(poly_seg_dist(hvsub.poly, ci.arr[k], ci.arr[k + 1]) for k in range(0, len(ci.arr) - 1))
                    if d_own < 0.65:
                        n_het_hit += 1
                continue
            if aabb_overlap(bi_box, hbox.bbox, pad=0.8):
                d_sh = min(poly_seg_dist(hbox.poly, ci.arr[k], ci.arr[k + 1]) for k in range(len(ci.arr) - 1))
                d_hh = convex_poly_dist(ci.head_tri, hbox.poly)
                if min(d_sh, d_hh) < 0.45:
                    n_het_hit += 1

        # Explicit Hs (exempt initial takeoff segment of own anchor_h_lbl!)
        for parent_lbl, h_lbl, pc, pxy, rad in exph_segs:
            is_own_h = (ci.anchor_h_lbl is not None and h_lbl == ci.anchor_h_lbl)
            is_dst_p = (parent_lbl == dst_lbl)
            if is_own_h:
                sub = ci.arr[3:]
            elif is_dst_p:
                sub = ci.arr[:-3]
            elif ci.anchor_h_lbl is None and parent_lbl == src_lbl:
                sub = ci.arr[3:-3]
            else:
                sub = ci.arr
            hit_h = False
            if len(sub) >= 2 and any(segments_intersect(sub[k], sub[k + 1], pc, pxy) for k in range(len(sub) - 1)):
                hit_h = True
            for hl2, hpoly, hbb in exph_boxes:
                if hl2 == h_lbl and aabb_overlap(bi_box, hbb, pad=0.8):
                    sub_t = ci.arr[3:] if is_own_h else ci.arr
                    if len(sub_t) >= 2:
                        d_st = min(poly_seg_dist(hpoly, sub_t[k], sub_t[k + 1]) for k in range(len(sub_t) - 1))
                        if d_st < 0.45 or convex_poly_dist(ci.head_tri, hpoly) < 0.45:
                            hit_h = True
            if hit_h:
                n_exph_hit += 1

        # Labels
        for lk, (cx, cy, hw, hh) in labels.items():
            lpoly = rect_poly(cx, cy, hw, hh)
            lbb = aabb_from_pts(lpoly)
            if aabb_overlap(bi_box, lbb, pad=0.8) or aabb_overlap(hi_box, lbb, pad=0.8):
                d_hl = convex_poly_dist(ci.head_tri, lpoly)
                d_sl = min(poly_seg_dist(lpoly, ci.arr[k], ci.arr[k + 1]) for k in range(len(ci.arr) - 1))
                if min(d_hl, d_sl) < 0.45:
                    n_label_hit += 1

        # Pairwise with j > i
        for j in range(i + 1, len(curves)):
            cj = curves[j]
            bj_box = aabb_from_pts(cj.arr)
            hj_box = aabb_from_pts(cj.head_tri)
            if not aabb_overlap(bi_box, bj_box, pad=2.0) and not aabb_overlap(hi_box, hj_box, pad=2.0):
                continue
            same_dst = (ci.edge[1] == cj.edge[1])
            if sat_convex_intersect(ci.head_tri, cj.head_tri, pad=0.35) or (
                same_dst and angle_diff_abs(ci.in_angle, cj.in_angle) < math.radians(24.0)
            ):
                n_head_head += 1
            d_hs1 = min(poly_seg_dist(ci.head_tri, cj.arr[k], cj.arr[k + 1]) for k in range(len(cj.arr) - 1))
            d_hs2 = min(poly_seg_dist(cj.head_tri, ci.arr[k], ci.arr[k + 1]) for k in range(len(ci.arr) - 1))
            if min(d_hs1, d_hs2) < 0.55:
                n_head_shaft += 1
            same_src = (ci.edge[0] == cj.edge[0])
            shared_p0_close = same_src and (float(np.hypot(ci.arr[0, 0] - cj.arr[0, 0], ci.arr[0, 1] - cj.arr[0, 1])) < 1.5)
            crossed = False
            for m1 in range(len(ci.arr) - 1):
                for m2 in range(len(cj.arr) - 1):
                    if shared_p0_close and m1 == 0 and m2 == 0:
                        continue
                    if segments_intersect(ci.arr[m1], ci.arr[m1 + 1], cj.arr[m2], cj.arr[m2 + 1]):
                        crossed = True
                        break
                if crossed:
                    break
            if crossed:
                n_shaft_cross += 1

    # Pairwise label overlaps
    lbl_items = list(labels.items())
    for i in range(len(lbl_items)):
        _, (x1, y1, hw1, hh1) = lbl_items[i]
        for j in range(i + 1, len(lbl_items)):
            _, (x2, y2, hw2, hh2) = lbl_items[j]
            if abs(x1 - x2) < (hw1 + hw2 + 0.5) and abs(y1 - y2) < (hh1 + hh2 + 0.4):
                n_label_overlap += 1

    return {
        "n_edges": len(curves),
        "total_arc_len_pt": round(total_arc_len, 1),
        "mean_arc_len_pt": round(total_arc_len / max(1, len(curves)), 1),
        "mean_stretch_ratio": round(total_arc_len / max(1e-6, total_chord_len), 3),
        "head_head_clashes": n_head_head,
        "head_shaft_clashes": n_head_shaft,
        "shaft_crossings": n_shaft_cross,
        "bond_crossings": n_bond_cross,
        "head_bond_hits": n_head_bond,
        "het_hits": n_het_hit,
        "exph_hits": n_exph_hit,
        "label_hits": n_label_hit,
        "label_overlaps": n_label_overlap,
        "max_target_indegree": max(in_deg.values(), default=0),
        "max_source_outdegree": max(out_deg.values(), default=0),
        "mean_ring_interior_frac": round(float(np.mean(ring_in_vals)) if ring_in_vals else 0.0, 3),
        "explicit_h_start_compliant": n_exph_compliant,
        "explicit_h_start_required": n_exph_required,
        "distorted_curves": n_distorted_curves,
    }


def _pt_in_poly_fast(pt: np.ndarray, poly: np.ndarray) -> bool:
    x, y = float(pt[0]), float(pt[1])
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = float(poly[i, 0]), float(poly[i, 1])
        xj, yj = float(poly[j, 0]), float(poly[j, 1])
        if ((yi > y) != (yj > y)) and (x < (xj - xi) * (y - yi) / (yj - yi + 1e-12) + xi):
            inside = not inside
        j = i
    return inside


# ==============================================================================
# Stage 1: Exact Lazy-Cut Joint MILP Solver (HiGHS)
# ==============================================================================
def solve_joint_milp(
    pm: PinningModel,
    sg: SceneGeometry,
    cfg: DualModeConfig,
    verbose: bool = True,
) -> LayoutSolution:
    t_start = time.perf_counter()
    md = sg.md

    # Filter eligible edges that have at least 1 generated curve candidate
    edges = [e for e in pm.candidate_edges if e in sg.curve_cands and len(sg.curve_cands[e]) > 0]
    edge_idx = {e: i for i, e in enumerate(edges)}
    n_edges = len(edges)

    # Flatten curve candidates y_k
    flat_curves: List[CurveCandidate] = []
    edge_to_y: Dict[int, List[int]] = {i: [] for i in range(n_edges)}
    for ei, e in enumerate(edges):
        for cc in sg.curve_cands[e]:
            yk = len(flat_curves)
            flat_curves.append(cc)
            edge_to_y[ei].append(yk)
    n_y = len(flat_curves)

    # Flatten carbon label candidates z_k
    flat_labels: List[LabelCandidate] = []
    lbl_to_z: Dict[str, List[int]] = {}
    for lk in sg.label_targets:
        lbl_to_z[lk] = []
        for lc in sg.label_cands[lk]:
            zk = len(flat_labels)
            flat_labels.append(lc)
            lbl_to_z[lk].append(zk)
    n_z = len(flat_labels)

    # Flatten explicit-H micro-adjustment candidates h_k
    flat_exph: List[ExplicitHCandidate] = []
    exph_to_h: Dict[str, List[int]] = {}
    for hk in sorted(sg.explicit_h_cands.keys()):
        exph_to_h[hk] = []
        for hc in sg.explicit_h_cands[hk]:
            hi = len(flat_exph)
            flat_exph.append(hc)
            exph_to_h[hk].append(hi)
    n_h = len(flat_exph)

    # Hub load-balancing continuous slack variables per heavy atom
    heavy_nodes = sorted(md.graph.nodes())
    node_idx = {v: i for i, v in enumerate(heavy_nodes)}
    n_nodes = len(heavy_nodes)

    # Column offsets in MILP vector
    OFF_X = 0
    OFF_Y = OFF_X + n_edges
    OFF_Z = OFF_Y + n_y
    OFF_H = OFF_Z + n_z
    OFF_IN2 = OFF_H + n_h
    OFF_IN3 = OFF_IN2 + n_nodes
    OFF_OUT2 = OFF_IN3 + n_nodes
    OFF_OUT3 = OFF_OUT2 + n_nodes
    N_BASE_VARS = OFF_OUT3 + n_nodes

    # Base linear objective coefficients & integrality
    base_c = np.zeros(N_BASE_VARS, dtype=float)
    base_int = np.zeros(N_BASE_VARS, dtype=int)
    base_lb = np.zeros(N_BASE_VARS, dtype=float)
    base_ub = np.ones(N_BASE_VARS, dtype=float)

    for ei, e in enumerate(edges):
        base_c[OFF_X + ei] = (
            cfg.w_edge_count
            + cfg.w_chem_pref * pm.edge_chem_cost[e]
            + pm.edge_direction_cost.get(e, 0.0)
        )
        base_int[OFF_X + ei] = 1
    for yk, cc in enumerate(flat_curves):
        sc = cc.static_cost_compact if cfg.w_static_mode == "compact" else cc.static_cost_aesthetic
        base_c[OFF_Y + yk] = sc
        base_int[OFF_Y + yk] = 1
    for zk, lc in enumerate(flat_labels):
        base_c[OFF_Z + zk] = cfg.w_label_static * lc.static_cost
        base_int[OFF_Z + zk] = 1
    for hi, hc in enumerate(flat_exph):
        base_c[OFF_H + hi] = cfg.w_exph_move * hc.move_cost
        base_int[OFF_H + hi] = 1
    for ni in range(n_nodes):
        base_c[OFF_IN2 + ni] = cfg.w_hub_in2
        base_c[OFF_IN3 + ni] = cfg.w_hub_in3
        base_c[OFF_OUT2 + ni] = cfg.w_hub_out2
        base_c[OFF_OUT3 + ni] = cfg.w_hub_out3
        base_ub[OFF_IN2 + ni] = 20.0
        base_ub[OFF_IN3 + ni] = 20.0
        base_ub[OFF_OUT2 + ni] = 20.0
        base_ub[OFF_OUT3 + ni] = 20.0

    # Dynamic constraint & slack storage (allows exact lazy cuts!)
    extra_c: List[float] = []
    extra_ub: List[float] = []
    # Each row is (dict{col: coeff}, lb, ub)
    rows: List[Tuple[Dict[int, float], float, float]] = []

    def add_slack(cost: float, ub: float = 10.0) -> int:
        col = N_BASE_VARS + len(extra_c)
        extra_c.append(cost)
        extra_ub.append(ub)
        return col

    # ------------------------------------------------------------------
    # Base Structural & Binding Constraints
    # ------------------------------------------------------------------
    # 1. sum_p y_{e,p} - x_e = 0
    for ei in range(n_edges):
        d = {OFF_X + ei: -1.0}
        for yk in edge_to_y[ei]:
            d[OFF_Y + yk] = 1.0
        rows.append((d, 0.0, 0.0))

    # 2. Optional edge count cap: sum x_e <= max_edges (skipped in fixed_manual mode)
    if cfg.fixed_edges is not None:
        fixed_set = set(cfg.fixed_edges)
        for ei, e in enumerate(edges):
            v_fix = 1.0 if e in fixed_set else 0.0
            rows.append(({OFF_X + ei: 1.0}, v_fix, v_fix))
    else:
        if cfg.max_edges is not None:
            rows.append(({OFF_X + ei: 1.0 for ei in range(n_edges)}, -np.inf, float(cfg.max_edges)))

        # 3. Module 1 Structural Pinning Constraints
        for b in pm.coverable_bonds:
            d = {OFF_X + edge_idx[e]: 1.0 for e in pm.bond_witnesses[b] if e in edge_idx}
            if d:
                rows.append((d, 1.0, np.inf))
        for node, inc in pm.isolated_anchors.items():
            d = {OFF_X + edge_idx[e]: 1.0 for e in inc if e in edge_idx}
            if d:
                rows.append((d, 1.0, np.inf))
        if cfg.strict_pinning:
            for cut in pm.pruned_cuts:
                d = {OFF_X + edge_idx[e]: 1.0 for e in cut.falsifiers if e in edge_idx}
                if d:
                    rows.append((d, 1.0, np.inf))

        # 3a. v9 User Must-Include hard constraints (x_e == 1)
        for e in pm.must_include_edges:
            if e in edge_idx:
                rows.append(({OFF_X + edge_idx[e]: 1.0}, 1.0, 1.0))

        # 3b. Mutual-pair anti-redundancy: never draw both u->v and v->u at the same time (unless user forced both)
        if pm.policy.forbid_mutual_pair:
            mi_set = set(pm.must_include_edges)
            seen_mp = set()
            for u, v in edges:
                pk = (u, v) if u < v else (v, u)
                if pk in seen_mp:
                    continue
                if (v, u) in edge_idx and not ((u, v) in mi_set and (v, u) in mi_set):
                    seen_mp.add(pk)
                    rows.append(({OFF_X + edge_idx[(u, v)]: 1.0, OFF_X + edge_idx[(v, u)]: 1.0}, -np.inf, 1.0))

    # 4. Every numbered carbon picks exactly 1 label slot
    for lk in sg.label_targets:
        rows.append(({OFF_Z + zk: 1.0 for zk in lbl_to_z[lk]}, 1.0, 1.0))

    # 5. Every explicit H picks exactly 1 position candidate
    for hk in sorted(sg.explicit_h_cands.keys()):
        rows.append(({OFF_H + hi: 1.0 for hi in exph_to_h[hk]}, 1.0, 1.0))

    # 5b. v4 Hard Takeoff Binding: if ANY selected edge starts from explicit H-u, lock H-u to original pos (cand 0)!
    # Guarantees 100% geometric sync between H letter and arrow tail (zero floating/detached tails!).
    for ei, (src_e, dst_e) in enumerate(edges):
        hl = sg.parent_to_exph.get(src_e)
        if hl is not None and hl in exph_to_h and len(exph_to_h[hl]) > 0:
            h0_col = OFF_H + exph_to_h[hl][0]  # cand_idx == 0 is always original unaltered H position
            rows.append(({OFF_X + ei: 1.0, h0_col: -1.0}, -np.inf, 0.0))

    # 6. Hub degree load-balancing inequalities
    for ni, v in enumerate(heavy_nodes):
        in_e = [OFF_X + ei for ei, e in enumerate(edges) if e[1] == v]
        if len(in_e) > 2:
            d2 = {col: 1.0 for col in in_e}
            d2[OFF_IN2 + ni] = -1.0
            rows.append((d2, -np.inf, 2.0))
        if len(in_e) > 3:
            d3 = {col: 1.0 for col in in_e}
            d3[OFF_IN3 + ni] = -1.0
            rows.append((d3, -np.inf, 3.0))
        out_e = [OFF_X + ei for ei, e in enumerate(edges) if e[0] == v]
        if len(out_e) > 2:
            do2 = {col: 1.0 for col in out_e}
            do2[OFF_OUT2 + ni] = -1.0
            rows.append((do2, -np.inf, 2.0))
        if len(out_e) > 3:
            do3 = {col: 1.0 for col in out_e}
            do3[OFF_OUT3 + ni] = -1.0
            rows.append((do3, -np.inf, 3.0))

    # 7. Pre-load ALL shared-target arrowhead clash cliques (tight & fast!)
    by_dst: Dict[str, List[int]] = {}
    for yk, cc in enumerate(flat_curves):
        by_dst.setdefault(cc.edge[1], []).append(yk)
    preloaded_curve_pairs: Set[Tuple[int, int]] = set()
    for dst, ylist in by_dst.items():
        if len(ylist) < 2:
            continue
        adj_hc: Dict[int, Set[int]] = {k: set() for k in ylist}
        for i_a in range(len(ylist)):
            ya = ylist[i_a]
            ca = flat_curves[ya]
            for i_b in range(i_a + 1, len(ylist)):
                yb = ylist[i_b]
                cb = flat_curves[yb]
                if ca.edge == cb.edge:
                    continue
                if angle_diff_abs(ca.in_angle, cb.in_angle) < math.radians(26.0) or sat_convex_intersect(
                    ca.head_tri, cb.head_tri, pad=HEAD_HARD_PAD
                ):
                    adj_hc[ya].add(yb)
                    adj_hc[yb].add(ya)
        for clq in _greedy_cliques(adj_hc):
            if len(clq) >= 2:
                s_col = add_slack(cfg.w_head_clash, ub=float(len(clq)))
                d = {OFF_Y + yk: 1.0 for yk in clq}
                d[s_col] = -1.0
                rows.append((d, -np.inf, 1.0))
                for ia in range(len(clq)):
                    for ib in range(ia + 1, len(clq)):
                        u, v = (clq[ia], clq[ib]) if clq[ia] < clq[ib] else (clq[ib], clq[ia])
                        preloaded_curve_pairs.add((u, v))

    # 8. Pre-load ALL label-label overlap conflicts (very sparse)
    for i_a in range(n_z):
        la = flat_labels[i_a]
        for i_b in range(i_a + 1, n_z):
            lb = flat_labels[i_b]
            if la.atom_lbl == lb.atom_lbl:
                continue
            if aabb_overlap(la.bbox, lb.bbox, pad=0.75):
                if convex_poly_dist(la.poly, lb.poly) < 0.75:
                    s_col = add_slack(cfg.w_label_label_hit, ub=1.0)
                    rows.append(({OFF_Z + i_a: 1.0, OFF_Z + i_b: 1.0, s_col: -1.0}, -np.inf, 1.0))

    # 9. Pre-load ALL label-vs-explicitH conflicts AND explicitH-vs-explicitH conflicts!
    for zk, lc in enumerate(flat_labels):
        for hi, hc in enumerate(flat_exph):
            if _label_exph_clash(lc, hc):
                s_col = add_slack(cfg.w_exph_label_hit, ub=1.0)
                rows.append(({OFF_Z + zk: 1.0, OFF_H + hi: 1.0, s_col: -1.0}, -np.inf, 1.0))

    # 9b. Explicit-H vs Explicit-H clearance protection (prevent H-7 colliding into H-8!)
    for i_a in range(n_h):
        ha = flat_exph[i_a]
        for i_b in range(i_a + 1, n_h):
            hb = flat_exph[i_b]
            if ha.h_lbl == hb.h_lbl:
                continue
            d_hh = convex_poly_dist(ha.text_box.poly, hb.text_box.poly)
            d_hb1 = poly_seg_dist(ha.text_box.poly, hb.bond_seg.p1, hb.bond_seg.p2) - hb.bond_seg.radius
            d_hb2 = poly_seg_dist(hb.text_box.poly, ha.bond_seg.p1, ha.bond_seg.p2) - ha.bond_seg.radius
            if min(d_hh, d_hb1, d_hb2) < 1.8:
                # Only allow if both stay at original unaltered positions (cand_idx==0)
                if ha.cand_idx == 0 and hb.cand_idx == 0:
                    continue
                s_col = add_slack(450.0, ub=1.0)
                rows.append(({OFF_H + i_a: 1.0, OFF_H + i_b: 1.0, s_col: -1.0}, -np.inf, 1.0))

    # 10. Track lazy conflict pairs already added
    added_curve_pair_pen: Dict[Tuple[int, int], float] = {p: cfg.w_head_clash for p in preloaded_curve_pairs}
    added_curve_label: Set[Tuple[int, int]] = set()
    added_curve_exph: Set[Tuple[int, int]] = set()

    # Exact Lazy Cutting-Plane Loop (Coarse-to-Fine Adaptive MIP Gap + Incremental COO Matrix)!
    best_true_obj = 1e18
    best_solution_state = None
    last_milp_obj = 0.0
    iters_done = 0
    coo_r: List[int] = []
    coo_c: List[int] = []
    coo_v: List[float] = []
    rlb_list: List[float] = []
    rub_list: List[float] = []
    synced_rows = 0
    in_exact_phase = not bool(getattr(cfg, "coarse_to_fine", True))
    prev_new_cuts = 999
    t_loop_start = time.perf_counter()
    max_total_wall = 150.0  # Emergency fuse only (normal/complex molecules finish in exact phase well below this)

    for it in range(1, cfg.max_lazy_iters + 1):
        iters_done = it
        n_vars = N_BASE_VARS + len(extra_c)
        c_vec = np.concatenate([base_c, np.array(extra_c, dtype=float)]) if extra_c else base_c
        int_vec = np.concatenate([base_int, np.zeros(len(extra_c), dtype=int)]) if extra_c else base_int
        lb_vec = np.concatenate([base_lb, np.zeros(len(extra_c), dtype=float)]) if extra_c else base_lb
        ub_vec = np.concatenate([base_ub, np.array(extra_ub, dtype=float)]) if extra_c else base_ub

        n_rows = len(rows)
        if synced_rows < n_rows:
            for ri in range(synced_rows, n_rows):
                rd, lb_r, ub_r = rows[ri]
                for col, val in rd.items():
                    coo_r.append(ri)
                    coo_c.append(col)
                    coo_v.append(val)
                rlb_list.append(lb_r)
                rub_list.append(ub_r)
            synced_rows = n_rows
        A_csc = csc_matrix((coo_v, (coo_r, coo_c)), shape=(n_rows, n_vars), dtype=float)
        rlb = np.asarray(rlb_list, dtype=float)
        rub = np.asarray(rub_list, dtype=float)

        if not in_exact_phase and (prev_new_cuts <= 5 or it >= cfg.max_lazy_iters - 4):
            in_exact_phase = True
        iter_gap = 0.008 if in_exact_phase else 0.08
        iter_tl = cfg.time_limit_per_iter if in_exact_phase else min(cfg.time_limit_per_iter, 3.0)

        res = milp(
            c=c_vec,
            integrality=int_vec,
            bounds=Bounds(lb_vec, ub_vec),
            constraints=LinearConstraint(A_csc, rlb, rub),
            options={"presolve": True, "time_limit": iter_tl, "mip_rel_gap": iter_gap},
        )
        if res.x is None:
            if not in_exact_phase:
                in_exact_phase = True
                res = milp(
                    c=c_vec,
                    integrality=int_vec,
                    bounds=Bounds(lb_vec, ub_vec),
                    constraints=LinearConstraint(A_csc, rlb, rub),
                    options={"presolve": True, "time_limit": cfg.time_limit_per_iter, "mip_rel_gap": 0.008},
                )
            if res.x is None:
                if best_solution_state is not None:
                    if verbose:
                        print(f"  [{cfg.mode_name} iter {it:02d}] solver stopped ({res.message}); keeping best incumbent.", flush=True)
                    break
                raise RuntimeError(f"Joint MILP failed at iter {it} ({cfg.mode_name}): {res.message}")

        xv = res.x
        dual_b = getattr(res, "mip_dual_bound", None)
        if in_exact_phase and res.success:
            last_milp_obj = max(last_milp_obj, float(res.fun))
        elif dual_b is not None and math.isfinite(float(dual_b)):
            last_milp_obj = max(last_milp_obj, float(dual_b))
        elif res.fun is not None:
            last_milp_obj = max(last_milp_obj, float(res.fun) / (1.0 + iter_gap))
        cur_milp_val = float(res.fun) if res.fun is not None else last_milp_obj
        sel_y = [yk for yk in range(n_y) if xv[OFF_Y + yk] > 0.5]
        sel_z = [zk for zk in range(n_z) if xv[OFF_Z + zk] > 0.5]
        sel_h = [hi for hi in range(n_h) if xv[OFF_H + hi] > 0.5]

        # Audit ALL unmodeled pairwise interactions in the current incumbent solution!
        missing_penalty = 0.0
        n_new_cuts = 0

        # A. Curve-Curve interactions among selected curves
        for i_a in range(len(sel_y)):
            ya = sel_y[i_a]
            ca = flat_curves[ya]
            for i_b in range(i_a + 1, len(sel_y)):
                yb = sel_y[i_b]
                cb = flat_curves[yb]
                pair = (ya, yb) if ya < yb else (yb, ya)
                inter = curve_pair_interaction(ca, cb)
                pen = 0.0
                if inter["head_clash"]:
                    pen += cfg.w_head_clash
                if inter["shaft_cross"]:
                    pen += cfg.w_shaft_cross * inter["cross_weight"]
                if inter["prox_pen"] > 1.0:
                    pen += cfg.w_prox * inter["prox_pen"]
                already = added_curve_pair_pen.get(pair, 0.0)
                if pen > already + 6.0:
                    delta_pen = pen - already
                    missing_penalty += delta_pen
                    # Lift over same-side colliding siblings of the same two edges (aggregated compact cut!)
                    ea_i = edge_idx[ca.edge]
                    eb_i = edge_idx[cb.edge]
                    # First add exact cut for (ya, yb)
                    s_col = add_slack(delta_pen, ub=1.0)
                    rows.append(({OFF_Y + ya: 1.0, OFF_Y + yb: 1.0, s_col: -1.0}, -np.inf, 1.0))
                    added_curve_pair_pen[pair] = pen
                    n_new_cuts += 1
                    # Also lift ONLY severe head-clashes (same side) between these two edges (at most 6 extra cuts)
                    added_extra = 0
                    for y1 in edge_to_y[ea_i]:
                        if flat_curves[y1].side != ca.side:
                            continue
                        for y2 in edge_to_y[eb_i]:
                            if flat_curves[y2].side != cb.side:
                                continue
                            p12 = (y1, y2) if y1 < y2 else (y2, y1)
                            if p12 in added_curve_pair_pen:
                                continue
                            it12 = curve_pair_interaction(flat_curves[y1], flat_curves[y2])
                            pen12 = (cfg.w_head_clash if it12["head_clash"] else 0.0) + (
                                cfg.w_shaft_cross * it12["cross_weight"] if it12["shaft_cross"] else 0.0
                            )
                            if pen12 >= 120.0:
                                s12 = add_slack(pen12, ub=1.0)
                                rows.append(({OFF_Y + y1: 1.0, OFF_Y + y2: 1.0, s12: -1.0}, -np.inf, 1.0))
                                added_curve_pair_pen[p12] = pen12
                                n_new_cuts += 1
                                added_extra += 1
                                if added_extra >= 6:
                                    break
                        if added_extra >= 6:
                            break

        # B. Curve-Label interactions (aggregated per (edge, label_slot) for tight LP relaxation!)
        for ya in sel_y:
            ca = flat_curves[ya]
            ea_i = edge_idx[ca.edge]
            for zk in sel_z:
                if (ya, zk) in added_curve_label:
                    continue
                lc = flat_labels[zk]
                h_hit, s_hit, p_pen = _curve_label_clash(ca, lc)
                pen = (cfg.w_label_head_hit if h_hit else 0.0) + (cfg.w_label_curve_hit if s_hit else 0.0) + p_pen
                if pen > 12.0:
                    missing_penalty += pen
                    # Aggregate all curves of ea_i that hit THIS label slot zk into ONE tight row!
                    hit_ys = [ya]
                    added_curve_label.add((ya, zk))
                    for y_sib in edge_to_y[ea_i]:
                        if y_sib == ya or (y_sib, zk) in added_curve_label:
                            continue
                        hh_s, sh_s, _ = _curve_label_clash(flat_curves[y_sib], lc)
                        if (h_hit and hh_s) or (s_hit and sh_s):
                            hit_ys.append(y_sib)
                            added_curve_label.add((y_sib, zk))
                    s_col = add_slack(pen, ub=1.0)
                    d_row = {OFF_Y + yy: 1.0 for yy in hit_ys}
                    d_row[OFF_Z + zk] = 1.0
                    d_row[s_col] = -1.0
                    rows.append((d_row, -np.inf, 1.0))
                    n_new_cuts += 1

        # C. Curve-ExplicitH interactions (aggregated per (edge, exph_slot)!)
        for ya in sel_y:
            ca = flat_curves[ya]
            ea_i = edge_idx[ca.edge]
            for hi in sel_h:
                if (ya, hi) in added_curve_exph:
                    continue
                hc = flat_exph[hi]
                hit, p_pen = _curve_exph_clash(ca, hc)
                pen = (cfg.w_exph_curve_hit if hit else 0.0) + p_pen
                if pen > 12.0:
                    missing_penalty += pen
                    hit_ys = [ya]
                    added_curve_exph.add((ya, hi))
                    for y_sib in edge_to_y[ea_i]:
                        if y_sib == ya or (y_sib, hi) in added_curve_exph:
                            continue
                        hit_s, _ = _curve_exph_clash(flat_curves[y_sib], hc)
                        if hit and hit_s:
                            hit_ys.append(y_sib)
                            added_curve_exph.add((y_sib, hi))
                    s_col = add_slack(pen, ub=1.0)
                    d_row = {OFF_Y + yy: 1.0 for yy in hit_ys}
                    d_row[OFF_H + hi] = 1.0
                    d_row[s_col] = -1.0
                    rows.append((d_row, -np.inf, 1.0))
                    n_new_cuts += 1

        true_obj = cur_milp_val + missing_penalty
        if true_obj < best_true_obj:
            best_true_obj = true_obj
            best_solution_state = (list(sel_y), list(sel_z), list(sel_h))

        gap = best_true_obj - last_milp_obj
        prev_new_cuts = n_new_cuts
        if verbose:
            pflag = "E" if in_exact_phase else "C"
            tflag = "" if res.success else " [TL]"
            print(
                f"  [{cfg.mode_name} iter {it:02d} {pflag}]{tflag} edges={len(sel_y)} | lb={last_milp_obj:.1f} | "
                f"true_ub={true_obj:.1f} | best_ub={best_true_obj:.1f} | new_cuts={n_new_cuts} | rows={len(rows)}",
                flush=True,
            )
        if not in_exact_phase:
            if n_new_cuts == 0 or gap <= 12.0:
                in_exact_phase = True
                continue
        else:
            if n_new_cuts == 0 or gap <= 12.0:
                break
        if (time.perf_counter() - t_loop_start) >= max_total_wall and best_solution_state is not None:
            if verbose:
                print(f"  [{cfg.mode_name} iter {it:02d}] emergency wall fuse ({max_total_wall:.0f}s) hit; keeping best incumbent.", flush=True)
            break

    sel_y, sel_z, sel_h = best_solution_state
    exph_pos = {flat_exph[hi].h_lbl: flat_exph[hi].xy.copy() for hi in sel_h}
    exph_moved = {
        hl: round(float(np.linalg.norm(exph_pos[hl] - md.pts[hl])), 2)
        for hl in exph_pos
        if float(np.linalg.norm(exph_pos[hl] - md.pts[hl])) > 0.05
    }

    init_curves = [
        SolvedCurve(
            edge=flat_curves[yk].edge,
            p0=flat_curves[yk].p0.copy(),
            p1=flat_curves[yk].p1.copy(),
            p2=flat_curves[yk].p2.copy(),
            p3=flat_curves[yk].p3.copy(),
            arr=flat_curves[yk].arr.copy(),
            head_tri=flat_curves[yk].head_tri.copy(),
            arc_len=flat_curves[yk].arc_len,
            chord_len=flat_curves[yk].chord_len,
            in_angle=flat_curves[yk].in_angle,
            side=flat_curves[yk].side,
            start_origin=flat_curves[yk].start_origin.copy(),
            start_anchor_lbl=flat_curves[yk].start_anchor_lbl,
            anchor_h_lbl=flat_curves[yk].anchor_h_lbl,
        )
        for yk in sel_y
    ]
    init_labels = {
        flat_labels[zk].atom_lbl: (
            float(flat_labels[zk].xy[0]),
            float(flat_labels[zk].xy[1]),
            flat_labels[zk].hw,
            flat_labels[zk].hh,
        )
        for zk in sel_z
    }

    # Stage 2: Continuous Polishing of curves & labels with locked topology!
    polished_curves, polished_labels = _continuous_polish(sg, init_curves, init_labels, exph_pos, cfg)
    selected_edges = [c.edge for c in polished_curves]
    pin_aud = audit_subset_pinning(pm, selected_edges)
    geom_aud = _audit_solution_geometry(sg, polished_curves, polished_labels, exph_pos)

    return LayoutSolution(
        mode_name=cfg.mode_name,
        compound_id=md.compound_id,
        selected_edges=selected_edges,
        curves=polished_curves,
        labels=polished_labels,
        explicit_h_pos=exph_pos,
        explicit_h_moved=exph_moved,
        pinning_audit=pin_aud,
        geom_metrics=geom_aud,
        solve_time_s=round(time.perf_counter() - t_start, 2),
        lazy_iters=iters_done,
        cert_gap=round(max(0.0, best_true_obj - last_milp_obj), 2),
    )


# ==============================================================================
# Stage 2: Continuous Polishing (Fine Bezier Control & Carbon Label Refinement)
# ==============================================================================
def _continuous_polish(
    sg: SceneGeometry,
    curves: List[SolvedCurve],
    labels: Dict[str, Tuple[float, float, float, float]],
    exph_pos: Dict[str, np.ndarray],
    cfg: DualModeConfig,
) -> Tuple[List[SolvedCurve], Dict[str, Tuple[float, float, float, float]]]:
    md = sg.md
    pts = md.pts
    elems = md.elems

    # Active explicit-H obstacles
    exph_segs = []
    exph_boxes = []
    for h_lbl, parent_lbl in md.explicit_h_map.items():
        xy = exph_pos[h_lbl]
        pc = pts[parent_lbl]
        c0 = sg.explicit_h_cands[h_lbl][0].text_box
        poly_h = rect_poly(float(xy[0]), float(xy[1]), c0.hw, c0.hh)
        exph_segs.append((parent_lbl, h_lbl, pc, xy, 1.80))
        exph_boxes.append((h_lbl, poly_h, aabb_from_pts(poly_h)))

    def _rebuild_curve(c_ref: SolvedCurve, scale_h: float, shift_t: float) -> Optional[SolvedCurve]:
        """v5 clean crescent polishing: operates strictly on trimmed chord (p0 -> p3),
        NO tip_rot_deg twisting, and MUST pass is_clean_monotone_arch!"""
        src, dst = c_ref.edge
        p_u, p_v = c_ref.start_origin, pts[dst]
        p0, p3 = c_ref.p0.copy(), c_ref.p3.copy()
        dv_t = p3 - p0
        L_trim = float(np.hypot(dv_t[0], dv_t[1]))
        if L_trim < 3.0:
            return None
        d_t = dv_t / L_trim
        n_t = np.array([-d_t[1], d_t[0]]) * float(c_ref.side)

        v1 = c_ref.p1 - p0
        v2 = c_ref.p2 - p0
        t1 = max(0.20, min(0.42, float(np.dot(v1, d_t)) / L_trim + shift_t))
        t2 = max(0.58, min(0.80, float(np.dot(v2, d_t)) / L_trim + shift_t))
        h1 = max(0.6, min(22.5, float(np.dot(v1, n_t)) * scale_h))
        h2 = max(0.6, min(22.5, float(np.dot(v2, n_t)) * scale_h))
        c1 = p0 + t1 * dv_t + h1 * n_t
        c2 = p0 + t2 * dv_t + h2 * n_t

        tip_dir = p3 - c2
        aim_dir = p_v - p3
        if float(np.dot(tip_dir, aim_dir)) / (float(np.linalg.norm(tip_dir)) * float(np.linalg.norm(aim_dir)) + 1e-9) < math.cos(math.radians(36.0)):
            return None
        arr = eval_cubic_bezier(p0, c1, c2, p3, n=17)
        if not is_clean_monotone_arch(p0, c1, c2, p3, arr):
            return None
        arc_len, _ = bezier_metrics(p0, c1, c2, p3, arr)
        if arc_len > max(2.35 * L_trim, L_trim + 24.0):
            return None
        tri = arrowhead_triangle(c2, p3)
        in_ang = math.atan2(p3[1] - p_v[1], p3[0] - p_v[0])
        return SolvedCurve(
            c_ref.edge, p0, c1, c2, p3, arr, tri, arc_len, L_trim, in_ang, c_ref.side,
            start_origin=c_ref.start_origin.copy(),
            start_anchor_lbl=c_ref.start_anchor_lbl,
            anchor_h_lbl=c_ref.anchor_h_lbl,
        )

    def _single_curve_energy(ci: SolvedCurve, others: List[SolvedCurve], cur_labels: Dict[str, Tuple[float, float, float, float]]) -> float:
        src, dst = ci.edge
        bi = aabb_from_pts(ci.arr)
        hi = aabb_from_pts(ci.head_tri)
        e_len = (0.35 if cfg.w_static_mode == "aesthetic" else 1.1) * ci.arc_len + 1.9 * stretch_penalty(ci.arc_len, ci.chord_len, rho_min=1.04, rho_max=1.28)
        pen = e_len

        # Bonds (respect explicit-H takeoff!)
        start_heavy_inc = None if ci.anchor_h_lbl is not None else src
        for hb in sg.heavy_bonds:
            if not aabb_overlap(bi, hb.bbox, pad=2.5) and not aabb_overlap(hi, hb.bbox, pad=2.5):
                continue
            inc_dst = (hb.a_lbl == dst or hb.b_lbl == dst)
            inc_src = (start_heavy_inc is not None and (hb.a_lbl == start_heavy_inc or hb.b_lbl == start_heavy_inc))
            inc = inc_dst or inc_src
            if aabb_overlap(hi, hb.bbox, pad=2.0):
                if inc_dst:
                    wd = seg_seg_dist(ci.head_tri[1], ci.head_tri[2], hb.p1, hb.p2) - hb.radius
                    if wd < 0.30:
                        pen += 950.0
                    elif wd < 2.0:
                        pen += (2.0 - wd) * 14.0
                else:
                    dh = poly_seg_dist(ci.head_tri, hb.p1, hb.p2) - hb.radius
                    if dh < 0.45:
                        pen += 950.0
                    elif dh < 2.2:
                        pen += (2.2 - dh) * 14.0
            sub = ci.arr[3:-3] if inc else ci.arr
            if len(sub) >= 2:
                if any(segments_intersect(sub[k], sub[k + 1], hb.p1, hb.p2) for k in range(len(sub) - 1)):
                    pen += 220.0
                else:
                    dm = min(seg_seg_dist(sub[k], sub[k + 1], hb.p1, hb.p2) for k in range(len(sub) - 1)) - hb.radius
                    if dm < 2.2:
                        pen += (2.2 - max(0.0, dm)) * 6.5

        # Heteroatoms
        for hk, hbox in sg.het_boxes.items():
            if hk == dst:
                continue
            if hk == src:
                hvsub = sg.het_heavy_subboxes.get(src)
                if hvsub is not None and aabb_overlap(bi, hvsub.bbox, pad=1.8):
                    d_own = min(poly_seg_dist(hvsub.poly, ci.arr[k], ci.arr[k + 1]) for k in range(0, len(ci.arr) - 1))
                    if d_own < 0.70:
                        pen += 450.0
                    elif d_own < 2.0:
                        pen += (2.0 - d_own) * 14.0
                continue
            if aabb_overlap(bi, hbox.bbox, pad=2.0) or aabb_overlap(hi, hbox.bbox, pad=2.0):
                d1 = convex_poly_dist(ci.head_tri, hbox.poly)
                d2 = min(poly_seg_dist(hbox.poly, ci.arr[k], ci.arr[k + 1]) for k in range(len(ci.arr) - 1))
                dm = min(d1, d2)
                if dm < 0.5:
                    pen += 380.0
                elif dm < 2.2:
                    pen += (2.2 - dm) * 12.0

        # Explicit Hs (exempt initial departure from own anchor_h_lbl!)
        for par, hl, pc, pxy, rad in exph_segs:
            is_own_h = (ci.anchor_h_lbl is not None and hl == ci.anchor_h_lbl)
            is_dst_p = (par == dst)
            if is_own_h:
                sub = ci.arr[3:]
            elif is_dst_p:
                sub = ci.arr[:-3]
            elif ci.anchor_h_lbl is None and par == src:
                sub = ci.arr[3:-3]
            else:
                sub = ci.arr
            if len(sub) >= 2 and any(segments_intersect(sub[k], sub[k + 1], pc, pxy) for k in range(len(sub) - 1)):
                pen += 420.0
        for hl, hpoly, hbb in exph_boxes:
            is_own_h = (ci.anchor_h_lbl is not None and hl == ci.anchor_h_lbl)
            if aabb_overlap(bi, hbb, pad=2.0) or aabb_overlap(hi, hbb, pad=2.0):
                d1 = convex_poly_dist(ci.head_tri, hpoly)
                sub_t = ci.arr[3:] if is_own_h else ci.arr
                d2 = min(poly_seg_dist(hpoly, sub_t[k], sub_t[k + 1]) for k in range(len(sub_t) - 1)) if len(sub_t) >= 2 else 99.0
                dm = min(d1, d2)
                if dm < 0.60:
                    pen += 420.0
                elif dm < 2.0:
                    pen += (2.0 - dm) * 12.0

        # Labels
        for lk, (cx, cy, hw, hh) in cur_labels.items():
            lpoly = rect_poly(cx, cy, hw, hh)
            lbb = aabb_from_pts(lpoly)
            if aabb_overlap(bi, lbb, pad=1.8) or aabb_overlap(hi, lbb, pad=1.8):
                d1 = convex_poly_dist(ci.head_tri, lpoly)
                d2 = min(poly_seg_dist(lpoly, ci.arr[k], ci.arr[k + 1]) for k in range(len(ci.arr) - 1))
                if d1 < 0.65:
                    pen += 420.0
                elif d1 < 1.9:
                    pen += (1.9 - d1) * 12.0
                if d2 < 0.55:
                    pen += 320.0
                elif d2 < 1.8:
                    pen += (1.8 - d2) * 9.0

        # Other selected curves
        for cj in others:
            bj = aabb_from_pts(cj.arr)
            hj = aabb_from_pts(cj.head_tri)
            if not aabb_overlap(bi, bj, pad=3.0) and not aabb_overlap(hi, hj, pad=3.0):
                continue
            same_dst = (dst == cj.edge[1])
            if sat_convex_intersect(ci.head_tri, cj.head_tri, pad=HEAD_HARD_PAD) or (
                same_dst and angle_diff_abs(ci.in_angle, cj.in_angle) < math.radians(26.0)
            ):
                pen += 950.0
            else:
                d_hh = convex_poly_dist(ci.head_tri, cj.head_tri)
                if d_hh < HEAD_COMFORT_PAD + 0.4:
                    pen += (HEAD_COMFORT_PAD + 0.4 - d_hh) * 20.0
            d_hs1 = min(poly_seg_dist(ci.head_tri, cj.arr[k], cj.arr[k + 1]) for k in range(len(cj.arr) - 1))
            d_hs2 = min(poly_seg_dist(cj.head_tri, ci.arr[k], ci.arr[k + 1]) for k in range(len(ci.arr) - 1))
            if min(d_hs1, d_hs2) < 0.70:
                pen += 800.0
            elif min(d_hs1, d_hs2) < 2.0:
                pen += (2.0 - min(d_hs1, d_hs2)) * 12.0
            same_src = (src == cj.edge[0])
            shared_p0_close = same_src and (float(np.hypot(ci.arr[0, 0] - cj.arr[0, 0], ci.arr[0, 1] - cj.arr[0, 1])) < 1.5)
            crossed = False
            for m1 in range(len(ci.arr) - 1):
                for m2 in range(len(cj.arr) - 1):
                    if shared_p0_close and m1 == 0 and m2 == 0:
                        continue
                    if segments_intersect(ci.arr[m1], ci.arr[m1 + 1], cj.arr[m2], cj.arr[m2 + 1]):
                        crossed = True
                        break
                if crossed:
                    break
            if crossed:
                pen += cfg.w_shaft_cross * (2.1 if same_src else 1.5)
            pi, pj = (ci.arr[4:-2], cj.arr[4:-2]) if shared_p0_close else (ci.arr[2:-2], cj.arr[2:-2])
            dmin_s = float(np.min(np.hypot(pi[:, None, 0] - pj[None, :, 0], pi[:, None, 1] - pj[None, :, 1])))
            if dmin_s < 2.6:
                pen += (2.6 - dmin_s) * 8.0

        return pen

    cur_curves = list(curves)
    cur_labels = dict(labels)

    # Coordinate polishing over curves (2 passes, strictly monotone crescent moves — zero S-bend twists!)
    polish_moves = [
        (0.88, 0.0), (1.12, 0.0),
        (0.94, 0.0), (1.06, 0.0),
        (1.0, -0.05), (1.0, 0.05),
    ]
    for _ in range(2):
        for i in range(len(cur_curves)):
            others = [cur_curves[j] for j in range(len(cur_curves)) if j != i]
            best_c = cur_curves[i]
            best_e = _single_curve_energy(best_c, others, cur_labels)
            for sc_h, sh_t in polish_moves:
                trial = _rebuild_curve(cur_curves[i], sc_h, sh_t)
                if trial is None:
                    continue
                te = _single_curve_energy(trial, others, cur_labels)
                if te < best_e - 0.5:
                    best_e, best_c = te, trial
            cur_curves[i] = best_c

    # Final micro-polish of carbon/atom labels around final curves & arrowheads!
    all_heavy_map = {k: pts[k] for k in pts if elems[k] != 1}
    adj_heavy_p: Dict[str, List[np.ndarray]] = {k: [] for k in pts}
    for a_b, b_b, _, _ in md.bonds:
        if elems[a_b] != 1 and elems[b_b] != 1:
            adj_heavy_p[a_b].append(pts[b_b])
            adj_heavy_p[b_b].append(pts[a_b])
    exph_traps = [
        (par, hl, pc, pxy, make_wedge_trapezoid(pc, pxy, w1=0.30, w2=1.45))
        for par, hl, pc, pxy, _ in exph_segs
    ]
    for lk in sg.label_targets:
        cx0, cy0, hw, hh = cur_labels[lk]
        p = pts[lk]
        other_pts = [v for ok, v in all_heavy_map.items() if ok != lk]
        nbs_xy = adj_heavy_p.get(lk, [])
        is_term_c = (elems[lk] == 6 and len(nbs_xy) == 1)
        own_het_extra = 3.2 if (elems[lk] != 6 and lk in sg.het_boxes) else 0.0
        ext_dir = None
        if nbs_xy:
            u_sum = np.zeros(2, float)
            for q in nbs_xy:
                dv = q - p
                ln = float(np.hypot(dv[0], dv[1]))
                if ln > 1e-4:
                    u_sum += dv / ln
            un = float(np.hypot(u_sum[0], u_sum[1]))
            if un > 0.15:
                ext_dir = -u_sum / un
        best_xy = (cx0, cy0)

        def _lbl_energy(cx: float, cy: float) -> float:
            lpoly = rect_poly(cx, cy, hw, hh)
            lbb = aabb_from_pts(lpoly)
            dv_p = np.array([cx - p[0], cy - p[1]], dtype=float)
            r_own = float(np.hypot(dv_p[0], dv_p[1]))
            u_d = (dv_p / r_own) if r_own > 1e-6 else np.array([1.0, 0.0])
            gap_est = max(0.0, r_own - own_het_extra - math.hypot(u_d[0] * hw, u_d[1] * hh))
            pen = score_label_static(
                ck=lk,
                p=p,
                elem=elems[lk],
                cx=cx,
                cy=cy,
                hw=hw,
                hh=hh,
                gap=gap_est,
                u_dir=u_d,
                ext_dir=ext_dir,
                is_term_c=is_term_c,
                other_pts=other_pts,
                heavy_bonds=sg.heavy_bonds,
                het_boxes=sg.het_boxes,
                ring_label_boxes=sg.ring_label_boxes,
            )
            for par, hl, pc, pxy, wtrap in exph_traps:
                d = convex_poly_dist(lpoly, wtrap) if wtrap is not None else (poly_seg_dist(lpoly, pc, pxy) - 0.90)
                if d < 0.30:
                    pen += 420.0
                elif d < 1.1:
                    pen += (1.1 - d) * 26.0
            for hl, hpoly, hbb in exph_boxes:
                if aabb_overlap(lbb, hbb, pad=1.6):
                    d = convex_poly_dist(lpoly, hpoly)
                    if d < 0.45:
                        pen += 420.0
                    elif d < 1.5:
                        pen += (1.5 - d) * 24.0
            for olk, (ox, oy, ohw, ohh) in cur_labels.items():
                if olk == lk:
                    continue
                ovx = (hw + ohw + 0.9) - abs(cx - ox)
                ovy = (hh + ohh + 0.7) - abs(cy - oy)
                if ovx > 0 and ovy > 0:
                    pen += 260.0 + min(ovx, ovy) * 28.0
            for cc in cur_curves:
                cbb = aabb_from_pts(cc.arr)
                hbb = aabb_from_pts(cc.head_tri)
                if aabb_overlap(lbb, hbb, pad=2.0):
                    d1 = convex_poly_dist(cc.head_tri, lpoly)
                    if d1 < 0.70:
                        pen += 450.0
                    elif d1 < 2.0:
                        pen += (2.0 - d1) * 18.0
                if aabb_overlap(lbb, cbb, pad=2.0):
                    d2 = min(poly_seg_dist(lpoly, cc.arr[k], cc.arr[k + 1]) for k in range(len(cc.arr) - 1))
                    if d2 < 0.60:
                        pen += 340.0
                    elif d2 < 1.8:
                        pen += (1.8 - d2) * 14.0
            return pen

        best_e = _lbl_energy(cx0, cy0)
        # Always test tight snug slots around target vertex + fine local micro-shift
        for gap in (1.35, 1.95, 2.65, 3.55):
            for ang in range(0, 360, 12):
                th = math.radians(ang)
                u = np.array([math.cos(th), math.sin(th)])
                eff_r = gap + own_het_extra + math.hypot(u[0] * hw, u[1] * hh)
                tx, ty = float(p[0] + eff_r * u[0]), float(p[1] + eff_r * u[1])
                e_t = _lbl_energy(tx, ty)
                if e_t < best_e - 0.3:
                    best_e, best_xy = e_t, (tx, ty)
        cx1, cy1 = best_xy
        for dx in (-0.8, -0.4, 0.0, 0.4, 0.8):
            for dy in (-0.8, -0.4, 0.0, 0.4, 0.8):
                if dx == 0.0 and dy == 0.0:
                    continue
                tx, ty = cx1 + dx, cy1 + dy
                e_t = _lbl_energy(tx, ty)
                if e_t < best_e - 0.3:
                    best_e, best_xy = e_t, (tx, ty)
        cur_labels[lk] = (best_xy[0], best_xy[1], hw, hh)

    return cur_curves, cur_labels


def make_dual_configs(n_min_strict: int, delta_n: int = 4) -> Tuple[DualModeConfig, DualModeConfig]:
    """Build matched Dual Solution configs:
    - Sol 1 (Compact / Minimal-Shortest): N <= n_min_strict, prioritize min count & shortest path
    - Sol 2 (Aesthetic-First / Min-Crossing): N <= n_min_strict + delta_n, prioritize 0 clashes, 0 crossings & beauty
    """
    cfg_sol1 = DualModeConfig(
        mode_name="sol1_compact",
        strict_pinning=True,
        max_edges=n_min_strict,
        w_edge_count=200.0,
        w_chem_pref=10.0,
        w_static_mode="compact",
        w_head_clash=1050.0,
        w_shaft_cross=220.0,
        w_prox=1.8,
        w_label_static=1.0,
        w_label_curve_hit=360.0,
        w_label_head_hit=560.0,
        w_label_label_hit=480.0,
        w_exph_move=18.0,
        w_exph_curve_hit=320.0,
        w_exph_label_hit=360.0,
        w_hub_in2=18.0,
        w_hub_in3=65.0,
        w_hub_out2=8.0,
        w_hub_out3=25.0,
    )
    cfg_sol2 = DualModeConfig(
        mode_name="sol2_aesthetic",
        strict_pinning=True,
        max_edges=n_min_strict + delta_n,
        w_edge_count=14.0,  # Low edge fee -> allows splitting congested hub/crossing into clean outer arcs!
        w_chem_pref=12.0,
        w_static_mode="aesthetic",
        w_head_clash=1500.0,
        w_shaft_cross=440.0,
        w_prox=3.2,
        w_label_static=1.2,
        w_label_curve_hit=540.0,
        w_label_head_hit=800.0,
        w_label_label_hit=640.0,
        w_exph_move=14.0,
        w_exph_curve_hit=560.0,
        w_exph_label_hit=480.0,
        w_hub_in2=55.0,
        w_hub_in3=180.0,
        w_hub_out2=22.0,
        w_hub_out3=75.0,
    )
    return cfg_sol1, cfg_sol2


def audit_baseline_cdxml(sg: SceneGeometry, pm: PinningModel, baseline_cdxml: Path) -> dict:
    """Audit the existing baseline Fig1A CDXML using the EXACT SAME geometric yardstick!"""
    import xml.etree.ElementTree as ET
    root = ET.parse(baseline_cdxml).getroot()
    page = root.find("page")
    md = sg.md

    # Parse fragment heavy nodes & explicit H coordinates from baseline CDXML to align frames
    frag = page.find("fragment")
    # Build mapping from baseline curves to nearest endpoints
    b_curves: List[SolvedCurve] = []
    for crv in page.findall("curve"):
        if crv.attrib.get("ArrowheadHead") != "Full":
            continue
        pts_c = np.array(list(map(float, crv.attrib["CurvePoints"].split()))).reshape(-1, 2)
        if len(pts_c) != 6:
            continue
        # Skip legend arrow (top-right corner)
        W = float(page.attrib.get("Width", "300"))
        if pts_c[0][0] > W - 95 and pts_c[0][1] < 48:
            continue
        s0, c1, c2, s3 = pts_c[0], pts_c[2], pts_c[3], pts_c[4]
        # Match nearest heavy/explicit-H takeoff anchor in sg.md.pts for accurate baseline compliance audit!
        heavy_keys = [k for k in md.pts if md.elems[k] != 1]
        src = min(heavy_keys, key=lambda k: float(np.linalg.norm(md.pts[k] - s0)))
        dst = min(heavy_keys, key=lambda k: float(np.linalg.norm(md.pts[k] - s3)))
        arr = eval_cubic_bezier(s0, c1, c2, s3, n=17)
        arc_len, _ = bezier_metrics(s0, c1, c2, s3, arr)
        L = float(np.linalg.norm(s3 - s0))
        tri = arrowhead_triangle(c2, s3)
        in_ang = math.atan2(s3[1] - md.pts[dst][1], s3[0] - md.pts[dst][0])
        b_curves.append(SolvedCurve((src, dst), s0, c1, c2, s3, arr, tri, arc_len, L, in_ang, 1, start_origin=md.pts[src].copy(), start_anchor_lbl=f"C-{src}", anchor_h_lbl=None))

    # Parse carbon numbers (small non-bold page <t> elements)
    b_labels: Dict[str, Tuple[float, float, float, float]] = {}
    for t in page.findall("t"):
        s_el = t.find("s")
        if s_el is None or not s_el.text:
            continue
        sz = float(s_el.attrib.get("size", "8"))
        bold = (s_el.attrib.get("face") == "1")
        if sz <= 7.5 and not bold:
            txt = s_el.text.strip()
            x, y = map(float, t.attrib["p"].split())
            cy = y - sz * 0.34
            hw = max(1.9, len(txt) * sz * 0.29)
            hh = sz * 0.44
            b_labels[txt] = (x, cy, hw, hh)

    exph_pos = {hl: md.pts[hl].copy() for hl in md.explicit_h_map}
    geom = _audit_solution_geometry(sg, b_curves, b_labels, exph_pos)
    pin = audit_subset_pinning(pm, md.baseline_hmbc)
    return {"pinning": pin, "geom": geom}
