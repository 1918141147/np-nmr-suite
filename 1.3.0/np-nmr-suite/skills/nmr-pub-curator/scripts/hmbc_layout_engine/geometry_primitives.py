"""Module 2 & 3: Precise 2D geometry primitives, SAT arrowhead collision,
multi-slot asymmetric Bezier curve candidates, explicit-H micro-adjustment candidates,
and carbon numbering slot candidates.
"""
from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "2")

import numpy as np

from .mol_loader import MoleculeData, load_molecule

# ACS Document 1996 / JACS-style calibrated visual sizes (in pt)
HEAD_LEN_PT = 3.20       # Conservative true visual arrowhead length (HeadSize=295)
HEAD_HALF_W_PT = 1.25    # Conservative half-width of triangular arrowhead wings
HEAD_HARD_PAD = 0.55     # Hard safety padding around arrowhead triangle
HEAD_COMFORT_PAD = 1.45  # Comfort breathing clearance around arrowhead
BOND_SPACING_PT = 2.59   # 18% of 14.4 pt
NUM_FONT_PT = 5.8


# ==============================================================================
# Fast 2D Computational Geometry Helpers (Zero-Allocation Scalar Core + AABB)
# ==============================================================================
def _pt_seg_dist_xy(px: float, py: float, ax: float, ay: float, bx: float, by: float) -> float:
    vx = bx - ax
    vy = by - ay
    l2 = vx * vx + vy * vy
    if l2 < 1e-12:
        return math.hypot(px - ax, py - ay)
    t = ((px - ax) * vx + (py - ay) * vy) / l2
    if t < 0.0:
        t = 0.0
    elif t > 1.0:
        t = 1.0
    return math.hypot(px - (ax + t * vx), py - (ay + t * vy))


def pt_seg_dist(p: np.ndarray, a: np.ndarray, b: np.ndarray) -> float:
    return _pt_seg_dist_xy(float(p[0]), float(p[1]), float(a[0]), float(a[1]), float(b[0]), float(b[1]))


def _segments_intersect_xy(
    p1x: float, p1y: float, p2x: float, p2y: float,
    q1x: float, q1y: float, q2x: float, q2y: float,
) -> bool:
    p_xhi = p1x if p1x >= p2x else p2x
    p_xlo = p2x if p1x >= p2x else p1x
    q_xhi = q1x if q1x >= q2x else q2x
    q_xlo = q2x if q1x >= q2x else q1x
    if p_xhi < q_xlo or q_xhi < p_xlo:
        return False
    p_yhi = p1y if p1y >= p2y else p2y
    p_ylo = p2y if p1y >= p2y else p1y
    q_yhi = q1y if q1y >= q2y else q2y
    q_ylo = q2y if q1y >= q2y else q1y
    if p_yhi < q_ylo or q_yhi < p_ylo:
        return False

    qdx = q2x - q1x
    qdy = q2y - q1y
    pdx = p2x - p1x
    pdy = p2y - p1y
    d1 = qdx * (p1y - q1y) - qdy * (p1x - q1x)
    d2 = qdx * (p2y - q1y) - qdy * (p2x - q1x)
    d3 = pdx * (q1y - p1y) - pdy * (q1x - p1x)
    d4 = pdx * (q2y - p1y) - pdy * (q2x - p1x)
    if ((d1 > 0.0 and d2 < 0.0) or (d1 < 0.0 and d2 > 0.0)) and ((d3 > 0.0 and d4 < 0.0) or (d3 < 0.0 and d4 > 0.0)):
        return True
    eps = 1e-7
    if abs(d1) < eps and q_xlo - eps <= p1x <= q_xhi + eps and q_ylo - eps <= p1y <= q_yhi + eps:
        return True
    if abs(d2) < eps and q_xlo - eps <= p2x <= q_xhi + eps and q_ylo - eps <= p2y <= q_yhi + eps:
        return True
    if abs(d3) < eps and p_xlo - eps <= q1x <= p_xhi + eps and p_ylo - eps <= q1y <= p_yhi + eps:
        return True
    if abs(d4) < eps and p_xlo - eps <= q2x <= p_xhi + eps and p_ylo - eps <= q2y <= p_yhi + eps:
        return True
    return False


def segments_intersect(p1: np.ndarray, p2: np.ndarray, q1: np.ndarray, q2: np.ndarray) -> bool:
    """Proper/improper 2D segment intersection with fast AABB guard."""
    return _segments_intersect_xy(
        float(p1[0]), float(p1[1]), float(p2[0]), float(p2[1]),
        float(q1[0]), float(q1[1]), float(q2[0]), float(q2[1]),
    )


def _seg_seg_dist_xy(
    p1x: float, p1y: float, p2x: float, p2y: float,
    q1x: float, q1y: float, q2x: float, q2y: float,
) -> float:
    if _segments_intersect_xy(p1x, p1y, p2x, p2y, q1x, q1y, q2x, q2y):
        return 0.0
    d1 = _pt_seg_dist_xy(p1x, p1y, q1x, q1y, q2x, q2y)
    d2 = _pt_seg_dist_xy(p2x, p2y, q1x, q1y, q2x, q2y)
    d3 = _pt_seg_dist_xy(q1x, q1y, p1x, p1y, p2x, p2y)
    d4 = _pt_seg_dist_xy(q2x, q2y, p1x, p1y, p2x, p2y)
    if d2 < d1:
        d1 = d2
    if d3 < d1:
        d1 = d3
    if d4 < d1:
        d1 = d4
    return d1


def seg_seg_dist(p1: np.ndarray, p2: np.ndarray, q1: np.ndarray, q2: np.ndarray) -> float:
    return _seg_seg_dist_xy(
        float(p1[0]), float(p1[1]), float(p2[0]), float(p2[1]),
        float(q1[0]), float(q1[1]), float(q2[0]), float(q2[1]),
    )


def aabb_from_pts(arr: np.ndarray) -> Tuple[float, float, float, float]:
    return (float(arr[:, 0].min()), float(arr[:, 0].max()), float(arr[:, 1].min()), float(arr[:, 1].max()))


def aabb_overlap(b1: Tuple[float, float, float, float], b2: Tuple[float, float, float, float], pad: float = 0.0) -> bool:
    return not (
        b1[1] + pad < b2[0]
        or b2[1] + pad < b1[0]
        or b1[3] + pad < b2[2]
        or b2[3] + pad < b1[2]
    )


def rect_poly(cx: float, cy: float, hw: float, hh: float) -> np.ndarray:
    return np.array(
        [[cx - hw, cy - hh], [cx + hw, cy - hh], [cx + hw, cy + hh], [cx - hw, cy + hh]],
        dtype=float,
    )


def _sat_convex_intersect_lists(p1_pts: List[List[float]], p2_pts: List[List[float]], pad: float = 0.0) -> bool:
    for poly in (p1_pts, p2_pts):
        n = len(poly)
        for i in range(n):
            a = poly[i]
            b = poly[(i + 1) % n]
            ex = b[0] - a[0]
            ey = b[1] - a[1]
            ln = math.hypot(ex, ey)
            if ln < 1e-9:
                continue
            nx_a = -ey / ln
            ny_a = ex / ln
            lo1 = 1e18
            hi1 = -1e18
            for pt in p1_pts:
                v = pt[0] * nx_a + pt[1] * ny_a
                if v < lo1:
                    lo1 = v
                if v > hi1:
                    hi1 = v
            lo2 = 1e18
            hi2 = -1e18
            for pt in p2_pts:
                v = pt[0] * nx_a + pt[1] * ny_a
                if v < lo2:
                    lo2 = v
                if v > hi2:
                    hi2 = v
            if hi1 + pad < lo2 or hi2 + pad < lo1:
                return False
    return True


def sat_convex_intersect(poly1: np.ndarray, poly2: np.ndarray, pad: float = 0.0) -> bool:
    """Exact 2D Separating Axis Theorem test for two convex polygons with optional inflation pad."""
    return _sat_convex_intersect_lists(poly1.tolist(), poly2.tolist(), pad=pad)


def convex_poly_dist(poly1: np.ndarray, poly2: np.ndarray) -> float:
    """Exact Euclidean distance between two convex polygons (0.0 if intersecting)."""
    p1_pts = poly1.tolist()
    p2_pts = poly2.tolist()
    if _sat_convex_intersect_lists(p1_pts, p2_pts, pad=0.0):
        return 0.0
    dmin = 1e9
    n1 = len(p1_pts)
    n2 = len(p2_pts)
    for i in range(n1):
        a1 = p1_pts[i]
        a2 = p1_pts[(i + 1) % n1]
        a1x, a1y, a2x, a2y = a1[0], a1[1], a2[0], a2[1]
        for j in range(n2):
            b1 = p2_pts[j]
            b2 = p2_pts[(j + 1) % n2]
            d = _seg_seg_dist_xy(a1x, a1y, a2x, a2y, b1[0], b1[1], b2[0], b2[1])
            if d < dmin:
                dmin = d
    return dmin


def poly_seg_dist(poly: np.ndarray, a: np.ndarray, b: np.ndarray) -> float:
    """Exact Euclidean distance between a convex polygon and a line segment."""
    p_pts = poly.tolist()
    ax, ay = float(a[0]), float(a[1])
    bx, by = float(b[0]), float(b[1])
    if _sat_convex_intersect_lists(p_pts, [[ax, ay], [bx, by]], pad=0.0):
        return 0.0
    dmin = 1e9
    n = len(p_pts)
    for i in range(n):
        c1 = p_pts[i]
        c2 = p_pts[(i + 1) % n]
        d = _seg_seg_dist_xy(c1[0], c1[1], c2[0], c2[1], ax, ay, bx, by)
        if d < dmin:
            dmin = d
    return dmin


def _polyline_poly_dist(
    arr: np.ndarray,
    poly: np.ndarray,
    poly_bbox: Tuple[float, float, float, float],
    pad: float = 2.4,
) -> float:
    """Exact min distance from polyline `arr` to convex `poly` whenever within `pad` (lossless AABB segment filter)."""
    px0, px1, py0, py1 = poly_bbox[0] - pad, poly_bbox[1] + pad, poly_bbox[2] - pad, poly_bbox[3] + pad
    p_pts = poly.tolist()
    pts_a = arr.tolist()
    dmin = 99.0
    n_p = len(p_pts)
    for k in range(len(pts_a) - 1):
        ax, ay = pts_a[k][0], pts_a[k][1]
        bx, by = pts_a[k + 1][0], pts_a[k + 1][1]
        if (ax if ax >= bx else bx) < px0 or (bx if ax >= bx else ax) > px1:
            continue
        if (ay if ay >= by else by) < py0 or (by if ay >= by else ay) > py1:
            continue
        if _sat_convex_intersect_lists(p_pts, [[ax, ay], [bx, by]], pad=0.0):
            return 0.0
        for i in range(n_p):
            c1 = p_pts[i]
            c2 = p_pts[(i + 1) % n_p]
            d = _seg_seg_dist_xy(c1[0], c1[1], c2[0], c2[1], ax, ay, bx, by)
            if d < dmin:
                dmin = d
    return dmin


def point_in_poly(pt: np.ndarray, poly: np.ndarray) -> bool:
    """Ray-casting point-in-polygon test."""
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


def angle_diff_abs(a: float, b: float) -> float:
    """Shortest unsigned angular difference in radians [0, pi]."""
    d = (a - b + math.pi) % (2.0 * math.pi) - math.pi
    return abs(d)


def eval_cubic_bezier(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, n: int = 17) -> np.ndarray:
    t = np.linspace(0.0, 1.0, n)[:, None]
    omt = 1.0 - t
    return (omt ** 3) * p0 + 3.0 * (omt ** 2) * t * p1 + 3.0 * omt * (t ** 2) * p2 + (t ** 3) * p3


def bezier_metrics(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, arr: np.ndarray) -> Tuple[float, float]:
    """Return (arc_length_pt, bend_energy) for a cubic Bezier curve."""
    diffs = np.diff(arr, axis=0)
    seg_lens = np.hypot(diffs[:, 0], diffs[:, 1])
    arc_len = float(seg_lens.sum())
    # Discrete Euler Elastica curvature energy: sum(dtheta^2 / ds)
    bend = 0.0
    if len(diffs) >= 2:
        angs = np.arctan2(diffs[:, 1], diffs[:, 0])
        for i in range(len(angs) - 1):
            dth = (angs[i + 1] - angs[i] + math.pi) % (2.0 * math.pi) - math.pi
            ds = max(0.3, 0.5 * (seg_lens[i] + seg_lens[i + 1]))
            bend += (dth * dth) / ds
    return arc_len, bend


def arrowhead_triangle(p2: np.ndarray, p3: np.ndarray, head_len: float = HEAD_LEN_PT, half_w: float = HEAD_HALF_W_PT) -> np.ndarray:
    """Construct exact isosceles arrowhead triangle [tip, left_wing, right_wing]."""
    te = p3 - p2
    nt = float(np.hypot(te[0], te[1]))
    u = te / nt if nt > 1e-6 else np.array([1.0, 0.0])
    v = np.array([-u[1], u[0]])
    base = p3 - u * head_len
    return np.array([p3, base + v * half_w, base - v * half_w], dtype=float)


def stretch_penalty(arc_len: float, chord_len: float, rho_min: float = 1.06, rho_max: float = 1.26) -> float:
    """Dead-zone stretch energy: zero penalty inside golden comfort band [rho_min, rho_max]."""
    rho = arc_len / max(chord_len, 4.0)
    if rho < rho_min:
        return 40.0 * (rho_min - rho) ** 2
    if rho > rho_max:
        return 25.0 * (rho - rho_max) ** 2
    return 0.0


def is_clean_monotone_arch(
    p0: np.ndarray,
    c1: np.ndarray,
    c2: np.ndarray,
    p3: np.ndarray,
    arr: Optional[np.ndarray] = None,
) -> bool:
    """Strict geometric gate guaranteeing a smooth, single-convex crescent arch:
    - Control points strictly between p0 and p3 along the trimmed chord (0.16 <= t1 < t2 <= 0.84) -> ZERO reverse hook!
    - Control points strictly on the SAME side of chord p0->p3 (h1 * h2 > 0) -> ZERO S-bend!
    - Balanced arch heights (0.45 <= |h1|/|h2| <= 2.25) -> ZERO lopsided kink!
    - Monotone turning angles along sampled curve -> visually clean ChemDraw crescent!
    """
    dv = p3 - p0
    L = float(np.hypot(dv[0], dv[1]))
    if L < 2.2:
        return False
    d = dv / L
    n = np.array([-d[1], d[0]])
    v1 = c1 - p0
    v2 = c2 - p0
    t1 = float(np.dot(v1, d)) / L
    t2 = float(np.dot(v2, d)) / L
    h1 = float(np.dot(v1, n))
    h2 = float(np.dot(v2, n))
    if not (0.16 <= t1 < t2 <= 0.84):
        return False
    if h1 * h2 <= 0.0:
        return False
    ah1, ah2 = abs(h1), abs(h2)
    if min(ah1, ah2) < 0.8:
        return False
    ratio = max(ah1, ah2) / max(1e-6, min(ah1, ah2))
    if ratio > 2.25:
        return False
    # Check sampled curve monotonicity & single-sign curvature
    pts_c = arr if arr is not None else eval_cubic_bezier(p0, c1, c2, p3, n=17)
    # 1. Chord projection strictly non-decreasing (no backward loop)
    proj = (pts_c[:, 0] - p0[0]) * d[0] + (pts_c[:, 1] - p0[1]) * d[1]
    if float(np.min(np.diff(proj))) < -0.15:
        return False
    # 2. Consistent turning sign (cross products of consecutive tangent vectors all same sign!)
    segs = np.diff(pts_c, axis=0)
    crosses = segs[:-1, 0] * segs[1:, 1] - segs[:-1, 1] * segs[1:, 0]
    if float(crosses.max()) > 1e-4 and float(crosses.min()) < -1e-4:
        return False
    return True


def _ellipse_takeoff_radius(u_dir: np.ndarray, rx: float, ry: float) -> float:
    """Smooth elliptical rim distance along unit direction u_dir (snug, non-touching clearance around single 'H')."""
    ux, uy = float(u_dir[0]), float(u_dir[1])
    denom = math.hypot(ry * ux, rx * uy)
    if denom < 1e-9:
        return min(rx, ry)
    return (rx * ry) / denom


# ==============================================================================
# Molecular Scene Obstacles & Candidates
# ==============================================================================
@dataclass
class BondSegment:
    a_lbl: str
    b_lbl: str
    p1: np.ndarray
    p2: np.ndarray
    radius: float  # Capsule half-width in pt (used by HMBC curve obstacle avoidance)
    is_explicit_h: bool = False
    is_double_inner: bool = False
    bond_kind: str = "single"  # 'single', 'cosy', 'wedge', 'double_inner' (used for exact visual label clearance)
    vis_poly: Optional[np.ndarray] = None  # Exact tapered trapezoid for wedges
    bbox: Tuple[float, float, float, float] = (0.0, 0.0, 0.0, 0.0)

    def __post_init__(self):
        x1, y1 = float(self.p1[0]), float(self.p1[1])
        x2, y2 = float(self.p2[0]), float(self.p2[1])
        r = self.radius
        self.bbox = (min(x1, x2) - r, max(x1, x2) + r, min(y1, y2) - r, max(y1, y2) + r)


def make_wedge_trapezoid(p1: np.ndarray, p2: np.ndarray, w1: float = 0.32, w2: float = 1.65) -> Optional[np.ndarray]:
    """Exact rendered ChemDraw wedge/hash trapezoid from narrow tip p1 to wide butt p2."""
    dv = p2 - p1
    L = float(np.hypot(dv[0], dv[1]))
    if L < 1e-4:
        return None
    perp = np.array([-dv[1] / L, dv[0] / L])
    return np.array([p1 - perp * w1, p1 + perp * w1, p2 + perp * w2, p2 - perp * w2], dtype=float)


def label_visual_bond_dist(lpoly: np.ndarray, hb: BondSegment) -> float:
    """Exact visual clearance (pt) from a carbon/atom number box to the true rendered stroke/trapezoid of a bond."""
    if hb.bond_kind == "wedge" and hb.vis_poly is not None:
        return convex_poly_dist(lpoly, hb.vis_poly)
    vis_r = 0.95 if hb.bond_kind == "cosy" else 0.38
    return poly_seg_dist(lpoly, hb.p1, hb.p2) - vis_r


def score_label_static(
    ck: str,
    p: np.ndarray,
    elem: int,
    cx: float,
    cy: float,
    hw: float,
    hh: float,
    gap: float,
    u_dir: np.ndarray,
    ext_dir: Optional[np.ndarray],
    is_term_c: bool,
    other_pts: List[np.ndarray],
    heavy_bonds: List[BondSegment],
    het_boxes: Dict[str, "TextBox"],
    ring_label_boxes: List["TextBox"],
) -> float:
    """Unified static accuracy & clearance cost for carbon/atom numbering (used by both MILP and Stage-2 polish)."""
    lpoly = rect_poly(cx, cy, hw, hh)
    lbox = aabb_from_pts(lpoly)

    # 1. Exact visual bond / tapered-wedge clearance (never inflated by curve-routing capsules!)
    db = 99.0
    db_wedge = 99.0
    for hb in heavy_bonds:
        if aabb_overlap(lbox, hb.bbox, pad=1.8):
            d_cur = label_visual_bond_dist(lpoly, hb)
            if d_cur < db:
                db = d_cur
            if hb.bond_kind == "wedge" and d_cur < db_wedge:
                db_wedge = d_cur
    bond_hit_pen = (
        max(0.0, 0.90 - db) * 26.0
        + (300.0 if db <= 0.15 else 0.0)
        + (420.0 if db_wedge <= 0.25 else 0.0)
    )

    # 2. Heteroatom text box clearance (lossless AABB filter: penalty only fires when dh < 1.7 pt)
    dh = 99.0
    for hk, hb in het_boxes.items():
        if hk != ck and aabb_overlap(lbox, hb.bbox, pad=1.8):
            d_cur = convex_poly_dist(lpoly, hb.poly)
            if d_cur < dh:
                dh = d_cur
    het_hit_pen = max(0.0, 1.7 - dh) * 20.0 + (260.0 if dh <= 0.35 else 0.0)
    if elem != 6 and ck in het_boxes:
        if aabb_overlap(lbox, het_boxes[ck].bbox, pad=1.1):
            d_own_het = convex_poly_dist(lpoly, het_boxes[ck].poly)
            het_hit_pen += max(0.0, 1.0 - d_own_het) * 32.0 + (280.0 if d_own_het <= 0.25 else 0.0)

    # 3. Ring-label clearance (lossless AABB filter: penalty only fires when dr < 1.6 pt)
    dr = 99.0
    for rb in ring_label_boxes:
        if aabb_overlap(lbox, rb.bbox, pad=1.7):
            d_cur = convex_poly_dist(lpoly, rb.poly)
            if d_cur < dr:
                dr = d_cur
    ring_hit_pen = max(0.0, 1.6 - dr) * 14.0 + (180.0 if dr <= 0.45 else 0.0)

    # 4. Strict Voronoi ownership guard: label MUST stay unambiguously closer to its own atom than any neighbor!
    if len(ck) >= 4:
        # Multi-character substituent tags (e.g. '19-OCH3'): compare nearest-edge distances
        d_self = max(0.1, float(np.hypot(max(0.0, abs(cx - p[0]) - hw), max(0.0, abs(cy - p[1]) - hh))))
        d_other = min(
            (float(np.hypot(max(0.0, abs(cx - q[0]) - hw), max(0.0, abs(cy - q[1]) - hh))) for q in other_pts),
            default=99.0,
        )
    else:
        d_self = float(np.hypot(cx - p[0], cy - p[1]))
        d_other = min((float(np.hypot(cx - q[0], cy - q[1])) for q in other_pts), default=99.0)
    ratio = d_self / max(d_other, 1e-6)
    own_pen = 0.0
    if ratio > 0.72:
        own_pen += (ratio - 0.72) * 36.0
    if ratio >= 0.90:
        own_pen += 320.0 + (ratio - 0.90) * 450.0

    # 5. Calibrated snugness gravity (strong enough to hug target atom, soft enough never to distort HMBC routing!)
    dg = max(0.0, gap - 1.35)
    dist_pen = 5.5 * dg + 1.8 * dg * dg

    # 6. Chemist's natural orientation (methyls at bond tip; ring vertices on outer bisector)
    bis_bonus = 0.0
    back_pen = 0.0
    if ext_dir is not None:
        dot_ext = float(np.dot(u_dir, ext_dir))
        if is_term_c:
            bis_bonus = 6.0 * dot_ext
            if dot_ext < -0.15:
                back_pen = 22.0 + (-0.15 - dot_ext) * 20.0
        else:
            bis_bonus = 2.8 * dot_ext

    return bond_hit_pen + het_hit_pen + ring_hit_pen + own_pen + dist_pen + back_pen - bis_bonus


@dataclass
class TextBox:
    key: str
    cx: float
    cy: float
    hw: float
    hh: float
    poly: np.ndarray
    bbox: Tuple[float, float, float, float]


@dataclass
class ExplicitHCandidate:
    h_lbl: str
    parent_lbl: str
    cand_idx: int
    xy: np.ndarray
    bond_seg: BondSegment
    text_box: TextBox
    move_cost: float  # 0.0 for original position; small cost for micro-shift


@dataclass
class CurveCandidate:
    edge: Tuple[str, str]
    cand_idx: int
    side: int  # +1 or -1
    start_origin: np.ndarray     # True physical departure center (H-u, H-subbox of HO/NH, or C-u)
    start_anchor_lbl: str        # Human-readable physical start anchor (e.g. 'H-3', 'H(NH)', 'C-23')
    anchor_h_lbl: Optional[str]  # Explicit H node label if starting from explicit H (e.g. 'H-3'), else None
    p0: np.ndarray
    p1: np.ndarray
    p2: np.ndarray
    p3: np.ndarray
    arr: np.ndarray  # (N, 2)
    bbox: Tuple[float, float, float, float]
    head_tri: np.ndarray  # (3, 2)
    head_bbox: Tuple[float, float, float, float]
    in_angle: float   # polar angle of P3 relative to dst
    out_angle: float  # polar angle of P0 relative to start_origin
    arc_len: float
    chord_len: float
    stretch_pen: float
    bend_energy: float
    ring_in_frac: float
    outward_score: float  # +1 = arched cleanly outward from molecule/ring, -1 = inward
    n_bond_cross: int
    bond_prox_pen: float
    head_bond_hit: bool
    head_bond_dist: float
    het_hit: bool
    het_prox_pen: float
    atom_prox_pen: float
    ring_lbl_pen: float
    exph_orig_hit: bool  # Whether this curve hits any OTHER explicit H in its original position (for diverse pruning!)
    static_cost_compact: float
    static_cost_aesthetic: float


@dataclass
class LabelCandidate:
    atom_lbl: str
    cand_idx: int
    xy: np.ndarray
    hw: float
    hh: float
    poly: np.ndarray
    bbox: Tuple[float, float, float, float]
    static_cost: float  # Lower = closer to exterior bisector, tighter to vertex, cleaner


@dataclass
class SceneGeometry:
    md: MoleculeData
    canvas_w: float
    canvas_h: float
    mol_center: np.ndarray
    heavy_bonds: List[BondSegment]
    het_boxes: Dict[str, TextBox]        # Full heteroatom boxes (O, N, HO, OH, NH)
    het_h_subboxes: Dict[str, TextBox]   # Isolated 'H' letter sub-box inside HO/OH/NH for true H-anchor takeoff
    het_heavy_subboxes: Dict[str, TextBox]  # Isolated 'O'/'N' letter sub-box inside HO/OH/NH
    het_h_free_x: Dict[str, float]       # +1.0 if H is on right (NH/OH -> left blocked), -1.0 if H is on left (HO -> right blocked)
    parent_to_exph: Dict[str, str]       # e.g. '3' -> 'H-3'
    ring_polys: List[np.ndarray]         # Small rings (3..7 atoms)
    ring_label_boxes: List[TextBox]
    explicit_h_cands: Dict[str, List[ExplicitHCandidate]]
    label_targets: List[str]
    label_cands: Dict[str, List[LabelCandidate]]
    curve_cands: Dict[Tuple[str, str], List[CurveCandidate]]


def _build_heteroatom_box(
    lbl: str, xy: np.ndarray, el: int, nh: int, adj_xy: List[np.ndarray], size_pt: float = 9.8
) -> Tuple[TextBox, Optional[TextBox], Optional[TextBox]]:
    """Build full heteroatom TextBox plus optional isolated H-char and heavy-atom-char sub-boxes for HO/OH/NH."""
    pt_sym = {1: "H", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}
    sym = pt_sym.get(el, "X")
    js = "Center"
    if adj_xy:
        dx_n = float(np.mean([p[0] for p in adj_xy]) - xy[0])
        js = "Right" if dx_n > 3.0 else ("Left" if dx_n < -3.0 else "Center")
    if nh == 0:
        txt = sym
        h_on_left = False
    elif js == "Right":
        txt = f"H{sym}" if nh == 1 else f"H{nh}{sym}"
        h_on_left = True
    else:
        txt = f"{sym}H" if nh == 1 else f"{sym}H{nh}"
        h_on_left = False

    hw = max(3.6, len(txt) * size_pt * 0.34)
    hh = size_pt * 0.45
    cx = float(xy[0])
    if js == "Right":
        cx = float(xy[0]) + 3.5 - hw
    elif js == "Left":
        cx = float(xy[0]) - 3.4 + hw
    cy = float(xy[1])
    poly = rect_poly(cx, cy, hw, hh)
    full_box = TextBox(lbl, cx, cy, hw, hh, poly, aabb_from_pts(poly))

    h_sub = None
    heavy_sub = None
    if el != 1 and nh >= 1 and len(txt) >= 2:
        # Split full text box horizontally into 'H' character half and 'O'/'N' character half!
        sub_hw = max(2.8, hw * 0.48)
        if h_on_left:
            h_cx = cx - hw + sub_hw
            hv_cx = cx + hw - sub_hw
        else:
            h_cx = cx + hw - sub_hw
            hv_cx = cx - hw + sub_hw
        h_poly = rect_poly(h_cx, cy, sub_hw, hh)
        hv_poly = rect_poly(hv_cx, cy, sub_hw, hh)
        h_sub = TextBox(f"H({lbl})", h_cx, cy, sub_hw, hh, h_poly, aabb_from_pts(h_poly))
        heavy_sub = TextBox(f"Heavy({lbl})", hv_cx, cy, sub_hw, hh, hv_poly, aabb_from_pts(hv_poly))
    return full_box, h_sub, heavy_sub


def _trim_ray_outside_box(origin: np.ndarray, u_dir: np.ndarray, base_r: float, box: Optional[TextBox], extra: float = 1.6) -> float:
    """Return radial distance along unit vector u_dir from origin that clears both base_r and optional TextBox."""
    r = base_r
    if box is None:
        return r
    # Ray-AABB exit distance from origin along u_dir
    xmin, xmax, ymin, ymax = box.bbox
    xmin -= extra
    xmax += extra
    ymin -= extra
    ymax += extra
    tx_hi = (xmax - origin[0]) / u_dir[0] if abs(u_dir[0]) > 1e-8 else 1e9
    tx_lo = (xmin - origin[0]) / u_dir[0] if abs(u_dir[0]) > 1e-8 else -1e9
    if tx_lo > tx_hi:
        tx_lo, tx_hi = tx_hi, tx_lo
    ty_hi = (ymax - origin[1]) / u_dir[1] if abs(u_dir[1]) > 1e-8 else 1e9
    ty_lo = (ymin - origin[1]) / u_dir[1] if abs(u_dir[1]) > 1e-8 else -1e9
    if ty_lo > ty_hi:
        ty_lo, ty_hi = ty_hi, ty_lo
    t_exit = min(tx_hi, ty_hi)
    if t_exit > 0 and max(tx_lo, ty_lo) <= t_exit:
        r = max(r, t_exit)
    return min(r, 11.5)


def build_scene_geometry(
    md: MoleculeData,
    eligible_edges: List[Tuple[str, str]],
    allow_explicit_h_adjust: bool = True,
    max_curve_cands: int = 10,
    max_label_cands: int = 8,
    show_ring_labels: bool = True,
) -> SceneGeometry:
    pts = md.pts
    elems = md.elems
    all_xy = np.array(list(pts.values()))
    max_x = float(all_xy[:, 0].max())
    max_y = float(all_xy[:, 1].max())
    canvas_w = max_x + 74.0
    canvas_h = max_y + 44.0
    heavy_pts_arr = np.array([pts[k] for k in pts if elems[k] != 1])
    mol_center = np.mean(heavy_pts_arr, axis=0)

    # Adjacency map (heavy atoms only for bond geometry & rings)
    adj_heavy: Dict[str, List[np.ndarray]] = {k: [] for k in pts}
    for a, b, _, _ in md.bonds:
        if elems[a] != 1 and elems[b] != 1:
            adj_heavy[a].append(pts[b])
            adj_heavy[b].append(pts[a])

    # Small rings (3..7 atoms) for ring-interior protection and double-bond offset
    ring_polys: List[np.ndarray] = []
    ring_atom_sets: List[Set[str]] = []
    for r_idx_tuple in md.mol.GetRingInfo().AtomRings():
        if 3 <= len(r_idx_tuple) <= 7:
            rlbls = [md.mol.GetAtomWithIdx(i).GetProp("jnp") for i in r_idx_tuple]
            rxy = np.array([pts[l] for l in rlbls if l in pts], dtype=float)
            if len(rxy) >= 3:
                ring_polys.append(rxy)
                ring_atom_sets.append(set(rlbls))

    # Ring label boxes (A, B, C, D, E, F...) — only active when preset displays ring letters (e.g. JACS风)
    ring_label_boxes: List[TextBox] = []
    if show_ring_labels:
        for rlbl, members in md.ring_labels.items():
            valid = [pts[m] for m in members if m in pts]
            if valid:
                ctr = np.mean(valid, axis=0)
                poly = rect_poly(float(ctr[0]), float(ctr[1]), 5.0, 5.4)
                ring_label_boxes.append(TextBox(f"RING_{rlbl}", float(ctr[0]), float(ctr[1]), 5.0, 5.4, poly, aabb_from_pts(poly)))

    # Heavy heteroatom text boxes + isolated H-char sub-boxes for HO/OH/NH + user superatom boxes (OMe, OTBS, etc.)
    het_boxes: Dict[str, TextBox] = {}
    het_h_subboxes: Dict[str, TextBox] = {}
    het_heavy_subboxes: Dict[str, TextBox] = {}
    het_h_free_x: Dict[str, float] = {}
    for k, xy in pts.items():
        if k in md.superatom_boxes:
            sb = md.superatom_boxes[k]
            sxy = sb["xy"]
            spoly = rect_poly(float(sxy[0]), float(sxy[1]), sb["hw"], sb["hh"])
            het_boxes[k] = TextBox(k, float(sxy[0]), float(sxy[1]), sb["hw"], sb["hh"], spoly, aabb_from_pts(spoly))
            continue
        if elems[k] not in (1, 6):
            fb, hsub, hvsub = _build_heteroatom_box(k, xy, elems[k], md.nhyds.get(k, 0), adj_heavy.get(k, []))
            het_boxes[k] = fb
            if hsub is not None and hvsub is not None:
                het_h_subboxes[k] = hsub
                het_heavy_subboxes[k] = hvsub
                # +1.0 if H is on the right of N/O (NH, OH); -1.0 if H is on the left (HO)
                het_h_free_x[k] = 1.0 if hsub.cx >= hvsub.cx else -1.0

    parent_to_exph: Dict[str, str] = {par: hl for hl, par in md.explicit_h_map.items()}

    # Build heavy bond segments (including accurate double-bond second rail!)
    heavy_bonds: List[BondSegment] = []
    for a, b, ord_s, disp in md.bonds:
        if elems[a] == 1 or elems[b] == 1:
            continue
        is_cosy = frozenset((a, b)) in md.cosy_bonds
        is_wedge = disp in ("WedgeBegin", "WedgedHashBegin")
        rad = 1.95 if (is_cosy or is_wedge) else 1.15
        # COSY bonds render as solid Bold lines (overriding stereo wedges/hashes), so treat them visually as 'cosy'
        bkind = "cosy" if is_cosy else ("wedge" if is_wedge else "single")
        p1, p2 = pts[a], pts[b]
        wpoly = make_wedge_trapezoid(p1, p2) if (is_wedge and not is_cosy) else None
        heavy_bonds.append(
            BondSegment(a, b, p1, p2, rad, is_explicit_h=False, is_double_inner=False, bond_kind=bkind, vis_poly=wpoly)
        )
        if ord_s == "2":
            dv = p2 - p1
            L = float(np.hypot(dv[0], dv[1]))
            if L > 1e-3:
                u = dv / L
                perp = np.array([-u[1], u[0]])
                # Find enclosing small ring center if cyclic double bond
                rc = None
                for r_set, r_poly in zip(ring_atom_sets, ring_polys):
                    if a in r_set and b in r_set:
                        rc = np.mean(r_poly, axis=0)
                        break
                if rc is not None:
                    sgn = 1.0 if float(np.dot(rc - 0.5 * (p1 + p2), perp)) > 0 else -1.0
                    off = sgn * BOND_SPACING_PT * perp
                    heavy_bonds.append(
                        BondSegment(a, b, p1 + off + u * 2.0, p2 + off - u * 2.0, 1.0, False, True, bond_kind="double_inner")
                    )
                else:
                    off = 0.5 * BOND_SPACING_PT * perp
                    heavy_bonds[-1] = BondSegment(a, b, p1 + off, p2 + off, 1.05, False, False, bond_kind=bkind)
                    heavy_bonds.append(BondSegment(a, b, p1 - off, p2 - off, 1.05, False, True, bond_kind="double_inner"))

    # Build explicit-H micro-adjustment candidates (preserve stereo Wedge/Dash & never cross heavy bonds!)
    explicit_h_cands: Dict[str, List[ExplicitHCandidate]] = {}
    for h_lbl, parent_lbl in sorted(md.explicit_h_map.items()):
        p_c = pts[parent_lbl]
        p_h0 = pts[h_lbl]
        v0 = p_h0 - p_c
        L0 = float(np.hypot(v0[0], v0[1]))
        phi0 = math.atan2(v0[1], v0[0])

        # Determine safe angular corridor around phi0 between adjacent heavy bonds of parent_lbl
        nb_angs = [math.atan2(q[1] - p_c[1], q[0] - p_c[0]) for q in adj_heavy.get(parent_lbl, [])]

        def min_sep_to_heavy_bonds(ang: float) -> float:
            return min((angle_diff_abs(ang, na) for na in nb_angs), default=math.pi)

        trials = [(0.0, 1.00, 0.0)]
        if allow_explicit_h_adjust:
            trials.extend([
                (0.0, 0.88, 1.2),
                (11.0, 0.94, 1.8),
                (-11.0, 0.94, 1.8),
                (16.0, 0.88, 2.8),
                (-16.0, 0.88, 2.8),
            ])
        cands_h: List[ExplicitHCandidate] = []
        for cidx, (ddeg, scale, mcost) in enumerate(trials):
            if cidx == 0:
                # Candidate 0 is ALWAYS exact unaltered template position (never clamp original H bond length!)
                xy_new = p_h0.copy()
                L_new = L0
            else:
                ang = phi0 + math.radians(ddeg)
                if min_sep_to_heavy_bonds(ang) < math.radians(22.0):
                    continue
                L_new = max(9.6, min(14.5, L0 * scale))
                xy_new = p_c + L_new * np.array([math.cos(ang), math.sin(ang)])
            tbox, _, _ = _build_heteroatom_box(h_lbl, xy_new, 1, 0, [p_c], size_pt=8.2)
            # Reject micro-shifted H that collides with non-incident heavy bonds or heavy atoms
            if cidx > 0:
                bad = False
                for hb in heavy_bonds:
                    if hb.a_lbl == parent_lbl or hb.b_lbl == parent_lbl:
                        continue
                    if poly_seg_dist(tbox.poly, hb.p1, hb.p2) < hb.radius + 1.0:
                        bad = True
                        break
                    if seg_seg_dist(p_c + 2.0 * (xy_new - p_c) / L_new, xy_new, hb.p1, hb.p2) < hb.radius + 0.8:
                        bad = True
                        break
                if bad:
                    continue
                for ok, oxy in pts.items():
                    if ok in (h_lbl, parent_lbl) or elems[ok] == 1:
                        continue
                    if float(np.hypot(xy_new[0] - oxy[0], xy_new[1] - oxy[1])) < 5.5:
                        bad = True
                        break
                if bad:
                    continue
            bseg = BondSegment(parent_lbl, h_lbl, p_c, xy_new, 1.80, is_explicit_h=True)
            cands_h.append(ExplicitHCandidate(h_lbl, parent_lbl, len(cands_h), xy_new, bseg, tbox, mcost))
        explicit_h_cands[h_lbl] = cands_h

    # Original explicit-H boxes & bonds for pre-screening outer bypass arcs during candidate selection!
    orig_exph_info = {
        hl: (cands[0].parent_lbl, cands[0].bond_seg, cands[0].text_box)
        for hl, cands in explicit_h_cands.items()
        if cands
    }

    # Generate multi-slot asymmetric Bezier curve candidates for every eligible HMBC edge
    all_heavy_nodes = [(k, pts[k]) for k in pts if elems[k] != 1]
    ring_poly_items = [(rp, aabb_from_pts(rp)) for rp in ring_polys]

    def _make_curve_candidate(
        src: str,
        dst: str,
        side: int,
        kappa: float,
        skew: float,
        tip_bias: float,
    ) -> Optional[CurveCandidate]:
        # v5 Chemically-Accurate & Guaranteed Smooth Crescent Construction:
        # Step 1: Resolve true physical start center (explicit H / H-subbox of HO/NH / implicit C)
        anchor_h_lbl: Optional[str] = parent_to_exph.get(src)
        start_kind = "carbon"
        if anchor_h_lbl is not None and anchor_h_lbl in orig_exph_info:
            p_u = pts[anchor_h_lbl]
            start_box = orig_exph_info[anchor_h_lbl][2]
            start_anchor_lbl = anchor_h_lbl
            start_kind = "explicit_h"
        elif src in het_h_subboxes:
            hsub = het_h_subboxes[src]
            p_u = np.array([hsub.cx, hsub.cy], dtype=float)
            start_box = hsub
            start_anchor_lbl = hsub.key
            start_kind = "het_h"
        else:
            p_u = pts[src]
            start_box = het_boxes.get(src)
            start_anchor_lbl = f"C-{src}" if elems[src] == 6 else src
            start_kind = "het_other" if elems[src] != 6 else "carbon"

        p_v = pts[dst]
        dv = p_v - p_u
        L = float(np.hypot(dv[0], dv[1]))
        if L < 4.5:
            return None
        d_hat = dv / L
        n_hat = np.array([-d_hat[1], d_hat[0]]) * float(side)

        # Step 2: Determine departure & arrival unit rays FIRST using desired arch takeoff angle,
        # so trimmed endpoints p0, p3 sit snugly around H / target C!
        # Gentle takeoff elevation angle scales naturally with kappa (6..62 deg, supports sleek shallow fan arcs!)
        dep_elev = math.atan(max(0.10, min(1.55, 2.0 * kappa * (1.0 - 0.25 * tip_bias))))
        arr_elev = math.atan(max(0.10, min(1.55, 2.0 * kappa * (1.0 + 0.25 * tip_bias))))
        u_start = math.cos(dep_elev) * d_hat + math.sin(dep_elev) * n_hat
        u_end_out = -math.cos(arr_elev) * d_hat + math.sin(arr_elev) * n_hat

        # v8 Party-Wall No-Fly Rule: unified crisp H-roof anchor (0.08*fx) so twin NH arrows start TOGETHER like C-8',
        # plus outer free-side ("east window", 0.85*fx) slot when skew < -0.10!
        if start_kind == "het_h" and src in het_h_free_x:
            fx = het_h_free_x[src]
            ux, uy = float(u_start[0]), float(u_start[1])
            if ux * fx < 0.06:
                vy_sign = 1.0 if (uy > 0.15 or (abs(uy) <= 0.15 and n_hat[1] >= 0.0)) else -1.0
                if skew < -0.10:
                    # Outer free-side ("east window") takeoff slot
                    new_ux = 0.85 * fx
                else:
                    # Unified crisp roof/floor anchor cleanly over H center (never stepping onto adjacent N/O)
                    new_ux = 0.08 * fx
                new_uy = vy_sign * math.sqrt(max(0.01, 1.0 - new_ux * new_ux))
                u_start = np.array([new_ux, new_uy], dtype=float)

        # Snug, non-touching ellipse clearance around single 'H' (~0.95 pt crisp gap!)
        if start_kind == "explicit_h":
            rs = _ellipse_takeoff_radius(u_start, rx=3.50, ry=3.95)
        elif start_kind == "het_h":
            rs = _ellipse_takeoff_radius(u_start, rx=3.90, ry=4.40)
        elif start_kind == "het_other":
            rs = _trim_ray_outside_box(p_u, u_start, 5.2, start_box, extra=1.2)
        else:
            rs = 2.9 if L > 14.0 else 2.2

        base_re = 5.0 if elems[dst] != 6 else (3.0 if L > 14.0 else 2.4)
        re_trim = _trim_ray_outside_box(p_v, u_end_out, base_re, het_boxes.get(dst), extra=1.3)

        # Prevent over-trimming on ultra-short adjacent pairs (never let p0 pass p3!)
        if rs + re_trim >= 0.72 * L:
            scale_r = (0.72 * L) / max(1e-6, rs + re_trim)
            if start_kind in ("explicit_h", "het_h"):
                # Keep H readable without touching glyph center (floor 3.0 pt)
                rs = max(3.0, rs * scale_r)
                re_trim = max(1.8, min(re_trim, 0.78 * L - rs))
            else:
                rs *= scale_r
                re_trim *= scale_r

        p0 = p_u + u_start * rs
        p3 = p_v + u_end_out * re_trim

        # Step 3: Build Bezier control points c1, c2 STRICTLY ON THE TRIMMED CHORD (p0 -> p3)!
        # This mathematically eliminates control points falling behind p0 (t1 < 0) or crossing chord (S-bends)!
        dv_t = p3 - p0
        L_trim = float(np.hypot(dv_t[0], dv_t[1]))
        if L_trim < 3.0:
            return None
        d_t = dv_t / L_trim
        n_t = np.array([-d_t[1], d_t[0]]) * float(side)

        t1 = max(0.22, min(0.40, 0.30 + 0.35 * skew))
        t2 = max(0.60, min(0.78, 0.70 + 0.35 * skew))
        # Arch height scaled cleanly to trimmed span L_trim (bounded 0.7..22.5 pt to support sleek shared-origin fan arcs)
        h_arch = max(0.7, min(22.5, kappa * L_trim * 1.15))
        h1 = max(0.5, h_arch * (1.24 - 0.30 * tip_bias))
        h2 = max(0.5, h_arch * (1.24 + 0.30 * tip_bias))
        c1 = p0 + t1 * dv_t + h1 * n_t
        c2 = p0 + t2 * dv_t + h2 * n_t

        # Verify arrowhead aims clearly toward target carbon p_v (v7: 36 deg unlocks clean bond-avoiding outer arcs!)
        tip_dir = p3 - c2
        aim_dir = p_v - p3
        nt1 = float(np.hypot(tip_dir[0], tip_dir[1]))
        nt2 = float(np.hypot(aim_dir[0], aim_dir[1]))
        if nt1 < 1e-5 or nt2 < 1e-5:
            return None
        cos_aim = float(np.dot(tip_dir, aim_dir) / (nt1 * nt2))
        if cos_aim < math.cos(math.radians(36.0)):
            return None

        arr = eval_cubic_bezier(p0, c1, c2, p3, n=17)
        # Hard Monotone Crescent Gate: ZERO S-bends, ZERO reverse hooks, ZERO kinks!
        if not is_clean_monotone_arch(p0, c1, c2, p3, arr):
            return None

        arc_len, bend_e = bezier_metrics(p0, c1, c2, p3, arr)
        if arc_len > max(2.35 * L_trim, L_trim + 24.0):
            return None
        spen = stretch_penalty(arc_len, L_trim, rho_min=1.04, rho_max=1.28)
        bbox = aabb_from_pts(arr)
        tri = arrowhead_triangle(c2, p3)
        hb_box = aabb_from_pts(tri)
        in_ang = math.atan2(p3[1] - p_v[1], p3[0] - p_v[0])
        out_ang = math.atan2(p0[1] - p_u[1], p0[0] - p_u[0])

        # Evaluate static obstacle interactions
        n_bond_cross = 0
        bond_prox_pen = 0.0
        head_bond_hit = False
        head_bond_dist = 99.0

        # When starting from explicit H-u, heavy bonds on carbon u are NOT incident to p_u (must avoid crossing them!)
        start_heavy_inc = None if anchor_h_lbl is not None else src
        for hb in heavy_bonds:
            if not aabb_overlap(bbox, hb.bbox, pad=2.5) and not aabb_overlap(hb_box, hb.bbox, pad=2.5):
                continue
            inc_dst = (hb.a_lbl == dst or hb.b_lbl == dst)
            inc_src = (start_heavy_inc is not None and (hb.a_lbl == start_heavy_inc or hb.b_lbl == start_heavy_inc))
            incident = inc_dst or inc_src
            if aabb_overlap(hb_box, hb.bbox, pad=2.2):
                if inc_dst:
                    wing_d = seg_seg_dist(tri[1], tri[2], hb.p1, hb.p2) - hb.radius
                    other_end = hb.b_lbl if hb.a_lbl == dst else hb.a_lbl
                    b_ang = math.atan2(pts[other_end][1] - p_v[1], pts[other_end][0] - p_v[0])
                    ang_sep = angle_diff_abs(in_ang, b_ang)
                    if ang_sep < math.radians(17.0) or wing_d < 0.25:
                        head_bond_hit = True
                    head_bond_dist = min(head_bond_dist, max(0.0, wing_d))
                    if wing_d < 1.8:
                        bond_prox_pen += (1.8 - max(0.0, wing_d)) * 4.0
                else:
                    d_hb = poly_seg_dist(tri, hb.p1, hb.p2) - hb.radius
                    if d_hb < 0.45:
                        head_bond_hit = True
                    head_bond_dist = min(head_bond_dist, max(0.0, d_hb))
                    if d_hb < 2.0:
                        bond_prox_pen += (2.0 - max(0.0, d_hb)) * 5.0

            if not aabb_overlap(bbox, hb.bbox, pad=2.3):
                continue
            if not incident:
                crossed = False
                for m_i in range(len(arr) - 1):
                    if segments_intersect(arr[m_i], arr[m_i + 1], hb.p1, hb.p2):
                        crossed = True
                        break
                if crossed:
                    n_bond_cross += 1
                else:
                    dmin = min(pt_seg_dist(q, hb.p1, hb.p2) for q in arr[1:-1]) - hb.radius
                    if dmin < 2.2:
                        bond_prox_pen += (2.2 - max(0.0, dmin)) * 3.8
            else:
                mid_sub = arr[3:-3]
                if len(mid_sub) >= 2:
                    crossed_inc = any(
                        segments_intersect(mid_sub[k], mid_sub[k + 1], hb.p1, hb.p2)
                        for k in range(len(mid_sub) - 1)
                    )
                    if crossed_inc:
                        n_bond_cross += 1
                    dmin_m = min(pt_seg_dist(q, hb.p1, hb.p2) for q in mid_sub) - hb.radius
                    if dmin_m < 1.8:
                        bond_prox_pen += (1.8 - max(0.0, dmin_m)) * 6.0
                # v7 Anti-Bond-Riding Guard: explicitly detect shaft riding along an incident bond near target!
                if inc_dst:
                    tail_pts = arr[-6:-1]
                    n_riding = sum(1 for q in tail_pts if (pt_seg_dist(q, hb.p1, hb.p2) - hb.radius) < 0.55)
                    if n_riding >= 2:
                        head_bond_hit = True
                        bond_prox_pen += n_riding * 22.0

        # Heteroatom text boxes (also protect the O/N half of HO/NH when starting from its H half!)
        het_hit = False
        het_prox_pen = 0.0
        for hk, hbox in het_boxes.items():
            if hk == dst:
                continue
            if hk == src:
                # v6: Check ALL segments including segment 0 (p0 -> arr[1]) so takeoff NEVER touches own N/O glyph!
                hvsub = het_heavy_subboxes.get(src)
                if hvsub is not None and aabb_overlap(bbox, hvsub.bbox, pad=2.1):
                    d_own_hv = _polyline_poly_dist(arr, hvsub.poly, hvsub.bbox, pad=2.1)
                    if d_own_hv < 0.70:
                        het_hit = True
                    elif d_own_hv < 2.0:
                        het_prox_pen += (2.0 - d_own_hv) * 8.0
                continue
            if aabb_overlap(hb_box, hbox.bbox, pad=2.3):
                d_th = convex_poly_dist(tri, hbox.poly)
                if d_th < 0.6:
                    het_hit = True
                elif d_th < 2.2:
                    het_prox_pen += (2.2 - d_th) * 6.0
            if aabb_overlap(bbox, hbox.bbox, pad=2.3):
                d_sh = _polyline_poly_dist(arr, hbox.poly, hbox.bbox, pad=2.3)
                if d_sh < 0.5:
                    het_hit = True
                elif d_sh < 2.2:
                    het_prox_pen += (2.2 - d_sh) * 5.0

        # Check own explicit-H bond (don't loop back through own C-u--H-u!) & pre-screen OTHER original explicit Hs
        exph_orig_hit = False
        for hl, (par_l, hb_h, hbox_h) in orig_exph_info.items():
            if hl == anchor_h_lbl:
                # Own explicit H: only forbid looping back across own H-C wedge or hitting own H with head/midbody
                if len(arr) >= 6 and any(segments_intersect(arr[k], arr[k + 1], hb_h.p1, hb_h.p2) for k in range(3, len(arr) - 1)):
                    n_bond_cross += 1
                continue
            # Other explicit Hs (original position pre-screen so clean bypass arcs survive Top-K pruning!)
            if aabb_overlap(bbox, hbox_h.bbox, pad=1.5) or aabb_overlap(hb_box, hbox_h.bbox, pad=1.5):
                d_st = _polyline_poly_dist(arr, hbox_h.poly, hbox_h.bbox, pad=1.5)
                d_ht = convex_poly_dist(tri, hbox_h.poly) if aabb_overlap(hb_box, hbox_h.bbox, pad=1.5) else 99.0
                if min(d_st, d_ht) < 0.70:
                    exph_orig_hit = True
            if not exph_orig_hit and (aabb_overlap(bbox, hb_h.bbox, pad=1.5) or aabb_overlap(hb_box, hb_h.bbox, pad=1.5)):
                sub_h = arr[3:-3] if par_l == dst else arr
                if len(sub_h) >= 2:
                    if any(segments_intersect(sub_h[k], sub_h[k + 1], hb_h.p1, hb_h.p2) for k in range(len(sub_h) - 1)):
                        exph_orig_hit = True
                    else:
                        d_sb = min(seg_seg_dist(sub_h[k], sub_h[k + 1], hb_h.p1, hb_h.p2) for k in range(len(sub_h) - 1)) - hb_h.radius
                        if d_sb < 0.50:
                            exph_orig_hit = True

        # Non-endpoint heavy atom vertices (when starting from H-u, even carbon u is avoided by mid-body!)
        atom_prox_pen = 0.0
        inner_pts = arr[2:-2]
        for ak, axy in all_heavy_nodes:
            if ak == dst or (anchor_h_lbl is None and ak == src):
                continue
            dmin_a = float(np.min(np.hypot(inner_pts[:, 0] - axy[0], inner_pts[:, 1] - axy[1])))
            if dmin_a < 3.6:
                atom_prox_pen += (3.6 - dmin_a) * 3.5

        # Small-ring interior fraction & ring label boxes (lossless AABB filter)
        in_ring_cnt = 0
        sample_ring = arr[2:-2]
        if ring_poly_items:
            for q in sample_ring:
                qx, qy = float(q[0]), float(q[1])
                if any((rbb[0] <= qx <= rbb[1] and rbb[2] <= qy <= rbb[3] and point_in_poly(q, rp)) for rp, rbb in ring_poly_items):
                    in_ring_cnt += 1
        ring_in_frac = in_ring_cnt / max(1, len(sample_ring))

        ring_lbl_pen = 0.0
        for rbox in ring_label_boxes:
            if aabb_overlap(bbox, rbox.bbox, pad=2.1):
                d_rl = _polyline_poly_dist(arr, rbox.poly, rbox.bbox, pad=2.1)
                if d_rl < 2.0:
                    ring_lbl_pen += (2.0 - d_rl) * 5.5

        # Outward arching flow score relative to molecule center
        mid_pt = arr[len(arr) // 2]
        out_vec = mid_pt - mol_center
        no = float(np.hypot(out_vec[0], out_vec[1]))
        outward_score = float(np.dot(out_vec / no, n_hat)) if no > 1e-4 else 0.0

        static_compact = (
            1.10 * arc_len
            + 1.50 * spen
            + 2.50 * bend_e
            + (480.0 if head_bond_hit else 0.0)
            + (220.0 if het_hit else 0.0)
            + 55.0 * n_bond_cross
            + 1.8 * bond_prox_pen
            + 1.5 * het_prox_pen
            + 1.2 * atom_prox_pen
            + 1.0 * ring_lbl_pen
            + 6.0 * ring_in_frac
        )

        # v7: Elevate head_bond_hit / bond-riding to Tier-1 hard priority (1150 >> crossing 440!)
        static_aesthetic = (
            0.35 * arc_len
            + 1.90 * spen
            + 5.00 * bend_e
            + (1150.0 if head_bond_hit else 0.0)
            + (620.0 if het_hit else 0.0)
            + 240.0 * n_bond_cross
            + 4.5 * bond_prox_pen
            + 4.2 * het_prox_pen
            + 2.4 * atom_prox_pen
            + 3.0 * ring_lbl_pen
            + 32.0 * ring_in_frac
            - 5.0 * outward_score
        )

        return CurveCandidate(
            edge=(src, dst),
            cand_idx=-1,
            side=side,
            start_origin=p_u.copy(),
            start_anchor_lbl=start_anchor_lbl,
            anchor_h_lbl=anchor_h_lbl,
            p0=p0,
            p1=c1,
            p2=c2,
            p3=p3,
            arr=arr,
            bbox=bbox,
            head_tri=tri,
            head_bbox=hb_box,
            in_angle=in_ang,
            out_angle=out_ang,
            arc_len=arc_len,
            chord_len=L_trim,
            stretch_pen=spen,
            bend_energy=bend_e,
            ring_in_frac=ring_in_frac,
            outward_score=outward_score,
            n_bond_cross=n_bond_cross,
            bond_prox_pen=bond_prox_pen,
            head_bond_hit=head_bond_hit,
            head_bond_dist=head_bond_dist,
            het_hit=het_hit,
            het_prox_pen=het_prox_pen,
            atom_prox_pen=atom_prox_pen,
            ring_lbl_pen=ring_lbl_pen,
            exph_orig_hit=exph_orig_hit,
            static_cost_compact=static_compact,
            static_cost_aesthetic=static_aesthetic,
        )

    curve_cands: Dict[Tuple[str, str], List[CurveCandidate]] = {}
    param_grid = [
        (side, kappa, skew, tip_bias)
        for side in (-1, 1)
        for kappa in (0.06, 0.11, 0.18, 0.25, 0.35, 0.46, 0.58, 0.72, 0.86)
        for skew, tip_bias in ((0.0, 0.0), (-0.18, -0.22), (0.18, 0.28))
    ]
    for src, dst in eligible_edges:
        raw_cands: List[CurveCandidate] = []
        for side, kappa, skew, tip_bias in param_grid:
            cc = _make_curve_candidate(src, dst, side, kappa, skew, tip_bias)
            if cc is not None:
                raw_cands.append(cc)
        if not raw_cands:
            continue
        # Ranking key for diverse top-K explicitly rewards clearing original explicit Hs (so 23->7 bypass survives!)
        def _rank_aes(x: CurveCandidate) -> float:
            return x.static_cost_aesthetic + (340.0 if x.exph_orig_hit else 0.0)

        def _rank_comp(x: CurveCandidate) -> float:
            return x.static_cost_compact + (220.0 if x.exph_orig_hit else 0.0)

        def _rank_shallow(x: CurveCandidate) -> float:
            # Rank shallow fan arcs without penalizing their deliberately low stretch ratio!
            return x.static_cost_aesthetic - 1.90 * x.stretch_pen + (340.0 if x.exph_orig_hit else 0.0)

        buckets: Dict[Tuple[int, int], CurveCandidate] = {}
        for cc in sorted(raw_cands, key=_rank_aes):
            bin_ang = int(math.floor((cc.in_angle + math.pi) / math.radians(28.0)))
            bk = (cc.side, bin_ang)
            if bk not in buckets:
                buckets[bk] = cc
        picked = sorted(buckets.values(), key=_rank_aes)
        by_comp = sorted(raw_cands, key=_rank_comp)
        picked_ids = {id(x) for x in picked}
        for cc in by_comp[:3]:
            if id(cc) not in picked_ids:
                picked.append(cc)
                picked_ids.add(id(cc))
        # Always guarantee at least 2 explicit-H-clear curves (if any exist) enter the candidate pool!
        exph_free = sorted([c for c in raw_cands if not c.exph_orig_hit], key=_rank_aes)
        for cc in exph_free[:2]:
            if id(cc) not in picked_ids:
                picked.append(cc)
                picked_ids.add(id(cc))

        # v8/v1.5 Fan-Corridor Preservation: always preserve up to 1 sleek shallow arc per side (arc/chord <= 1.028)
        # Prefer unified H-roof anchor on HO/OH/NH/NH2 so twin arrows fan cleanly even on tilted hand-drawn structures!
        shallow_reserved: List[CurveCandidate] = []
        for s_dir in (1, -1):
            sh_cands = [
                c for c in raw_cands
                if c.side == s_dir and not c.head_bond_hit and not c.het_hit
                and (c.arc_len / max(1e-6, c.chord_len)) <= 1.028
            ]
            if sh_cands:
                if src in het_h_subboxes:
                    h_cx = het_h_subboxes[src].cx
                    roof_sh = [c for c in sh_cands if abs(float(c.p0[0]) - h_cx) <= 1.8]
                    if roof_sh:
                        sh_cands = roof_sh
                best_sh = min(sh_cands, key=_rank_shallow)
                shallow_reserved.append(best_sh)
                if id(best_sh) not in picked_ids:
                    picked.append(best_sh)
                    picked_ids.add(id(best_sh))

        pos_s = sorted([c for c in picked if c.side > 0], key=_rank_aes)
        neg_s = sorted([c for c in picked if c.side < 0], key=_rank_aes)
        final_c: List[CurveCandidate] = []
        half_k = max_curve_cands // 2
        final_c.extend(pos_s[:half_k])
        final_c.extend(neg_s[:half_k])
        final_ids = {id(c) for c in final_c}
        # Guarantee reserved shallow fan heroes survive the max_curve_cands trim!
        for sh_c in shallow_reserved:
            if id(sh_c) not in final_ids:
                if len(final_c) >= max_curve_cands:
                    # Replace the worst-ranked same-side (or overall worst) curve
                    same_idxs = [idx for idx, x in enumerate(final_c) if x.side == sh_c.side]
                    drop_idx = max(same_idxs, key=lambda idx: _rank_aes(final_c[idx])) if same_idxs else len(final_c) - 1
                    final_ids.discard(id(final_c[drop_idx]))
                    final_c[drop_idx] = sh_c
                else:
                    final_c.append(sh_c)
                final_ids.add(id(sh_c))
        rem = [c for c in picked if id(c) not in final_ids]
        rem.sort(key=_rank_aes)
        final_c.extend(rem[: max(0, max_curve_cands - len(final_c))])
        for i_c, cc in enumerate(final_c):
            cc.cand_idx = i_c
        curve_cands[(src, dst)] = final_c

    # Generate carbon numbering candidates (diverse clean slots per atom)
    label_targets = [
        k for k in sorted(pts.keys())
        if elems[k] == 6 or (elems[k] not in (1, 6) and bool(re.match(r"^\d+[']?$", k)))
    ]
    all_heavy_map = {k: pts[k] for k in pts if elems[k] != 1}
    label_cands: Dict[str, List[LabelCandidate]] = {}
    for ck in label_targets:
        p = pts[ck]
        disp_ck = ck.replace("'", "′")
        hw_b = max(1.9, len(disp_ck) * NUM_FONT_PT * 0.29)
        hh_b = NUM_FONT_PT * 0.44
        nbs_xy = adj_heavy.get(ck, [])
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
        other_pts = [v for ok, v in all_heavy_map.items() if ok != ck]
        is_term_c = (elems[ck] == 6 and len(nbs_xy) == 1)
        own_het_extra = 3.2 if (elems[ck] != 6 and ck in het_boxes) else 0.0
        gap_grid = (1.35, 1.95, 2.65, 3.55, 4.55)

        cands_raw: List[Tuple[float, float, LabelCandidate]] = []
        for gap in gap_grid:
            for ang_deg in range(0, 360, 15):
                th = math.radians(ang_deg)
                u_dir = np.array([math.cos(th), math.sin(th)])
                # Exact anisotropic center offset so box edge hugs target vertex at consistent visual gap!
                eff_r = gap + own_het_extra + math.hypot(u_dir[0] * hw_b, u_dir[1] * hh_b)
                cand_xy = p + eff_r * u_dir
                cx, cy = float(cand_xy[0]), float(cand_xy[1])
                poly = rect_poly(cx, cy, hw_b, hh_b)
                lbox = aabb_from_pts(poly)

                static_cost = score_label_static(
                    ck=ck,
                    p=p,
                    elem=elems[ck],
                    cx=cx,
                    cy=cy,
                    hw=hw_b,
                    hh=hh_b,
                    gap=gap,
                    u_dir=u_dir,
                    ext_dir=ext_dir,
                    is_term_c=is_term_c,
                    other_pts=other_pts,
                    heavy_bonds=heavy_bonds,
                    het_boxes=het_boxes,
                    ring_label_boxes=ring_label_boxes,
                )
                lc = LabelCandidate(ck, -1, cand_xy, hw_b, hh_b, poly, lbox, static_cost)
                cands_raw.append((static_cost, th, lc))

        # Pick diverse best slots (at most 1 per 36-deg sector so MILP gets true geometric escape options!)
        cands_raw.sort(key=lambda x: x[0])
        chosen: List[LabelCandidate] = []
        chosen_angs: List[float] = []
        for sc, th, lc in cands_raw:
            if len(chosen) >= max_label_cands:
                break
            if any(angle_diff_abs(th, ca) < math.radians(34.0) for ca in chosen_angs):
                continue
            lc.cand_idx = len(chosen)
            chosen.append(lc)
            chosen_angs.append(th)
        if not chosen:
            lc0 = cands_raw[0][2]
            lc0.cand_idx = 0
            chosen = [lc0]
        label_cands[ck] = chosen

    return SceneGeometry(
        md=md,
        canvas_w=canvas_w,
        canvas_h=canvas_h,
        mol_center=mol_center,
        heavy_bonds=heavy_bonds,
        het_boxes=het_boxes,
        het_h_subboxes=het_h_subboxes,
        het_heavy_subboxes=het_heavy_subboxes,
        het_h_free_x=het_h_free_x,
        parent_to_exph=parent_to_exph,
        ring_polys=ring_polys,
        ring_label_boxes=ring_label_boxes,
        explicit_h_cands=explicit_h_cands,
        label_targets=label_targets,
        label_cands=label_cands,
        curve_cands=curve_cands,
    )


# ==============================================================================
# Pairwise Curve-Curve Collision & Aesthetic Metric Evaluation
# ==============================================================================
def curve_pair_interaction(ci: CurveCandidate, cj: CurveCandidate) -> dict:
    """Compute exact geometric interaction between two curve candidates:
    - head_clash: hard conflict (arrowhead triangles overlap or shared-target angle < 26 deg or head hits shaft)
    - shaft_cross: shaft segments intersect
    - cross_weight: angle- and tip-proximity-weighted crossing penalty (favors 90-deg mid-shaft if unavoidable)
    - braided: shared-target fan order reversed
    - prox_pen: smooth proximity repulsion for breathing room
    """
    res = {
        "head_clash": False,
        "shaft_cross": False,
        "cross_weight": 0.0,
        "braided": False,
        "prox_pen": 0.0,
    }
    if not aabb_overlap(ci.bbox, cj.bbox, pad=3.2):
        return res

    same_dst = (ci.edge[1] == cj.edge[1])
    same_src = (ci.edge[0] == cj.edge[0])

    # 1. Exact SAT Arrowhead-Arrowhead collision + shared-target angular separation floor!
    if aabb_overlap(ci.head_bbox, cj.head_bbox, pad=HEAD_COMFORT_PAD + 0.5):
        if sat_convex_intersect(ci.head_tri, cj.head_tri, pad=HEAD_HARD_PAD):
            res["head_clash"] = True
        else:
            d_hh = convex_poly_dist(ci.head_tri, cj.head_tri)
            if d_hh < HEAD_COMFORT_PAD:
                res["prox_pen"] += (HEAD_COMFORT_PAD - d_hh) * 14.0
    if same_dst and angle_diff_abs(ci.in_angle, cj.in_angle) < math.radians(26.0):
        res["head_clash"] = True

    # 2. Arrowhead-vs-Other-Shaft collision (hard clash if triangle hits shaft!)
    if aabb_overlap(ci.head_bbox, cj.bbox, pad=1.2):
        d_hs1 = min(poly_seg_dist(ci.head_tri, cj.arr[k], cj.arr[k + 1]) for k in range(len(cj.arr) - 1))
        if d_hs1 < 0.75:
            res["head_clash"] = True
        elif d_hs1 < 1.8:
            res["prox_pen"] += (1.8 - d_hs1) * 9.0
    if aabb_overlap(cj.head_bbox, ci.bbox, pad=1.2):
        d_hs2 = min(poly_seg_dist(cj.head_tri, ci.arr[k], ci.arr[k + 1]) for k in range(len(ci.arr) - 1))
        if d_hs2 < 0.75:
            res["head_clash"] = True
        elif d_hs2 < 1.8:
            res["prox_pen"] += (1.8 - d_hs2) * 9.0

    # 3. Shaft-Shaft intersection (v8: never falsely penalize shared-source touching at segment 0!)
    ai, aj = ci.arr, cj.arr
    n_seg_i = len(ai) - 1
    n_seg_j = len(aj) - 1
    shared_p0_close = same_src and (float(np.hypot(ai[0, 0] - aj[0, 0], ai[0, 1] - aj[0, 1])) < 1.5)
    if aabb_overlap(ci.bbox, cj.bbox, pad=0.2):
        best_cw = 0.0
        for m1 in range(n_seg_i):
            p1, p2 = ai[m1], ai[m1 + 1]
            for m2 in range(n_seg_j):
                if shared_p0_close and m1 == 0 and m2 == 0:
                    continue
                q1, q2 = aj[m2], aj[m2 + 1]
                if segments_intersect(p1, p2, q1, q2):
                    res["shaft_cross"] = True
                    vi = p2 - p1
                    vj = q2 - q1
                    ni = float(np.hypot(vi[0], vi[1]))
                    nj = float(np.hypot(vj[0], vj[1]))
                    cos_th = abs(float(np.dot(vi, vj)) / (ni * nj + 1e-9))
                    ti = (m1 + 0.5) / n_seg_i
                    tj = (m2 + 0.5) / n_seg_j
                    # Penalize grazing angles (cos_th -> 1) and tip-region crossings (t -> 1)
                    cw = (1.0 + 1.8 * cos_th * cos_th) * (1.0 + 1.4 * max(ti * ti, tj * tj))
                    if cw > best_cw:
                        best_cw = cw
        res["cross_weight"] = best_cw

    # 4. Shared-source fan order (v8 Anti-Source-Braiding: amplify actual braided crossings without flooding non-crossing cuts!)
    if same_src and res["shaft_cross"]:
        po = ci.start_origin
        vt_i = ci.p3 - po
        vt_j = cj.p3 - po
        phi_i = math.atan2(vt_i[1], vt_i[0])
        phi_j = math.atan2(vt_j[1], vt_j[0])
        dphi = math.atan2(math.sin(phi_j - phi_i), math.cos(phi_j - phi_i))
        if 0.08 < abs(dphi) < 2.1:
            vl_i = ci.arr[5] - po
            vl_j = cj.arr[5] - po
            psi_i = math.atan2(vl_i[1], vl_i[0])
            psi_j = math.atan2(vl_j[1], vl_j[0])
            dpsi = math.atan2(math.sin(psi_j - psi_i), math.cos(psi_j - psi_i))
            if (dphi * dpsi) < -0.05:
                res["braided"] = True
                res["cross_weight"] += 0.65

    # 5. Shaft-Shaft comfort proximity repulsion (mid-bodies; exempt shared root segment when fanning neatly from same p0!)
    pi, pj = (ai[4:-2], aj[4:-2]) if shared_p0_close else (ai[2:-2], aj[2:-2])
    D = np.hypot(pi[:, None, 0] - pj[None, :, 0], pi[:, None, 1] - pj[None, :, 1])
    dmin = float(D.min())
    if dmin < 2.6:
        close_frac = float(np.mean(D.min(axis=1) < 2.2))
        res["prox_pen"] += close_frac * 22.0 + (2.6 - dmin) * 3.5

    return res

