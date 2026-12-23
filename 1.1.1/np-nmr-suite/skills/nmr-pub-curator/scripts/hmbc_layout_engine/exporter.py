"""CDXML Exporters (ACS 1996 Styled + Zero-Drift In-Place User Overlay) for NP NMR Suite v1.1."""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from .geometry_primitives import SceneGeometry
from .joint_milp_solver import LayoutSolution


def hex_to_rgb01(h: str) -> Tuple[float, float, float]:
    h = h.lstrip("#")
    return (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0)


def format_cdxml_formula_spans(txt_lbl: str, sz_lbl: float, bold: bool) -> str:
    """Emit proper ChemDraw CDXML <s> spans with Bold+Subscript (face=33) or Subscript (face=32) for digits."""
    f_norm = ' face="1"' if bold else ""
    f_sub = ' face="33"' if bold else ' face="32"'
    parts: List[str] = []
    for tok in re.split(r"(\d+)", txt_lbl):
        if not tok:
            continue
        if tok.isdigit():
            parts.append(f'<s font="3" size="{sz_lbl:.1f}" color="3"{f_sub}>{tok}</s>')
        else:
            parts.append(f'<s font="3" size="{sz_lbl:.1f}" color="3"{f_norm}>{tok}</s>')
    return "".join(parts)


def export_styled_cdxml(
    sg: SceneGeometry,
    sol: LayoutSolution,
    out_cdxml: Path,
    pa: dict,
    display_cid: Optional[str] = None,
) -> Path:
    """Write strictly ACS Document 1996 editable .cdxml using JACS风 / JNP风 preset colors & typography,
    while honoring 100% locked 2D coordinates from sg.md.pts (and sol.explicit_h_pos if nudging allowed)."""
    md = sg.md
    pts = {k: v.copy() for k, v in md.pts.items()}
    for hl, xy in sol.explicit_h_pos.items():
        pts[hl] = xy.copy()

    elems = md.elems
    nhyds = md.nhyds
    bonds = md.bonds
    cosy_set = md.cosy_bonds
    all_xy = np.array(list(pts.values()))
    OX = float(all_xy[:, 0].min())
    max_x = float(all_xy[:, 0].max())
    max_y = float(all_xy[:, 1].max())
    CANVAS_W = max(sg.canvas_w, max_x + 74.0)
    CANVAS_H = max(sg.canvas_h, max_y + 44.0)

    c_hmbc = hex_to_rgb01(pa["hmbc_color"])
    c_cosy = hex_to_rgb01(pa["cosy_color"])
    c_num = hex_to_rgb01(pa["carbon_num_color"])
    c_ring = hex_to_rgb01(pa["ring_label_color"])

    uid, zid = [200], [1]
    nid_next = lambda: (uid.__setitem__(0, uid[0] + 1) or uid[0])
    z_next = lambda: (zid.__setitem__(0, zid[0] + 1) or zid[0])
    els: List[str] = []

    if pa.get("show_ring_labels", True) and md.ring_labels:
        for rlbl, members in md.ring_labels.items():
            valid = [pts[m] for m in members if m in pts]
            if not valid:
                continue
            ctr = np.mean(valid, axis=0)
            els.append(
                f'  <t id="{nid_next()}" p="{ctr[0]:.2f} {ctr[1]+3.5:.2f}" Z="{z_next()}" '
                f'IgnoreWarnings="yes" CaptionJustification="Center" Justification="Center" LineHeight="auto">'
                f'<s font="3" size="{pa["ring_label_size_pt"]:.1f}" color="7" face="1">{rlbl}</s></t>'
            )

    fid = nid_next()
    node_ids: Dict[str, int] = {}
    flines = [f'  <fragment id="{fid}">']
    pt_el_sym = {1: "H", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}
    adj_pts: Dict[str, List[np.ndarray]] = {k: [] for k in pts}
    for j1, j2, _, _ in bonds:
        adj_pts[j1].append(pts[j2])
        adj_pts[j2].append(pts[j1])

    # Map atom label -> formal charge from RDKit mol (e.g. pyrylium [O+], quaternary [N+])
    formal_charges: Dict[str, int] = {}
    for _at in md.mol.GetAtoms():
        if _at.HasProp("jnp"):
            _chg = int(_at.GetFormalCharge())
            if _chg != 0:
                formal_charges[_at.GetProp("jnp")] = _chg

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
            chg = formal_charges.get(k, 0)
            txt_lbl = sym if nh == 0 else (f"{sym}H" if nh == 1 else f"{sym}H{nh}")
            js = "Auto"
            if adj_pts[k]:
                dx_n = float(np.mean([p[0] for p in adj_pts[k]]) - xy[0])
                js = "Right" if dx_n > 3.0 else ("Left" if dx_n < -3.0 else "Auto")
            # Note: ChemDraw Desktop automatically reverses NH/OH -> HN/HO when LabelJustification="Right";
            # pre-reversing inside CDXML text causes double-flip back to "NH"! Keep canonical formula order.
            if chg > 0:
                txt_lbl += "+" if chg == 1 else f"{chg}+"
            elif chg < 0:
                txt_lbl += "-" if chg == -1 else f"{-chg}-"
            is_bold = bool(pa.get("heteroatom_bold", True) or el == 1)
            sz_lbl = pa.get("explicit_h_size_pt", 8.2) if el == 1 else pa.get("heteroatom_size_pt", 9.8)
            nh_attr = f' NumHydrogens="{nh}"' if nh > 0 else ""
            chg_attr = f' Charge="{chg}"' if chg != 0 else ""
            spans_xml = format_cdxml_formula_spans(txt_lbl, sz_lbl, is_bold)
            flines.append(
                f'    <n id="{nid}" p="{xy[0]:.2f} {xy[1]:.2f}" Z="{z}" Element="{el}"{nh_attr}{chg_attr}>'
                f'<t id="{nid_next()}" p="{xy[0]:.2f} {xy[1]:.2f}" LabelJustification="{js}" Justification="{js}">'
                f'{spans_xml}</t></n>'
            )

    for j1, j2, ord_s, disp in bonds:
        is_c = frozenset((j1, j2)) in cosy_set
        oa = f' Order="{ord_s}"' if ord_s != "1" else ""
        # JACS/JNP convention: COSY bonds ALWAYS render as solid Bold lines (overriding stereo wedges/hashes)
        da = ' Display="Bold" color="5"' if is_c else (f' Display="{disp}"' if disp else "")
        flines.append(f'    <b id="{nid_next()}" Z="{z_next()}" B="{node_ids[j1]}" E="{node_ids[j2]}"{oa}{da}/>')
    flines.append("  </fragment>")
    els.append("\n".join(flines))

    hs = int(pa["hmbc_head_size"])
    lw_h = float(pa["hmbc_line_width_pt"])
    for crv in sol.curves:
        s0, c1, c2, s3 = crv.p0, crv.p1, crv.p2, crv.p3
        ps = (
            f"{s0[0]:.2f} {s0[1]:.2f} {s0[0]:.2f} {s0[1]:.2f} "
            f"{c1[0]:.2f} {c1[1]:.2f} {c2[0]:.2f} {c2[1]:.2f} "
            f"{s3[0]:.2f} {s3[1]:.2f} {s3[0]:.2f} {s3[1]:.2f}"
        )
        els.append(
            f'  <curve id="{nid_next()}" Z="{z_next()}" CurvePoints="{ps}" FillType="None" '
            f'LineWidth="{lw_h:.2f}" color="4" ArrowheadHead="Full" ArrowheadType="Solid" '
            f'HeadSize="{hs}" ArrowheadCenterSize="{int(hs*0.86)}" ArrowheadWidth="{int(hs*0.30)}"/>'
        )

    num_sz = float(pa["carbon_num_size_pt"])
    for ck, (cx, cy, _, _) in sol.labels.items():
        disp_ck = ck.replace("'", "′")
        els.append(
            f'  <t id="{nid_next()}" p="{cx:.2f} {cy + num_sz * 0.34:.2f}" Z="{z_next()}" '
            f'IgnoreWarnings="yes" CaptionJustification="Center" Justification="Center" LineHeight="auto">'
            f'<s font="3" size="{num_sz:.1f}" color="6">{disp_ck}</s></t>'
        )

    lx, ly = CANVAS_W - 64.0, 20.0
    ps_l = f"{lx:.2f} {ly:.2f} {lx:.2f} {ly:.2f} {lx:.2f} {ly:.2f} {lx+18:.2f} {ly:.2f} {lx+18:.2f} {ly:.2f} {lx+18:.2f} {ly:.2f}"
    els.append(f'  <curve id="{nid_next()}" Z="{z_next()}" CurvePoints="{ps_l}" FillType="None" LineWidth="{pa["bold_width_pt"]:.2f}" color="5"/>')
    els.append(f'  <t id="{nid_next()}" p="{lx+23:.2f} {ly+3:.2f}" Z="{z_next()}" IgnoreWarnings="yes" CaptionJustification="Left" Justification="Left" LineHeight="auto"><s font="3" size="9.0" color="3" face="1">COSY</s></t>')
    s0l = np.array([lx, ly + 16.0])
    s3l = np.array([lx + 18.0, ly + 16.0])
    c1l = np.array([lx + 5.4, ly + 11.8])
    c2l = np.array([lx + 12.6, ly + 11.8])
    ps_h = f"{s0l[0]:.2f} {s0l[1]:.2f} {s0l[0]:.2f} {s0l[1]:.2f} {c1l[0]:.2f} {c1l[1]:.2f} {c2l[0]:.2f} {c2l[1]:.2f} {s3l[0]:.2f} {s3l[1]:.2f} {s3l[0]:.2f} {s3l[1]:.2f}"
    els.append(
        f'  <curve id="{nid_next()}" Z="{z_next()}" CurvePoints="{ps_h}" FillType="None" '
        f'LineWidth="{lw_h:.2f}" color="4" ArrowheadHead="Full" ArrowheadType="Solid" '
        f'HeadSize="{hs}" ArrowheadCenterSize="{int(hs*0.86)}" ArrowheadWidth="{int(hs*0.30)}"/>'
    )
    els.append(f'  <t id="{nid_next()}" p="{lx+23:.2f} {ly+19:.2f}" Z="{z_next()}" IgnoreWarnings="yes" CaptionJustification="Left" Justification="Left" LineHeight="auto"><s font="3" size="9.0" color="3" face="1">HMBC</s></t>')

    title_cid = display_cid or md.compound_id
    els.append(
        f'  <t id="{nid_next()}" p="{0.5*(OX+max_x):.2f} {max_y+28:.2f}" Z="{z_next()}" '
        f'IgnoreWarnings="yes" CaptionJustification="Center" Justification="Center" LineHeight="auto">'
        f'<s font="3" size="10.5" color="3" face="1">{title_cid}</s></t>'
    )

    xml = f'''<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >
<CDXML CreationProgram="nmr-cegar-v1.5"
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

    out_cdxml.parent.mkdir(parents=True, exist_ok=True)
    out_cdxml.write_text(xml, encoding="utf-8")
    return out_cdxml


def export_overlay_cdxml(
    user_cdxml: Path,
    sg: SceneGeometry,
    sol: LayoutSolution,
    out_cdxml: Path,
    pa: dict,
    highlight_cosy: bool = True,
    add_carbon_labels: bool = True,
) -> Path:
    """In-Place CDXML Overlay: preserves 100% of user's original <fragment> XML (coords, explicit Hs,
    fonts, line widths, DoublePosition, CrossingBonds, superatoms) with 0.0000 pt structure drift."""
    tree = ET.parse(user_cdxml)
    root = tree.getroot()
    page = root.find("page")
    md = sg.md
    tf = md.cdx_transform
    sc = float(tf.get("scale", 1.0))
    off = np.array(tf.get("offset_xy", [0.0, 0.0]), dtype=float)
    inv_sc = 1.0 / max(1e-6, sc)

    def to_native(pt: np.ndarray) -> np.ndarray:
        return (pt - off) * inv_sc

    ct = root.find("colortable")
    if ct is None:
        ct = ET.Element("colortable")
        ET.SubElement(ct, "color", {"r": "1.00", "g": "1.00", "b": "1.00"})
        ET.SubElement(ct, "color", {"r": "0.00", "g": "0.00", "b": "0.00"})
        root.insert(0, ct)

    def ensure_color(rgb01: Tuple[float, float, float]) -> str:
        existing = ct.findall("color")
        for idx, c_el in enumerate(existing, start=2):
            r, g, b = float(c_el.attrib["r"]), float(c_el.attrib["g"]), float(c_el.attrib["b"])
            if abs(r - rgb01[0]) < 0.02 and abs(g - rgb01[1]) < 0.02 and abs(b - rgb01[2]) < 0.02:
                return str(idx)
        new_idx = len(existing) + 2
        ET.SubElement(ct, "color", {"r": f"{rgb01[0]:.3f}", "g": f"{rgb01[1]:.3f}", "b": f"{rgb01[2]:.3f}"})
        return str(new_idx)

    col_hmbc = ensure_color(hex_to_rgb01(pa["hmbc_color"]))
    col_cosy = ensure_color(hex_to_rgb01(pa["cosy_color"]))
    col_num = ensure_color(hex_to_rgb01(pa["carbon_num_color"]))

    ft = root.find("fonttable")
    font_id = "3"
    if ft is not None:
        f_els = ft.findall("font")
        arial = next((f for f in f_els if "arial" in f.attrib.get("name", "").lower()), None)
        if arial is not None:
            font_id = arial.attrib.get("id", "3")
        elif f_els:
            font_id = f_els[0].attrib.get("id", "3")

    max_id, max_z = 1000, 100
    for el in root.iter():
        if "id" in el.attrib and el.attrib["id"].isdigit():
            max_id = max(max_id, int(el.attrib["id"]))
        if "Z" in el.attrib and el.attrib["Z"].isdigit():
            max_z = max(max_z, int(el.attrib["Z"]))

    def next_id() -> str:
        nonlocal max_id
        max_id += 1
        return str(max_id)

    def next_z() -> str:
        nonlocal max_z
        max_z += 1
        return str(max_z)

    if highlight_cosy and md.cosy_bonds:
        lbl_to_nid = tf.get("lbl_to_orig_nid", {})
        cosy_nid_pairs = {
            frozenset((lbl_to_nid[a], lbl_to_nid[b]))
            for pair in md.cosy_bonds
            for a, b in [tuple(pair)]
            if a in lbl_to_nid and b in lbl_to_nid
        }
        fid = tf.get("frag_id")
        frags = page.findall("fragment")
        src_frag = next((f for f in frags if fid and f.attrib.get("id") == fid), frags[0])
        for b_el in src_frag.findall("b"):
            if frozenset((b_el.attrib.get("B", ""), b_el.attrib.get("E", ""))) in cosy_nid_pairs:
                b_el.set("color", col_cosy)
                # JACS/JNP convention: COSY bonds ALWAYS render as solid Bold lines (overriding stereo wedges/hashes)
                b_el.set("Display", "Bold")

    hs = int(pa["hmbc_head_size"])
    lw_h = float(pa["hmbc_line_width_pt"]) * inv_sc
    for crv in sol.curves:
        s0, c1, c2, s3 = to_native(crv.p0), to_native(crv.p1), to_native(crv.p2), to_native(crv.p3)
        ps = (
            f"{s0[0]:.2f} {s0[1]:.2f} {s0[0]:.2f} {s0[1]:.2f} "
            f"{c1[0]:.2f} {c1[1]:.2f} {c2[0]:.2f} {c2[1]:.2f} "
            f"{s3[0]:.2f} {s3[1]:.2f} {s3[0]:.2f} {s3[1]:.2f}"
        )
        ET.SubElement(page, "curve", {
            "id": next_id(),
            "Z": next_z(),
            "CurvePoints": ps,
            "FillType": "None",
            "LineWidth": f"{lw_h:.2f}",
            "color": col_hmbc,
            "ArrowheadHead": "Full",
            "ArrowheadType": "Solid",
            "HeadSize": str(hs),
            "ArrowheadCenterSize": str(int(hs * 0.86)),
            "ArrowheadWidth": str(int(hs * 0.30)),
        })

    if add_carbon_labels:
        num_sz = float(pa["carbon_num_size_pt"]) * inv_sc
        for ck, (cx, cy, _, _) in sol.labels.items():
            pn = to_native(np.array([cx, cy], dtype=float))
            disp_ck = ck.replace("'", "′")
            t_el = ET.SubElement(page, "t", {
                "id": next_id(),
                "p": f"{pn[0]:.2f} {pn[1] + num_sz * 0.34:.2f}",
                "Z": next_z(),
                "IgnoreWarnings": "yes",
                "CaptionJustification": "Center",
                "Justification": "Center",
                "LineHeight": "auto",
            })
            s_el = ET.SubElement(t_el, "s", {"font": font_id, "size": f"{num_sz:.1f}", "color": col_num})
            s_el.text = disp_ck

    out_cdxml.parent.mkdir(parents=True, exist_ok=True)
    out_cdxml.write_bytes(ET.tostring(root, encoding="utf-8", xml_declaration=True))
    return out_cdxml
