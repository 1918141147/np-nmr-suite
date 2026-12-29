# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "pymol-open-source-whl>=3.0,<4",
#     "numpy>=1.26,<2.3",
# ]
# ///
"""Headless 600-dpi PyMOL ball-and-stick renderer worker for np-nmr-pub-kit.

Invoked via:
    uv run pymol_render_worker.py --job render_job.json

Outputs transparent 600-dpi PNG, editable .pse session, and exact sub-pixel 2D
projected atom coordinates JSON for vector NOESY overlay alignment.
"""
import argparse, json, math, os, sys
import numpy as np

import pymol
pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()
from pymol import cmd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--job", required=True, help="Path to render job JSON")
    args = ap.parse_args()
    job = json.load(open(args.job, encoding="utf-8-sig"))

    mol2_path = job["mol2_path"]
    if not os.path.isfile(mol2_path):
        print(f"ERROR: MOL2 file not found: {mol2_path}", file=sys.stderr)
        cmd.quit()
        sys.exit(1)

    cmd.load(mol2_path, "mol")
    n_atoms = cmd.count_atoms("all")
    if n_atoms == 0:
        print("ERROR: PyMOL loaded 0 atoms!", file=sys.stderr)
        cmd.quit()
        sys.exit(1)

    model = cmd.get_model("mol")
    coords = {at.name: np.array(at.coord, dtype=float) for at in model.atom}

    keep_hs = job.get("keep_hs", [])
    cmd.hide("everything", "all")
    if keep_hs:
        sel = "not elem H or (" + " or ".join(f"name {h}" for h in keep_hs) + ")"
    else:
        sel = "not elem H"
    cmd.show("sticks", sel)
    cmd.show("spheres", sel)

    # Apply preset element colors
    colors = job["pymol_colors"]
    for el, rgb in colors.items():
        cname = f"col_{el}"
        cmd.set_color(cname, rgb)
        cmd.color(cname, f"elem {el}")

    cmd.set("stick_radius", float(job.get("stick_radius", 0.14)))
    cmd.set("sphere_scale", float(job.get("sphere_scale", 0.22)))
    cmd.set("valence", 1)
    cmd.set("stick_h_scale", 0.78)
    cmd.set("depth_cue", 1)
    cmd.set("fog_start", 0.45)
    cmd.set("ray_shadows", 1)
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_gain", 0.08)
    cmd.set("antialias", 2)
    cmd.set("specular", 0.35)
    cmd.set("shininess", 25.0)
    cmd.set("direct", 0.55)
    cmd.set("ambient", 0.35)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("orthoscopic", 0)
    fov_deg = float(job.get("fov_deg", 20.0))
    cmd.set("field_of_view", fov_deg)

    R_cam = np.array(job["R_cam"], dtype=float).reshape(3, 3)  # world -> camera
    all_pts = np.array(list(coords.values()))
    mol_center = 0.5 * (all_pts.min(axis=0) + all_pts.max(axis=0))

    W_PX = int(job.get("width", 2400))
    H_PX = int(job.get("height", 2100))
    zoom_mul = float(job.get("zoom", 1.0))
    proj_cam = np.array([R_cam @ (coords[k] - mol_center) for k in coords])
    aspect = W_PX / H_PX
    fov_rad = math.radians(fov_deg)
    pad_ang = float(job.get("pad_angstrom", 2.1))
    max_x = np.max(np.abs(proj_cam[:, 0])) + pad_ang
    max_y = np.max(np.abs(proj_cam[:, 1])) + pad_ang
    half_h_need = max(max_y, max_x / aspect) / max(0.25, zoom_mul)
    cam_dist = half_h_need / math.tan(fov_rad / 2.0)

    view_18 = R_cam.T.flatten().tolist() + [
        0.0, 0.0, -cam_dist,
        float(mol_center[0]), float(mol_center[1]), float(mol_center[2]),
        max(1.0, cam_dist - 15.0), cam_dist + 15.0, -fov_deg,
    ]
    cmd.set_view(view_18)
    actual_view = cmd.get_view()

    V_R = np.array(actual_view[:9]).reshape(3, 3)
    cam_t = np.array(actual_view[9:12])
    orig = np.array(actual_view[12:15])
    tan_half = math.tan(math.radians(float(cmd.get("field_of_view")) / 2.0))
    vdw_map = {"C": 1.70, "H": 1.20, "O": 1.52, "N": 1.55, "Br": 1.85, "Cl": 1.75, "F": 1.47, "S": 1.80, "P": 1.80}
    sp_scale = float(job.get("sphere_scale", 0.22))

    atom_2d = {}
    for at in model.atom:
        p_w = np.array(at.coord, dtype=float)
        p_c = V_R.T @ (p_w - orig) + cam_t
        z_dist = -p_c[2]
        half_h = z_dist * tan_half
        px = W_PX * 0.5 + (p_c[0] / half_h) * (H_PX * 0.5)
        py = H_PX * 0.5 - (p_c[1] / half_h) * (H_PX * 0.5)
        r_px = (vdw_map.get(at.symbol, 1.5) * sp_scale / half_h) * (H_PX * 0.5)
        atom_2d[at.name] = {
            "elem": at.symbol,
            "px": round(float(px), 2),
            "py": round(float(py), 2),
            "z_cam": round(float(p_c[2]), 4),
            "r_px": round(float(r_px), 2),
        }

    png_out = job["png_out"]
    pse_out = job["pse_out"]
    coords_out = job["coords_out"]
    cmd.png(png_out, width=W_PX, height=H_PX, dpi=int(job.get("dpi", 600)), ray=1)
    cmd.save(pse_out)
    with open(coords_out, "w", encoding="utf-8") as f:
        json.dump({
            "renderer": "pymol-open-source",
            "width": W_PX, "height": H_PX, "dpi": int(job.get("dpi", 600)),
            "view": list(actual_view),
            "R_cam": V_R.T.tolist(),
            "origin": [round(float(v), 5) for v in orig],
            "atoms": atom_2d,
        }, f, indent=2)

    print(f"PyMOL rendered {n_atoms} atoms -> {png_out}")
    cmd.quit()


if __name__ == "__main__":
    main()
