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
"""Automated Phase 0+1 regression tests for np-nmr-suite (spec_v2 contract & Layer 6/7 gates).

Run with:
    uv run tests/test_spec_v2_and_gates.py
Strictly uses public/synthetic molecules only and enforces <= 4 local CPU threads.
"""

from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_ev] = "4"

REPO_ROOT = Path(__file__).resolve().parent.parent
CURATOR_SCRIPTS = REPO_ROOT / "np-nmr-suite" / "skills" / "nmr-pub-curator" / "scripts"
BRIDGE_SCRIPTS = REPO_ROOT / "np-nmr-suite" / "skills" / "local-nmr-bridge" / "scripts"
MENTHOL_SPEC = REPO_ROOT / "np-nmr-suite" / "skills" / "nmr-pub-curator" / "examples" / "menthol_demo" / "menthol_spec.json"

sys.path.insert(0, str(CURATOR_SCRIPTS))
import nmr_pub_cli as cli  # noqa: E402


def _make_alkene_spec(smiles: str, dh_1: str, dh_2: str, name: str = "test-alkene") -> dict:
    return {
        "compound_id": "T_ALK",
        "compound_name": name,
        "formula": "C4H8",
        "ihd": 1,
        "rings": 0,
        "smiles": smiles,
        "atom_map_to_label": {"1": "1", "2": "2", "3": "3", "4": "4"},
        "solvent": "CDCl3",
        "freq_h_mhz": 600,
        "freq_c_mhz": 150,
        "rows": [
            {"pos": "1", "dC": 18.0, "ctype": "CH3", "dH": "1.65, d (6.5)"},
            {"pos": "2", "dC": 125.0, "ctype": "CH", "dH": dh_1},
            {"pos": "3", "dC": 125.0, "ctype": "CH", "dH": dh_2},
            {"pos": "4", "dC": 18.0, "ctype": "CH3", "dH": "1.65, d (6.5)"},
        ],
        "fig1a_cosy": [["1", "2"], ["2", "3"], ["3", "4"]],
        "fig1a_hmbc": [["1", "2"], ["1", "3"], ["4", "3"], ["4", "2"]],
        "fig1b_noesy": [],
    }


def test_version_alignment() -> None:
    assert cli.CLI_VERSION == "1.2.0", f"Unexpected CLI_VERSION: {cli.CLI_VERSION}"
    sys.path.insert(0, str(BRIDGE_SCRIPTS))
    import nmr_bridge  # noqa: E402

    assert nmr_bridge.BRIDGE_VERSION == "1.8.0", f"Unexpected BRIDGE_VERSION: {nmr_bridge.BRIDGE_VERSION}"
    print("[PASS] test_version_alignment (CLI=1.2.0, Bridge=1.8.0)")


def test_j_parser_parity() -> None:
    assert cli._parse_dh_j_constants("5.42, d (15.8)") == [15.8]
    assert cli._parse_dh_j_constants("1.96, dddd (12.1, 4.3, 3.6, 2.0)") == [12.1, 4.3, 3.6, 2.0]
    assert cli._parse_dh_j_constants("5.42 (1H, d, J = 15.8 Hz)") == [15.8]
    assert cli._parse_dh_j_constants("5.42 (2H, d, 15.8)") == [15.8]
    assert cli._parse_dh_j_constants("5.42 (2H, m)") == []
    assert cli._parse_dh_j_constants("5.80, m (overlap, 5.82-5.78)") == []
    assert cli._parse_dh_j_constants("6.15 (br s, 1H)") == []
    print("[PASS] test_j_parser_parity (JNP/JMC styles + 2H/overlap suppression)")


def test_v1_backward_compat_and_v2_contract() -> None:
    menthol = json.loads(MENTHOL_SPEC.read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="nmr_test_v2_") as td:
        out = Path(td)
        # 1. Legacy v1 spec must pass cleanly
        rep_v1 = cli.cmd_validate(copy.deepcopy(menthol), out / "v1", strict_exit=True)
        assert rep_v1["ok"] is True
        assert rep_v1["spec_schema_version"] == "1.0"
        assert rep_v1["has_qc_results"] is False

        # 2. Valid v2 spec with DP4+ + ECD + dft_3d_conformer must pass cleanly
        v2 = copy.deepcopy(menthol)
        v2["spec_schema_version"] = "2.0"
        v2["lifecycle"] = {"stage": "qc_ecd_done", "updated_at": "2026-12-29T13:50:00", "history": []}
        v2["qc_results"] = {
            "contract_version": "1.0",
            "hpc_project_slug": "menthol_demo",
            "dp4": {
                "completed": True,
                "bank": "QM",
                "winner_isomer_id": "iso1",
                "winner_full_prob_pct": 99.4,
                "all_isomers_prob_pct": {"iso1": 99.4, "iso2": 0.6},
                "winner_smiles_mapped": menthol["smiles"],
            },
            "ecd": {
                "completed": True,
                "assigned_enantiomer": "primary",
                "cosine_similarity": 0.91,
                "assigned_smiles_mapped": menthol["smiles"],
            },
            "dft_3d_conformer": {
                "xyz_path": None,
                "mol_path": None,
                "source_stage": "ecd",
                "boltzmann_pct": 88.2,
                "enantiomer_inverted": False,
            },
        }
        rep_v2 = cli.cmd_validate(v2, out / "v2_ok", strict_exit=True)
        assert rep_v2["ok"] is True
        assert rep_v2["spec_schema_version"] == "2.0"
        assert rep_v2["has_qc_results"] is True

        # 3. Broken v2 spec (bad probability > 100, bad cosine > 1, formula-mutated & same-formula connectivity-mutated SMILES) must FAIL
        bad = copy.deepcopy(v2)
        bad["qc_results"]["dp4"]["winner_full_prob_pct"] = 105.0
        bad["qc_results"]["ecd"]["cosine_similarity"] = 1.4
        bad["qc_results"]["dp4"]["winner_smiles_mapped"] = "CCCCCCCCCCO"  # wrong formula C10H22O
        bad["qc_results"]["ecd"]["assigned_smiles_mapped"] = "CCCCCCCCCC=O"  # same formula C10H20O, wrong connectivity
        rep_bad = cli.cmd_validate(bad, out / "v2_bad", strict_exit=False)
        assert rep_bad["ok"] is False
        joined = "\n".join(rep_bad["warnings"])
        assert "winner_full_prob_pct" in joined
        assert "cosine_similarity" in joined
        assert "formula mismatch" in joined
        assert "connectivity differs" in joined
    print("[PASS] test_v1_backward_compat_and_v2_contract")


def test_layer6_bredt_macrocycle_and_stereo_j() -> None:
    with tempfile.TemporaryDirectory(prefix="nmr_test_l6_") as td:
        out = Path(td)
        # 1. Anti-Bredt bicyclo[2.2.1]hept-1-ene (S=6) embedded inside an external 12-membered macrocycle!
        # Old bredt_max_s bug let the macrocycle mask S=6; fixed bredt_min_s MUST catch it.
        anti_bredt_macro = {
            "compound_id": "AB_MACRO",
            "formula": "C14H20",
            "ihd": 5,
            "rings": 3,
            "smiles": "[C:1]12=[CH:2][CH2:3][CH:4]([CH2:5][CH2:6]1)[CH2:7][CH2:8][CH2:9][CH2:10][CH2:11][CH2:12][CH2:13][CH2:14]2",
            "atom_map_to_label": {str(i): str(i) for i in range(1, 15)},
            "solvent": "CDCl3",
            "freq_h_mhz": 600,
            "freq_c_mhz": 150,
            "rows": [],
            "fig1a_cosy": [],
            "fig1a_hmbc": [],
            "fig1b_noesy": [],
        }
        # Note: build a true bridged bicyclo[2.2.1]hept-1-ene with an external macrocycle linking C3 and C5
        anti_bredt_macro["smiles"] = (
            "[C:1]12=[CH:2][CH:3]3[CH:4]([CH2:5]1)[CH:6]([CH2:7]2)[CH2:8][CH2:9][CH2:10][CH2:11][CH2:12][CH2:13][CH2:14]3"
        )
        anti_bredt_macro["formula"] = "C14H22"
        rep_ab = cli.cmd_validate(anti_bredt_macro, out / "ab", strict_exit=False)
        assert len(rep_ab["warnings"]) == 1 and "[ChemGate-Bredt]" in rep_ab["warnings"][0], (
            f"Expected exact single anti-Bredt block inside macrocycle, got: {rep_ab['warnings']}"
        )

        # 2. Cis-but-2-ene with trans 3J = 15.8 Hz in JNP outside-paren style MUST trigger [Stereo-J]
        cis_bad_j = _make_alkene_spec("[CH3:1]/[CH:2]=[CH:3]\\[CH3:4]", "5.42, d (15.8)", "5.42, d (15.8)")
        rep_j = cli.cmd_validate(cis_bad_j, out / "j_bad", strict_exit=False)
        assert any("[Stereo-J]" in w for w in rep_j["warnings"]), f"Expected [Stereo-J] block, got: {rep_j['warnings']}"

        # 3. Trans-but-2-ene with (2H, m) MUST NOT trigger false [Stereo-J] from '2' in '2H'
        trans_ok = _make_alkene_spec("[CH3:1]/[CH:2]=[CH:3]/[CH3:4]", "5.42 (2H, m)", "5.42 (2H, m)")
        rep_ok = cli.cmd_validate(trans_ok, out / "j_ok", strict_exit=False)
        assert not any("[Stereo-J]" in w for w in rep_ok["warnings"]), f"False [Stereo-J] on (2H, m): {rep_ok['warnings']}"
    print("[PASS] test_layer6_bredt_macrocycle_and_stereo_j")


def test_draft_and_lock_numbering_mode_a() -> None:
    with tempfile.TemporaryDirectory(prefix="nmr_test_gate_") as td:
        out = Path(td)
        menthol = json.loads(MENTHOL_SPEC.read_text(encoding="utf-8"))
        cdx, png = cli.cmd_draft_2d(menthol, out, with_numbers=False)
        assert cdx.is_file() and png.is_file()
        spec_out, synced_p, num_cdx, num_png = cli.sync_spec_labels_from_cdxml(
            copy.deepcopy(menthol), MENTHOL_SPEC, cdx, out_dir=out, strict_gate=True, emit_numbered_preview=True
        )
        assert synced_p is None  # Mode A unnumbered preserves spec.json cleanly
        assert num_cdx is not None and num_cdx.is_file()
        assert num_png is not None and num_png.is_file()

        # Carbon P1-3 + AtomMapNum-before-CIP regression:
        # Flipping ONE wedge in 1_2D_Draft.cdxml (diastereomer) MUST trigger strict [Stereo-Diff]!
        cdx_flip = out / "1_2D_Draft_flipped.cdxml"
        raw_xml = cdx.read_text(encoding="utf-8")
        assert 'Display="WedgeBegin"' in raw_xml
        cdx_flip.write_text(raw_xml.replace('Display="WedgeBegin"', 'Display="WedgedHashBegin"', 1), encoding="utf-8")
        hit_stereo_diff = False
        try:
            cli.sync_spec_labels_from_cdxml(
                copy.deepcopy(menthol), MENTHOL_SPEC, cdx_flip, out_dir=out, strict_gate=True, emit_numbered_preview=False
            )
        except SystemExit as se:
            hit_stereo_diff = "[Stereo-Diff]" in str(se)
        assert hit_stereo_diff, "Expected strict [Stereo-Diff] block when single diastereomer wedge is inverted!"
    print("[PASS] test_draft_and_lock_numbering_mode_a (Mode A + [Stereo-Diff] wedge-flip block PASS)")


def test_build_3d_mol_dft_chirality_and_autodiscovery() -> None:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Geometry import Point3D

    menthol = json.loads(MENTHOL_SPEC.read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="nmr_test_3d_") as td:
        td_p = Path(td)
        # Create a real 3D (-)-Menthol .mol
        m = Chem.AddHs(Chem.MolFromSmiles(menthol["smiles"]))
        for a in m.GetAtoms():
            a.SetAtomMapNum(0)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.numThreads = 4
        assert AllChem.EmbedMolecule(m, params) == 0
        AllChem.MMFFOptimizeMolecule(m)
        dft_mol_p = td_p / "menthol_dft.mol"
        dft_mol_p.write_text(Chem.MolToMolBlock(m), encoding="utf-8")

        # 1. Auto-discovery from qc_results.dft_3d_conformer.mol_path (even without top-level structure_3d_path)
        sp_v2 = copy.deepcopy(menthol)
        sp_v2["spec_schema_version"] = "2.0"
        sp_v2["qc_results"] = {
            "contract_version": "1.0",
            "dft_3d_conformer": {
                "mol_path": str(dft_mol_p),
                "xyz_path": None,
                "method_note": "DFT-optimized lowest-energy conformer (B3LYP-D3BJ/6-31G(d))",
                "source_stage": "ecd",
            },
        }
        mol_h, atom_names, jnp_map, prov = cli.build_3d_mol(sp_v2, fast_3d=True)
        assert "DFT-optimized lowest-energy conformer" in prov
        assert len(jnp_map) == 11
        assert mol_h.GetNumAtoms() == 31

        # 2. Enantiomer 3D .mol must emit advisory when loaded against (-)-Menthol SMILES
        m_inv = Chem.Mol(m)
        conf_inv = m_inv.GetConformer()
        for i in range(m_inv.GetNumAtoms()):
            pt = conf_inv.GetAtomPosition(i)
            conf_inv.SetAtomPosition(i, Point3D(pt.x, pt.y, -pt.z))
        ent_mol_p = td_p / "menthol_ent.mol"
        ent_mol_p.write_text(Chem.MolToMolBlock(m_inv), encoding="utf-8")
        sp_ent = copy.deepcopy(menthol)
        sp_ent["structure_3d_path"] = str(ent_mol_p)
        import io as _io
        from contextlib import redirect_stdout
        buf = _io.StringIO()
        with redirect_stdout(buf):
            cli.build_3d_mol(sp_ent, fast_3d=True)
        assert "[3D-STEREO-ADVISORY]" in buf.getvalue(), f"Expected stereo advisory, got: {buf.getvalue()}"
    print("[PASS] test_build_3d_mol_dft_chirality_and_autodiscovery")


def test_build_word_unified_qc_si_and_seq_fields() -> None:
    from PIL import Image
    from docx import Document

    menthol = json.loads(MENTHOL_SPEC.read_text(encoding="utf-8"))
    preset_all = json.loads((CURATOR_SCRIPTS.parent / "references" / "style_presets.json").read_text(encoding="utf-8"))
    preset = preset_all["JACS风"]

    with tempfile.TemporaryDirectory(prefix="nmr_test_word_qc_") as td:
        td_p = Path(td)
        # Create two crisp dummy QC figure PNGs
        fig_dp4 = td_p / "Fig_DP4_JNP_Regression_1.png"
        fig_ecd = td_p / "Fig_ECD_JNP_mirror_1.png"
        Image.new("RGB", (600, 360), (245, 245, 245)).save(fig_dp4)
        Image.new("RGB", (600, 360), (240, 248, 255)).save(fig_ecd)

        # 1. Legacy v1 spec must NOT add Quantum-Chemical SI section
        v1_docx = cli.cmd_build_word(copy.deepcopy(menthol), td_p / "v1_out", "JACS风", preset)
        d1 = Document(str(v1_docx))
        txt1 = "\n".join(p.text for p in d1.paragraphs)
        assert "Quantum-Chemical Calculations" not in txt1

        # 2. Full spec_v2 with BOTH DP4+ (with dot-style raw level!) and ECD results + old "pending DP4+" prose
        sp_v2 = copy.deepcopy(menthol)
        sp_v2["spec_schema_version"] = "2.0"
        sp_v2["elucidation_paragraphs"] = [
            "The planar structure of 1 was established from 2D NMR; relative configuration pending DP4+ calculation."
        ]
        sp_v2["qc_results"] = {
            "contract_version": "1.0",
            "hpc_project_slug": "menthol_full",
            "dp4": {
                "completed": True,
                "bank": "QM",
                "level": "mPW1PW91.6-31+G(d,p).PCM",
                "opt_method": "B3LYP/6-31G(d)",
                "energy_scheme": "G_SMD_M06-2X+Shermo",
                "solvent": "chloroform",
                "halo_dp4_used": False,
                "winner_isomer_id": "iso1",
                "winner_label": "1a",
                "winner_stereo_descriptor": "(1R*,3R*,4S*)-1a",
                "winner_smiles_mapped": menthol["smiles"],
                "winner_full_prob_pct": 99.62,
                "all_isomers_prob_pct": {"iso1": 99.62, "iso2": 0.38},
                "high_severity_warnings": 0,
                "fig_regression_png": str(fig_dp4),
                "classic_2015_xlsx_path": str(td_p / "DP4plus_Classic_2015_1.xlsx"),
                "official_2023_xlsx_path": str(td_p / "DP4plusApp_Official_2023_1.xlsx"),
            },
            "ecd": {
                "completed": True,
                "opt_method": "B3LYP-D3BJ/6-31G(d)",
                "tddft_method": "CAM-B3LYP/def2-TZVP (nstates=40)",
                "solvent": "methanol",
                "energy_scheme": "Shermo qRRHO",
                "assigned_enantiomer": "primary",
                "assigned_stereo_descriptor": "(1R,3R,4S)-1",
                "assigned_smiles_mapped": menthol["smiles"],
                "cosine_similarity": 0.945,
                "energy_shift_ev": -0.15,
                "sigma_ev": 0.30,
                "dft_lowest_conformer_id": "1-1",
                "dft_lowest_boltzmann_pct": 92.4,
                "fig_mirror_png": str(fig_ecd),
                "audit_xlsx_path": str(td_p / "Boltzmann_Audit_1.xlsx"),
            },
        }
        v2_docx = cli.cmd_build_word(sp_v2, td_p / "v2_out", "JACS风", preset)
        d2 = Document(str(v2_docx))
        txt2 = "\n".join(p.text for p in d2.paragraphs)
        # Must NOT skip DP4+ paragraph just because old prose said "pending DP4+"!
        assert "DP4+ probability analysis supported (1R*,3R*,4S*)-1a" in txt2
        assert "mPW1PW91/6-31+G(d,p) (PCM)" in txt2
        assert "mPW1PW91.6-31+G(d,p).PCM" not in txt2
        assert "absolute configuration of 1 was assigned as (1R,3R,4S)-1" in txt2
        assert "Supporting Information — Quantum-Chemical Calculations (1)" in txt2
        # Verify cached SEQ display numbers increment cleanly ("Table S1"/"Table S2" and "Figure S1"/"Figure S2")
        assert "Table S1." in txt2 and "Table S2." in txt2, f"Missing sequential cached Table S1/S2:\n{txt2}"
        assert "Figure S1." in txt2 and "Figure S2." in txt2, f"Missing sequential cached Figure S1/S2:\n{txt2}"
        xml_str = d2.element.xml
        assert xml_str.count("SEQ TableS") == 2, f"Expected 2 SEQ TableS fields, got {xml_str.count('SEQ TableS')}"
        assert xml_str.count("SEQ FigureS") == 2, f"Expected 2 SEQ FigureS fields, got {xml_str.count('SEQ FigureS')}"
        assert len(d2.inline_shapes) == 2, f"Expected 2 embedded QC figures, got {len(d2.inline_shapes)}"
        assert "updateFields" in d2.settings.element.xml
        # Verify pure black font (0 non-black runs)
        non_black = [
            r.font.color.rgb
            for p in d2.paragraphs
            for r in p.runs
            if r.text.strip() and r.font.color is not None and r.font.color.rgb is not None and str(r.font.color.rgb) != "000000"
        ]
        assert non_black == [], f"Found non-black runs in unified QC Word: {non_black}"
    print("[PASS] test_build_word_unified_qc_si_and_seq_fields (0 non-black, cached S1/S2, formatted level, pending-DP4+ handled)")


def test_qc_pathway_decision_branches() -> None:
    menthol = json.loads(MENTHOL_SPEC.read_text(encoding="utf-8"))
    dummy_p = Path("dummy_spec.json")

    # 1. Rigid chromophore-free (-)-Menthol -> rigid_no_chromophore (skips DP4+, warns Mosher/VCD!)
    r_men = cli._recommend_qc_pathway(copy.deepcopy(menthol), dummy_p)
    assert r_men["route"] == "rigid_no_chromophore", f"Expected rigid_no_chromophore, got {r_men}"
    assert "Mosher" in r_men["chromophore_note"]

    # 2. Rigid chromophore-bearing bicyclic ketone with NOESY lock -> rigid_direct_ecd (skips DP4+!)
    sp_rigid_chr = {
        "compound_id": "K1",
        "formula": "C8H12O",
        "smiles": "O=[C:1]1[CH2:2][C@@H:3]2[CH2:4][CH2:5][C@@H:6]1[CH2:7][CH2:8]2",
        "atom_map_to_label": {str(i): str(i) for i in range(1, 9)},
        "solvent": "CDCl3",
        "fig1b_noesy": [{"h1": "H-3", "h2": "H-6", "atom1": "3", "atom2": "6", "category": "beta"}],
    }
    r_rig = cli._recommend_qc_pathway(sp_rigid_chr, dummy_p)
    assert r_rig["route"] == "rigid_direct_ecd", f"Expected rigid_direct_ecd, got {r_rig}"

    # 3. X-ray crystal available -> xray_available
    sp_xray = copy.deepcopy(sp_rigid_chr)
    sp_xray["xray_data"] = "Crystallographic data deposited at CCDC."
    r_xr = cli._recommend_qc_pathway(sp_xray, dummy_p)
    assert r_xr["route"] == "xray_available", f"Expected xray_available, got {r_xr}"

    # 4. Achiral molecule (0 stereocenters) -> achiral
    sp_ach = {
        "compound_id": "ACH",
        "formula": "C9H6O2",
        "smiles": "O=[C:1]1[O:2][c:3]2[cH:4][cH:5][cH:6][cH:7][c:8]2[CH:9]=[CH:10]1",
        "atom_map_to_label": {str(i): str(i) for i in range(1, 11)},
        "solvent": "CDCl3",
        "fig1b_noesy": [],
    }
    r_ach = cli._recommend_qc_pathway(sp_ach, dummy_p)
    assert r_ach["route"] == "achiral", f"Expected achiral, got {r_ach}"

    # 5. Unassigned >=2 stereocenters -> dp4_required
    sp_un = copy.deepcopy(menthol)
    sp_un["smiles"] = "[CH3:7][CH:1]1[CH2:6][CH2:5][CH:4]([CH:8]([CH3:9])[CH3:10])[CH:3]([OH:11])[CH2:2]1"
    r_un = cli._recommend_qc_pathway(sp_un, dummy_p)
    assert r_un["route"] == "dp4_required", f"Expected dp4_required, got {r_un}"

    # 6. Flexible 14-membered macrocycle with filled wedges -> flexible_or_uncovered_choice (A/B choice!)
    sp_mac = {
        "compound_id": "MAC",
        "formula": "C16H28O2",
        "smiles": "[C@@H:1]1([CH3:15])[CH2:2][CH2:3][CH2:4][CH2:5][C@@:6]([CH3:16])([OH:17])[CH2:7][CH2:8][CH2:9][CH2:10][CH2:11][CH2:12][CH2:13][C:14](=[O:18])1",
        "atom_map_to_label": {str(i): str(i) for i in range(1, 19)},
        "solvent": "CDCl3",
        "fig1b_noesy": [{"h1": "H-1", "h2": "H3-16", "atom1": "1", "atom2": "16", "category": "beta"}],
    }
    r_mac = cli._recommend_qc_pathway(sp_mac, dummy_p)
    assert r_mac["route"] == "flexible_or_uncovered_choice", f"Expected flexible_or_uncovered_choice, got {r_mac}"
    assert len(r_mac["options"]) == 2
    print("[PASS] test_qc_pathway_decision_branches (6/6 stereochemistry routing cases PASS)")


def test_cascade_rename_and_audit_p0_p1_regressions() -> None:
    from docx import Document
    from docx.oxml.ns import qn
    from PIL import Image

    menthol = json.loads(MENTHOL_SPEC.read_text(encoding="utf-8"))

    # 1. Carbon P0-1: _cascade_rename_spec_labels MUST update string-typed hmbc_all/cosy/noesy_all, slash pos, ring_labels, & qc_results
    sp_ren = copy.deepcopy(menthol)
    sp_ren["qc_results"] = {
        "contract_version": "1.0",
        "dp4": {"completed": True, "winner_stereo_descriptor": "(1R*,3R*,4S*)-1a"},
    }
    rmap = {"2": "6", "6": "2", "3": "5", "5": "3", "3-OH": "5-OH"}
    renamed = cli._cascade_rename_spec_labels(sp_ren, rmap)
    row_c5 = next(r for r in renamed["rows"] if r["pos"] == "5" and r.get("dC") == 71.5)
    assert "C-6" in row_c5["hmbc_all"] and "C-3" in row_c5["hmbc_all"] and "C-5" not in row_c5["hmbc_all"], (
        f"Stale string hmbc_all after rename: {row_c5['hmbc_all']}"
    )
    assert "H2-6" in row_c5["cosy"] and "H-3a" in row_c5["noesy_all"], f"Stale cosy/noesy_all: {row_c5}"
    assert renamed["qc_results"]["dp4"]["winner_stereo_descriptor"] == "(1R*,5R*,4S*)-1a"
    with tempfile.TemporaryDirectory(prefix="nmr_ren_") as td:
        rep_r = cli.cmd_validate(renamed, Path(td), strict_exit=True)
        assert rep_r["ok"] is True

    # 2. Carbon P1-1: J-parser broadened multiplets, overlapped, locants, and 3J/4J prefixes
    assert cli._parse_dh_j_constants("5.42, d (15.8, overlapped)") == [15.8]
    assert cli._parse_dh_j_constants("5.42, dtq (15.4, 7.0, 1.5)") == [15.4, 7.0, 1.5]
    assert cli._parse_dh_j_constants("5.42 (1H, d, J = 9.2 Hz, overlapped with H-16)") == [9.2]
    assert cli._parse_dh_j_constants("5.42 (1H, dd, 3J = 9.5 Hz, 4J = 1.8 Hz)") == [9.5, 1.8]

    # 3. Carbon P0-4 & P1-5: Zero-NOESY bypass, 1-unassigned epimer, and UV-transparent nitrile/sulfone
    dummy_p = Path("dummy_spec.json")
    sp_no_noesy = {
        "compound_id": "K0", "formula": "C8H12O",
        "smiles": "O=[C:1]1[CH2:2][C@@H:3]2[CH2:4][CH2:5][C@@H:6]1[CH2:7][CH2:8]2",
        "atom_map_to_label": {str(i): str(i) for i in range(1, 9)},
        "solvent": "CDCl3", "fig1b_noesy": [],
    }
    assert cli._recommend_qc_pathway(sp_no_noesy, dummy_p)["route"] == "flexible_or_uncovered_choice"

    sp_1_un = {
        "compound_id": "K1U", "formula": "C10H18O",
        "smiles": "[CH3:7][C@@H:1]1[CH2:6][CH2:5][CH:4]([CH:8]([CH3:9])[CH3:10])[C:3](=[O:11])[CH2:2]1",
        "atom_map_to_label": {str(i): str(i) for i in range(1, 12)},
        "solvent": "CDCl3", "fig1b_noesy": [],
    }
    assert cli._recommend_qc_pathway(sp_1_un, dummy_p)["route"] == "dp4_required"

    sp_nitrile = {
        "compound_id": "CN1", "formula": "C8H13N",
        "smiles": "[N:8]#[C:7][C@@H:1]1[CH2:2][CH2:3][C@@H:4]([CH3:9])[CH2:5][CH2:6]1",
        "atom_map_to_label": {str(i): str(i) for i in range(1, 10)},
        "solvent": "CDCl3", "fig1b_noesy": [{"h1": "H-1", "h2": "H-4", "atom1": "1", "atom2": "4", "category": "beta"}],
    }
    assert cli._recommend_qc_pathway(sp_nitrile, dummy_p)["route"] == "rigid_no_chromophore"

    # 4. Helium P0-3 & P1-8 & Carbon P1-2: None inside all_isomers_prob_pct, bad sum, and explicit null atom_map_to_label
    mol_null, _ = cli.build_labeled_mol({"smiles": "[CH4:1]", "atom_map_to_label": None})
    assert mol_null.GetNumAtoms() == 1
    sp_bad_p = copy.deepcopy(menthol)
    sp_bad_p["qc_results"] = {
        "contract_version": "1.0",
        "dp4": {"completed": True, "all_isomers_prob_pct": {"iso1": None, "iso2": 99.0}},
    }
    w_bad, _ = cli._validate_spec_v2_contract(sp_bad_p, cli.build_labeled_mol(menthol)[0])
    assert any("got None" in w for w in w_bad), f"Expected None rejection in all_isomers_prob_pct, got: {w_bad}"

    # 5. Helium P1-5, P1-6 & Carbon P1-4: OOXML tblBorders before tblLook, tblGrid widths, tall figure clamp, mirror cosine label
    preset = json.loads((CURATOR_SCRIPTS.parent / "references" / "style_presets.json").read_text(encoding="utf-8"))["JACS风"]
    with tempfile.TemporaryDirectory(prefix="nmr_ooxml_") as td:
        td_p = Path(td)
        tall_fig = td_p / "Fig_ECD_tall.png"
        Image.new("RGB", (400, 1200), (240, 240, 240)).save(tall_fig)  # tall 1:3 portrait PNG
        sp_mir = copy.deepcopy(menthol)
        sp_mir["spec_schema_version"] = "2.0"
        sp_mir["qc_results"] = {
            "contract_version": "1.0",
            "ecd": {
                "completed": True,
                "assigned_enantiomer": "enantiomer",
                "assigned_stereo_descriptor": "(1S,3S,4R)-1",
                "cosine_similarity": -0.923,
                "fig_mirror_png": str(tall_fig),
            },
        }
        dx_p = cli.cmd_build_word(sp_mir, td_p / "out", "JACS风", preset)
        d = Document(str(dx_p))
        qc_tbl = d.tables[-1]
        pr_tags = [el.tag.split("}")[-1] for el in qc_tbl._tbl.tblPr]
        assert "tblBorders" in pr_tags and "tblLayout" in pr_tags
        if "tblLook" in pr_tags:
            assert pr_tags.index("tblBorders") < pr_tags.index("tblLook"), f"Bad OOXML tblPr order: {pr_tags}"
        grid_ws = [int(gc.get(qn("w:w"))) for gc in qc_tbl._tbl.tblGrid]
        assert grid_ws == [1300, 2800, 1000, 1100, 1000, 2100], f"Bad tblGrid widths: {grid_ws}"
        assert "0.923 (mirror)" in qc_tbl.rows[1].cells[2].text
        # Embedded tall portrait image must be height-clamped <= 4.65 inches!
        assert d.inline_shapes[0].height / 914400.0 <= 4.65
    print("[PASS] test_cascade_rename_and_audit_p0_p1_regressions (ALL dual-audit P0/P1 counterexamples PASS)")


def main() -> int:
    test_version_alignment()
    test_j_parser_parity()
    test_v1_backward_compat_and_v2_contract()
    test_layer6_bredt_macrocycle_and_stereo_j()
    test_draft_and_lock_numbering_mode_a()
    test_build_3d_mol_dft_chirality_and_autodiscovery()
    test_build_word_unified_qc_si_and_seq_fields()
    test_qc_pathway_decision_branches()
    test_cascade_rename_and_audit_p0_p1_regressions()
    print("\nALL np-nmr-suite Post-Dual-Audit regression tests PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
