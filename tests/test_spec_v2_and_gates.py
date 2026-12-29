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
    print("[PASS] test_draft_and_lock_numbering_mode_a")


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

        # 2. Full spec_v2 with BOTH DP4+ and ECD results must emit pure-black prose + SEQ TableS + SEQ FigureS + figures
        sp_v2 = copy.deepcopy(menthol)
        sp_v2["spec_schema_version"] = "2.0"
        sp_v2["qc_results"] = {
            "contract_version": "1.0",
            "hpc_project_slug": "menthol_full",
            "dp4": {
                "completed": True,
                "bank": "QM",
                "level": "mPW1PW91/6-31+G(d,p) (PCM)",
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
        assert "DP4+ probability analysis supported (1R*,3R*,4S*)-1a" in txt2
        assert "absolute configuration of 1 was assigned as (1R,3R,4S)-1" in txt2
        assert "Supporting Information — Quantum-Chemical Calculations (1)" in txt2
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
    print("[PASS] test_build_word_unified_qc_si_and_seq_fields (0 non-black runs, 2 SEQ TableS + 2 SEQ FigureS)")


def main() -> int:
    test_version_alignment()
    test_j_parser_parity()
    test_v1_backward_compat_and_v2_contract()
    test_layer6_bredt_macrocycle_and_stereo_j()
    test_draft_and_lock_numbering_mode_a()
    test_build_3d_mol_dft_chirality_and_autodiscovery()
    test_build_word_unified_qc_si_and_seq_fields()
    print("\nALL np-nmr-suite Phase 0+1+2 regression tests PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
