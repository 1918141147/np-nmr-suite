"""Independent third-party CASE (LSD 3.5.3) spectroscopic sufficiency auditor.

Translates a MoleculeData instance + any HMBC edge subset into a strictly standardized
LSD 3.5.3 input file (fixed 1D/HSQC/COSY/heteroatom-status constraints, varying ONLY the
HMBC list), invokes the official Windows LSD binary (`lsd.exe` + `outlsd.exe`), and reports:
  - exact constitutional isomer count (or cap/timeout indicator)
  - whether the ground-truth planar connectivity is present among LSD solutions
  - runtime in seconds

Strictly enforces single-threaded execution (safe for CPU cap <= 4 cores).
"""
from __future__ import annotations

import os
import re
import subprocess
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from rdkit import Chem

import shutil

def _read_windows_registry_env(var_name: str) -> str:
    """Fallback read of Windows User/Machine Registry env vars so newly-set LSD_BIN_DIR works without restarting older shells."""
    if os.name != "nt":
        return ""
    try:
        import winreg
        for hive, subkey in (
            (winreg.HKEY_CURRENT_USER, r"Environment"),
            (winreg.HKEY_LOCAL_MACHINE, r"SYSTEM\CurrentControlSet\Control\Session Manager\Environment"),
        ):
            try:
                with winreg.OpenKey(hive, subkey) as key:
                    val, _ = winreg.QueryValueEx(key, var_name)
                    if isinstance(val, str) and val.strip():
                        return os.path.expandvars(val.strip())
            except OSError:
                continue
    except Exception:
        pass
    return ""


def _resolve_lsd_binary(name: str) -> Path:
    names = (f"{name}.exe", name) if os.name == "nt" else (name,)
    env_dir = os.environ.get("LSD_BIN_DIR", "").strip() or _read_windows_registry_env("LSD_BIN_DIR")
    if env_dir:
        for nm in names:
            cand = Path(env_dir) / nm
            if cand.is_file():
                return cand
    for nm in names:
        found = shutil.which(nm)
        if found:
            return Path(found)
    local_dir = Path(__file__).resolve().parents[2] / "tools" / "lsd"
    for nm in names:
        cand = local_dir / nm
        if cand.is_file():
            return cand
    return Path(names[0])

def find_lsd_binaries() -> Tuple[Optional[Path], Optional[Path]]:
    """Dynamically locate official LSD 3.5.3 binaries (LSD_BIN_DIR/winreg, PATH, or local tools/lsd)."""
    l_exe = _resolve_lsd_binary("lsd")
    o_exe = _resolve_lsd_binary("outlsd")
    return (l_exe if l_exe.is_file() else None), (o_exe if o_exe.is_file() else None)


LSD_EXE = _resolve_lsd_binary("lsd")
OUTLSD_EXE = _resolve_lsd_binary("outlsd")


@dataclass
class LSDAuditResult:
    label: str
    regime: str
    n_hmbc_in: int
    n_hmbc_lsd: int
    n_solutions: int
    capped: bool
    timed_out: bool
    true_structure_found: Optional[bool]
    elapsed_s: float
    exit_code: int
    status_note: str = ""
    sample_isomer_smiles: List[str] = field(default_factory=list)


def _canonical_planar_smiles(mol_or_smi) -> Optional[str]:
    """Return canonical stereochemistry-stripped SMILES for constitutional graph equality."""
    if isinstance(mol_or_smi, str):
        m = Chem.MolFromSmiles(mol_or_smi)
    else:
        m = Chem.Mol(mol_or_smi)
    if m is None:
        return None
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for b in m.GetBonds():
        b.SetStereo(Chem.BondStereo.STEREONONE)
    try:
        Chem.SanitizeMol(m)
        return Chem.MolToSmiles(m, isomericSmiles=False, canonical=True)
    except Exception:
        return None


def _rdkit_hyb_to_lsd(atom: Chem.Atom) -> int:
    hyb = atom.GetHybridization()
    if hyb == Chem.HybridizationType.SP:
        return 1
    if hyb == Chem.HybridizationType.SP2:
        return 2
    return 3


def _build_lsd_text(
    md,
    hmbc_edges: Sequence[Tuple[str, str]],
    regime: str = "L2_hetero_silent_fixed",
    max_solutions: int = 2000,
    max_time_s: int = 12,
    uncoverable_internal_bonds: Optional[Set[frozenset]] = None,
) -> Tuple[str, int]:
    """Generate LSD 3.5.3 input text.

    Regimes (all share 100% identical 1D+HSQC+COSY inputs, swapping ONLY HMBC edges):
      - 'L1_spectroscopic': MULT (1D/DEPT/HSQC) + carbonyl C=O BOND + carbon heteroatom-neighbor
        PROP (13C shift status) + HSQC + COSY + HMBC. Zero non-carbonyl bonds given.
      - 'L2_hetero_silent_fixed': L1 + terminal -OH/-NH2 and NMR-silent heteroatom bonds
        (e.g. O-O peroxide or uncoverable internal C-O bridges with 0 raw HMBC) fixed;
        ALL non-COSY C-C bonds and ALL HMBC-covered C-O/C-N bridges remain 100% FREE.
    """
    mol = md.mol
    lbl_to_rdidx: Dict[str, int] = {}
    for a in mol.GetAtoms():
        lbl_to_rdidx[a.GetProp("jnp")] = a.GetIdx()

    # Deterministic 1-based LSD numbering: carbons first, then heteroatoms
    atoms_sorted = sorted(
        mol.GetAtoms(),
        key=lambda a: (0 if a.GetAtomicNum() == 6 else 1, a.GetIdx()),
    )
    lbl_to_lsd: Dict[str, int] = {}
    rdidx_to_lsd: Dict[int, int] = {}
    for i, a in enumerate(atoms_sorted, start=1):
        lbl_to_lsd[a.GetProp("jnp")] = i
        rdidx_to_lsd[a.GetIdx()] = i

    lines: List[str] = [
        f"; Auto-generated LSD 3.5.3 audit file for {md.compound_id} ({regime})",
        "CNTD 1",
        f"MAXS {max_solutions}",
        f"MAXT {max_time_s}",
        "",
    ]

    # 1. MULT lines: index, symbol, hybridization (1/2/3), attached H count, [formal charge]
    for a in atoms_sorted:
        idx = rdidx_to_lsd[a.GetIdx()]
        sym = a.GetSymbol()
        nh = int(a.GetTotalNumHs())
        chg = int(a.GetFormalCharge())
        # Count Kekule double/triple bonds (LSD 3.5.3 manual rules):
        #   - triple bond or >=2 double bonds -> sp (1)
        #   - exactly 1 double bond (or aromatic C) -> sp2 (2)
        #   - otherwise -> sp3 (3)
        # Hypervalent atoms: S4 / S6, P5, N5.
        n_double = sum(1 for b in a.GetBonds() if 1.9 <= b.GetBondTypeAsDouble() < 2.9)
        n_triple = sum(1 for b in a.GetBonds() if b.GetBondTypeAsDouble() >= 2.9)
        tot_val = int(a.GetTotalValence())

        lsd_sym = sym
        if sym == "S":
            lsd_sym = "S6" if tot_val >= 6 else ("S4" if tot_val == 4 else "S")
        elif sym == "P":
            lsd_sym = "P5" if tot_val >= 5 else "P"
        elif sym == "N":
            lsd_sym = "N5" if tot_val >= 5 else "N"

        if sym == "O":
            if chg == 1:
                hyb = 2
            else:
                hyb = 2 if n_double >= 1 else 3
        elif sym == "C":
            has_arom = a.GetIsAromatic() or any(1.4 <= b.GetBondTypeAsDouble() < 1.9 for b in a.GetBonds())
            if n_triple >= 1 or n_double >= 2:
                hyb = 1
            elif n_double == 1 or has_arom:
                hyb = 2
            else:
                hyb = 3
        else:
            if n_triple >= 1 or n_double >= 2:
                hyb = 1
            elif n_double == 1:
                hyb = 2
            else:
                hyb = 3

        if chg != 0:
            lines.append(f"MULT {idx} {lsd_sym} {hyb} {nh} {chg}")
        else:
            lines.append(f"MULT {idx} {lsd_sym} {hyb} {nh}")

    lines.append("")

    # 2. Standard 1D/IR functional group BOND constraints (identical across all HMBC sets!)
    fixed_bonds: Set[Tuple[int, int]] = set()
    # Always fix unambiguous terminal X=O double bonds (C=O, S=O, P=O; degree-1 sp2 neutral oxygen)
    for b in mol.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if b.GetBondTypeAsDouble() >= 1.9:
            if (a1.GetSymbol() == "O" and a1.GetDegree() == 1 and a2.GetSymbol() in ("C", "S", "P")) or (
                a2.GetSymbol() == "O" and a2.GetDegree() == 1 and a1.GetSymbol() in ("C", "S", "P")
            ):
                u, v = sorted((rdidx_to_lsd[a1.GetIdx()], rdidx_to_lsd[a2.GetIdx()]))
                fixed_bonds.add((u, v))

    if regime == "L2_hetero_silent_fixed":
        # Fix terminal -OH / -NH2 groups WITHOUT observed active-H HMBCs (chemically silent to C/H HMBC)
        # AND fix NMR-blind internal heteroatom bonds (0 covering raw HMBCs, e.g. O-O peroxide)
        uncov = uncoverable_internal_bonds or set()
        for b in mol.GetBonds():
            a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
            l1, l2 = a1.GetProp("jnp"), a2.GetProp("jnp")
            is_terminal_silent_het = (
                (a1.GetSymbol() != "C" and a1.GetDegree() == 1 and l1 not in md.active_h_labels)
                or (a2.GetSymbol() != "C" and a2.GetDegree() == 1 and l2 not in md.active_h_labels)
            )
            is_oo = (a1.GetSymbol() == "O" and a2.GetSymbol() == "O")
            is_uncov_het = (frozenset({l1, l2}) in uncov) and (a1.GetSymbol() != "C" or a2.GetSymbol() != "C")
            if is_terminal_silent_het or is_oo or is_uncov_het:
                u, v = sorted((rdidx_to_lsd[a1.GetIdx()], rdidx_to_lsd[a2.GetIdx()]))
                fixed_bonds.add((u, v))

    for u, v in sorted(fixed_bonds):
        lines.append(f"BOND {u} {v}")

    # 3. Carbon heteroatom-neighbor PROP constraints (standard 13C shift status, like strych.lsd)
    has_het = any(a.GetAtomicNum() != 6 for a in atoms_sorted)
    if has_het:
        lines.append("")
        lines.append("HETE L1")
        for a in atoms_sorted:
            if a.GetAtomicNum() == 6:
                n_het_nbrs = sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum() != 6)
                idx = rdidx_to_lsd[a.GetIdx()]
                # Exact heteroatom neighbor count (from 13C chemical shift / oxygenation status)
                if n_het_nbrs == 0:
                    # Strictly carbon-only neighbors: use CARB L2 -> PROP idx 0 L2 (all neighbors are carbon)
                    pass
                else:
                    lines.append(f"PROP {idx} {n_het_nbrs} L1")
        # Also forbid non-oxygenated aliphatic/aromatic carbons from grabbing free O/N
        non_het_cs = [
            rdidx_to_lsd[a.GetIdx()]
            for a in atoms_sorted
            if a.GetAtomicNum() == 6 and sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum() != 6) == 0
        ]
        if non_het_cs:
            lines.append("CARB L2")
            # Chunk list lines to stay well under LSD line length limit
            for ci in range(0, len(non_het_cs), 15):
                chunk = non_het_cs[ci:ci + 15]
                lname = f"L{10 + ci // 15}"
                lines.append(f"LIST {lname} " + " ".join(map(str, chunk)))
                lines.append(f"PROP {lname} 0 L2")

    lines.append("")

    # 4. Identify protonated heavy atoms (eligible proton IDs for HMQC/COSY/HMBC)
    hsqc_set: Set[int] = set()
    for a in atoms_sorted:
        if a.GetTotalNumHs() > 0:
            hsqc_set.add(rdidx_to_lsd[a.GetIdx()])

    # 5. COSY correlations (only between atoms with H, strictly 1 bond apart on true graph)
    cosy_pairs: Set[Tuple[int, int]] = set()
    used_protons: Set[int] = set()
    for pair in md.cosy_bonds:
        u_lbl, v_lbl = sorted(pair)
        if u_lbl in lbl_to_lsd and v_lbl in lbl_to_lsd:
            ui, vi = lbl_to_lsd[u_lbl], lbl_to_lsd[v_lbl]
            if ui in hsqc_set and vi in hsqc_set:
                a, b = (ui, vi) if ui < vi else (vi, ui)
                cosy_pairs.add((a, b))
                used_protons.add(a)
                used_protons.add(b)

    # 6. HMBC correlations: LSD syntax is `HMBC <carbon_dst> <proton_src>`
    # Lossless command deduplication (respects LSD 3.5.3 300-command limit on 70+ HA molecules):
    #   - Skip HMBC(u, v) when {u, v} is already asserted at dist==1 via BOND or COSY.
    #   - Deduplicate unordered pair {u, v} since `1 <= dist_G(u, v) <= 2` is symmetric.
    #   - Emit HMQC only for protons actually referenced in COSY or HMBC.
    dist1_pairs: Set[Tuple[int, int]] = set(fixed_bonds) | set(cosy_pairs)
    lsd_hmbc_pairs: List[Tuple[int, int]] = []
    seen_hmbc_undir: Set[Tuple[int, int]] = set()
    import networkx as nx
    for src_lbl, dst_lbl in hmbc_edges:
        if src_lbl not in lbl_to_lsd or dst_lbl not in lbl_to_lsd:
            continue
        try:
            d_heavy = nx.shortest_path_length(md.graph, src_lbl, dst_lbl)
        except Exception:
            continue
        if d_heavy not in (1, 2):
            continue
        si = lbl_to_lsd[src_lbl]
        di = lbl_to_lsd[dst_lbl]
        if si not in hsqc_set:
            continue
        ukey = (si, di) if si < di else (di, si)
        if ukey in dist1_pairs or ukey in seen_hmbc_undir:
            continue
        seen_hmbc_undir.add(ukey)
        lsd_hmbc_pairs.append((di, si))
        used_protons.add(si)

    for idx in sorted(used_protons):
        lines.append(f"HMQC {idx} {idx}")
    lines.append("")
    for u, v in sorted(cosy_pairs):
        lines.append(f"COSY {u} {v}")
    lines.append("")
    for di, si in lsd_hmbc_pairs:
        lines.append(f"HMBC {di} {si}")

    lines.append("EXIT")
    return "\n".join(lines) + "\n", len(lsd_hmbc_pairs)


def run_lsd_audit(
    md,
    hmbc_edges: Sequence[Tuple[str, str]],
    label: str = "subset",
    regime: str = "L2_hetero_silent_fixed",
    max_solutions: int = 2000,
    max_time_s: int = 12,
    uncoverable_internal_bonds: Optional[Set[frozenset]] = None,
    save_lsd_path: Optional[Path] = None,
) -> LSDAuditResult:
    """Run LSD 3.5.3 on `hmbc_edges` and return exact isomer count + ground-truth verification."""
    lsd_exe, outlsd_exe = find_lsd_binaries()
    if not lsd_exe:
        raise FileNotFoundError(f"LSD binary not found at {LSD_EXE}")

    lsd_text, n_hmbc_lsd = _build_lsd_text(
        md,
        hmbc_edges,
        regime=regime,
        max_solutions=max_solutions,
        max_time_s=max_time_s,
        uncoverable_internal_bonds=uncoverable_internal_bonds,
    )
    if save_lsd_path is not None:
        save_lsd_path.parent.mkdir(parents=True, exist_ok=True)
        save_lsd_path.write_text(lsd_text, encoding="utf-8")

    true_smi = _canonical_planar_smiles(md.mol)

    with tempfile.TemporaryDirectory(prefix="lsd_audit_") as tmpdir:
        tmp = Path(tmpdir)
        in_file = tmp / "case.lsd"
        in_file.write_text(lsd_text, encoding="utf-8")
        t0 = time.perf_counter()
        proc = subprocess.run(
            [str(lsd_exe), "case.lsd"],
            cwd=str(tmp),
            capture_output=True,
            text=True,
            timeout=max_time_s + 15,
        )
        elapsed = time.perf_counter() - t0
        out_all = (proc.stdout or "") + "\n" + (proc.stderr or "")

        n_sol = -1
        m_sol = re.search(r"(\d+)\s+solutions?\s+found", out_all, re.I)
        m_cap = re.search(r"after\s+(\d+)\s+solutions?", out_all, re.I)
        if m_sol:
            n_sol = int(m_sol.group(1))
        elif m_cap:
            n_sol = int(m_cap.group(1))
        elif "No solution" in out_all or "0 solution" in out_all:
            n_sol = 0

        capped = (m_cap is not None) or (n_sol >= max_solutions) or ("too many solutions" in out_all.lower())
        timed_out = ("time limit" in out_all.lower()) or (elapsed >= max_time_s - 0.25 and n_sol >= 0)

        sol_file = tmp / "case.sol"
        true_found: Optional[bool] = None
        sample_smis: List[str] = []
        if sol_file.exists() and n_sol > 0:
            # Convert solutions to SMILES via outlsd.exe 5
            try:
                p_out = subprocess.run(
                    [str(outlsd_exe), "5"],
                    cwd=str(tmp),
                    input=sol_file.read_text(encoding="latin-1", errors="ignore"),
                    capture_output=True,
                    text=True,
                    timeout=15,
                )
                raw_smis = [ln.strip() for ln in (p_out.stdout or "").splitlines() if ln.strip()]
                canon_set = set()
                for rs in raw_smis:
                    cs = _canonical_planar_smiles(rs)
                    if cs:
                        canon_set.add(cs)
                # Deduplicate constitutional isomers by canonical SMILES (LSD may emit symmetry-duplicate atom numberings!)
                if not capped and not timed_out:
                    n_sol_unique = len(canon_set)
                    status_note = f"raw_lsd={n_sol}, unique_const_isomers={n_sol_unique}"
                    n_sol = n_sol_unique
                else:
                    status_note = f"raw_lsd={n_sol} (capped/timed_out), unique_in_sample={len(canon_set)}"
                true_found = (true_smi in canon_set) if true_smi else None
                sample_smis = sorted(canon_set)[:5]
            except Exception as ex:
                status_note = f"outlsd_err: {ex}"
        else:
            status_note = out_all.strip().splitlines()[-1] if out_all.strip() else "no_output"

    return LSDAuditResult(
        label=label,
        regime=regime,
        n_hmbc_in=len(hmbc_edges),
        n_hmbc_lsd=n_hmbc_lsd,
        n_solutions=n_sol,
        capped=capped,
        timed_out=timed_out,
        true_structure_found=true_found,
        elapsed_s=round(elapsed, 3),
        exit_code=proc.returncode,
        status_note=status_note,
        sample_isomer_smiles=sample_smis,
    )
