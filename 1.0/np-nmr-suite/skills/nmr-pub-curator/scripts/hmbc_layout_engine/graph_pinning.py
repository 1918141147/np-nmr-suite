"""Module 1: Mathematical structural pinning via Weighted Set Cover + Anti-Isomer Hitting Set.

Determines the minimal HMBC subsets (Basic vs Strict) that preserve 100% of the
bond-witnessing and local-isomer-falsifying power of the full raw HMBC dataset,
explicitly keeping active-H (OH/NH) and heteroatom HMBCs intact.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, FrozenSet, List, Optional, Set, Tuple

# Respect local CPU concurrency cap <= 4
for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "2")

import networkx as nx
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from .mol_loader import MoleculeData, load_molecule


@dataclass
class AntiIsomerCut:
    cut_id: str
    category: str  # 'relocate_substituent', 'flip_cosy_chain', 'swap_adjacent', 'rewire_bridge'
    description: str
    falsifiers: FrozenSet[Tuple[str, str]]  # Observed 2J/3J HMBC edges with d_G'(u, v) >= 3


@dataclass
class DirectionalPolicy:
    """Chemically intuitive HMBC arrow-direction policy (tunable knobs)."""
    ban_to_methyl_when_reverse_exists: bool = True  # Hard-ban H -> CH3 when CH3 -> C is observed
    w_to_methyl_fallback: float = 350.0             # Huge soft penalty if only H -> CH3 exists (never fake-flip!)
    forbid_mutual_pair: bool = True                 # Prevent drawing both u->v and v->u simultaneously
    bonus_methyl_src: float = -12.0                 # Reward strong singlet/terminal methyl starting arrows
    bonus_active_h_src: float = -10.0               # Reward diagnostic OH/NH starting arrows
    penalty_ch2_src: float = 8.0                    # Mildly prefer crisp CH/CH3 over crowded CH2
    bonus_quat_dst: float = -3.0                    # Mildly prefer terminating on quaternary/carbonyl C


@dataclass
class PinningModel:
    compound_id: str
    candidate_edges: List[Tuple[str, str]]  # All eligible 2J/3J observed HMBCs (after directional filtering)
    excluded_edges: List[Tuple[str, str, str]]  # e.g., 4J or banned reverse-to-methyl edges
    to_methyl_fallback_edges: Set[Tuple[str, str]]  # Unidirectional H->CH3 kept only as last-resort fallback
    coverable_bonds: List[Tuple[str, str]]  # Non-COSY bonds coverable by raw 2J/3J HMBC
    uncoverable_internal_bonds: List[Tuple[str, str]]  # Non-COSY internal bonds with 0 raw HMBC witnesses
    terminal_hetero_bonds: List[Tuple[str, str]]  # Terminal C=O or unobserved free -OH
    bond_witnesses: Dict[Tuple[str, str], List[Tuple[str, str]]]  # bond -> list of witnessing HMBCs
    isolated_anchors: Dict[str, List[Tuple[str, str]]]  # isolated C/active-H -> incident HMBCs
    all_cuts: List[AntiIsomerCut]
    pruned_cuts: List[AntiIsomerCut]  # Non-dominated minimal hitting-set cuts
    unfalsifiable_isomers: List[str]
    edge_chem_cost: Dict[Tuple[str, str], float] = field(default_factory=dict)
    edge_direction_cost: Dict[Tuple[str, str], float] = field(default_factory=dict)
    policy: DirectionalPolicy = field(default_factory=DirectionalPolicy)
    must_include_edges: List[Tuple[str, str]] = field(default_factory=list)
    must_exclude_edges: List[Tuple[str, str]] = field(default_factory=list)


def _bond_key(u: str, v: str) -> Tuple[str, str]:
    return (u, v) if u <= v else (v, u)


def _is_terminal_unobserved_hetero(G: nx.Graph, u: str, v: str, active_h_labels: Set[str]) -> bool:
    """True for terminal =O or unobserved free -OH (deg=1 non-carbon without observed HMBC)."""
    for a, b in ((u, v), (v, u)):
        if G.nodes[a]["atomic_num"] != 6 and G.degree(a) == 1 and a not in active_h_labels:
            return True
    return False


def _generate_anti_isomers(
    md: MoleculeData,
    eligible_edges: List[Tuple[str, str]],
) -> Tuple[List[AntiIsomerCut], List[str]]:
    """Generate chemically meaningful local decoy isomers and compute strict falsifiers (d_G' >= 3)."""
    G = md.graph
    cuts: List[AntiIsomerCut] = []
    unfalsifiable: List[str] = []
    cosy_G = nx.Graph()
    cosy_G.add_nodes_from(G.nodes())
    for pair in md.cosy_bonds:
        u, v = tuple(pair)
        cosy_G.add_edge(u, v)

    def eval_decoy(G_decoy: nx.Graph, cut_id: str, cat: str, desc: str):
        falsifiers = []
        for u, v in eligible_edges:
            if not nx.has_path(G_decoy, u, v):
                falsifiers.append((u, v))
            else:
                d_dec = nx.shortest_path_length(G_decoy, u, v)
                # Strict falsification: observed 2J/3J becomes impossible >= 4J (d_heavy >= 3)
                if d_dec >= 3:
                    falsifiers.append((u, v))
        if falsifiers:
            cuts.append(AntiIsomerCut(cut_id, cat, desc, frozenset(falsifiers)))
        else:
            unfalsifiable.append(f"[{cat}] {desc}")

    # Category 1: Relocate isolated non-COSY substituents (methyls, active-H OH, OCH3 group)
    # Include both degree-1 carbons (methyls) and degree-1 active-H heteroatoms (e.g. 17-OH),
    # plus 2-atom methoxy groups like 6-OCH3 -> O-6 -> 6
    seen_reloc = set()
    for node in sorted(G.nodes()):
        if cosy_G.degree(node) > 0:
            continue
        if G.degree(node) != 1:
            continue
        parent = next(G.neighbors(node))
        # Determine moving unit: if parent is 2-deg oxygen (like O-6 in 6-OCH3), move whole OCH3!
        move_root = node
        anchor = parent
        attach_edge = (node, parent)
        if G.nodes[parent]["atomic_num"] == 8 and G.degree(parent) == 2 and node != parent:
            other = next(nb for nb in G.neighbors(parent) if nb != node)
            move_root = parent
            anchor = other
            attach_edge = (parent, other)
        elif G.nodes[node]["atomic_num"] != 6 and node not in md.active_h_labels:
            continue  # skip carbonyl =O or silent -OH

        # Try reattaching to skeleton carbons at distance 1 from anchor (and 2 within same ring)
        cand_targets = [
            nb for nb in G.neighbors(anchor)
            if nb != move_root and G.nodes[nb]["atomic_num"] == 6 and G.degree(nb) >= 2
        ]
        for tgt in sorted(cand_targets):
            key = (node, anchor, tgt)
            if key in seen_reloc:
                continue
            seen_reloc.add(key)
            Gd = G.copy()
            Gd.remove_edge(*attach_edge)
            Gd.add_edge(move_root, tgt, order=1)
            eval_decoy(
                Gd,
                f"reloc_{node}_{anchor}_to_{tgt}",
                "relocate_substituent",
                f"取代基 {node} 从 C-{anchor} 错挂到邻位 C-{tgt}",
            )

    # Category 2: Flip linear COSY chain fragments of length 2..4 with external attachments
    for comp in nx.connected_components(cosy_G):
        if len(comp) < 2 or len(comp) > 5:
            continue
        sub = cosy_G.subgraph(comp)
        # Check if simple path (all degrees <= 2, two endpoints of deg 1)
        ends = [n for n in sub.nodes() if sub.degree(n) == 1]
        if len(ends) != 2 or any(sub.degree(n) > 2 for n in sub.nodes()):
            continue
        chain = nx.shortest_path(sub, ends[0], ends[1])
        # Build flipped graph by swapping node identities along reversed chain (preserving internal COSY!)
        rev_map = {chain[i]: chain[-(i + 1)] for i in range(len(chain))}
        # Only meaningful if external attachments actually change
        Gd = nx.relabel_nodes(G, rev_map, copy=True)
        # Check whether the labeled edge set actually changed
        e_orig = {frozenset(e) for e in G.edges()}
        e_new = {frozenset(e) for e in Gd.edges()}
        if e_orig != e_new:
            chain_str = "-".join(chain)
            eval_decoy(
                Gd,
                f"flip_{'_'.join(chain)}",
                "flip_cosy_chain",
                f"COSY 片段 ({chain_str}) 头尾翻转拼装",
            )

    # Category 3: Swap two adjacent non-COSY skeleton carbons/carbonyls (tests regio-assignment!)
    for u, v in sorted(_bond_key(a, b) for a, b in G.edges()):
        if frozenset((u, v)) in md.cosy_bonds:
            continue
        if G.nodes[u]["atomic_num"] != 6 or G.nodes[v]["atomic_num"] != 6:
            continue
        if G.degree(u) < 2 or G.degree(v) < 2:
            continue
        # Only swap if neither is locked to a distinct large COSY network that makes swap trivial?
        # Even better: check if swapping u <-> v preserves ALL COSY bonds; if it breaks COSY, COSY already ruled it out!
        Gd = nx.relabel_nodes(G, {u: v, v: u}, copy=True)
        cosy_preserved = all(Gd.has_edge(*tuple(cb)) for cb in md.cosy_bonds)
        if not cosy_preserved:
            continue
        e_orig = {frozenset(e) for e in G.edges()}
        e_new = {frozenset(e) for e in Gd.edges()}
        if e_orig != e_new:
            eval_decoy(
                Gd,
                f"swap_{u}_{v}",
                "swap_adjacent",
                f"相邻非 COSY 碳 C-{u} 与 C-{v} 身份互换",
            )

    # Category 4: Rewire 2-degree heteroatom bridges (ether / hemiketal / imide NH)
    for node in sorted(G.nodes()):
        if G.nodes[node]["atomic_num"] == 6 or G.degree(node) != 2:
            continue
        nbs = sorted(G.neighbors(node))
        for idx_end in (0, 1):
            u_end = nbs[idx_end]
            other_end = nbs[1 - idx_end]
            # Try reattaching bridge end u_end to a carbon neighbor of u_end
            for alt in sorted(G.neighbors(u_end)):
                if alt in (node, other_end) or G.nodes[alt]["atomic_num"] != 6 or G.degree(alt) < 2:
                    continue
                Gd = G.copy()
                Gd.remove_edge(node, u_end)
                Gd.add_edge(node, alt, order=1)
                eval_decoy(
                    Gd,
                    f"bridge_{node}_{u_end}_to_{alt}",
                    "rewire_bridge",
                    f"杂原子桥 {node} 的 {u_end} 端错连到 C-{alt}",
                )

    return cuts, unfalsifiable


def _prune_dominated_cuts(cuts: List[AntiIsomerCut]) -> List[AntiIsomerCut]:
    """Remove duplicate and superset cuts (if D1 is subset of D2, hitting D1 automatically hits D2)."""
    by_set: Dict[FrozenSet[Tuple[str, str]], AntiIsomerCut] = {}
    for c in cuts:
        if c.falsifiers not in by_set:
            by_set[c.falsifiers] = c
        else:
            # Merge description for interpretability
            prev = by_set[c.falsifiers]
            if c.description not in prev.description and len(prev.description) < 120:
                prev.description += " / " + c.description

    unique_cuts = sorted(by_set.values(), key=lambda c: (len(c.falsifiers), c.cut_id))
    kept: List[AntiIsomerCut] = []
    for c in unique_cuts:
        if any(k.falsifiers.issubset(c.falsifiers) for k in kept):
            continue
        kept.append(c)
    return kept


def build_pinning_model(
    md: MoleculeData,
    policy: Optional[DirectionalPolicy] = None,
    must_include: Optional[List[Tuple[str, str]]] = None,
    must_exclude: Optional[List[Tuple[str, str]]] = None,
) -> PinningModel:
    if policy is None:
        policy = DirectionalPolicy()
    G = md.graph
    mi_set = set(must_include if must_include is not None else md.must_include_hmbc)
    me_set = set(must_exclude if must_exclude is not None else md.must_exclude_hmbc) - mi_set
    eligible_edges: List[Tuple[str, str]] = []
    excluded_edges: List[Tuple[str, str, str]] = []
    to_methyl_fallback_edges: Set[Tuple[str, str]] = set()

    for e in sorted(md.raw_hmbc):
        meta = md.raw_hmbc_meta[e]
        if e in me_set:
            excluded_edges.append((e[0], e[1], "user_must_exclude"))
            continue
        if e in mi_set:
            # User explicit must-include overrides directional/J-order filters!
            eligible_edges.append(e)
            continue
        if meta["j_order"] not in (2, 3):
            excluded_edges.append((e[0], e[1], f"{meta['j_order']}J_excluded_from_pinning"))
            continue
        # Directional Policy Rule 1: hard-ban H -> CH3 whenever observed reverse CH3 -> C exists!
        if policy.ban_to_methyl_when_reverse_exists and meta["is_to_methyl"] and meta["has_reverse_obs"]:
            excluded_edges.append((e[0], e[1], f"banned_to_methyl_use_reverse_{e[1]}->{e[0]}"))
            continue
        if meta["is_to_methyl"] and not meta["has_reverse_obs"]:
            to_methyl_fallback_edges.add(e)
        eligible_edges.append(e)
    active_mi = [e for e in sorted(mi_set) if e in eligible_edges]

    # Classify all non-COSY heavy-atom bonds
    coverable_bonds: List[Tuple[str, str]] = []
    uncoverable_internal_bonds: List[Tuple[str, str]] = []
    terminal_hetero_bonds: List[Tuple[str, str]] = []
    bond_witnesses: Dict[Tuple[str, str], List[Tuple[str, str]]] = {}

    for u, v in sorted(_bond_key(a, b) for a, b in G.edges()):
        if frozenset((u, v)) in md.cosy_bonds:
            continue
        if _is_terminal_unobserved_hetero(G, u, v, md.active_h_labels):
            terminal_hetero_bonds.append((u, v))
            continue
        f_uv = frozenset((u, v))
        witnesses = [
            e for e in eligible_edges
            if f_uv in md.raw_hmbc_meta[e]["common_edges"]
        ]
        if witnesses:
            coverable_bonds.append((u, v))
            bond_witnesses[(u, v)] = witnesses
        else:
            uncoverable_internal_bonds.append((u, v))

    # Isolated anchor check: every non-COSY quaternary carbon, isolated methyl, or observed active-H
    cosy_nodes = set()
    for cb in md.cosy_bonds:
        cosy_nodes.update(cb)
    isolated_anchors: Dict[str, List[Tuple[str, str]]] = {}
    for node in sorted(G.nodes()):
        if node in cosy_nodes:
            continue
        is_carbon = (G.nodes[node]["atomic_num"] == 6)
        is_act_h = (node in md.active_h_labels)
        if not (is_carbon or is_act_h):
            continue
        inc = [e for e in eligible_edges if e[0] == node or e[1] == node]
        if inc:
            isolated_anchors[node] = inc

    # Anti-isomer cuts
    all_cuts, unfalsifiable = _generate_anti_isomers(md, eligible_edges)
    pruned_cuts = _prune_dominated_cuts(all_cuts)

    # Chemical preference & directional habit cost per edge (lower = more desirable chemically)
    edge_chem_cost: Dict[Tuple[str, str], float] = {}
    edge_direction_cost: Dict[Tuple[str, str], float] = {}
    for e in eligible_edges:
        m = md.raw_hmbc_meta[e]
        cost = 0.0
        if m["is_cosy_redundant"]:
            cost += 0.85  # Prefer non-COSY-redundant HMBCs
        if m["weak"]:
            cost += 0.40
        if m["overlap"]:
            cost += 0.20
        # Gentle tie-break favoring shorter 2D chord length
        cost += 0.004 * m["chord_len_pt"]
        edge_chem_cost[e] = cost

        # Explicit directional habit cost (in MILP objective pt units directly!)
        dcost = 0.0
        if e in to_methyl_fallback_edges:
            dcost += policy.w_to_methyl_fallback
        if m["is_methyl_src"]:
            dcost += policy.bonus_methyl_src
        if m["is_active_h"]:
            dcost += policy.bonus_active_h_src
        if m["is_ch2_src"]:
            dcost += policy.penalty_ch2_src
        if m["is_quaternary_dst"]:
            dcost += policy.bonus_quat_dst
        edge_direction_cost[e] = dcost

    return PinningModel(
        compound_id=md.compound_id,
        candidate_edges=eligible_edges,
        excluded_edges=excluded_edges,
        to_methyl_fallback_edges=to_methyl_fallback_edges,
        coverable_bonds=coverable_bonds,
        uncoverable_internal_bonds=uncoverable_internal_bonds,
        terminal_hetero_bonds=terminal_hetero_bonds,
        bond_witnesses=bond_witnesses,
        isolated_anchors=isolated_anchors,
        all_cuts=all_cuts,
        pruned_cuts=pruned_cuts,
        unfalsifiable_isomers=unfalsifiable,
        edge_chem_cost=edge_chem_cost,
        edge_direction_cost=edge_direction_cost,
        policy=policy,
        must_include_edges=active_mi,
        must_exclude_edges=sorted(me_set),
    )


def solve_pure_pinning(pm: PinningModel, strict: bool = True) -> dict:
    """Solve pure Module 1 minimum-cardinality HMBC selection (Basic vs Strict)."""
    edges = pm.candidate_edges
    n = len(edges)
    idx = {e: i for i, e in enumerate(edges)}

    # Objective: 1000.0 per edge (dominates directional bonuses so cardinality stays strictly minimum!)
    c = np.array([1000.0 + pm.edge_chem_cost[e] * 5.0 + pm.edge_direction_cost[e] for e in edges], dtype=float)
    rows_A = []
    lbs = []
    ubs = []

    # 1. Cover every coverable non-COSY bond at least once
    for b in pm.coverable_bonds:
        row = np.zeros(n, dtype=float)
        for e in pm.bond_witnesses[b]:
            row[idx[e]] = 1.0
        rows_A.append(row)
        lbs.append(1.0)
        ubs.append(np.inf)

    # 2. Isolated anchors (isolated C / methyl / active H) at least 1 incident edge
    for node, inc in pm.isolated_anchors.items():
        row = np.zeros(n, dtype=float)
        for e in inc:
            row[idx[e]] = 1.0
        rows_A.append(row)
        lbs.append(1.0)
        ubs.append(np.inf)

    # 3. Strict anti-isomer hitting-set cuts
    if strict:
        for cut in pm.pruned_cuts:
            row = np.zeros(n, dtype=float)
            for e in cut.falsifiers:
                if e in idx:
                    row[idx[e]] = 1.0
            rows_A.append(row)
            lbs.append(1.0)
            ubs.append(np.inf)

    # 4. Optional mutual-pair anti-redundancy (x[u->v] + x[v->u] <= 1, unless user forced both)
    if pm.policy.forbid_mutual_pair:
        mi_set = set(pm.must_include_edges)
        seen_mp = set()
        for u, v in edges:
            pair_k = (u, v) if u < v else (v, u)
            if pair_k in seen_mp:
                continue
            if (v, u) in idx and not ((u, v) in mi_set and (v, u) in mi_set):
                seen_mp.add(pair_k)
                row = np.zeros(n, dtype=float)
                row[idx[(u, v)]] = 1.0
                row[idx[(v, u)]] = 1.0
                rows_A.append(row)
                lbs.append(-np.inf)
                ubs.append(1.0)

    # 5. User must-include hard constraints (x_e == 1)
    for e in pm.must_include_edges:
        if e in idx:
            row = np.zeros(n, dtype=float)
            row[idx[e]] = 1.0
            rows_A.append(row)
            lbs.append(1.0)
            ubs.append(1.0)

    A = np.vstack(rows_A)
    res = milp(
        c=c,
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A, lbs, ubs),
        options={"presolve": True},
    )
    if not res.success:
        raise RuntimeError(f"Pure pinning MILP failed ({pm.compound_id}, strict={strict}): {res.message}")

    selected = [edges[i] for i in range(n) if res.x[i] > 0.5]
    return {
        "strict": strict,
        "n_edges": len(selected),
        "selected": selected,
        "status": res.message,
    }


def audit_subset_pinning(pm: PinningModel, subset: List[Tuple[str, str]]) -> dict:
    """Verify how well ANY HMBC subset (e.g., baseline, Sol 1, Sol 2) pins the structure & obeys direction rules."""
    S = set(subset)
    missed_bonds = [b for b in pm.coverable_bonds if not any(e in S for e in pm.bond_witnesses[b])]
    missed_anchors = [k for k, inc in pm.isolated_anchors.items() if not any(e in S for e in inc)]
    missed_cuts = [c for c in pm.all_cuts if not (S & c.falsifiers)]
    to_methyl_used = [e for e in subset if e in pm.to_methyl_fallback_edges]
    mutual_pairs = [(u, v) for (u, v) in subset if u < v and (v, u) in S]
    return {
        "n_edges": len(subset),
        "bonds_covered": len(pm.coverable_bonds) - len(missed_bonds),
        "bonds_total": len(pm.coverable_bonds),
        "missed_bonds": missed_bonds,
        "missed_anchors": missed_anchors,
        "isomers_falsified": len(pm.all_cuts) - len(missed_cuts),
        "isomers_total": len(pm.all_cuts),
        "missed_isomer_descs": [c.description for c in missed_cuts],
        "to_methyl_fallback_used": to_methyl_used,
        "mutual_pairs_used": mutual_pairs,
    }


if __name__ == "__main__":
    import sys

    if len(sys.argv) < 3:
        print("Usage: python -m hmbc_layout_engine.graph_pinning <spec.json> <structure.cdxml>")
        raise SystemExit(2)
    md = load_molecule(Path(sys.argv[1]), Path(sys.argv[2]))
    pm = build_pinning_model(md)
    sol_strict = solve_pure_pinning(pm, strict=True)
    aud_strict = audit_subset_pinning(pm, sol_strict["selected"])
    print(f"Strict Min ({sol_strict['n_edges']} edges): bonds={aud_strict['bonds_covered']}/{aud_strict['bonds_total']}, isomers={aud_strict['isomers_falsified']}/{aud_strict['isomers_total']}")
