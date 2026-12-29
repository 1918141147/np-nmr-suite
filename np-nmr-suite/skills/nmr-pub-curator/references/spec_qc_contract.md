# Single-Source Compound Spec v2 (`spec_v2`) — NMR ↔ Quantum-Chemistry Bridge Contract

> **Contract Version**: `spec_schema_version = "2.0"` (`qc_results.contract_version = "1.0"`)
> **Compatibility**: 100% backward-compatible with all existing `v1` `*_spec.json` files (`spec_schema_version`, `lifecycle`, and `qc_results` are all optional top-level keys).

## 1. Design Principle (Loose Coupling, Deterministic Handoff)

- **`np-nmr-suite`** (MIT, `uv run` zero-setup, local) remains the single source of truth for **NMR elucidation, carbon numbering (`atom_map_to_label`), 2D structure lock, minimal-crossing COSY/HMBC, 3D NOESY, SI spectra, and final manuscript assembly**.
- **`auto-ecd-dp4`** (local HPC state machine) remains the single source of truth for **conformer search, xTB/DFT/SMD/TD-DFT/GIAO calculations, Boltzmann weighting, and raw QC archival packages**.
- **NEVER hand-edit `smiles` chirality via LLM prose after DP4+/ECD!** All stereochemical updates and DFT lowest-energy 3D conformer promotion flow deterministically through versioned `*_spec_v<N+1>.json` files conforming to this contract.

## 2. Canonical Field Ownership

| Block | Owner (Writer) | Consumer (Reader) | Mutation Rule |
| :--- | :--- | :--- | :--- |
| `compound_id`, `formula`, `rows`, `fig1a_*`, `fig1b_noesy`, `nmr_source_path` | `np-nmr-suite` | Both | Versioned update only on `lock-numbering` |
| `smiles` + `atom_map_to_label` | `np-nmr-suite` (planar/relative + numbering); `auto-ecd-dp4 export-back` (stereochemistry refinement ONLY, strictly preserving existing `atom_map_to_label`!) | Both | Graph-isomorphism verified; connectivity & carbon numbering MUST remain invariant |
| `structure_3d_path` + `conformer_source_note` | `np-nmr-suite` (`.cif` / manual) or promoted from `qc_results.dft_3d_conformer` | `np-nmr-suite` (`render-3d`, `build-word`) | X-ray `.cif` takes precedence over DFT `.xyz` unless explicitly overridden |
| `lifecycle` | Both (append-only `history`) | Both | Tracks `elucidated → numbering_locked → qc_dp4_done → qc_ecd_done → pub_finalized` |
| `qc_results.dp4` / `qc_results.ecd` / `qc_results.dft_3d_conformer` | `auto-ecd-dp4` (`export-back`) | `np-nmr-suite` (`validate`, `render-3d`, `build-word`) | DP4+ and ECD sub-blocks coexist independently without clobbering each other |

## 3. Hard Validation Invariants (Enforced on Both Sides)

1. **Formula & Connectivity Invariance**: Whenever `qc_results.dp4.winner_smiles_mapped` or `qc_results.ecd.assigned_smiles_mapped` is present, it must parse cleanly in RDKit, have the **exact same molecular formula** as `spec["formula"]`, and share the **exact same heavy-atom connectivity graph** as `spec["smiles"]` (only stereochemical descriptors may refine).
2. **Numerical Bounds**:
   - All DP4+ probabilities (`winner_full_prob_pct`, `all_isomers_prob_pct[*]`) must lie in `[0.0, 100.0]`.
   - ECD `cosine_similarity` must lie in `[-1.0, 1.0]`.
   - `dft_3d_conformer.boltzmann_pct` (if set) must lie in `[0.0, 100.0]`.
3. **Shared Layer-6 Stereo & Ring-Strain Physics**:
   - Both `nmr_pub_cli.py validate` and `hpc_flow.py init` enforce identical Wiseman-Bredt anti-Bredt bridgehead double bond blocking (`min` over all locking bridged cages `S <= 7`, immune to external macrocycle masking), impossible small-ring (`<= 7`) `trans`-alkene blocking, and unified parenthesized `J`-coupling parsing (accepting both JNP `5.42, d (15.8)` and JMC `5.42 (1H, d, J = 15.8 Hz)` while ignoring proton counts `2H` and overlap ranges `5.82-5.78`).
4. **Non-Destructive Versioning**: Neither framework ever overwrites an existing `*_spec*.json`; every write-back creates a strictly incrementing `*_spec_v<N>.json` and records `lifecycle.parent_spec_path`.
