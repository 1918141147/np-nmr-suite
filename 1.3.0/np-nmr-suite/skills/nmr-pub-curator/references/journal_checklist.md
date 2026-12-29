# Journal NMR Elucidation & Figure Pre-Submission Audit Checklist

Run this mandatory checklist before finalizing any manuscript, table, or 2D/3D NMR figure (JNP / JACS / Org. Lett. / JOC):

1. **Formula, IHD & Ring Count Math**
   - Verify $\text{IHD} = C - \frac{H + X - N}{2} + 1$.
   - Count ALL $\pi$ bonds (carbonyls + alkenes + alkynes + imines + aromatics) and verify `rings = IHD - total_pi_bonds` matches the polycyclic descriptor (`monocyclic`, `bicyclic`, `tricyclic`, ..., `heptacyclic`) everywhere in the text!
   - Double-check sub-domain ring counts (e.g., a fused 6/5/5 system is `tricyclic`, never `bicyclic`).
2. **Halogen Isotopic Patterns & Experimental Placeholders**
   - For Br- or Cl-containing molecules, report the characteristic $^{79}\text{Br}/^{81}\text{Br}$ (~1:1) or $^{35}\text{Cl}/^{37}\text{Cl}$ (~3:1) `[M + 2 + H]+` / `[M + 2 + Na]+` measured peaks from the raw HRMS spectrum (never fabricate; use `[xxx.xxxx]` placeholder if raw spectrum lacks it).
   - For unmeasured constants (`mp`, `[α]_D`, `UV`, `IR`, `CCDC`), keep explicit bracketed placeholders `[...]` — NEVER guess or copy from analogs.
3. **JNP / ACS Standard Terminology & Nomenclature**
   - Use **`nonprotonated carbon`** (not "quaternary carbon" for heteroatom-bearing or olefinic carbons, and not "oxygenated tertiary carbon" for `C-OH` with no H!).
   - Use **unprimed IUPAC names** for ring substructures (e.g., `4-hydroxycyclohex-2-en-1-one`), reserving primed locants (`C-4′–C-9′`) strictly for numbered atom references.
4. **Overlapped Multiplets & Geminal `$^2J$` Consistency**
   - Cross-check geminal `$^2J$` between diastereotopic `CH2` partners (`Ha` vs `Hb`): they MUST match within `±0.5 Hz`. If one partner's outer wing is obscured by an adjacent methyl/multiplet, report it honestly as `m` or `overlapped` with an explanatory footnote rather than reporting a distorted `$J$`.
5. **100% Single-Source Sync (Excel Audit ↔ Word Text ↔ Fig 1A ↔ Fig 1B)**
   - Every HMBC correlation cited in the text MUST appear in Fig 1A and in Sheet 2 (`Fig 1A Arrows`).
   - Every nonprotonated/quaternary carbon MUST be locked by at least one Fig 1A HMBC arrow.
   - Every NOESY correlation drawn in Fig 1B MUST be experimentally verified (phase-sensitive negative cross-peak / clean ROE) and consistent with 3D geometry (`d_HH <= 3.5 Å`).
   - Never assign relative configuration from an in-plane olefinic methyl that is nearly equidistant to both epimers; never place the same proton into contradictory α-face and β-face categories (use a separate `Interdomain` class for cross-domain contacts).
6. **3D Conformer Provenance Honesty**
   - `.cif` input → caption MUST say `single-crystal X-ray conformer`.
   - DFT `.xyz` input → caption MUST say `DFT-optimized conformer`.
   - Auto-generated RDKit `ETKDGv3/MMFF94` → caption MUST say `MMFF94-minimized conformer`.
7. **Visual Quality Gate (Mandatory Inspection)**
   - Panel (A): uniform `14.4 pt` heavy-atom bonds (zero stretched bridges), zero parallel overlapping HMBC arrows, zero carbon-number collisions.
   - Panel (B): selective key white hydrogens only (zero hedgehog clutter), arrowheads cleanly stopping outside white H spheres (never piercing centers), zero label collisions, matched visual height with Panel (A), unified bottom legend bar.
8. **Standardized Word Table 1 Format (Reproducible Publication Spec)**
   - ALWAYS generate Word Table 1 via `nmr_pub_cli.py build-word` (never hand-build plain unshaded 3-col tables).
   - **Layout**: For `> 16` rows (standard for diterpenes, triterpenes, alkaloids, PKS–NRPS macrocycles), use the **7-column side-by-side split** (`position | δC, type | δH (J in Hz) | [spacer 283 dxa] | position | δC, type | δH (J in Hz)`, fixed widths `850 / 1304 / 2324 / 283 / 850 / 1304 / 2324` dxa, total `9239 dxa` ≈ `16.3 cm`, centered within `2.2 cm` margins). Never split a diastereotopic `CH2` (`a/b`) pair across the left/right break. For small molecules (`<= 16` rows), automatically use the identically styled 3-column layout (`1200 / 1800 / 3800` dxa).
   - **Header & Three-Line Rules**: 2-row merged header (`position` vertically merged; compound ID + italic superscript `a` horizontally merged across `δC` + `δH`), `#F2F2F2` light-gray shading (spacer column unshaded & borderless), top rule `1.25 pt` (`sz="10"`), thin rule under compound ID `0.5 pt` (`sz="4"`), header bottom rule `0.75 pt` (`sz="6"`), final table bottom rule `1.25 pt` (`sz="10"`), all vertical/interior borders `nil`, `<w:tblHeader/>` enabled on header rows.
   - **Typography & Footnotes**: `9.0 pt` Times New Roman, `1.5 pt` before/after paragraph spacing, `1.05` line spacing, vertically centered; `position` & `δC, type` centered, `δH (J in Hz)` left-aligned; rich-text `CH₂`/`CH₃` subscripts, italic `δ`/`J`, italic superscript `c_footnote`/`h_footnote`; rich-text `8.5 pt` footnotes paragraph placed **immediately below Table 1** (before Experimental Section).
9. **Appended SI Experimental Spectra Section (JMC House Format, Option A)**
   - **Spectrum Order & Pairing**: Append `Supporting Information — Experimental Spectra (<id>)` on a new page at the end of `<id>_Structure_Elucidation.docx`, strictly ordered as **`¹H → ¹³C → HSQC → COSY → HMBC → NOESY/ROESY → HRMS → (UV) → (IR)`** (2 centered figures per page, caption **below** each figure, Word native `SEQ FigureS \* ARABIC \* CHARFORMAT` numbering). Keep verified frequency and deuterated solvent in `¹H`, `¹³C`, `COSY`, and `NOESY/ROESY` captions; **omit single-nucleus frequency** in `HSQC` and `HMBC` captions (e.g., `HSQC spectrum of **X** (DMSO-d₆).`).
   - **Original Instrument Images First**: Embed authentic raw/exported `UV`, `IR`, `HRMS`, and `ORTEP` images directly without redrawing. Only clean clearly erroneous preset frequency headers (e.g., `AVIII 400` on a `600 MHz` 1D spectrum) inside a new versioned `.mnova` copy and re-export at 300 dpi.
   - **HRMS Atomic 3-Part Unit (1 Spectrum + 1-Row Table + Caption)**: Place **1 clean target-ion spectrum** above an **editable 6-column `Table Grid` (`af1`) table** (`Measured m/z | Cal m/z | Error(mmu) | Error(ppm) | Ion Formula | Ion`, fixed widths `1260 / 1180 / 1140 / 1140 / 1806 / 1780` dxa = `8306 dxa` so `Ion` stays single-line; `#F2F2F2` header, thin black borders, `9.0 pt` Times New Roman, italic `m/z`, true subscripts/superscripts), followed immediately by the caption. If multiple MS modes are supplied, select the single cleanest unambiguous trace and briefly note why in the caption; if only low-resolution ESIMS is available, tabulate the target ion with `—` in error columns and note pending HR-ESI-MS.
   - **Color & Missing-Data Policy**: Keep ALL text, tables, and captions in **pure black (`#000000`)**; mark unmeasured/pending `[...]` placeholders (e.g., `[pending follow-up]`, `[xxx–xxx]`, `[±xx.x]`, `[appearance]`) with **pure black text + yellow highlight (`WD_COLOR_INDEX.YELLOW`)** so any collaborator can spot and fill them immediately (reserving `--track-blue` strictly for revision-tracked edits) — never fabricate missing spectra or constants.
