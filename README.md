# Vessel-Sparing Anti-Aβ Peptide Design: Multi-Probe SASA, 10 ns Explicit-Solvent MD & 30-Trajectory MM-GBSA

Reproducible computational workflow, datasets, and figures accompanying:

> **Dynamic Epitope Accessibility and 2×2 Cross-Docked MM-GBSA Screening of Composition-Driven Vessel-Sparing Anti-Amyloid-β Model Peptides**  
> Benjamin Goodluck Otuya — Department of Human Physiology, Ahmadu Bello University, Zaria, Nigeria

## Key Verified Findings
- **9 Patient-Derived Cryo-EM Slabs (4 Plaque Aβ42 vs 5 Vascular CAA Aβ40):** At IgG Fab scale (`8.0 Å`), `M35` drops to `0.0 Å²` on plaques vs `49.0 Å²` on vessels (Cliff's δ = −0.60); vascular CAA carries a strongly negative surface potential (`−3.45 kcal/mol/e`) vs nearly neutral plaque flanks (`−0.65 kcal/mol/e`).
- **10 ns Explicit-Solvent MD (`7Q4B` vs `8QN6`, 310 K, 0.15 M NaCl):** Vascular `M35–G38` remains **4.1× to >60× more exposed** at the `5.0 Å` binder probe and **6×–8× more flexible** (`RMSF 2.73–4.43 Å` vs `0.47–0.56 Å`), while `E22–D23` stays **2.4×–3.2× more exposed** on plaques.
- **160-Trajectory 2×2 Cross-Docked MD + OpenMM OBC2 MM-GBSA (`n = 10` replicates/cell):**
  - Holding **Site M35–G38** constant: `VSP-04` **ΔΔG = −10.01 kcal/mol** (`p = 0.0124`), `VSP-03` **−15.76** (`p = 0.0015`), composition-matched scrambled `VSP-04-SCR` **−16.11** (`p = 0.0009`) vs hydrophobic `LPFFD` **+3.16** (`p = 0.575`, ns) — proving composition-driven repulsion!
  - Holding **Site H13–E22** constant: no peptide shows significant selectivity (`p > 0.06`), revealing residual off-target affinity for flexible linear peptides on the shared flank.

## Repository Layout
- `scripts/` — All Python/OpenMM scripts for multi-probe SASA, 3D ANM, electrostatics, 10 ns MD analysis, 1,000-peptide null benchmark, and 30-trajectory MM-GBSA
- `data/` — All processed CSV/JSON tables driving the manuscript
- `figures/` — 300-DPI publication figures (`Figure_1`–`Figure_4` + `TOC_Graphic_JCIM.png`)
