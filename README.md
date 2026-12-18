# Vessel-Sparing Anti-Aβ Peptide Design: Multi-Probe SASA, 10 ns Explicit-Solvent MD & 30-Trajectory MM-GBSA

Reproducible computational workflow, datasets, and figures accompanying:

> **Dynamic Epitope Accessibility, Electrostatic Counter-Selection, and Exploratory MM-GBSA Design of Vessel-Sparing Anti-Amyloid-β Peptides**  
> Benjamin Goodluck Otuya — Department of Human Physiology, Ahmadu Bello University, Zaria, Nigeria

## Key Verified Findings
- **9 Patient-Derived Cryo-EM Slabs (4 Plaque Aβ42 vs 5 Vascular CAA Aβ40):** At IgG Fab scale (`8.0 Å`), `M35` drops to `0.0 Å²` on plaques vs `49.0 Å²` on vessels (Cliff's δ = −0.60); vascular CAA carries a strongly negative surface potential (`−3.45 kcal/mol/e`) vs nearly neutral plaque flanks (`−0.65 kcal/mol/e`).
- **10 ns Explicit-Solvent MD (`7Q4B` vs `8QN6`, 310 K, 0.15 M NaCl):** Vascular `M35–G38` remains **4.1× to >60× more exposed** at the `5.0 Å` binder probe and **6×–8× more flexible** (`RMSF 2.73–4.43 Å` vs `0.47–0.56 Å`), while `E22–D23` stays **2.4×–3.2× more exposed** on plaques.
- **30-Trajectory Bound-Complex MD + OpenMM OBC2 MM-GBSA:**
  - `VSP-04` (`CEYQWHPNDQC`, anionic): **ΔΔG = −12.68 kcal/mol** (`−40.51` vs `−27.83 kcal/mol`) — **10.3×** stronger plaque selectivity than `LPFFD`
  - `VSP-03` (`EYQWHPNDQ`, anionic): **ΔΔG = −5.92 kcal/mol** (`−31.15` vs `−25.23 kcal/mol`)
  - `KLVFFAEDV` (control): **ΔΔG = −3.83 kcal/mol**
  - `LPFFD` (control): **ΔΔG = −1.23 kcal/mol**
  - `VSP-07` (`RWQDYPSNE`, cationic `R1+` control): **ΔΔG = +2.14 kcal/mol** (vessel-biased — validates electrostatic counter-selection!)

## Repository Layout
- `scripts/` — All Python/OpenMM scripts for multi-probe SASA, 3D ANM, electrostatics, 10 ns MD analysis, 1,000-peptide null benchmark, and 30-trajectory MM-GBSA
- `data/` — All processed CSV/JSON tables driving the manuscript
- `figures/` — 300-DPI publication figures (`Figure_1`–`Figure_4` + `TOC_Graphic_JCIM.png`)
