# Vessel-Sparing Anti-Aβ Peptide Design: Multi-Probe SASA, 10 ns Explicit-Solvent MD & 280-Trajectory MM-GBSA

Reproducible simulation scripts, processed datasets, and publication figures accompanying:

> **Dynamic Epitope Accessibility and 2×2 Cross-Docked MM-GBSA Screening of Composition-Driven Vessel-Sparing Anti-Amyloid-β Model Peptides**  
> Benjamin Goodluck Otuya — Department of Human Physiology, Ahmadu Bello University, Zaria, Nigeria

## Key Findings
- **9 Patient-Derived Cryo-EM Slabs (4 Plaque Aβ42 vs 5 Vascular CAA Aβ40):** Multi-probe interior-slab SASA (`1.4–8.0 Å`), 3D ANM, and salt-bridge/ESP auditing show vascular `M35–G38` exposure (`49.0 vs 0.0 Å²` at `8.0 Å`) and high terminal mobility.
- **10 ns Explicit-Solvent MD (`7Q4B` vs `8QN6`, 310 K, 0.15 M NaCl):** Vascular `M35–G38` stays **4.1× to 60.5× more exposed** (`G37` buried at `<0.2 Å²` on `7Q4B`) and `6×–8×` more mobile, while `E22–D23` stays `2.4×–3.2×` more exposed on plaques.
- **160-Trajectory 2×2 Cross-Docked OBC2 MM-GBSA (`n = 10` replicates/cell):**
  - Holding **Site M35–G38** constant: anionic hydrophilic `VSP-04` (`ΔΔG = −10.01 kcal/mol`, `p = 0.012`), `VSP-03` (`−15.76`, `p = 0.0015`), and composition-matched scrambled `VSP-04-SCR` (`−16.11`, `p = 0.0009`) show significant plaque preference where hydrophobic `LPFFD` fails (`+3.16`, `p = 0.57`).
  - Holding **Site H13–E22** constant: no peptide shows significant selectivity (`p > 0.06`), ruling out simple global charge repulsion.
- **120-Trajectory Orthogonal Isosteric Charge/GRAVY Sweep & Atomic Contact Maps (`n = 10`/cell):** Identifies a 2D physicochemical window centered near **net charge `−2` and `GRAVY ≈ −2.14`** (`DQYAPQETQ`: `ΔΔG = −8.93 kcal/mol`, `p = 0.016`) and resolves residue-level contacts (`7Q4B` `LEU34/VAL36/MET35/LEU17` lateral cleft vs `8QN6` folded `ARG5/GLU3/PHE4/ASP7` arm).

## Repository Contents
- `requirements.txt` — Python / OpenMM dependencies
- `scripts/` — Pure scientific analysis, OpenMM MD/MM-GBSA, and figure-generation scripts:
  - `upgrade_exact_slab_multiprobe.py` — 9-structure interior-slab multi-probe SASA (`1.4–8.0 Å`)
  - `run_local_anm_and_bootstrap.py` — 3D ANM flexibility and clinical window SASA
  - `run_electrostatics_hbonds.py` — Salt-bridge (`K28–A42`, `D23–K28`) and surface ESP audit
  - `analyze_full_7q4b_vs_8qn6_md.py` — PBC-unwrapped 10 ns explicit-solvent MD RMSD, RMSF & dynamic SASA
  - `design_counterselected_peptides.py` & `run_peptide_null_benchmark.py` — Model peptide design & 1,000-peptide design-space screen
  - `Kaggle_2x2_CrossDock_10Rep_MMGBSA.py` & `save_and_plot_crossdock_2x2.py` — 160-trajectory 2×2 cross-docked OBC2 MM-GBSA campaign
  - `Kaggle_DoseResponse_ContactMap_120MD.py` & `save_and_plot_doseresponse.py` — 120-trajectory orthogonal Charge/GRAVY sweep & atomic contact maps
  - `make_jcim_figures.py` — Publication figure generator
- `data/` — Processed CSV/JSON datasets reproducing all tables and figures
- `figures/` — 300-DPI publication figures (`Figure_1` to `Figure_5`)
