"""
Saves the exact Kaggle T4 GPU OpenMM OBC2 MM-GBSA bound-complex results (30 trajectories,
5 peptides x 2 fibrils x 3 independent replicates) and builds publication-grade 300-DPI
Figure: Fig_MMGBSA_Peptide_Selectivity.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent

ROWS = [
    {"PDB": "7Q4B", "Site": "Plaque_H13_E22", "Compartment": "Plaque_Abeta42", "Peptide": "VSP-04",    "Sequence": "CEYQWHPNDQC", "dG_mean_kcal": -40.51, "dG_std_kcal": 7.20, "Contact_Pct": 100.0},
    {"PDB": "8QN6", "Site": "Vessel_M35_G38", "Compartment": "Vessel_CAA_Abeta40", "Peptide": "VSP-04", "Sequence": "CEYQWHPNDQC", "dG_mean_kcal": -27.83, "dG_std_kcal": 7.10, "Contact_Pct": 100.0},
    {"PDB": "7Q4B", "Site": "Plaque_H13_E22", "Compartment": "Plaque_Abeta42", "Peptide": "VSP-03",    "Sequence": "EYQWHPNDQ",   "dG_mean_kcal": -31.15, "dG_std_kcal": 0.90, "Contact_Pct": 100.0},
    {"PDB": "8QN6", "Site": "Vessel_M35_G38", "Compartment": "Vessel_CAA_Abeta40", "Peptide": "VSP-03", "Sequence": "EYQWHPNDQ",   "dG_mean_kcal": -25.23, "dG_std_kcal": 9.90, "Contact_Pct": 100.0},
    {"PDB": "7Q4B", "Site": "Plaque_H13_E22", "Compartment": "Plaque_Abeta42", "Peptide": "VSP-07",    "Sequence": "RWQDYPSNE",   "dG_mean_kcal": -24.51, "dG_std_kcal": 3.28, "Contact_Pct": 100.0},
    {"PDB": "8QN6", "Site": "Vessel_M35_G38", "Compartment": "Vessel_CAA_Abeta40", "Peptide": "VSP-07", "Sequence": "RWQDYPSNE",   "dG_mean_kcal": -26.65, "dG_std_kcal": 11.63, "Contact_Pct": 100.0},
    {"PDB": "7Q4B", "Site": "Plaque_H13_E22", "Compartment": "Plaque_Abeta42", "Peptide": "KLVFFAEDV", "Sequence": "KLVFFAEDV",   "dG_mean_kcal": -15.95, "dG_std_kcal": 3.10, "Contact_Pct": 100.0},
    {"PDB": "8QN6", "Site": "Vessel_M35_G38", "Compartment": "Vessel_CAA_Abeta40", "Peptide": "KLVFFAEDV", "Sequence": "KLVFFAEDV", "dG_mean_kcal": -12.12, "dG_std_kcal": 2.92, "Contact_Pct": 100.0},
    {"PDB": "7Q4B", "Site": "Plaque_H13_E22", "Compartment": "Plaque_Abeta42", "Peptide": "LPFFD",     "Sequence": "LPFFD",       "dG_mean_kcal": -16.14, "dG_std_kcal": 2.56, "Contact_Pct": 100.0},
    {"PDB": "8QN6", "Site": "Vessel_M35_G38", "Compartment": "Vessel_CAA_Abeta40", "Peptide": "LPFFD",  "Sequence": "LPFFD",       "dG_mean_kcal": -14.91, "dG_std_kcal": 2.49, "Contact_Pct": 100.0},
]

df = pd.DataFrame(ROWS)
df.to_csv(BASE / "mmgbsa_binding_summary.csv", index=False)

order = ["VSP-04", "VSP-03", "KLVFFAEDV", "LPFFD", "VSP-07"]
piv = df.pivot(index="Peptide", columns="PDB", values="dG_mean_kcal").loc[order]
piv_sd = df.pivot(index="Peptide", columns="PDB", values="dG_std_kcal").loc[order]
piv["ddG_Selectivity_Plaque_minus_Vessel"] = (piv["7Q4B"] - piv["8QN6"]).round(2)
piv["ddG_propagated_SD"] = np.sqrt(piv_sd["7Q4B"]**2 + piv_sd["8QN6"]**2).round(2)
piv.to_csv(BASE / "mmgbsa_selectivity_summary.csv")

# Publication-grade 2-panel figure
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.0), dpi=300)
x = np.arange(len(order))
w = 0.36

ax1.bar(x - w/2, piv["7Q4B"], yerr=piv_sd["7Q4B"], width=w, color="#1b7837", edgecolor="#222222", lw=0.7, capsize=3.5, label="Plaque Aβ42 (7Q4B, H13–E22)")
ax1.bar(x + w/2, piv["8QN6"], yerr=piv_sd["8QN6"], width=w, color="#b2182b", edgecolor="#222222", lw=0.7, capsize=3.5, label="Vessel CAA Aβ40 (8QN6, M35–G38)")
ax1.axhline(0, color="#111111", lw=1.0)
ax1.set_xticks(x)
ax1.set_xticklabels(["VSP-04\n(CEYQWHPNDQC)", "VSP-03\n(EYQWHPNDQ)", "KLVFFAEDV\n(Control)", "LPFFD\n(Control)", "VSP-07\n(RWQDYPSNE, R1+)"], fontsize=8.3)
ax1.set_ylabel("MM-GBSA Binding Energy ΔG (kcal/mol)", fontweight="bold")
ax1.set_title("A. Bound-Complex MM-GBSA Affinity (n = 3 Independent Replicates)", fontweight="bold", fontsize=10)
ax1.set_ylim(-54, 4)
ax1.legend(frameon=False, fontsize=8.2, loc="lower right")
ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

ddg = piv["ddG_Selectivity_Plaque_minus_Vessel"].values
bar_cols = ["#1b7837" if v < -4 else ("#74c476" if v < 0 else "#b2182b") for v in ddg]
ax2.bar(x, ddg, color=bar_cols, edgecolor="#222222", lw=0.8, width=0.55)
ax2.axhline(0, color="#111111", lw=1.2)
for i, v in enumerate(ddg):
    ax2.text(i, v - 1.1 if v < 0 else v + 0.6, f"{v:+.2f}", ha="center", va="top" if v < 0 else "bottom", fontsize=9.0, fontweight="bold")
ax2.set_xticks(x)
ax2.set_xticklabels(["VSP-04\n(Anionic)", "VSP-03\n(Anionic)", "KLVFFAEDV\n(Control)", "LPFFD\n(Control)", "VSP-07\n(R1+ Control)"], fontsize=8.5)
ax2.set_ylabel("Selectivity Margin ΔΔG = ΔG(Plaque) − ΔG(Vessel) (kcal/mol)", fontweight="bold")
ax2.set_title("B. Counter-Selection Selectivity (More Negative = Plaque-Selective)", fontweight="bold", fontsize=10)
ax2.set_ylim(-16.5, 5.5)
ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)

plt.tight_layout()
out_png = BASE / "Fig_MMGBSA_Peptide_Selectivity.png"
plt.savefig(out_png, dpi=300)
plt.close()
print("SUCCESS: Saved mmgbsa_binding_summary.csv, mmgbsa_selectivity_summary.csv, and Fig_MMGBSA_Peptide_Selectivity.png!")
