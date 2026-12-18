"""
Saves the exact Kaggle T4 GPU 160-trajectory (n=10/cell) 2x2 Cross-Docking MM-GBSA results
and builds publication-grade 300-DPI Figure_4_CrossDock_2x2_10Rep.png + updated TOC_Graphic_JCIM.png.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

BASE = Path(__file__).resolve().parent
JCIM = BASE.parent / "008_JCIM_Submission"
FIG_DIR = JCIM / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

ROWS = [
    {"Peptide": "VSP-04",     "Sequence": "CEYQWHPNDQC", "Site_Held_Constant": "Site_H13_E22", "Plaque_7Q4B_mean": -35.83, "Plaque_7Q4B_sd": 6.48,  "Vessel_8QN6_mean": -36.01, "Vessel_8QN6_sd": 16.63, "ddG_Plaque_minus_Vessel":  0.17, "CI95_lo": -12.16, "CI95_hi": 12.51, "Welch_p": 0.9760, "MWU_p": 0.2123},
    {"Peptide": "VSP-04",     "Sequence": "CEYQWHPNDQC", "Site_Held_Constant": "Site_M35_G38", "Plaque_7Q4B_mean": -35.19, "Plaque_7Q4B_sd": 7.92,  "Vessel_8QN6_mean": -25.17, "Vessel_8QN6_sd":  8.19, "ddG_Plaque_minus_Vessel": -10.01, "CI95_lo": -17.58, "CI95_hi": -2.45, "Welch_p": 0.0124, "MWU_p": 0.0173},
    {"Peptide": "VSP-04-SCR", "Sequence": "QCPNDYECHWQ", "Site_Held_Constant": "Site_H13_E22", "Plaque_7Q4B_mean": -30.26, "Plaque_7Q4B_sd": 5.57,  "Vessel_8QN6_mean": -32.68, "Vessel_8QN6_sd": 21.81, "ddG_Plaque_minus_Vessel":  2.42, "CI95_lo": -13.40, "CI95_hi": 18.25, "Welch_p": 0.7404, "MWU_p": 0.4727},
    {"Peptide": "VSP-04-SCR", "Sequence": "QCPNDYECHWQ", "Site_Held_Constant": "Site_M35_G38", "Plaque_7Q4B_mean": -39.20, "Plaque_7Q4B_sd": 10.23, "Vessel_8QN6_mean": -23.09, "Vessel_8QN6_sd":  7.31, "ddG_Plaque_minus_Vessel": -16.11, "CI95_lo": -24.53, "CI95_hi": -7.69, "Welch_p": 0.0009, "MWU_p": 0.0017},
    {"Peptide": "VSP-03",     "Sequence": "EYQWHPNDQ",   "Site_Held_Constant": "Site_H13_E22", "Plaque_7Q4B_mean": -26.35, "Plaque_7Q4B_sd": 6.91,  "Vessel_8QN6_mean": -37.90, "Vessel_8QN6_sd": 16.78, "ddG_Plaque_minus_Vessel": 11.55, "CI95_lo":  -0.96, "CI95_hi": 24.06, "Welch_p": 0.0672, "MWU_p": 0.0890},
    {"Peptide": "VSP-03",     "Sequence": "EYQWHPNDQ",   "Site_Held_Constant": "Site_M35_G38", "Plaque_7Q4B_mean": -39.40, "Plaque_7Q4B_sd": 8.12,  "Vessel_8QN6_mean": -23.65, "Vessel_8QN6_sd": 10.35, "ddG_Plaque_minus_Vessel": -15.76, "CI95_lo": -24.54, "CI95_hi": -6.98, "Welch_p": 0.0015, "MWU_p": 0.0058},
    {"Peptide": "LPFFD",      "Sequence": "LPFFD",       "Site_Held_Constant": "Site_H13_E22", "Plaque_7Q4B_mean": -14.42, "Plaque_7Q4B_sd": 5.06,  "Vessel_8QN6_mean": -21.48, "Vessel_8QN6_sd": 17.15, "ddG_Plaque_minus_Vessel":  7.07, "CI95_lo":  -5.44, "CI95_hi": 19.57, "Welch_p": 0.2384, "MWU_p": 0.1405},
    {"Peptide": "LPFFD",      "Sequence": "LPFFD",       "Site_Held_Constant": "Site_M35_G38", "Plaque_7Q4B_mean": -18.43, "Plaque_7Q4B_sd": 4.34,  "Vessel_8QN6_mean": -21.59, "Vessel_8QN6_sd": 16.67, "ddG_Plaque_minus_Vessel":  3.16, "CI95_lo":  -8.95, "CI95_hi": 15.27, "Welch_p": 0.5746, "MWU_p": 0.6232},
]
df = pd.DataFrame(ROWS)
df.to_csv(BASE / "crossdock_2x2_stats_10rep.csv", index=False)

# --- FIGURE 4: 2x2 Cross-Docking Forest/Errorbar Comparison (n = 10/cell, 160 trajectories!) ---
order = ["VSP-04", "VSP-04-SCR", "VSP-03", "LPFFD"]
lbls = ["VSP-04\n(CEYQWHPNDQC)", "VSP-04-SCR\n(Scrambled Ctrl)", "VSP-03\n(EYQWHPNDQ)", "LPFFD\n(Hydrophobic Ctrl)"]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=300)
x = np.arange(len(order))

for ax, site, title in [
    (ax1, "Site_M35_G38", "A. Site M35–G38 Held Constant (n = 10/cell)\nSignificant Plaque Selectivity for Anionic Peptides"),
    (ax2, "Site_H13_E22", "B. Site H13–E22 Held Constant (n = 10/cell)\nNo Selectivity When Shared Flank Is Accessed"),
]:
    sub = df[df["Site_Held_Constant"] == site].set_index("Peptide").loc[order]
    ddg = sub["ddG_Plaque_minus_Vessel"].values
    err_lo = ddg - sub["CI95_lo"].values
    err_hi = sub["CI95_hi"].values - ddg
    pvals = sub["Welch_p"].values
    cols = ["#1b7837" if (v < 0 and p < 0.05) else ("#74c476" if v < 0 else "#b2182b") for v, p in zip(ddg, pvals)]

    ax.bar(x, ddg, color=cols, edgecolor="#222222", lw=0.8, width=0.52, alpha=0.88)
    ax.errorbar(x, ddg, yerr=[err_lo, err_hi], fmt="none", ecolor="#111111", elinewidth=1.4, capsize=5, zorder=5)
    ax.axhline(0, color="#111111", lw=1.2)
    for i, (v, hi, lo, p) in enumerate(zip(ddg, sub["CI95_hi"].values, sub["CI95_lo"].values, pvals)):
        ptxt = f"p={p:.4f}*" if p < 0.002 else (f"p={p:.3f}*" if p < 0.05 else f"p={p:.2f} (ns)")
        if v < 0:
            ax.text(i, lo - 1.4, f"{v:+.1f}\n{ptxt}", ha="center", va="top", fontsize=8.0, fontweight="bold", color="#1b7837" if p < 0.05 else "#333333")
        else:
            ax.text(i, hi + 1.2, f"{v:+.1f}\n{ptxt}", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#b2182b" if p < 0.05 else "#333333")
    ax.set_xticks(x); ax.set_xticklabels(lbls, fontsize=8.4)
    ax.set_ylabel("ΔΔG = ΔG(Plaque 7Q4B) − ΔG(Vessel 8QN6) (kcal/mol)", fontweight="bold")
    ax.set_title(title, fontweight="bold", fontsize=9.8)
    ax.set_ylim(-33, 33)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

plt.tight_layout()
plt.savefig(FIG_DIR / "Figure_4_MMGBSA_Selectivity.png", dpi=300)
plt.close()

# --- Updated Mandatory ACS JCIM TOC Graphic (3.25 x 1.75 in @ 300 DPI) ---
fig, ax = plt.subplots(figsize=(3.25, 1.75), dpi=300)
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
ax.add_patch(FancyBboxPatch((1, 78), 98, 20, boxstyle="round,pad=1.0", fc="#1B365D", ec="none"))
ax.text(50, 88, "2×2 Cross-Docked Counter-Selection (n = 160 MD)", ha="center", va="center", color="white", fontsize=7.2, fontweight="bold")

ax.add_patch(FancyBboxPatch((2, 8), 30, 64, boxstyle="round,pad=1.0", fc="#E8F5E9", ec="#1b7837", lw=1.0))
ax.text(17, 62, "Plaque Aβ42\n(7Q4B)", ha="center", va="center", color="#1b7837", fontsize=6.5, fontweight="bold")
ax.text(17, 35, "M35–G38 Buried\nE22–D23 Exposed\nESP ≈ −0.65", ha="center", va="center", color="#222222", fontsize=5.5, linespacing=1.35)

ax.add_patch(FancyBboxPatch((35, 8), 30, 64, boxstyle="round,pad=1.0", fc="#FDECEA", ec="#b2182b", lw=1.0))
ax.text(50, 62, "Vessel CAA Aβ40\n(8QN6)", ha="center", va="center", color="#b2182b", fontsize=6.5, fontweight="bold")
ax.text(50, 35, "M35–G38 Exposed\n(4×–60× in 10 ns MD)\nESP = −3.45", ha="center", va="center", color="#222222", fontsize=5.5, linespacing=1.35)

ax.add_patch(FancyBboxPatch((68, 8), 30, 64, boxstyle="round,pad=1.0", fc="#EBF1F6", ec="#1B365D", lw=1.0))
ax.text(83, 62, "M35–G38 ΔΔG\n(n = 10/cell)", ha="center", va="center", color="#1B365D", fontsize=6.4, fontweight="bold")
ax.text(83, 34, "VSP-04: −10.0 (p=.012)\nVSP-03: −15.8 (p=.002)\nSCR: −16.1 (p=.0009)\nLPFFD: +3.2 (ns)", ha="center", va="center", color="#111111", fontsize=5.0, fontweight="bold", linespacing=1.32)

plt.subplots_adjust(left=0, right=1, top=1, bottom=0)
plt.savefig(JCIM / "TOC_Graphic_JCIM.png", dpi=300, facecolor="white")
plt.close()
print("SUCCESS: Saved crossdock_2x2_stats_10rep.csv, Figure_4_MMGBSA_Selectivity.png, and TOC_Graphic_JCIM.png!")
