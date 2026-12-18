"""
Saves the 120-trajectory Orthogonal Charge/GRAVY Dose-Response & Atomic Contact Map results
and builds publication-grade 300-DPI Figure_5_DoseResponse_ContactMap.png for ACS JCIM.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
JCIM = BASE.parent / "008_JCIM_Submission"
FIG_DIR = JCIM / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

ROWS = [
    {"Peptide": "CHG_0_G2",  "Sequence": "NQYAPQNTQ", "Charge":  0, "GRAVY": -2.14, "Plaque_7Q4B": -29.53, "Plaque_SD": 7.08, "Vessel_8QN6": -26.45, "Vessel_SD":  6.88, "ddG_P_minus_V": -3.09, "CI95_lo":  -9.64, "CI95_hi":  3.47, "Welch_p": 0.3362, "MWU_p": 0.2413, "Top7Q4B": "LEU34(100%), VAL36(100%), GLY33(95%), LEU17(93%), MET35(87%)", "Top8QN6": "ARG5(100%), GLU3(100%), PHE4(93%), ASP7(88%), PHE20(65%)"},
    {"Peptide": "CHG_m1_G2", "Sequence": "DQYAPQNTQ", "Charge": -1, "GRAVY": -2.14, "Plaque_7Q4B": -28.68, "Plaque_SD": 5.27, "Vessel_8QN6": -23.61, "Vessel_SD":  8.06, "ddG_P_minus_V": -5.07, "CI95_lo": -11.54, "CI95_hi":  1.41, "Welch_p": 0.1162, "MWU_p": 0.1620, "Top7Q4B": "LEU34(100%), VAL36(100%), MET35(98%), LEU17(94%), ILE32(83%)", "Top8QN6": "ARG5(100%), GLU3(100%), PHE4(86%), ASP7(85%), PHE20(64%)"},
    {"Peptide": "CHG_m2_G2", "Sequence": "DQYAPQETQ", "Charge": -2, "GRAVY": -2.14, "Plaque_7Q4B": -30.41, "Plaque_SD": 8.59, "Vessel_8QN6": -21.48, "Vessel_SD":  6.00, "ddG_P_minus_V": -8.93, "CI95_lo": -15.95, "CI95_hi": -1.92, "Welch_p": 0.0158, "MWU_p": 0.0257, "Top7Q4B": "LEU34(100%), VAL36(100%), MET35(95%), LEU17(92%), PHE19(83%)", "Top8QN6": "ARG5(100%), GLU3(99%), PHE4(95%), PHE20(76%), ASP7(50%)"},
    {"Peptide": "CHG_m3_G2", "Sequence": "DQYAPQETD", "Charge": -3, "GRAVY": -2.14, "Plaque_7Q4B": -23.02, "Plaque_SD": 5.81, "Vessel_8QN6": -17.83, "Vessel_SD":  5.16, "ddG_P_minus_V": -5.20, "CI95_lo": -10.36, "CI95_hi": -0.03, "Welch_p": 0.0488, "MWU_p": 0.0757, "Top7Q4B": "LEU34(100%), VAL36(100%), ILE32(87%), PHE19(86%), MET35(82%)", "Top8QN6": "ARG5(100%), GLU3(100%), ASP7(72%), PHE4(70%), PHE20(40%)"},
    {"Peptide": "CHG_m2_G1", "Sequence": "DLYAPQETG", "Charge": -2, "GRAVY": -0.99, "Plaque_7Q4B": -22.87, "Plaque_SD": 5.47, "Vessel_8QN6": -17.45, "Vessel_SD":  9.06, "ddG_P_minus_V": -5.43, "CI95_lo": -12.57, "CI95_hi":  1.72, "Welch_p": 0.1261, "MWU_p": 0.1212, "Top7Q4B": "LEU34(100%), VAL36(100%), MET35(93%), LEU17(90%), PHE19(85%)", "Top8QN6": "ARG5(99%), GLU3(97%), PHE4(83%), ASP7(80%), PHE20(50%)"},
    {"Peptide": "CHG_m2_G3", "Sequence": "DQNQPQETN", "Charge": -2, "GRAVY": -2.98, "Plaque_7Q4B": -24.56, "Plaque_SD": 7.68, "Vessel_8QN6": -25.98, "Vessel_SD": 11.47, "ddG_P_minus_V":  1.42, "CI95_lo":  -7.85, "CI95_hi": 10.69, "Welch_p": 0.7493, "MWU_p": 0.5708, "Top7Q4B": "LEU34(100%), VAL36(100%), LEU17(95%), MET35(95%), ILE32(93%)", "Top8QN6": "ARG5(100%), GLU3(100%), ASP7(90%), PHE4(79%), HIS6(66%)"},
]
df = pd.DataFrame(ROWS)
df.to_csv(BASE / "dose_response_stats_120rep.csv", index=False)

# Build 3-panel publication-grade Figure 5
fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9), dpi=300)

# Panel A: Isosteric Charge Sweep at fixed GRAVY = -2.14
ax = axes[0]
c_df = df[df["GRAVY"] == -2.14].sort_values("Charge", ascending=False)  # 0, -1, -2, -3
x_c = np.arange(len(c_df))
ddg_c = c_df["ddG_P_minus_V"].values
yerr_c = [ddg_c - c_df["CI95_lo"].values, c_df["CI95_hi"].values - ddg_c]
ax.axhline(0, color="#111111", lw=1.1, ls="--")
ax.errorbar(x_c, ddg_c, yerr=yerr_c, fmt="o-", color="#1b7837", ecolor="#222222", lw=2.3, ms=8, capsize=5)
for i, (_, r) in enumerate(c_df.iterrows()):
    pt = f"p={r['Welch_p']:.3f}*" if r["Welch_p"] < 0.05 else f"p={r['Welch_p']:.2f}"
    ax.text(i, r["CI95_lo"] - 1.2, f"{r['ddG_P_minus_V']:+.1f}\n({pt})", ha="center", va="top", fontsize=7.8,
            fontweight="bold", color="#1b7837" if r["Welch_p"] < 0.05 else "#444444")
ax.set_xticks(x_c); ax.set_xticklabels(["0\n(NQYAPQNTQ)", "−1\n(DQYAPQNTQ)", "−2 (Peak)\n(DQYAPQETQ)", "−3\n(DQYAPQETD)"], fontsize=7.8)
ax.set_ylabel("ΔΔG (Plaque 7Q4B − Vessel 8QN6, kcal/mol)", fontweight="bold")
ax.set_title("A. Isosteric Charge Sweep (GRAVY = −2.14)", fontweight="bold", fontsize=9.6)
ax.set_ylim(-21, 7); ax.set_xlim(-0.5, 3.5)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# Panel B: GRAVY Sweep at fixed Charge = -2
ax = axes[1]
g_df = df[df["Charge"] == -2].sort_values("GRAVY", ascending=False)  # -0.99, -2.14, -2.98
x_g = np.arange(len(g_df))
ddg_g = g_df["ddG_P_minus_V"].values
yerr_g = [ddg_g - g_df["CI95_lo"].values, g_df["CI95_hi"].values - ddg_g]
ax.axhline(0, color="#111111", lw=1.1, ls="--")
ax.errorbar(x_g, ddg_g, yerr=yerr_g, fmt="s-", color="#2166ac", ecolor="#222222", lw=2.3, ms=8, capsize=5)
for i, (_, r) in enumerate(g_df.iterrows()):
    pt = f"p={r['Welch_p']:.3f}*" if r["Welch_p"] < 0.05 else f"p={r['Welch_p']:.2f}"
    if r["ddG_P_minus_V"] < 0:
        ax.text(i, r["CI95_lo"] - 1.2, f"{r['ddG_P_minus_V']:+.1f}\n({pt})", ha="center", va="top", fontsize=7.8,
                fontweight="bold", color="#2166ac" if r["Welch_p"] < 0.05 else "#444444")
    else:
        ax.text(i, r["CI95_hi"] + 0.9, f"{r['ddG_P_minus_V']:+.1f}\n({pt})", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#b2182b")
ax.set_xticks(x_g); ax.set_xticklabels(["−0.99\n(DLYAPQETG)", "−2.14 (Peak)\n(DQYAPQETQ)", "−2.98\n(DQNQPQETN)"], fontsize=8.0)
ax.set_ylabel("ΔΔG (Plaque 7Q4B − Vessel 8QN6, kcal/mol)", fontweight="bold")
ax.set_title("B. Hydrophilicity Sweep (Charge = −2)", fontweight="bold", fontsize=9.6)
ax.set_ylim(-21, 16); ax.set_xlim(-0.5, 2.5)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# Panel C: Atomic Contact Map (Peak Optimum CHG_m2_G2: Plaque 7Q4B vs Vessel 8QN6)
ax = axes[2]
res_lbls = ["7Q4B: LEU34", "7Q4B: VAL36", "7Q4B: MET35", "7Q4B: LEU17", "7Q4B: PHE19",
            "8QN6: ARG5", "8QN6: GLU3", "8QN6: PHE4", "8QN6: PHE20", "8QN6: ASP7"]
occ_vals = [100.0, 100.0, 95.4, 91.7, 83.3, 100.0, 99.2, 95.0, 75.8, 49.6]
bar_cols = ["#1b7837"]*5 + ["#b2182b"]*5
yc = np.arange(len(res_lbls))
ax.barh(yc, occ_vals, color=bar_cols, edgecolor="#222222", lw=0.6, alpha=0.88)
for i, v in enumerate(occ_vals):
    ax.text(v + 1.5, i, f"{v:.0f}%", va="center", fontsize=7.8, fontweight="bold")
ax.axhline(4.5, color="#333333", ls=":", lw=1.1)
ax.set_yticks(yc); ax.set_yticklabels(res_lbls, fontsize=8.0); ax.invert_yaxis(); ax.set_xlim(0, 118)
ax.set_xlabel("Heavy-Atom Contact Occupancy (< 4.5 Å, %)", fontweight="bold")
ax.set_title("C. Atomic Contact Map (Optimum DQYAPQETQ)", fontweight="bold", fontsize=9.6)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

plt.tight_layout()
out_fig = FIG_DIR / "Figure_5_DoseResponse_ContactMap.png"
plt.savefig(out_fig, dpi=300)
plt.close()
print(f"SUCCESS: Saved dose_response_stats_120rep.csv & {out_fig.name}!")
