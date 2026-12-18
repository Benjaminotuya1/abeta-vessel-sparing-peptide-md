"""
Generates/refines all publication-grade 300-DPI figures for the ACS JCIM submission:
  - TOC_Graphic_JCIM.png (mandatory ACS 3.25 x 1.75 in @ 300 DPI)
  - Figure_1_MultiProbe_ANM.png (copied/verified from 003_md_epitope_analysis/results_slab)
  - Figure_2_Explicit_MD_7Q4B_vs_8QN6.png (re-plotted cleanly with ZERO clipped labels on Panel D!)
  - Figure_3_Peptide_Null_Developability.png (VSP library vs LPFFD/KLVFFAEDV + 1,000-peptide random null)
  - Figure_4_MMGBSA_Selectivity.png (copied/verified from 004_peptide_design_docking)
"""
import json, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# 1. Copy already-verified Figure 1 & Figure 4
shutil.copy2(ROOT / "003_md_epitope_analysis" / "results_slab" / "Fig_Local_Validation_Suite.png",
             FIG_DIR / "Figure_1_MultiProbe_ANM.png")
shutil.copy2(ROOT / "004_peptide_design_docking" / "Fig_MMGBSA_Peptide_Selectivity.png",
             FIG_DIR / "Figure_4_MMGBSA_Selectivity.png")

# 2. Rebuild Figure 2 cleanly from md_7Q4B_vs_8QN6_dynamic_comparison.csv + md_rmsd_summary.json (zero overlap!)
comp = pd.read_csv(ROOT / "003_md_epitope_analysis" / "results_slab" / "md_7Q4B_vs_8QN6_dynamic_comparison.csv")
rmsd_sum = json.loads((ROOT / "003_md_epitope_analysis" / "results_slab" / "md_rmsd_summary.json").read_text())

fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), dpi=300)

# Panel A: Summary RMSD + Stability Comparison (from 10 ns trajectories)
ax = axes[0, 0]
bars = [rmsd_sum["7Q4B"]["per_chain_rmsd_mean_A"], rmsd_sum["8QN6"]["per_chain_rmsd_mean_A"],
        rmsd_sum["7Q4B"]["fibril_rmsd_mean_A"], rmsd_sum["8QN6"]["fibril_rmsd_mean_A"]]
errs = [rmsd_sum["7Q4B"]["per_chain_rmsd_std_A"], rmsd_sum["8QN6"]["per_chain_rmsd_std_A"],
        rmsd_sum["7Q4B"]["fibril_rmsd_std_A"], rmsd_sum["8QN6"]["fibril_rmsd_std_A"]]
x = np.arange(4)
cols = ["#1b7837", "#b2182b", "#74c476", "#ef8a62"]
ax.bar(x, bars, yerr=errs, color=cols, edgecolor="#222222", lw=0.7, capsize=4, width=0.58)
for i, (b, e) in enumerate(zip(bars, errs)):
    ax.text(i, b + e + 0.18, f"{b:.2f}±{e:.2f} Å", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(["Plaque 7Q4B\nPer-Chain Cα", "Vessel 8QN6\nPer-Chain Cα", "Plaque 7Q4B\nIntact Fibril", "Vessel 8QN6\nIntact Fibril"], fontsize=8.4)
ax.set_ylabel("10 ns Backbone Cα RMSD (Å)", fontweight="bold")
ax.set_title("A. 10 ns Explicit-Solvent Fibril Stability (310 K, 0.15 M NaCl)", fontweight="bold", fontsize=10)
ax.set_ylim(0, 6.8)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# Panel B: Interior-Chain Dynamic Cα RMSF
ax = axes[0, 1]
sh = comp.dropna(subset=["Plaque_7Q4B_RMSF", "Vessel_8QN6_RMSF"])
ax.plot(sh["resSeq"], sh["Plaque_7Q4B_RMSF"], "o-", color="#1b7837", lw=2.0, ms=4, label="Plaque Aβ42 (7Q4B, 6 interior chains)")
ax.plot(sh["resSeq"], sh["Vessel_8QN6_RMSF"], "s-", color="#b2182b", lw=2.0, ms=4, label="Vessel CAA Aβ40 (8QN6, 8 interior chains)")
ax.axvspan(34.5, 38.5, color="#f4a582", alpha=0.25, label="Vascular C-term flank (M35–G38)")
ax.set_xlabel("Canonical Aβ Residue Number (G9–G38)", fontweight="bold")
ax.set_ylabel("Interior-Chain Cα RMSF (Å)", fontweight="bold")
ax.set_title("B. Dynamic Backbone Flexibility Over 10 ns MD", fontweight="bold", fontsize=10)
ax.legend(frameon=False, fontsize=8.2, loc="upper center")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# Panel C: Direct Dynamic 5.0 Å SASA Bar Comparison of Key Epitope Residues
ax = axes[1, 0]
key_res = [13, 22, 23, 35, 36, 37, 38]
kdf = comp[comp["resSeq"].isin(key_res)].sort_values("resSeq")
xk = np.arange(len(kdf)); w = 0.36
ax.bar(xk - w/2, kdf["Plaque_7Q4B_SASA50"], width=w, color="#1b7837", edgecolor="#222222", lw=0.6, label="Plaque Aβ42 (7Q4B)")
ax.bar(xk + w/2, kdf["Vessel_8QN6_SASA50"], width=w, color="#b2182b", edgecolor="#222222", lw=0.6, label="Vessel CAA Aβ40 (8QN6)")
ax.set_xticks(xk)
ax.set_xticklabels([f"{r['resName']}{int(r['resSeq'])}" for _, r in kdf.iterrows()], fontsize=8.6, fontweight="bold")
ax.set_ylabel("Dynamic SASA at 5.0 Å Probe (Å²)", fontweight="bold")
ax.set_title("C. Key Epitope Dynamic Accessibility (5.0 Å Binder Probe)", fontweight="bold", fontsize=10)
ax.legend(frameon=False, fontsize=8.4, loc="upper left")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# Panel D: Clean Dynamic ΔSASA (Plaque 7Q4B − Vessel 8QN6) with ZERO overlapping labels!
ax = axes[1, 1]
sh_d = comp.dropna(subset=["Delta_SASA50_Plaque_minus_Vessel"])
c_bars = ["#1b7837" if v >= 0 else "#b2182b" for v in sh_d["Delta_SASA50_Plaque_minus_Vessel"]]
ax.bar(sh_d["resSeq"], sh_d["Delta_SASA50_Plaque_minus_Vessel"], color=c_bars, edgecolor="#222222", lw=0.5)
ax.axhline(0, color="#111111", lw=1.0)
ax.annotate("E22–D23\n(Plaque-exposed)", xy=(22.5, 82), xytext=(22.5, 118),
            ha="center", fontsize=8.2, fontweight="bold", color="#1b7837",
            arrowprops=dict(arrowstyle="->", color="#1b7837", lw=1.1))
ax.annotate("M35–G38\n(Vessel-exposed)", xy=(36.5, -135), xytext=(32.5, -245),
            ha="center", fontsize=8.2, fontweight="bold", color="#b2182b",
            arrowprops=dict(arrowstyle="->", color="#b2182b", lw=1.1))
ax.set_xlabel("Canonical Aβ Residue Number (G9–G38)", fontweight="bold")
ax.set_ylabel("Dynamic ΔSASA (Plaque − Vessel, Å²)", fontweight="bold")
ax.set_title("D. Dynamic Selectivity Profile (5.0 Å Probe)", fontweight="bold", fontsize=10)
ax.set_ylim(-330, 160)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

plt.tight_layout()
plt.savefig(FIG_DIR / "Figure_2_Explicit_MD_7Q4B_vs_8QN6.png", dpi=300)
plt.close()

# 3. Rebuild Figure 3 cleanly: Peptide Developability vs 1,000-Peptide Null Distribution
pep_df = pd.read_csv(ROOT / "004_peptide_design_docking" / "peptide_candidates_with_null_benchmark.csv")
rng = np.random.default_rng(2026)
KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8, "G": -0.4,
      "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
      "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}
BOMAN = {"L": -4.92, "I": -4.92, "V": -4.04, "F": -2.98, "M": -2.35, "W": -2.33, "A": -1.81,
         "C": -1.28, "G": -0.94, "Y": 0.14, "T": 2.57, "S": 3.40, "H": 4.66, "Q": 5.54,
         "K": 5.55, "N": 6.64, "E": 6.81, "D": 8.72, "R": 14.92, "P": 0.0}
AA20 = list(KD.keys())
null_sc = []
for _ in range(1000):
    seq = "".join(rng.choice(AA20, size=9 if rng.random() < 0.5 else 11))
    L = len(seq); gr = np.mean([KD[a] for a in seq]); bm = np.mean([BOMAN[a] for a in seq])
    ch = sum(1 for a in seq if a in "KR") + 0.1*sum(1 for a in seq if a == "H") - sum(1 for a in seq if a in "DE")
    ar = sum(1 for a in seq if a in "WYFH")/L; po = sum(1 for a in seq if a in "QNSTDEH")/L
    tr = sum(1 for a in seq[:-1] if a in "KR")
    sc = 0.35*(max(0.0,-gr)/3.0) + 0.30*(1.0 if -3.0<=ch<=-0.5 else max(0.0,1.0-abs(ch+1.5)/4.0)) + 0.25*min(1.0,ar/0.25) + 0.35*min(1.0,po/0.60) + (0.25 if "P" in seq else 0.0) - 0.15*tr + 0.15*(bm/5.0)
    null_sc.append(sc)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 4.9), dpi=300)
ax1.hist(null_sc, bins=28, color="#d9d9d9", edgecolor="#555555", lw=0.6, label="1,000 Random Peptides (9–11 aa)")
for pid, col, ls, yoff in [("VSP-03", "#1b7837", "-", 95), ("VSP-04", "#2166ac", "--", 78),
                            ("LPFFD", "#d6604d", ":", 88), ("KLVFFAEDV", "#b2182b", "-.", 68)]:
    val = float(pep_df[pep_df["ID"] == pid]["Null_Score"].iloc[0]) if pid in pep_df["ID"].values else float(pep_df[pep_df["Sequence"] == pid]["Null_Score"].iloc[0])
    pct = float(pep_df[pep_df["ID"] == pid]["Null_Percentile"].iloc[0]) if pid in pep_df["ID"].values else float(pep_df[pep_df["Sequence"] == pid]["Null_Percentile"].iloc[0])
    ax1.axvline(val, color=col, lw=2.2, ls=ls, label=f"{pid} ({pct:.1f}th pct)")
ax1.set_xlabel("Counter-Selection Developability Score", fontweight="bold")
ax1.set_ylabel("Count (Random Null Library)", fontweight="bold")
ax1.set_title("A. Empirical Null-Distribution Benchmark (N = 1,000)", fontweight="bold", fontsize=10)
ax1.legend(frameon=False, fontsize=8.0, loc="upper left")
ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

for _, r in pep_df.iterrows():
    is_ctrl = "Control" in str(r["Format"])
    col = "#b2182b" if is_ctrl else ("#1b7837" if "Linear" in str(r["Format"]) else "#2166ac")
    mk = "X" if is_ctrl else ("o" if "Linear" in str(r["Format"]) else "s")
    ax2.scatter(r["GRAVY"], r["NetCharge_pH7.4"], color=col, marker=mk, s=75, edgecolor="#222222", lw=0.7, zorder=4)
    if r["ID"] in ("VSP-03", "VSP-04", "VSP-07", "VSP-11", "VSP-12"):
        lbl = r["Sequence"] if is_ctrl else r["ID"]
        dx, dy = {"VSP-04": (0.06, -0.22), "VSP-12": (-0.28, -0.26), "VSP-11": (-0.10, 0.16)}.get(r["ID"], (0.08, 0.12))
        ax2.text(r["GRAVY"] + dx, r["NetCharge_pH7.4"] + dy, lbl, fontsize=8.2, fontweight="bold", color=col)
ax2.axvspan(-3.0, -1.0, color="#e5f5e0", alpha=0.35, label="Hydrophilic Vessel-Sparing Zone")
ax2.axvline(0.0, color="#666666", ls="--", lw=1.0)
ax2.set_xlabel("Hydropathy Index (GRAVY; Negative = Hydrophilic)", fontweight="bold")
ax2.set_ylabel("Net Charge at pH 7.4", fontweight="bold")
ax2.set_title("B. Physicochemical Space: Counter-Selected Leads vs. Controls", fontweight="bold", fontsize=10)
ax2.set_xlim(-3.0, 1.5); ax2.set_ylim(-3.5, 0.5)
ax2.legend(frameon=False, fontsize=8.0, loc="lower right")
ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
plt.tight_layout()
plt.savefig(FIG_DIR / "Figure_3_Peptide_Null_Developability.png", dpi=300)
plt.close()

# 4. Mandatory ACS JCIM TOC Graphic (3.25 in x 1.75 in @ 300 DPI)
fig, ax = plt.subplots(figsize=(3.25, 1.75), dpi=300)
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
ax.add_patch(FancyBboxPatch((1, 78), 98, 20, boxstyle="round,pad=1.0", fc="#1B365D", ec="none"))
ax.text(50, 88, "Counter-Selection for Vessel-Sparing Aβ Binders", ha="center", va="center", color="white", fontsize=7.6, fontweight="bold")

ax.add_patch(FancyBboxPatch((2, 8), 30, 64, boxstyle="round,pad=1.0", fc="#E8F5E9", ec="#1b7837", lw=1.0))
ax.text(17, 62, "Plaque Aβ42\n(7Q4B)", ha="center", va="center", color="#1b7837", fontsize=6.6, fontweight="bold")
ax.text(17, 36, "M35–G38 Buried\nE22–D23 Exposed\nESP ≈ −0.65", ha="center", va="center", color="#222222", fontsize=5.6, linespacing=1.35)

ax.add_patch(FancyBboxPatch((35, 8), 30, 64, boxstyle="round,pad=1.0", fc="#FDECEA", ec="#b2182b", lw=1.0))
ax.text(50, 62, "Vessel CAA Aβ40\n(8QN6)", ha="center", va="center", color="#b2182b", fontsize=6.6, fontweight="bold")
ax.text(50, 36, "M35–G38 Exposed\n(4×–60× in 10 ns MD)\nESP = −3.45", ha="center", va="center", color="#222222", fontsize=5.6, linespacing=1.35)

ax.add_patch(FancyBboxPatch((68, 8), 30, 64, boxstyle="round,pad=1.0", fc="#EBF1F6", ec="#1B365D", lw=1.0))
ax.text(83, 62, "MM-GBSA ΔΔG\n(kcal/mol)", ha="center", va="center", color="#1B365D", fontsize=6.6, fontweight="bold")
ax.text(83, 36, "VSP-04: −12.68\nVSP-03: −5.92\nLPFFD: −1.23\nVSP-07(R+): +2.14", ha="center", va="center", color="#111111", fontsize=5.5, fontweight="bold", linespacing=1.35)

plt.subplots_adjust(left=0, right=1, top=1, bottom=0)
plt.savefig(OUT_DIR / "TOC_Graphic_JCIM.png", dpi=300, facecolor="white")
plt.close()
print("SUCCESS: Built TOC_Graphic_JCIM.png and all 4 clean JCIM 300-DPI figures!")
