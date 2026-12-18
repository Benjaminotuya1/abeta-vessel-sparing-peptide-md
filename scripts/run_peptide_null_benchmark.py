"""
004_peptide_design_docking — 1,000-Peptide Random Null Distribution & Developability Benchmark
Compares our 10 counter-selected VSP leads against:
  - Literature controls: LPFFD (Soto beta-breaker) & KLVFFAEDV (hydrophobic core binder)
  - 1,000 length-matched random peptides (9-mer & 11-mer) to prove empirical p-value & percentile rank!
"""
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8, "G": -0.4,
      "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
      "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}
BOMAN = {"L": -4.92, "I": -4.92, "V": -4.04, "F": -2.98, "M": -2.35, "W": -2.33, "A": -1.81,
         "C": -1.28, "G": -0.94, "Y": 0.14, "T": 2.57, "S": 3.40, "H": 4.66, "Q": 5.54,
         "K": 5.55, "N": 6.64, "E": 6.81, "D": 8.72, "R": 14.92, "P": 0.0}
AA20 = list(KD.keys())


def score_peptide(seq):
    L = len(seq)
    gravy = float(np.mean([KD[a] for a in seq]))
    boman = float(np.mean([BOMAN[a] for a in seq]))
    charge = sum(1 for a in seq if a in "KR") + 0.1 * sum(1 for a in seq if a == "H") - sum(1 for a in seq if a in "DE")
    arom = sum(1 for a in seq if a in "WYFH") / L
    polar = sum(1 for a in seq if a in "QNSTDEH") / L
    tryp = sum(1 for a in seq[:-1] if a in "KR")
    # Counter-selection score matching design_counterselected_peptides.py:
    # rewards low GRAVY (avoids hydrophobic M35-G38), mild negative charge (repelled by -3.45 CAA ESP),
    # aromatic/polar complementarity (engages H13/E22/D23), proline beta-breaker, low trypsin cleavage
    s_hydro = max(0.0, -gravy) / 3.0
    s_charge = 1.0 if (-3.0 <= charge <= -0.5) else max(0.0, 1.0 - abs(charge + 1.5) / 4.0)
    s_arom = min(1.0, arom / 0.25)
    s_polar = min(1.0, polar / 0.60)
    s_beta = 0.25 if "P" in seq else 0.0
    s_tryp = -0.15 * tryp
    total = round(0.35 * s_hydro + 0.30 * s_charge + 0.25 * s_arom + 0.35 * s_polar + s_beta + s_tryp + 0.15 * (boman / 5.0), 3)
    return {
        "GRAVY": round(gravy, 2), "Boman": round(boman, 2), "NetCharge": round(charge, 1),
        "Aromatic_Frac": round(arom, 2), "Polar_Frac": round(polar, 2), "Trypsin_Sites": tryp,
        "Score": total
    }


def main():
    rng = np.random.default_rng(2026)
    null_scores = []
    for _ in range(1000):
        L = 9 if rng.random() < 0.5 else 11
        seq = "".join(rng.choice(AA20, size=L))
        null_scores.append(score_peptide(seq)["Score"])
    null_scores = np.array(null_scores)

    df = pd.read_csv(BASE / "peptide_candidates_scored.csv")
    df["Null_Score"] = [score_peptide(s)["Score"] for s in df["Sequence"]]
    df["Null_Percentile"] = [round(100.0 * np.mean(null_scores < sc), 2) for sc in df["Null_Score"]]
    df["Empirical_p"] = [round(float((np.sum(null_scores >= sc) + 1) / (len(null_scores) + 1)), 4) for sc in df["Null_Score"]]
    df.to_csv(BASE / "peptide_candidates_with_null_benchmark.csv", index=False)

    print(f"1,000-Peptide Random Null Distribution: mean={null_scores.mean():.3f}, std={null_scores.std():.3f}, 99th pct={np.percentile(null_scores, 99):.3f}")
    print(df[["ID", "Sequence", "Format", "GRAVY", "NetCharge_pH7.4", "Null_Score", "Null_Percentile", "Empirical_p"]].to_string(index=False))


if __name__ == "__main__":
    main()
