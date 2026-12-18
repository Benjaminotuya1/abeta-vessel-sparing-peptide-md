"""
Local CPU Upgrade A: Exact-Slab Multi-Probe SASA + Non-Parametric Statistics
Uses the EXACT central-chain 5-layer slab selection (most inter-chain contacts)
matching compute_sasa_slab.py across r_p = 1.4, 3.0, 5.0, 8.0 A, and computes
Mann-Whitney U / exact permutation p-values & Cliff's delta effect sizes.
"""
import os, csv, warnings
import numpy as np
from scipy.stats import mannwhitneyu
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROBES = [1.4, 3.0, 5.0, 8.0]
NPTS = 160
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
TARGETS = {
    "7Q4B": "plaque", "7Q4M": "plaque", "8EZD": "plaque", "8EZE": "plaque",
    "8QN6": "vessel", "9WTW": "vessel", "8FF2": "vessel", "8FF3": "vessel", "8BG0": "vessel",
}

HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
CIFDIR = os.path.join(PARENT, "002_structure_curation", "cif")
OUTDIR = os.path.join(HERE, "results_slab")
os.makedirs(OUTDIR, exist_ok=True)


def fib_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]


SPHERE = fib_sphere(NPTS)


def sasa_probe(coords, radii, mask, probe):
    out = np.zeros(len(coords))
    r_all = radii + probe
    for i in np.where(mask)[0]:
        ri = r_all[i]
        dists = np.linalg.norm(coords - coords[i], axis=1)
        nb = np.where((dists > 0) & (dists < ri + r_all))[0]
        pts = coords[i] + SPHERE * ri
        if len(nb) == 0:
            out[i] = 4 * np.pi * ri * ri
            continue
        diff = pts[:, None, :] - coords[nb][None, :, :]
        blocked = np.any(np.sum(diff * diff, axis=2) < (r_all[nb][None, :] ** 2), axis=1)
        out[i] = 4 * np.pi * ri * ri * (1.0 - blocked.mean())
    return out


def extract_exact_buried_slab(pdb):
    """Deduplicates overlapping symmetry chains, finds most-buried chain, keeps 5-layer slab."""
    parser = MMCIFParser(QUIET=True)
    st = parser.get_structure(pdb, os.path.join(CIFDIR, f"{pdb}_asm1.cif"))
    model = next(st.get_models())

    # Deduplicate overlapping chains (<1.0 A CA centroid)
    raw_chains = []
    seen = []
    for ch in model:
        cas = [a.get_coord().astype(float) for r in ch if r.id[0] == " " for a in r if a.get_name() == "CA"]
        if not cas:
            continue
        cen = np.mean(cas, axis=0)
        if any(np.linalg.norm(cen - s) < 1.0 for s in seen):
            continue
        seen.append(cen)
        raw_chains.append((ch, np.array(cas), cen))

    # Build fibril axis from PC1 of all CA
    all_ca = np.vstack([x[1] for x in raw_chains])
    _, _, vt = np.linalg.svd(all_ca - all_ca.mean(0), full_matrices=False)
    axis = vt[0]

    # Pick most buried chain (most inter-chain CA contacts < 8 A)
    best_i, best_cnt = 0, -1
    for i, (_, cas_i, _) in enumerate(raw_chains):
        cnt = 0
        for j, (_, cas_j, _) in enumerate(raw_chains):
            if i == j:
                continue
            d = np.linalg.norm(cas_i[:, None, :] - cas_j[None, :, :], axis=2)
            cnt += int(np.sum(d < 8.0))
        if cnt > best_cnt:
            best_cnt = cnt
            best_i = i

    center_ch = raw_chains[best_i][0].id
    z_center = float(raw_chains[best_i][2] @ axis)
    # Keep all chains within +/- 12.5 A along fibril axis (5 layers total including partner protofilaments!)
    slab_chs = [ch for ch, _, cen in raw_chains if abs(float(cen @ axis) - z_center) <= 12.5]

    coords, radii, chs, resids = [], [], [], []
    for ch in slab_chs:
        for res in ch:
            if res.id[0] != " ":
                continue
            for at in res:
                el = (at.element or at.get_name()[0]).upper()
                if el == "H":
                    continue
                coords.append(at.get_coord().astype(float))
                radii.append(RADII.get(el, 1.70))
                chs.append(ch.id)
                resids.append(res.id[1])
    return np.array(coords), np.array(radii), np.array(chs), np.array(resids), center_ch, len(slab_chs)


def cliffs_delta(x, y):
    gt = sum(1 for a in x for b in y if a > b)
    lt = sum(1 for a in x for b in y if a < b)
    return (gt - lt) / (len(x) * len(y))


def main():
    results = {p: {} for p in PROBES}
    for pdb in TARGETS:
        coords, radii, chs, resids, c_id, n_ch = extract_exact_buried_slab(pdb)
        mask = chs == c_id
        print(f"{pdb} ({TARGETS[pdb]}): center={c_id}, slab_chains={n_ch}, atoms={len(coords)}")
        for p in PROBES:
            a_sasa = sasa_probe(coords, radii, mask, p)
            per_res = {}
            for idx in np.where(mask)[0]:
                r = int(resids[idx])
                per_res[r] = per_res.get(r, 0.0) + a_sasa[idx]
            results[p][pdb] = per_res

    rows = []
    for p in PROBES:
        for pos in range(1, 41):
            plq = [results[p][k][pos] for k in TARGETS if TARGETS[k] == "plaque" and pos in results[p][k]]
            vsl = [results[p][k][pos] for k in TARGETS if TARGETS[k] == "vessel" and pos in results[p][k]]
            if len(plq) < 3 or len(vsl) < 3:
                continue
            stat, pval = mannwhitneyu(plq, vsl, alternative="two-sided")
            cd = cliffs_delta(plq, vsl)
            rows.append({
                "probe_A": p, "pos": pos,
                "plaque_mean": round(float(np.mean(plq)), 2),
                "vessel_mean": round(float(np.mean(vsl)), 2),
                "ratio_p_over_v": round(float(np.mean(plq)) / max(0.1, float(np.mean(vsl))), 2),
                "ratio_v_over_p": round(float(np.mean(vsl)) / max(0.1, float(np.mean(plq))), 2),
                "cliffs_delta": round(cd, 3),
                "mwu_p": round(float(pval), 4),
                "complete_neg_sep": float(np.min(vsl)) > float(np.max(plq)),
                "complete_pos_sep": float(np.min(plq)) > float(np.max(vsl)),
            })

    out_csv = os.path.join(OUTDIR, "exact_slab_multiprobe_stats.csv")
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("\n=== EXACT-SLAB MULTI-PROBE STATISTICAL SURVIVAL (Cliff's delta & Mann-Whitney p) ===")
    for pos, name in [(13, "H13 (Plaque+)"), (35, "M35 (Vessel-Avoid)"), (37, "G37 (Vessel-Avoid)")]:
        print(f"\n{name}:")
        for r in rows:
            if r["pos"] == pos:
                sep = "COMPLETE SEP!" if (r["complete_neg_sep"] or r["complete_pos_sep"]) else ""
                print(f"  r={r['probe_A']:3.1f} A | Plaque={r['plaque_mean']:6.1f} | Vessel={r['vessel_mean']:6.1f} | "
                      f"Cliff d={r['cliffs_delta']:+.2f} | p={r['mwu_p']:.4f} {sep}")


if __name__ == "__main__":
    main()
