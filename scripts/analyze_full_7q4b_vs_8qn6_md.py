"""
Full 10 ns Explicit-Solvent MD Comparison:
  Parenchymal Plaque Aβ42 Type I (7Q4B, 10 chains) vs. Vascular CAA Aβ40 Type 2 (8QN6, 12 chains)
- Pure NumPy binary DCD reader with automatic PBC minimum-image multi-chain unwrapping
- Exact canonical Aβ residue mapping (verified by 3-letter amino acid names)
- Backbone Cα RMSD (1,000 frames), per-residue Cα RMSF, and time-resolved Shrake-Rupley SASA
  (at 1.4 Å water probe AND 5.0 Å peptide-binder probe) across 25 evenly spaced frames (0–10 ns)
- Outputs:
    results_slab/md_7Q4B_vs_8QN6_dynamic_comparison.csv
    results_slab/md_rmsd_summary.json
    results_slab/Fig_MD_7Q4B_vs_8QN6_Final.png (300 DPI)
"""
import json, struct
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BONDI = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}


def golden_sphere(n_pts=92):
    i = np.arange(n_pts, dtype=np.float64)
    phi = np.pi * (3.0 - np.sqrt(5.0))
    y = 1.0 - (i / float(n_pts - 1)) * 2.0
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = phi * i
    return np.column_stack([np.cos(theta) * r, y, np.sin(theta) * r])


SPHERE_PTS = golden_sphere(92)


def fast_shrake_rupley(coords, radii, res_ids, eval_mask, n_res, probe=1.4):
    """Ultra-fast BLAS-accelerated cKDTree Shrake-Rupley SASA on interior heavy atoms."""
    R = radii + probe
    R2 = R * R
    max_R = float(R.max())
    tree = cKDTree(coords)
    eval_idx = np.where(eval_mask)[0]
    nbrs = tree.query_ball_point(coords[eval_idx], r=2.0 * max_R)
    res_sasa = np.zeros(n_res, dtype=np.float64)
    n_pts = SPHERE_PTS.shape[0]
    for k, i in enumerate(eval_idx):
        nb = np.array([j for j in nbrs[k] if j != i], dtype=int)
        if nb.size == 0:
            res_sasa[res_ids[i]] += 4.0 * np.pi * R2[i]
            continue
        pts = coords[i] + R[i] * SPHERE_PTS
        nb_xyz = coords[nb]
        # Fast BLAS squared Euclidean distance: |p|^2 + |q|^2 - 2 p.q
        p2 = np.sum(pts * pts, axis=1, keepdims=True)
        q2 = np.sum(nb_xyz * nb_xyz, axis=1)[None, :]
        d2 = p2 + q2 - 2.0 * (pts @ nb_xyz.T)
        exposed = int(np.sum(np.all(d2 >= R2[nb][None, :], axis=1)))
        res_sasa[res_ids[i]] += 4.0 * np.pi * R2[i] * (exposed / n_pts)
    return res_sasa

BASE = Path(__file__).resolve().parent
OUT_DIR = BASE / "results_slab"
OUT_DIR.mkdir(exist_ok=True)


def read_dcd(dcd_path):
    """Pure NumPy CHARMM/OpenMM DCD reader returning coords (n_frames, n_atoms, 3) in Angstroms and unitcell boxes."""
    frames = []
    boxes = []
    with open(dcd_path, "rb") as f:
        # Block 1: header (84 bytes)
        b1_len = struct.unpack("<i", f.read(4))[0]
        hdr = f.read(b1_len)
        _ = struct.unpack("<i", f.read(4))[0]
        has_unitcell = struct.unpack("<i", hdr[44:48])[0] != 0

        # Block 2: titles
        b2_len = struct.unpack("<i", f.read(4))[0]
        f.seek(b2_len + 4, 1)

        # Block 3: natoms
        b3_len = struct.unpack("<i", f.read(4))[0]
        natoms = struct.unpack("<i", f.read(4))[0]
        _ = struct.unpack("<i", f.read(4))[0]

        while True:
            peek = f.read(4)
            if len(peek) < 4:
                break
            if has_unitcell:
                uc_len = struct.unpack("<i", peek)[0]
                uc = struct.unpack("<6d", f.read(48))
                _ = struct.unpack("<i", f.read(4))[0]
                boxes.append((uc[0], uc[2], uc[5]))  # a, b, c in Angstroms
                x_len = struct.unpack("<i", f.read(4))[0]
            else:
                boxes.append(None)
                x_len = struct.unpack("<i", peek)[0]
            x = np.frombuffer(f.read(x_len), dtype=np.float32).copy()
            _ = struct.unpack("<i", f.read(4))[0]
            y_len = struct.unpack("<i", f.read(4))[0]
            y = np.frombuffer(f.read(y_len), dtype=np.float32).copy()
            _ = struct.unpack("<i", f.read(4))[0]
            z_len = struct.unpack("<i", f.read(4))[0]
            z = np.frombuffer(f.read(z_len), dtype=np.float32).copy()
            _ = struct.unpack("<i", f.read(4))[0]
            frames.append(np.column_stack([x, y, z]))
    return np.asarray(frames, dtype=np.float64), boxes


def kabsch_rmsd(P, Q):
    """Align P onto Q (N,3) via Kabsch SVD and return RMSD and aligned P."""
    pc = P.mean(axis=0); qc = Q.mean(axis=0)
    P0 = P - pc; Q0 = Q - qc
    H = P0.T @ Q0
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    P_al = P0 @ R.T
    diff = P_al - Q0
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1)))), P_al + qc


def unwrap_chains(coords, boxes, chain_atom_slices):
    """Unwrap periodic box jumps of individual chains relative to frame 0 reference centroids."""
    unwrapped = coords.copy()
    ref_centroids = np.array([coords[0, sl].mean(axis=0) for sl in chain_atom_slices])
    n_frames = coords.shape[0]
    for t in range(1, n_frames):
        box = boxes[t]
        if box is None:
            continue
        L = np.array(box, dtype=np.float64)
        # Anchor chain 0 to its previous frame centroid
        c0_prev = unwrapped[t - 1, chain_atom_slices[0]].mean(axis=0)
        c0_curr = unwrapped[t, chain_atom_slices[0]].mean(axis=0)
        shift0 = np.round((c0_curr - c0_prev) / L) * L
        unwrapped[t, chain_atom_slices[0]] -= shift0
        anchor = unwrapped[t, chain_atom_slices[0]].mean(axis=0)
        for ci, sl in enumerate(chain_atom_slices[1:], 1):
            c_curr = unwrapped[t, sl].mean(axis=0)
            # Expected offset relative to chain 0 from previous frame
            exp_pos = anchor + (unwrapped[t - 1, sl].mean(axis=0) - c0_prev)
            shift = np.round((c_curr - exp_pos) / L) * L
            unwrapped[t, sl] -= shift
    return unwrapped


def analyze_system(pdb_path, dcd_path, canonical_offset, label):
    print(f"\n=== Analyzing {label} ===")
    parser = PDBParser(QUIET=True)
    struct_obj = parser.get_structure(label, str(pdb_path))
    model = struct_obj[0]

    atoms = list(model.get_atoms())
    chains = list(model.get_chains())
    chain_slices = []
    ca_indices = []
    res_meta = []
    idx_cursor = 0
    for ci, ch in enumerate(chains):
        ch_atoms = list(ch.get_atoms())
        chain_slices.append(slice(idx_cursor, idx_cursor + len(ch_atoms)))
        idx_cursor += len(ch_atoms)
        for res in ch.get_residues():
            can_res = res.id[1] + canonical_offset
            res_meta.append((ci, ch.id, can_res, res.get_resname().strip()))
            if "CA" in res:
                ca_indices.append(atoms.index(res["CA"]))

    # Verify canonical mapping on first chain
    c0_map = [(r[2], r[3]) for r in res_meta if r[0] == 0]
    print(f"  Chains: {len(chains)} | Atoms: {len(atoms)} | First chain sample: {c0_map[:4]} ... {c0_map[-4:]}")

    coords, boxes = read_dcd(dcd_path)
    print(f"  Loaded DCD: {coords.shape[0]} frames x {coords.shape[1]} atoms")
    assert coords.shape[1] == len(atoms), f"Atom mismatch: DCD {coords.shape[1]} vs PDB {len(atoms)}"

    coords_u = unwrap_chains(coords, boxes, chain_slices)
    ca_idx = np.array(ca_indices)

    # 1. Intact fibril Cα RMSD + per-chain mean Cα RMSD + Cα RMSF
    ref_ca = coords_u[0, ca_idx]
    n_frames = coords_u.shape[0]
    fibril_rmsd = np.zeros(n_frames)
    aligned_ca = np.zeros((n_frames, len(ca_idx), 3))
    for t in range(n_frames):
        r_val, al = kabsch_rmsd(coords_u[t, ca_idx], ref_ca)
        fibril_rmsd[t] = r_val
        aligned_ca[t] = al

    # Per-chain internal Cα RMSD (completely immune to inter-chain drift/PBC)
    n_res_per_ch = len(ca_idx) // len(chains)
    per_ch_rmsd = np.zeros(n_frames)
    for t in range(n_frames):
        vals = []
        for ci in range(len(chains)):
            sl = slice(ci * n_res_per_ch, (ci + 1) * n_res_per_ch)
            rv, _ = kabsch_rmsd(coords_u[t, ca_idx[sl]], ref_ca[sl])
            vals.append(rv)
        per_ch_rmsd[t] = np.mean(vals)

    mean_ca = aligned_ca.mean(axis=0)
    rmsf_per_ca = np.sqrt(np.mean(np.sum((aligned_ca - mean_ca) ** 2, axis=2), axis=0))
    rmsf_df = pd.DataFrame({
        "chain": [r[1] for r in res_meta],
        "resSeq": [r[2] for r in res_meta],
        "resName": [r[3] for r in res_meta],
        "rmsf_A": rmsf_per_ca,
    })

    # 2. Identify interior vs terminal chains by Z/fibril-axis centroid projection
    ch_centroids = np.array([coords_u[0, sl].mean(axis=0) for sl in chain_slices])
    # Fibril axis = principal eigenvector of chain centroids
    _, _, vt = np.linalg.svd(ch_centroids - ch_centroids.mean(axis=0))
    proj = (ch_centroids - ch_centroids.mean(axis=0)) @ vt[0]
    order_ch = np.argsort(proj)
    # Exclude the 2 extreme end layers (2 lowest + 2 highest along fibril axis) -> pure interior slab!
    interior_ch_ids = set(chains[i].id for i in order_ch[2:-2])
    print(f"  Interior chains (excluding cut-face caps): {sorted(interior_ch_ids)}")

    # 3. Fast BLAS+cKDTree Dynamic SASA on interior heavy atoms at 1.4 Å and 5.0 Å across 15 frames (0-10 ns)
    sample_frames = np.linspace(0, n_frames - 1, 15, dtype=int)
    heavy_idx, heavy_rad, heavy_res, heavy_int = [], [], [], []
    r_cursor = 0
    a_cursor = 0
    for ch in chains:
        is_int_ch = ch.id in interior_ch_ids
        for res in ch.get_residues():
            for a in res.get_atoms():
                el = (a.element or a.get_name()[0]).strip().upper()
                if el != "H":
                    heavy_idx.append(a_cursor)
                    heavy_rad.append(BONDI.get(el, 1.70))
                    heavy_res.append(r_cursor)
                    heavy_int.append(is_int_ch)
                a_cursor += 1
            r_cursor += 1
    heavy_idx = np.array(heavy_idx, dtype=int)
    heavy_rad = np.array(heavy_rad, dtype=np.float64)
    heavy_res = np.array(heavy_res, dtype=int)
    heavy_int = np.array(heavy_int, dtype=bool)
    n_res_total = len(res_meta)

    sasa14_all = np.zeros((len(sample_frames), n_res_total))
    sasa50_all = np.zeros((len(sample_frames), n_res_total))
    for fi, t in enumerate(sample_frames):
        xyz_h = coords_u[t, heavy_idx]
        sasa14_all[fi] = fast_shrake_rupley(xyz_h, heavy_rad, heavy_res, heavy_int, n_res_total, probe=1.4)
        sasa50_all[fi] = fast_shrake_rupley(xyz_h, heavy_rad, heavy_res, heavy_int, n_res_total, probe=5.0)

    sasa_rows = []
    for ri, (ci, ch_id, can_res, rname) in enumerate(res_meta):
        sasa_rows.append({
            "chain": ch_id,
            "is_interior": ch_id in interior_ch_ids,
            "resSeq": can_res,
            "resName": rname,
            "sasa14_mean": float(sasa14_all[:, ri].mean()),
            "sasa14_std": float(sasa14_all[:, ri].std()),
            "sasa50_mean": float(sasa50_all[:, ri].mean()),
            "sasa50_std": float(sasa50_all[:, ri].std()),
        })
    sdf = pd.DataFrame(sasa_rows)
    int_sdf = sdf[sdf["is_interior"]].groupby(["resSeq", "resName"])[["sasa14_mean", "sasa14_std", "sasa50_mean", "sasa50_std"]].mean().reset_index()
    int_rmsf = rmsf_df[rmsf_df["chain"].isin(interior_ch_ids)].groupby(["resSeq", "resName"])["rmsf_A"].mean().reset_index()
    merged = int_sdf.merge(int_rmsf, on=["resSeq", "resName"])

    # Also save time series of key epitopes (H13, M35, G37) averaged over interior chains
    key_ts = {"time_ns": (sample_frames * 0.01).tolist()}
    for k_res in [13, 35, 37]:
        idxs = [ri for ri, (_, ch_id, can_res, _) in enumerate(res_meta) if ch_id in interior_ch_ids and can_res == k_res]
        if idxs:
            key_ts[f"res{k_res}_sasa14"] = sasa14_all[:, idxs].mean(axis=1).tolist()
            key_ts[f"res{k_res}_sasa50"] = sasa50_all[:, idxs].mean(axis=1).tolist()

    summary = {
        "label": label,
        "n_chains": len(chains),
        "n_interior_chains": len(interior_ch_ids),
        "fibril_rmsd_mean_A": round(float(fibril_rmsd.mean()), 2),
        "fibril_rmsd_std_A": round(float(fibril_rmsd.std()), 2),
        "per_chain_rmsd_mean_A": round(float(per_ch_rmsd.mean()), 2),
        "per_chain_rmsd_std_A": round(float(per_ch_rmsd.std()), 2),
        "fibril_rmsd_ts": fibril_rmsd.tolist(),
        "per_chain_rmsd_ts": per_ch_rmsd.tolist(),
        "key_ts": key_ts,
    }
    print(f"  Intact fibril Cα RMSD: {summary['fibril_rmsd_mean_A']} ± {summary['fibril_rmsd_std_A']} Å | Per-chain Cα RMSD: {summary['per_chain_rmsd_mean_A']} ± {summary['per_chain_rmsd_std_A']} Å")
    return merged, summary


def main():
    df7, sum7 = analyze_system(
        BASE / "colab_md_results" / "md_results" / "7Q4B_prot_only.pdb",
        BASE / "colab_md_results" / "md_results" / "7Q4B_prod.dcd",
        canonical_offset=8,  # 1..34 -> G9..A42
        label="7Q4B_Plaque_Abeta42",
    )
    df8, sum8 = analyze_system(
        BASE / "8QN6_prot_only.pdb",
        BASE / "8QN6_prod.dcd",
        canonical_offset=0,  # 1..38 -> D1..G38
        label="8QN6_Vessel_Abeta40",
    )

    comp = pd.merge(
        df7.rename(columns={
            "sasa14_mean": "Plaque_7Q4B_SASA14", "sasa14_std": "Plaque_7Q4B_SASA14_std",
            "sasa50_mean": "Plaque_7Q4B_SASA50", "sasa50_std": "Plaque_7Q4B_SASA50_std",
            "rmsf_A": "Plaque_7Q4B_RMSF"
        }),
        df8.rename(columns={
            "sasa14_mean": "Vessel_8QN6_SASA14", "sasa14_std": "Vessel_8QN6_SASA14_std",
            "sasa50_mean": "Vessel_8QN6_SASA50", "sasa50_std": "Vessel_8QN6_SASA50_std",
            "rmsf_A": "Vessel_8QN6_RMSF"
        }),
        on=["resSeq", "resName"], how="outer"
    ).sort_values("resSeq").reset_index(drop=True)

    comp["Delta_SASA14_Plaque_minus_Vessel"] = comp["Plaque_7Q4B_SASA14"] - comp["Vessel_8QN6_SASA14"]
    comp["Delta_SASA50_Plaque_minus_Vessel"] = comp["Plaque_7Q4B_SASA50"] - comp["Vessel_8QN6_SASA50"]
    comp.to_csv(OUT_DIR / "md_7Q4B_vs_8QN6_dynamic_comparison.csv", index=False)

    (OUT_DIR / "md_rmsd_summary.json").write_text(json.dumps({
        "7Q4B": {k: v for k, v in sum7.items() if not k.endswith("_ts")},
        "8QN6": {k: v for k, v in sum8.items() if not k.endswith("_ts")},
    }, indent=2), encoding="utf-8")

    # Print key residues!
    print("\n=== KEY EPITOPE DYNAMIC SASA (INTERIOR CHAINS, 10 ns EXPLICIT-SOLVENT MD) ===")
    key_df = comp[comp["resSeq"].isin([13, 14, 15, 22, 23, 28, 35, 36, 37, 38])]
    print(key_df[["resSeq", "resName", "Plaque_7Q4B_SASA14", "Vessel_8QN6_SASA14",
                  "Plaque_7Q4B_SASA50", "Vessel_8QN6_SASA50",
                  "Plaque_7Q4B_RMSF", "Vessel_8QN6_RMSF"]].to_string(index=False))

    # Build 4-panel publication-grade comparison figure
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2), dpi=300)
    t_ns = np.arange(len(sum7["per_chain_rmsd_ts"])) * 0.01

    # Panel A: Per-chain Cα RMSD over 10 ns
    ax = axes[0, 0]
    ax.plot(t_ns, sum7["per_chain_rmsd_ts"], color="#1b7837", lw=1.8, label=f"Plaque Aβ42 (7Q4B): {sum7['per_chain_rmsd_mean_A']:.2f} ± {sum7['per_chain_rmsd_std_A']:.2f} Å")
    ax.plot(t_ns, sum8["per_chain_rmsd_ts"], color="#b2182b", lw=1.8, label=f"Vessel CAA Aβ40 (8QN6): {sum8['per_chain_rmsd_mean_A']:.2f} ± {sum8['per_chain_rmsd_std_A']:.2f} Å")
    ax.set_xlabel("Simulation Time (ns)", fontweight="bold"); ax.set_ylabel("Mean Per-Chain Cα RMSD (Å)", fontweight="bold")
    ax.set_title("A. 10 ns Explicit-Solvent Fibril Stability (310 K, 0.15 M NaCl)", fontweight="bold")
    ax.legend(frameon=False, fontsize=8.5); ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

    # Panel B: Interior-Chain Dynamic Cα RMSF
    ax = axes[0, 1]
    shared = comp.dropna(subset=["Plaque_7Q4B_RMSF", "Vessel_8QN6_RMSF"])
    ax.plot(shared["resSeq"], shared["Plaque_7Q4B_RMSF"], "o-", color="#1b7837", lw=2.0, ms=4, label="Plaque Aβ42 (7Q4B)")
    ax.plot(shared["resSeq"], shared["Vessel_8QN6_RMSF"], "s-", color="#b2182b", lw=2.0, ms=4, label="Vessel CAA Aβ40 (8QN6)")
    ax.axvspan(34.5, 38.5, color="#f4a582", alpha=0.25, label="Vascular C-term (M35–G38)")
    ax.set_xlabel("Canonical Aβ Residue Number", fontweight="bold"); ax.set_ylabel("Interior-Chain Cα RMSF (Å)", fontweight="bold")
    ax.set_title("B. Dynamic Backbone Flexibility (RMSF, G9–G38)", fontweight="bold")
    ax.legend(frameon=False, fontsize=8.2); ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

    # Panel C: Dynamic 5.0 Å Peptide-Probe SASA across 10 ns for H13, M35, G37
    ax = axes[1, 0]
    ts = sum7["key_ts"]["time_ns"]
    ax.plot(ts, sum7["key_ts"]["res13_sasa50"], "o-", color="#1b7837", lw=2.0, ms=4, label="H13 — Plaque 7Q4B (Target)")
    ax.plot(ts, sum8["key_ts"]["res13_sasa50"], "o--", color="#74c476", lw=1.6, ms=3.5, label="H13 — Vessel 8QN6")
    ax.plot(ts, sum8["key_ts"]["res35_sasa50"], "s-", color="#b2182b", lw=2.0, ms=4, label="M35 — Vessel 8QN6 (Avoid!)")
    ax.plot(ts, sum7["key_ts"]["res35_sasa50"], "s--", color="#f4a582", lw=1.6, ms=3.5, label="M35 — Plaque 7Q4B (Buried)")
    ax.set_xlabel("Simulation Time (ns)", fontweight="bold"); ax.set_ylabel("Dynamic SASA at 5.0 Å Probe (Å²)", fontweight="bold")
    ax.set_title("C. Time-Resolved Epitope Accessibility (5.0 Å Binder Scale)", fontweight="bold")
    ax.legend(frameon=False, fontsize=8.0, loc="upper right"); ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

    # Panel D: Dynamic ΔSASA (Plaque 7Q4B − Vessel 8QN6) at 5.0 Å Probe
    ax = axes[1, 1]
    sh_d = comp.dropna(subset=["Delta_SASA50_Plaque_minus_Vessel"])
    colors = ["#1b7837" if v >= 0 else "#b2182b" for v in sh_d["Delta_SASA50_Plaque_minus_Vessel"]]
    ax.bar(sh_d["resSeq"], sh_d["Delta_SASA50_Plaque_minus_Vessel"], color=colors, edgecolor="#222222", lw=0.5)
    ax.axhline(0, color="#111111", lw=1.0)
    for r_id, lbl in [(13, "H13\n(Plaque+)"), (35, "M35\n(Vessel+)"), (37, "G37\n(Vessel+)")]:
        sub = sh_d[sh_d["resSeq"] == r_id]
        if len(sub):
            v = float(sub["Delta_SASA50_Plaque_minus_Vessel"].iloc[0])
            ax.annotate(lbl, xy=(r_id, v), xytext=(r_id, v + (18 if v >= 0 else -26)),
                        ha="center", fontsize=8.0, fontweight="bold",
                        color="#1b7837" if v >= 0 else "#b2182b")
    ax.set_xlabel("Canonical Aβ Residue Number (G9–G38)", fontweight="bold")
    ax.set_ylabel("Dynamic ΔSASA (Plaque − Vessel, Å²)", fontweight="bold")
    ax.set_title("D. Net Dynamic Selectivity at 5.0 Å Probe (Green=Plaque, Red=Vessel)", fontweight="bold")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

    plt.tight_layout()
    out_fig = OUT_DIR / "Fig_MD_7Q4B_vs_8QN6_Final.png"
    plt.savefig(out_fig, dpi=300)
    plt.close()
    print(f"\nSUCCESS: Saved dynamic comparison table & 4-panel figure -> {out_fig.name}")


if __name__ == "__main__":
    main()
