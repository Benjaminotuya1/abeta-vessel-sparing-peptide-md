"""
Kaggle Free T4 GPU — Path B Q1 JCIM Upgrade:
  Full 2x2 Cross-Docking Matrix x n = 10 Independent Replicates x Scrambled-Composition Control
  (4 peptides x 4 fibril-site cells x 10 replicates = 160 independent bound-complex MD/MM-GBSA trajectories!)

Peptides:
  - VSP-04     (CEYQWHPNDQC) — Top anionic lead (net charge -1.9)
  - VSP-04-SCR (QCPNDYECHWQ) — Exact composition-matched scrambled control (identical charge/GRAVY/MW!)
  - VSP-03     (EYQWHPNDQ)   — Anionic linear lead (net charge -1.9)
  - LPFFD      (LPFFD)       — Classic Soto literature benchmark

2x2 Cross-Docking Sites (eliminates site-choice confound!):
  1. Plaque 7Q4B  @ Site_H13_E22  (canonical H13-K16, E22-D23 -> 1-based [5,6,7,8,14,15])
  2. Vessel 8QN6  @ Site_H13_E22  (canonical H13-K16, E22-D23 -> 1-based [13,14,15,16,22,23])
  3. Plaque 7Q4B  @ Site_M35_G38  (canonical M35-G38          -> 1-based [27,28,29,30])
  4. Vessel 8QN6  @ Site_M35_G38  (canonical M35-G38          -> 1-based [35,36,37,38])

Runtime optimization (~1.5 - 2.2 hours total on Kaggle T4 GPU, with per-cell checkpointing):
  - 4-chain (2-layer) Cα-restrained fibril slabs (2.25x faster O(N^2) OBC2!)
  - 3 fs HMR (hydrogenMass = 3.0 amu, 1.5x faster!)
  - 60 ps guided docking + 300 ps completely free MD (last 240 ps = 24 snapshots/rep)
"""
import os, gzip, shutil, time, urllib.request
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, mannwhitneyu, t as tdist
import PeptideBuilder
from Bio.PDB import PDBIO
from openmm.app import *
from openmm import *
from openmm.unit import *

os.makedirs("crossdock_results", exist_ok=True)
STD_AA = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}

PEPTIDES = {
    "VSP-04":     "CEYQWHPNDQC",
    "VSP-04-SCR": "QCPNDYECHWQ",
    "VSP-03":     "EYQWHPNDQ",
    "LPFFD":      "LPFFD",
}
N_REPS = 10

CELLS = [
    ("7Q4B", False, [5, 6, 7, 8, 14, 15],       "Site_H13_E22"),
    ("8QN6", True,  [13, 14, 15, 16, 22, 23],   "Site_H13_E22"),
    ("7Q4B", False, [27, 28, 29, 30],           "Site_M35_G38"),
    ("8QN6", True,  [35, 36, 37, 38],           "Site_M35_G38"),
]


def build_clean_fibril_slab(pdb_id, use_assembly=False, n_keep_chains=4):
    cif_path = f"{pdb_id}_raw.cif"
    if not os.path.exists(cif_path):
        if use_assembly:
            gz = f"{pdb_id}-assembly1.cif.gz"
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{gz}", gz)
            with gzip.open(gz, "rb") as fin, open(cif_path, "wb") as fout:
                shutil.copyfileobj(fin, fout)
        else:
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.cif", cif_path)

    pdbx = PDBxFile(cif_path)
    pos_nm = np.array([[p.x, p.y, p.z] for p in pdbx.positions.value_in_unit(nanometer)])
    unique_chains, seen_c = [], []
    for ch in pdbx.topology.chains():
        res_list = [r for r in ch.residues() if r.name in STD_AA]
        if len(res_list) < 20:
            continue
        ca_idx = [a.index for r in res_list for a in r.atoms() if a.name == "CA"]
        if not ca_idx:
            continue
        cent = pos_nm[ca_idx].mean(axis=0)
        if any(np.linalg.norm(cent - c) < 0.15 for c in seen_c):
            continue
        seen_c.append(cent)
        unique_chains.append((ch, cent))

    cents = np.array([c for _, c in unique_chains])
    _, _, vt = np.linalg.svd(cents - cents.mean(axis=0))
    order = np.argsort((cents - cents.mean(axis=0)) @ vt[0])
    mid = len(order) // 2
    keep_chains = [unique_chains[i][0] for i in order[max(0, mid - n_keep_chains // 2):max(0, mid - n_keep_chains // 2) + n_keep_chains]]

    new_top, new_pos = Topology(), []
    for ci, ch in enumerate(keep_chains):
        nc = new_top.addChain(chr(65 + ci))
        std_res = [r for r in ch.residues() if r.name in STD_AA]
        atom_map = {}
        for ri, r in enumerate(std_res):
            nr = new_top.addResidue(r.name, nc, id=str(ri + 1))
            for a in r.atoms():
                if a.element is not None and a.element.symbol == "H":
                    continue
                na = new_top.addAtom(a.name, a.element, nr)
                atom_map[a] = na
                new_pos.append(pos_nm[a.index])
            if ri == len(std_res) - 1:
                names = {a.name for a in nr.atoms()}
                if "OXT" not in names and {"C", "O", "CA"}.issubset(names):
                    pC = pos_nm[[a.index for a in r.atoms() if a.name == "C"][0]]
                    pO = pos_nm[[a.index for a in r.atoms() if a.name == "O"][0]]
                    pCA = pos_nm[[a.index for a in r.atoms() if a.name == "CA"][0]]
                    v1 = (pC - pCA); v1 /= np.linalg.norm(v1)
                    v2 = (pO - pC); v2 /= np.linalg.norm(v2)
                    v_oxt = 2 * np.dot(v1, v2) * v1 - v2
                    v_oxt = -v_oxt if np.dot(v_oxt, v2) > 0.5 else v_oxt
                    v_oxt /= np.linalg.norm(v_oxt)
                    na_oxt = new_top.addAtom("OXT", element.oxygen, nr)
                    new_pos.append(pC + 0.125 * v_oxt)
                    new_top.addBond(atom_map[[a for a in r.atoms() if a.name == "C"][0]], na_oxt)
        for b in pdbx.topology.bonds():
            if b[0] in atom_map and b[1] in atom_map:
                new_top.addBond(atom_map[b[0]], atom_map[b[1]])
    return new_top, np.array(new_pos)


def build_peptide_pdb(name, seq):
    geo = PeptideBuilder.initialize_res(seq[0])
    for aa in seq[1:]:
        PeptideBuilder.add_residue(geo, aa, phi=-135.0, psi_im1=135.0)
    PeptideBuilder.add_terminal_OXT(geo)
    out = f"crossdock_results/pep_{name}.pdb"
    io = PDBIO(); io.set_structure(geo); io.save(out)
    return PDBFile(out)


def get_epitope_anchor(fib_top, fib_pos, target_res_ids):
    fib_cent = fib_pos.mean(axis=0)
    pts = []
    for c_i, c in enumerate(fib_top.chains()):
        if c_i in (1, 2):  # interior middle chains of 4-chain slab
            for r in c.residues():
                if int(r.id) in target_res_ids:
                    for a in r.atoms():
                        pts.append(fib_pos[a.index])
    ep_cent = np.mean(pts, axis=0)
    out_vec = ep_cent - fib_cent
    out_vec /= np.linalg.norm(out_vec)
    return ep_cent, out_vec


def run_cell(pdb_id, use_assembly, target_res_ids, site_name, pep_name, pep_seq):
    t0 = time.time()
    ff_gb = ForceField("amber14-all.xml", "implicit/obc2.xml")
    fib_top, fib_pos = build_clean_fibril_slab(pdb_id, use_assembly=use_assembly, n_keep_chains=4)
    pep_pdb = build_peptide_pdb(pep_name, pep_seq)
    pep_pos0 = np.array([[p.x, p.y, p.z] for p in pep_pdb.positions.value_in_unit(nanometer)])
    ep_cent, out_vec = get_epitope_anchor(fib_top, fib_pos, target_res_ids)

    rep_records = []
    rng = np.random.default_rng(abs(hash(f"{pdb_id}_{site_name}_{pep_name}")) % (2**32))

    for rep in range(1, N_REPS + 1):
        q = rng.normal(size=3); q /= np.linalg.norm(q)
        ang = rng.uniform(0, 2 * np.pi)
        K = np.array([[0, -q[2], q[1]], [q[2], 0, -q[0]], [-q[1], q[0], 0]])
        R = np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * (K @ K)
        p_rot = (pep_pos0 - pep_pos0.mean(axis=0)) @ R.T
        p_placed = p_rot + ep_cent + 0.55 * out_vec
        d_min = float(np.min(np.linalg.norm(p_placed[:, None, :] - fib_pos[None, :, :], axis=2)))
        while d_min < 0.35:
            p_placed += 0.10 * out_vec
            d_min = float(np.min(np.linalg.norm(p_placed[:, None, :] - fib_pos[None, :, :], axis=2)))

        mod = Modeller(fib_top, fib_pos * nanometer)
        mod.add(pep_pdb.topology, p_placed * nanometer)
        variants = ["HIE" if r.name == "HIS" else None for r in mod.topology.residues()]
        mod.addHydrogens(ff_gb, variants=variants)
        prot_top = mod.topology
        n_chains_fib = len(list(fib_top.chains()))
        fib_idx = [a.index for c_i, c in enumerate(prot_top.chains()) if c_i < n_chains_fib for a in c.atoms()]
        pep_idx = [a.index for c_i, c in enumerate(prot_top.chains()) if c_i >= n_chains_fib for a in c.atoms()]

        sys_md = ff_gb.createSystem(
            prot_top, nonbondedMethod=NoCutoff, constraints=HBonds, hydrogenMass=3.0 * amu,
            soluteDielectric=1.0, solventDielectric=78.5, implicitSolventKappa=1.27 / nanometer
        )
        pos_init = mod.positions.value_in_unit(nanometer)
        f_rest = CustomExternalForce("0.5*k_fib*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        f_rest.addGlobalParameter("k_fib", 400.0)
        f_rest.addPerParticleParameter("x0"); f_rest.addPerParticleParameter("y0"); f_rest.addPerParticleParameter("z0")
        for c_i, c in enumerate(prot_top.chains()):
            if c_i < n_chains_fib:
                for a in c.atoms():
                    if a.name == "CA":
                        p0 = pos_init[a.index]
                        f_rest.addParticle(a.index, [p0.x, p0.y, p0.z])
        sys_md.addForce(f_rest)

        f_dock = CustomExternalForce("0.5*k_dock*max(0, sqrt((x-ex)^2+(y-ey)^2+(z-ez)^2) - 0.65)^2")
        f_dock.addGlobalParameter("k_dock", 50.0)
        f_dock.addGlobalParameter("ex", float(ep_cent[0]))
        f_dock.addGlobalParameter("ey", float(ep_cent[1]))
        f_dock.addGlobalParameter("ez", float(ep_cent[2]))
        for a_i in pep_idx:
            f_dock.addParticle(a_i, [])
        sys_md.addForce(f_dock)

        sim = Simulation(prot_top, sys_md, LangevinMiddleIntegrator(310 * kelvin, 2 / picosecond, 0.003 * picoseconds),
                         Platform.getPlatformByName("CUDA"))
        sim.context.setPositions(mod.positions)
        sim.minimizeEnergy(maxIterations=1000)
        sim.context.setVelocitiesToTemperature(310 * kelvin)

        # Stage 1: 60 ps guided docking
        sim.step(20000)
        # Stage 2: 300 ps completely FREE bound-complex MD
        sim.context.setParameter("k_dock", 0.0)

        mod_fib = Modeller(prot_top, mod.positions); mod_fib.delete([c for ci, c in enumerate(mod_fib.topology.chains()) if ci >= n_chains_fib])
        mod_pep = Modeller(prot_top, mod.positions); mod_pep.delete([c for ci, c in enumerate(mod_pep.topology.chains()) if ci < n_chains_fib])
        def mk_gb(t):
            s = ff_gb.createSystem(t, nonbondedMethod=NoCutoff, constraints=None,
                                   soluteDielectric=1.0, solventDielectric=78.5, implicitSolventKappa=1.27 / nanometer)
            return Context(s, VerletIntegrator(0.001), Platform.getPlatformByName("CUDA")), s
        c_com, s_com = mk_gb(prot_top)
        c_fib, s_fib = mk_gb(mod_fib.topology)
        c_pep, s_pep = mk_gb(mod_pep.topology)

        dgs, contacts = [], []
        n_f = len(fib_idx)
        for blk in range(30):  # 30 x 10 ps = 300 ps; sample last 240 ps (24 frames)
            sim.step(3333)
            if blk >= 6:
                xyz = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(nanometer)
                c_com.setPositions(xyz * nanometer); ec = c_com.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
                c_fib.setPositions(xyz[:n_f] * nanometer); ef = c_fib.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
                c_pep.setPositions(xyz[n_f:] * nanometer); ep = c_pep.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
                dgs.append(ec - ef - ep)
                dmin_A = float(np.linalg.norm(xyz[n_f:, None, :] - xyz[None, :n_f, :], axis=2).min()) * 10.0
                contacts.append(1.0 if dmin_A < 4.5 else 0.0)

        rep_records.append({
            "PDB": pdb_id, "Site": site_name, "Peptide": pep_name, "Sequence": pep_seq,
            "Replicate": rep, "dG_kcal": round(float(np.mean(dgs)), 3),
            "Contact_Pct": round(100.0 * float(np.mean(contacts)), 1),
        })
        del c_com, c_fib, c_pep, s_com, s_fib, s_pep, sim, sys_md

    vals = [r["dG_kcal"] for r in rep_records]
    print(f"  {pdb_id} | {site_name:12s} | {pep_name:10s} | n={N_REPS} | dG = {np.mean(vals):+6.2f} +/- {np.std(vals, ddof=1):.2f} kcal/mol | {(time.time()-t0)/60:.1f} min", flush=True)
    return rep_records


def main():
    t_all = time.time()
    all_reps = []
    ckpt = "crossdock_results/all_160_replicates.csv"
    for pep_name, pep_seq in PEPTIDES.items():
        for pdb_id, use_asm, res_ids, site_name in CELLS:
            recs = run_cell(pdb_id, use_asm, res_ids, site_name, pep_name, pep_seq)
            all_reps.extend(recs)
            pd.DataFrame(all_reps).to_csv(ckpt, index=False)  # checkpoint after every cell!

    df = pd.DataFrame(all_reps)
    # Compute exact Welch t-tests, 95% CIs, and Mann-Whitney p-values for every Site-Matched & Cross-Docked comparison!
    stat_rows = []
    for pep_name in PEPTIDES:
        for site_name in ["Site_H13_E22", "Site_M35_G38"]:
            v7 = df[(df["Peptide"] == pep_name) & (df["Site"] == site_name) & (df["PDB"] == "7Q4B")]["dG_kcal"].values
            v8 = df[(df["Peptide"] == pep_name) & (df["Site"] == site_name) & (df["PDB"] == "8QN6")]["dG_kcal"].values
            diff = float(v7.mean() - v8.mean())
            _, p_w = ttest_ind(v7, v8, equal_var=False)
            _, p_u = mannwhitneyu(v7, v8, alternative="two-sided")
            se = np.sqrt(v7.var(ddof=1)/len(v7) + v8.var(ddof=1)/len(v8))
            df_w = ((v7.var(ddof=1)/len(v7) + v8.var(ddof=1)/len(v8))**2) / (((v7.var(ddof=1)/len(v7))**2)/(len(v7)-1) + ((v8.var(ddof=1)/len(v8))**2)/(len(v8)-1))
            tc = float(tdist.ppf(0.975, df_w))
            stat_rows.append({
                "Peptide": pep_name, "Site_Held_Constant": site_name,
                "Plaque_7Q4B_mean": round(float(v7.mean()), 2), "Plaque_7Q4B_sd": round(float(v7.std(ddof=1)), 2),
                "Vessel_8QN6_mean": round(float(v8.mean()), 2), "Vessel_8QN6_sd": round(float(v8.std(ddof=1)), 2),
                "ddG_Plaque_minus_Vessel": round(diff, 2),
                "CI95_lo": round(diff - tc * se, 2), "CI95_hi": round(diff + tc * se, 2),
                "Welch_p": round(float(p_w), 4), "MWU_p": round(float(p_u), 4),
            })
    sdf = pd.DataFrame(stat_rows)
    sdf.to_csv("crossdock_results/crossdock_2x2_stats_10rep.csv", index=False)
    print(f"\n================ FINAL 2x2 CROSS-DOCKING TABLE (n=10/cell, {(time.time()-t_all)/60:.1f} min) ================")
    print(sdf.to_string(index=False))


if __name__ == "__main__":
    main()
