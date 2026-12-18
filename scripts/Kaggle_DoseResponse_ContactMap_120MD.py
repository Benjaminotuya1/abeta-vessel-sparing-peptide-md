"""
Kaggle Free T4 GPU — JCIM Lock-In Upgrade:
  1. Orthogonal 6-Peptide Isosteric Charge & GRAVY Dose-Response Series (120 trajectories, n=10/cell):
       - Isosteric Charge Sweep at IDENTICAL GRAVY (-2.14) via N->D / Q->E mutations:
           CHG_0_G2  (NQYAPQNTQ): Charge  0, GRAVY -2.14
           CHG_m1_G2 (DQYAPQNTQ): Charge -1, GRAVY -2.14
           CHG_m2_G2 (DQYAPQETQ): Charge -2, GRAVY -2.14
           CHG_m3_G2 (DQYAPQETD): Charge -3, GRAVY -2.14
       - Hydrophilicity Sweep at FIXED Charge (-2):
           CHG_m2_G1 (DLYAPQETG): Charge -2, GRAVY -0.99
           CHG_m2_G2 (DQYAPQETQ): Charge -2, GRAVY -2.14
           CHG_m2_G3 (DQNQPQETN): Charge -2, GRAVY -2.98
  2. Exact Per-Residue Fibril Contact Occupancy (< 4.5 A) across the final 240 ps of every replicate
     -> Directly resolves the "buried-site paradox" on Plaque 7Q4B vs Vessel 8QN6!

Expected Runtime on Kaggle T4 GPU: ~1.5 - 1.8 hours total (with per-cell checkpointing).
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

os.makedirs("doseresponse_results", exist_ok=True)
STD_AA = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}

PEPTIDES = {
    "CHG_0_G2":  ("NQYAPQNTQ",  0, -2.14),
    "CHG_m1_G2": ("DQYAPQNTQ", -1, -2.14),
    "CHG_m2_G2": ("DQYAPQETQ", -2, -2.14),
    "CHG_m3_G2": ("DQYAPQETD", -3, -2.14),
    "CHG_m2_G1": ("DLYAPQETG", -2, -0.99),
    "CHG_m2_G3": ("DQNQPQETN", -2, -2.98),
}
N_REPS = 10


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
        if len(res_list) < 20: continue
        ca_idx = [a.index for r in res_list for a in r.atoms() if a.name == "CA"]
        if not ca_idx: continue
        cent = pos_nm[ca_idx].mean(axis=0)
        if any(np.linalg.norm(cent - c) < 0.15 for c in seen_c): continue
        seen_c.append(cent); unique_chains.append((ch, cent))
    cents = np.array([c for _, c in unique_chains])
    _, _, vt = np.linalg.svd(cents - cents.mean(axis=0))
    order = np.argsort((cents - cents.mean(axis=0)) @ vt[0])
    mid = len(order) // 2
    keep_chains = [unique_chains[i][0] for i in order[max(0, mid-n_keep_chains//2):max(0, mid-n_keep_chains//2)+n_keep_chains]]
    new_top, new_pos = Topology(), []
    for ci, ch in enumerate(keep_chains):
        nc = new_top.addChain(chr(65 + ci))
        std_res = [r for r in ch.residues() if r.name in STD_AA]
        atom_map = {}
        for ri, r in enumerate(std_res):
            nr = new_top.addResidue(r.name, nc, id=str(ri + 1))
            for a in r.atoms():
                if a.element is not None and a.element.symbol == "H": continue
                na = new_top.addAtom(a.name, a.element, nr)
                atom_map[a] = na; new_pos.append(pos_nm[a.index])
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
    out = f"doseresponse_results/pep_{name}.pdb"
    io = PDBIO(); io.set_structure(geo); io.save(out)
    return PDBFile(out)


def run_cell(pdb_id, use_assembly, target_res_ids, canonical_offset, pep_name, pep_seq):
    t0 = time.time()
    ff_gb = ForceField("amber14-all.xml", "implicit/obc2.xml")
    fib_top, fib_pos = build_clean_fibril_slab(pdb_id, use_assembly=use_assembly, n_keep_chains=4)
    pep_pdb = build_peptide_pdb(pep_name, pep_seq)
    pep_pos0 = np.array([[p.x, p.y, p.z] for p in pep_pdb.positions.value_in_unit(nanometer)])

    fib_cent = fib_pos.mean(axis=0)
    pts = [fib_pos[a.index] for c_i, c in enumerate(fib_top.chains()) if c_i in (1, 2)
           for r in c.residues() if int(r.id) in target_res_ids for a in r.atoms()]
    ep_cent = np.mean(pts, axis=0)
    out_vec = ep_cent - fib_cent; out_vec /= np.linalg.norm(out_vec)

    rep_records = []
    contact_counts = {}  # canonical_res_label -> frames in contact (<4.5 A)
    total_frames = 0
    rng = np.random.default_rng(abs(hash(f"{pdb_id}_{pep_name}_DR")) % (2**32))

    for rep in range(1, N_REPS + 1):
        q = rng.normal(size=3); q /= np.linalg.norm(q)
        ang = rng.uniform(0, 2 * np.pi)
        K = np.array([[0, -q[2], q[1]], [q[2], 0, -q[0]], [-q[1], q[0], 0]])
        R = np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * (K @ K)
        p_placed = (pep_pos0 - pep_pos0.mean(axis=0)) @ R.T + ep_cent + 0.55 * out_vec
        d_min = float(np.min(np.linalg.norm(p_placed[:, None, :] - fib_pos[None, :, :], axis=2)))
        while d_min < 0.35:
            p_placed += 0.10 * out_vec
            d_min = float(np.min(np.linalg.norm(p_placed[:, None, :] - fib_pos[None, :, :], axis=2)))

        mod = Modeller(fib_top, fib_pos * nanometer)
        mod.add(pep_pdb.topology, p_placed * nanometer)
        mod.addHydrogens(ff_gb, variants=["HIE" if r.name == "HIS" else None for r in mod.topology.residues()])
        prot_top = mod.topology
        n_chains_fib = len(list(fib_top.chains()))
        fib_idx = [a.index for c_i, c in enumerate(prot_top.chains()) if c_i < n_chains_fib for a in c.atoms()]
        pep_idx = [a.index for c_i, c in enumerate(prot_top.chains()) if c_i >= n_chains_fib for a in c.atoms()]

        # Map heavy fibril atoms to canonical Aβ residue label (e.g., M35, E22, K28)
        fib_heavy_idx, fib_heavy_lbl = [], []
        for c_i, c in enumerate(prot_top.chains()):
            if c_i < n_chains_fib:
                for r in c.residues():
                    can_lbl = f"{r.name}{int(r.id) + canonical_offset}"
                    for a in r.atoms():
                        if a.element is not None and a.element.symbol != "H":
                            fib_heavy_idx.append(a.index)
                            fib_heavy_lbl.append(can_lbl)
        pep_heavy_idx = [a.index for c_i, c in enumerate(prot_top.chains()) if c_i >= n_chains_fib
                         for a in c.atoms() if a.element is not None and a.element.symbol != "H"]
        fib_heavy_idx = np.array(fib_heavy_idx, dtype=int)
        pep_heavy_idx = np.array(pep_heavy_idx, dtype=int)
        unique_lbls = sorted(set(fib_heavy_lbl))
        lbl_to_pos = {lb: np.where(np.array(fib_heavy_lbl) == lb)[0] for lb in unique_lbls}

        sys_md = ff_gb.createSystem(prot_top, nonbondedMethod=NoCutoff, constraints=HBonds, hydrogenMass=3.0*amu,
                                    soluteDielectric=1.0, solventDielectric=78.5, implicitSolventKappa=1.27/nanometer)
        pos_init = mod.positions.value_in_unit(nanometer)
        f_rest = CustomExternalForce("0.5*k_fib*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        f_rest.addGlobalParameter("k_fib", 400.0)
        f_rest.addPerParticleParameter("x0"); f_rest.addPerParticleParameter("y0"); f_rest.addPerParticleParameter("z0")
        for c_i, c in enumerate(prot_top.chains()):
            if c_i < n_chains_fib:
                for a in c.atoms():
                    if a.name == "CA":
                        p0 = pos_init[a.index]; f_rest.addParticle(a.index, [p0.x, p0.y, p0.z])
        sys_md.addForce(f_rest)

        f_dock = CustomExternalForce("0.5*k_dock*max(0, sqrt((x-ex)^2+(y-ey)^2+(z-ez)^2) - 0.65)^2")
        f_dock.addGlobalParameter("k_dock", 50.0)
        f_dock.addGlobalParameter("ex", float(ep_cent[0])); f_dock.addGlobalParameter("ey", float(ep_cent[1])); f_dock.addGlobalParameter("ez", float(ep_cent[2]))
        for a_i in pep_idx: f_dock.addParticle(a_i, [])
        sys_md.addForce(f_dock)

        sim = Simulation(prot_top, sys_md, LangevinMiddleIntegrator(310*kelvin, 2/picosecond, 0.003*picoseconds), Platform.getPlatformByName("CUDA"))
        sim.context.setPositions(mod.positions); sim.minimizeEnergy(maxIterations=1000); sim.context.setVelocitiesToTemperature(310*kelvin)
        sim.step(20000)  # 60 ps guided docking
        sim.context.setParameter("k_dock", 0.0)  # 300 ps FREE MD

        mod_fib = Modeller(prot_top, mod.positions); mod_fib.delete([c for ci, c in enumerate(mod_fib.topology.chains()) if ci >= n_chains_fib])
        mod_pep = Modeller(prot_top, mod.positions); mod_pep.delete([c for ci, c in enumerate(mod_pep.topology.chains()) if ci < n_chains_fib])
        def mk_gb(t):
            s = ff_gb.createSystem(t, nonbondedMethod=NoCutoff, constraints=None, soluteDielectric=1.0, solventDielectric=78.5, implicitSolventKappa=1.27/nanometer)
            return Context(s, VerletIntegrator(0.001), Platform.getPlatformByName("CUDA")), s
        c_com, s_com = mk_gb(prot_top); c_fib, s_fib = mk_gb(mod_fib.topology); c_pep, s_pep = mk_gb(mod_pep.topology)

        dgs = []
        n_f = len(fib_idx)
        for blk in range(30):
            sim.step(3333)
            if blk >= 6:
                xyz = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(nanometer)
                c_com.setPositions(xyz*nanometer); ec = c_com.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
                c_fib.setPositions(xyz[:n_f]*nanometer); ef = c_fib.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
                c_pep.setPositions(xyz[n_f:]*nanometer); ep = c_pep.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
                dgs.append(ec - ef - ep)
                # Per-residue heavy-atom contact map (< 0.45 nm = 4.5 A)
                fh_xyz = xyz[fib_heavy_idx]
                ph_xyz = xyz[pep_heavy_idx]
                dmat = np.linalg.norm(ph_xyz[:, None, :] - fh_xyz[None, :, :], axis=2)
                min_per_fib_atom = dmat.min(axis=0)
                total_frames += 1
                for lb, idxs in lbl_to_pos.items():
                    if float(min_per_fib_atom[idxs].min()) < 0.45:
                        contact_counts[lb] = contact_counts.get(lb, 0) + 1

        rep_records.append({"PDB": pdb_id, "Peptide": pep_name, "Sequence": pep_seq, "Replicate": rep, "dG_kcal": round(float(np.mean(dgs)), 3)})
        del c_com, c_fib, c_pep, s_com, s_fib, s_pep, sim, sys_md

    vals = [r["dG_kcal"] for r in rep_records]
    top_contacts = sorted([(lb, round(100.0 * cnt / total_frames, 1)) for lb, cnt in contact_counts.items()], key=lambda x: -x[1])[:6]
    top_str = ", ".join(f"{lb}:{pct}%" for lb, pct in top_contacts)
    print(f"  {pdb_id} | {pep_name:10s} ({pep_seq}) | dG={np.mean(vals):+6.2f}+/-{np.std(vals,ddof=1):.2f} | TopContacts: [{top_str}] | {(time.time()-t0)/60:.1f}m", flush=True)
    cmap_rows = [{"PDB": pdb_id, "Peptide": pep_name, "Residue": lb, "Contact_Occupancy_Pct": round(100.0 * cnt / total_frames, 1)}
                 for lb, cnt in contact_counts.items()]
    return rep_records, cmap_rows


def main():
    t_all = time.time()
    all_reps, all_cmaps = [], []
    for pep_name, (pep_seq, chg, grv) in PEPTIDES.items():
        r7, cm7 = run_cell("7Q4B", False, [27, 28, 29, 30], 8, pep_name, pep_seq)
        r8, cm8 = run_cell("8QN6", True,  [35, 36, 37, 38], 0, pep_name, pep_seq)
        all_reps.extend(r7 + r8); all_cmaps.extend(cm7 + cm8)
        pd.DataFrame(all_reps).to_csv("doseresponse_results/all_120_replicates.csv", index=False)
        pd.DataFrame(all_cmaps).to_csv("doseresponse_results/per_residue_contact_maps.csv", index=False)

    df = pd.DataFrame(all_reps)
    stats = []
    for pep_name, (pep_seq, chg, grv) in PEPTIDES.items():
        v7 = df[(df["Peptide"]==pep_name)&(df["PDB"]=="7Q4B")]["dG_kcal"].values
        v8 = df[(df["Peptide"]==pep_name)&(df["PDB"]=="8QN6")]["dG_kcal"].values
        diff = float(v7.mean() - v8.mean())
        _, pw = ttest_ind(v7, v8, equal_var=False)
        _, pu = mannwhitneyu(v7, v8, alternative="two-sided")
        se = np.sqrt(v7.var(ddof=1)/len(v7) + v8.var(ddof=1)/len(v8))
        dfw = ((v7.var(ddof=1)/len(v7)+v8.var(ddof=1)/len(v8))**2)/(((v7.var(ddof=1)/len(v7))**2)/(len(v7)-1)+((v8.var(ddof=1)/len(v8))**2)/(len(v8)-1))
        tc = float(tdist.ppf(0.975, dfw))
        stats.append({"Peptide": pep_name, "Sequence": pep_seq, "Charge": chg, "GRAVY": grv,
                      "Plaque_7Q4B": round(float(v7.mean()),2), "Plaque_SD": round(float(v7.std(ddof=1)),2),
                      "Vessel_8QN6": round(float(v8.mean()),2), "Vessel_SD": round(float(v8.std(ddof=1)),2),
                      "ddG_P_minus_V": round(diff,2), "CI95_lo": round(diff-tc*se,2), "CI95_hi": round(diff+tc*se,2),
                      "Welch_p": round(float(pw),4), "MWU_p": round(float(pu),4)})
    sdf = pd.DataFrame(stats)
    sdf.to_csv("doseresponse_results/dose_response_stats_120rep.csv", index=False)
    print(f"\n================ DOSE-RESPONSE TABLE (n=10/cell, {(time.time()-t_all)/60:.1f} min) ================")
    print(sdf.to_string(index=False))


if __name__ == "__main__":
    main()
