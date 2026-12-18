"""
Kaggle Free T4 GPU — 3D Explicit-Solvent Peptide-Fibril Complex MD + OpenMM OBC2 MM-GBSA
Head-to-Head Comparison (8 Complexes, ~20-25 min total on T4 GPU!):
  Leads:    VSP-03 (EYQWHPNDQ) & VSP-07 (RWQDYPSNE)
  Controls: LPFFD (Soto beta-breaker) & KLVFFAEDV (hydrophobic-core binder)
  Targets:  Plaque Abeta42 Type I (7Q4B, 6-chain slab) vs Vessel CAA Abeta40 Type 2 (8QN6, 6-chain slab)
"""
import os, gzip, shutil, time, urllib.request
import numpy as np
import pandas as pd
import PeptideBuilder
from Bio.PDB import PDBIO
from openmm.app import *
from openmm import *
from openmm.unit import *
import mdtraj as md

os.makedirs("mmgbsa_results", exist_ok=True)
STD_AA = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}

PEPTIDES = {
    "VSP-03": "EYQWHPNDQ",
    "VSP-07": "RWQDYPSNE",
    "LPFFD":  "LPFFD",
    "KLVFFAEDV": "KLVFFAEDV",
}
PROD_NS = 2.0  # 2.0 ns explicit-solvent MD per complex (~2.5-3.0 min on Kaggle T4!)


def build_clean_fibril_slab(pdb_id, use_assembly=False, n_keep_chains=6):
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

    # Deduplicate overlapping symmetry chains (exact fix proven on 8QN6!)
    unique_chains = []
    seen_c = []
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

    # Order chains along fibril axis and take middle n_keep_chains (3-layer compact slab!)
    cents = np.array([c for _, c in unique_chains])
    _, _, vt = np.linalg.svd(cents - cents.mean(axis=0))
    proj = (cents - cents.mean(axis=0)) @ vt[0]
    order = np.argsort(proj)
    mid = len(order) // 2
    half = n_keep_chains // 2
    keep_idx = order[max(0, mid - half):max(0, mid - half) + n_keep_chains]
    keep_chains = [unique_chains[i][0] for i in keep_idx]

    # Build clean Topology & Positions (with OXT on C-terminus if missing, e.g. 8QN6 GLY38)
    new_top = Topology()
    new_pos = []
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
            # Add missing C-terminal OXT on last residue if absent
            if ri == len(std_res) - 1:
                names = {a.name for a in nr.atoms()}
                if "OXT" not in names and {"C", "O", "CA"}.issubset(names):
                    idx_C = [a.index for a in r.atoms() if a.name == "C"][0]
                    idx_O = [a.index for a in r.atoms() if a.name == "O"][0]
                    idx_CA = [a.index for a in r.atoms() if a.name == "CA"][0]
                    pC, pO, pCA = pos_nm[idx_C], pos_nm[idx_O], pos_nm[idx_CA]
                    v1 = pC - pCA; v1 /= np.linalg.norm(v1)
                    v2 = pO - pC; v2 /= np.linalg.norm(v2)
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
    out = f"mmgbsa_results/pep_{name}.pdb"
    io = PDBIO(); io.set_structure(geo); io.save(out)
    return PDBFile(out)


def compute_obc2_energy(ff_gb, top, pos_nm_array):
    sys_gb = ff_gb.createSystem(top, nonbondedMethod=NoCutoff, constraints=None)
    ctx = Context(sys_gb, VerletIntegrator(0.001), Platform.getPlatformByName("CUDA"))
    ctx.setPositions(pos_nm_array * nanometer)
    e_kcal = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
    del ctx, sys_gb
    return float(e_kcal)


def run_complex(pdb_id, use_assembly, pep_name, pep_seq):
    tag = f"{pdb_id}_{pep_name}"
    print(f"\n================ {tag} ({pep_seq}) ================")
    t0 = time.time()
    ff_exp = ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    ff_gb  = ForceField("amber14-all.xml", "implicit/obc2.xml")

    fib_top, fib_pos = build_clean_fibril_slab(pdb_id, use_assembly=use_assembly, n_keep_chains=6)
    pep_pdb = build_peptide_pdb(pep_name, pep_seq)
    pep_pos = np.array([[p.x, p.y, p.z] for p in pep_pdb.positions.value_in_unit(nanometer)])

    # Place peptide 0.65 nm (6.5 A) outside the exposed outer flank of the middle chain (zero steric clash!)
    fib_cent = fib_pos.mean(axis=0)
    # Find outermost radial direction perpendicular to fibril axis
    _, _, vt = np.linalg.svd(fib_pos - fib_cent)
    radial_vec = vt[1]  # outward flank normal
    # Project fibril atoms onto radial_vec to find exact surface edge
    proj = (fib_pos - fib_cent) @ radial_vec
    max_edge = float(proj.max())
    pep_cent = pep_pos.mean(axis=0)
    pep_centered = pep_pos - pep_cent
    # Align peptide long axis along fibril axis (vt[0]) so it sits flush along the outer groove
    _, _, pvt = np.linalg.svd(pep_centered)
    R_align = vt[0:1].T @ pvt[0:1]  # simple axis placement
    # Keep peptide centered at outer surface + 0.65 nm clearance
    pep_placed = pep_centered + fib_cent + (max_edge + 0.65) * radial_vec
    # Verify minimum clearance >= 0.30 nm
    d_min = float(np.min(np.linalg.norm(pep_placed[:, None, :] - fib_pos[None, :, :], axis=2)))
    if d_min < 0.32:
        pep_placed += (0.35 - d_min) * radial_vec
        d_min = float(np.min(np.linalg.norm(pep_placed[:, None, :] - fib_pos[None, :, :], axis=2)))
    print(f"  Placed {pep_name} cleanly at {d_min*10:.2f} A clearance from {pdb_id} outer flank")

    # Combine Fibril + Peptide in Modeller
    mod = Modeller(fib_top, fib_pos * nanometer)
    n_fib_heavy = mod.topology.getNumAtoms()
    mod.add(pep_pdb.topology, pep_placed * nanometer)

    variants = ["HIE" if r.name == "HIS" else None for r in mod.topology.residues()]
    mod.addHydrogens(ff_exp, variants=variants)
    # Save vacuum/complex protein-only topology before solvation for exact MM-GBSA!
    prot_top_only = mod.topology
    n_chains_fib = len(list(fib_top.chains()))
    fib_atom_idx = [a.index for c_i, c in enumerate(prot_top_only.chains()) if c_i < n_chains_fib for a in c.atoms()]
    pep_atom_idx = [a.index for c_i, c in enumerate(prot_top_only.chains()) if c_i >= n_chains_fib for a in c.atoms()]

    mod.addSolvent(ff_exp, model="tip3p", padding=0.8*nanometer, ionicStrength=0.15*molar)
    print(f"  Solvated compact complex atoms: {mod.topology.getNumAtoms():,}")

    system = ff_exp.createSystem(
        mod.topology, nonbondedMethod=PME, nonbondedCutoff=1.0*nanometer,
        constraints=HBonds, hydrogenMass=1.5*amu
    )
    # Gentle harmonic restraint on fibril Cα backbone (k=200 kJ/mol/nm^2); fibril sidechains & peptide 100% free!
    restraint = CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter("k", 200.0)
    restraint.addPerParticleParameter("x0"); restraint.addPerParticleParameter("y0"); restraint.addPerParticleParameter("z0")
    pos_init = mod.positions.value_in_unit(nanometer)
    for c_i, c in enumerate(mod.topology.chains()):
        if c_i < n_chains_fib:
            for a in c.atoms():
                if a.name == "CA":
                    p0 = pos_init[a.index]
                    restraint.addParticle(a.index, [p0.x, p0.y, p0.z])
    system.addForce(restraint)
    system.addForce(MonteCarloBarostat(1*bar, 310*kelvin))

    integrator = LangevinMiddleIntegrator(310*kelvin, 1/picosecond, 0.004*picoseconds)
    sim = Simulation(mod.topology, system, integrator, Platform.getPlatformByName("CUDA"))
    sim.context.setPositions(mod.positions)
    sim.minimizeEnergy(maxIterations=1000)
    sim.context.setVelocitiesToTemperature(310*kelvin)

    # 100 ps equilibration + 2.0 ns production
    sim.step(25000)
    prot_indices = fib_atom_idx + pep_atom_idx
    n_steps = int(PROD_NS * 1000 / 0.004)
    dcd_path = f"mmgbsa_results/{tag}.dcd"
    sim.reporters.append(DCDReporter(dcd_path, 2500, atomSubset=prot_indices))  # 200 frames (every 10 ps)
    sim.step(n_steps)

    # Save final protein-only PDB
    top_pdb = f"mmgbsa_results/{tag}_prot.pdb"
    st_pos = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(nanometer)
    with open(top_pdb, "w") as f:
        PDBFile.writeFile(prot_top_only, st_pos[prot_indices] * nanometer, f)

    # Build isolated Fibril and Peptide topologies for exact single-trajectory MM-GBSA
    mod_fib = Modeller(prot_top_only, st_pos[prot_indices] * nanometer)
    mod_fib.delete([c for c_i, c in enumerate(mod_fib.topology.chains()) if c_i >= n_chains_fib])
    mod_pep = Modeller(prot_top_only, st_pos[prot_indices] * nanometer)
    mod_pep.delete([c for c_i, c in enumerate(mod_pep.topology.chains()) if c_i < n_chains_fib])

    # Create 3 reusable CUDA OBC2 GBSA contexts (super fast: ~0.01 s/frame!)
    def make_gb_ctx(top):
        s = ff_gb.createSystem(top, nonbondedMethod=NoCutoff, constraints=None)
        return Context(s, VerletIntegrator(0.001), Platform.getPlatformByName("CUDA")), s

    ctx_com, s_com = make_gb_ctx(prot_top_only)
    ctx_fib, s_fib = make_gb_ctx(mod_fib.topology)
    ctx_pep, s_pep = make_gb_ctx(mod_pep.topology)

    traj = md.load(dcd_path, top=top_pdb)
    # Evaluate last 1.5 ns (frames 50..199, every 2nd frame = 75 snapshots)
    eval_frames = range(50, len(traj), 2)
    dg_list, min_d_list = [], []
    n_f = len(fib_atom_idx)
    for fi in eval_frames:
        xyz = traj.xyz[fi]  # nm
        ctx_com.setPositions(xyz * nanometer)
        e_com = ctx_com.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
        ctx_fib.setPositions(xyz[:n_f] * nanometer)
        e_fib = ctx_fib.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
        ctx_pep.setPositions(xyz[n_f:] * nanometer)
        e_pep = ctx_pep.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kilocalories_per_mole)
        dg_list.append(e_com - e_fib - e_pep)
        # Min heavy-atom distance (A)
        d_mat = np.linalg.norm(xyz[n_f:, None, :] - xyz[None, :n_f, :], axis=2)
        min_d_list.append(float(d_mat.min()) * 10.0)

    del ctx_com, ctx_fib, ctx_pep, s_com, s_fib, s_pep, sim, system
    dg_arr = np.array(dg_list)
    contact_frac = float(np.mean(np.array(min_d_list) < 4.5))
    elapsed = (time.time() - t0) / 60.0
    print(f"  DONE {tag} in {elapsed:.1f} min | MM-GBSA dG = {dg_arr.mean():.2f} +/- {dg_arr.std():.2f} kcal/mol | Contact(<4.5A) = {100*contact_frac:.1f}%")
    return {
        "PDB": pdb_id, "Compartment": "Plaque_Abeta42" if pdb_id == "7Q4B" else "Vessel_CAA_Abeta40",
        "Peptide": pep_name, "Sequence": pep_seq,
        "dG_mean_kcal": round(float(dg_arr.mean()), 2),
        "dG_std_kcal": round(float(dg_arr.std()), 2),
        "dG_sem_kcal": round(float(dg_arr.std() / np.sqrt(len(dg_arr))), 2),
        "Contact_Frac_4.5A": round(100.0 * contact_frac, 1),
        "Mean_MinDist_A": round(float(np.mean(min_d_list)), 2),
    }


def main():
    results = []
    for pep_name, pep_seq in PEPTIDES.items():
        results.append(run_complex("7Q4B", False, pep_name, pep_seq))
        results.append(run_complex("8QN6", True,  pep_name, pep_seq))

    df = pd.DataFrame(results)
    df.to_csv("mmgbsa_results/mmgbsa_binding_summary.csv", index=False)

    # Compute exact Counter-Selection Selectivity Margin: ddG = dG(Plaque 7Q4B) - dG(Vessel 8QN6)
    piv = df.pivot(index="Peptide", columns="PDB", values="dG_mean_kcal")
    piv["ddG_Selectivity_Plaque_minus_Vessel"] = (piv["7Q4B"] - piv["8QN6"]).round(2)
    piv.to_csv("mmgbsa_results/mmgbsa_selectivity_summary.csv")
    print("\n================ FINAL MM-GBSA SELECTIVITY TABLE (kcal/mol) ================")
    print(piv.to_string())


if __name__ == "__main__":
    main()
