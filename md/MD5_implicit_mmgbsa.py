#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
MD5_implicit_mmgbsa.py -- tier-A dynamics: implicit-solvent MD + MM-GBSA.

This is the cheap, high-throughput half of the MD stage.  Every prepared
complex gets:

  1. restrained minimisation, then free minimisation,
  2. a short restrained heat-up,
  3. an unrestrained production run in GB-OBC2 implicit solvent,
  4. single-trajectory MM-GBSA on the saved frames,
  5. ligand heavy-atom RMSD to the docked pose on every frame.

Why implicit first
------------------
The question tier A answers is not "what is the absolute affinity" -- no
end-point method answers that.  It is *"does this pose survive 300 K at all,
and is its interaction energy in the same league as the native hormone?"*
Running that in GB costs minutes per complex instead of hours, so the whole
matrix can be done and only the survivors need explicit water (MD6).

Caveats, stated up front because they belong in the paper too
------------------------------------------------------------
  * No configurational entropy term.  Reported numbers are interaction
    energies, not free energies, and are only comparable *within* this set.
  * Gasteiger ligand charges (AM1-BCC needs AmberTools, which has no Windows
    build).  Absolute electrostatics are therefore soft; relative comparisons
    across a congeneric set are much less affected.
  * Single trajectory, so receptor reorganisation energy cancels by
    construction -- intentional, since it is the dominant source of noise in
    three-trajectory MM-GBSA.
  * GB is not water.  Buried bridging waters -- which matter for ABA
    recognition -- are absent here and are the reason MD6 exists.

Usage
-----
  python md/MD5_implicit_mmgbsa.py --ns 2 --receptors PYR1_3K3K2_DOCK
  python md/MD5_implicit_mmgbsa.py --ns 5 --frames 200
  python md/MD5_implicit_mmgbsa.py --benchmark
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import md_common as mdc  # noqa: E402

ROOT = HERE.parent
MD_DIR = ROOT / "Molecular_Dynamics"
SYS_DIR = MD_DIR / "systems"
OUT_DIR = MD_DIR / "tierA_implicit"
CACHE = MD_DIR / "caches" / "MD5_implicit_cache.json"

LIG_RESNAME = "LIG"


# ----------------------------------------------------------------------------


def load_openff_ligand(sdf_path: Path):
    from openff.toolkit import Molecule

    off = Molecule.from_file(str(sdf_path), file_format="sdf", allow_undefined_stereo=True)
    if isinstance(off, list):
        off = off[0]
    off.assign_partial_charges(partial_charge_method="gasteiger")
    return off


def build_systems(complex_pdb: Path, off_lig, hydrogen_mass=3.0):
    """
    Build the three OpenMM systems needed for single-trajectory MM-GBSA:
    complex, receptor-alone, ligand-alone -- all from the identical
    force field so that the energies subtract cleanly.
    """
    from openmm import app, unit
    import openmm

    pdb = app.PDBFile(str(complex_pdb))
    ff = mdc.make_forcefield([off_lig], implicit=True)

    lig_idx = mdc.ligand_indices(pdb.topology, LIG_RESNAME)
    prot_idx = mdc.protein_indices(pdb.topology, LIG_RESNAME)
    if not lig_idx:
        raise RuntimeError(f"no residue named {LIG_RESNAME} in {complex_pdb}")

    def make(topology, positions):
        system = ff.createSystem(
            topology,
            nonbondedMethod=app.NoCutoff,
            constraints=app.HBonds,
            rigidWater=False,
            hydrogenMass=hydrogen_mass * unit.amu,
            removeCMMotion=True,
        )
        mdc.add_gbsa_obc(system, topology)
        return system

    complex_system = make(pdb.topology, pdb.positions)

    # receptor-alone and ligand-alone topologies
    model_rec = app.Modeller(pdb.topology, pdb.positions)
    model_rec.delete([r for r in model_rec.topology.residues() if r.name == LIG_RESNAME])
    rec_system = make(model_rec.topology, model_rec.positions)

    model_lig = app.Modeller(pdb.topology, pdb.positions)
    model_lig.delete([r for r in model_lig.topology.residues() if r.name != LIG_RESNAME])
    lig_system = make(model_lig.topology, model_lig.positions)

    return pdb, complex_system, rec_system, lig_system, prot_idx, lig_idx


def add_positional_restraints(system, positions, indices, k=10.0):
    """
    Harmonic position restraints, k in kcal/mol/A^2.

    Note the non-periodic distance expression.  An implicit-solvent System
    still carries OpenMM's default 2 nm periodic box vectors even though
    nothing uses them, so `periodicdistance` would wrap every restraint
    against a 2 nm cell and launch the protein across the universe on the
    first step.
    """
    import openmm
    from openmm import unit

    force = openmm.CustomExternalForce(
        "0.5*k*((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    force.addGlobalParameter("k", k * unit.kilocalorie_per_mole / unit.angstrom**2)
    force.addPerParticleParameter("x0")
    force.addPerParticleParameter("y0")
    force.addPerParticleParameter("z0")
    for i in indices:
        p = positions[i]
        force.addParticle(int(i), [p.x, p.y, p.z])
    return system.addForce(force)


def energy_of(context, positions):
    from openmm import unit

    context.setPositions(positions)
    st = context.getState(getEnergy=True)
    return st.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)


def run_one(spec_path: Path, args):
    import openmm
    from openmm import app, unit
    import mdtraj as md

    spec = json.loads(spec_path.read_text())
    tag = spec_path.parent.name
    outdir = OUT_DIR / tag
    outdir.mkdir(parents=True, exist_ok=True)

    complex_pdb = ROOT / spec["complex_pdb"]
    ligand_sdf = ROOT / spec["ligand_sdf"]

    t0 = time.time()
    off_lig = load_openff_ligand(ligand_sdf)
    pdb, sys_cplx, sys_rec, sys_lig, prot_idx, lig_idx = build_systems(
        complex_pdb, off_lig, hydrogen_mass=args.hydrogen_mass)
    t_param = time.time() - t0

    platform, props = mdc.pick_platform()

    # ---- integrator + simulation ----------------------------------------
    dt = args.timestep * unit.femtoseconds
    integrator = openmm.LangevinMiddleIntegrator(
        args.temperature * unit.kelvin, args.friction / unit.picosecond, dt)
    integrator.setRandomNumberSeed(args.seed)

    # Restrain the protein backbone during minimisation and heat-up so the
    # crystal fold is not destroyed by the implicit-solvent approximation
    # before the ligand has had a chance to settle.
    bb = [a.index for a in pdb.topology.atoms()
          if a.residue.name != LIG_RESNAME and a.name in ("CA", "C", "N", "O")]
    restraint_idx = add_positional_restraints(sys_cplx, pdb.positions, bb, k=args.restraint_k)

    sim = app.Simulation(pdb.topology, sys_cplx, integrator, platform, props)
    sim.context.setPositions(pdb.positions)

    # ---- stage 1: restrained minimisation --------------------------------
    e0 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilocalorie_per_mole)
    sim.minimizeEnergy(maxIterations=args.min_steps)
    e1 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilocalorie_per_mole)

    # ---- stage 2: restrained heat-up -------------------------------------
    sim.context.setVelocitiesToTemperature(args.temperature * unit.kelvin, args.seed)
    sim.step(int(args.equil_ps * 1000 / args.timestep))

    # ---- release restraints, free minimise, short re-equilibration -------
    sim.context.setParameter("k", 0.0)
    sim.minimizeEnergy(maxIterations=args.min_steps // 2)
    sim.step(int(args.equil_ps * 1000 / args.timestep))

    # ---- stage 3: production ---------------------------------------------
    n_steps = int(round(args.ns * 1e6 / args.timestep))
    save_every = max(1, n_steps // args.frames)
    traj_path = outdir / "production.dcd"
    sim.reporters.append(app.DCDReporter(str(traj_path), save_every))
    sim.reporters.append(app.StateDataReporter(
        str(outdir / "production.log"), save_every, step=True, time=True,
        potentialEnergy=True, temperature=True, speed=True, separator=","))

    t_md0 = time.time()
    sim.step(n_steps)
    t_md = time.time() - t_md0

    # persist the final state and a reference topology for analysis
    with open(outdir / "final_state.pdb", "w") as fh:
        st = sim.context.getState(getPositions=True)
        app.PDBFile.writeFile(sim.topology, st.getPositions(), fh, keepIds=True)

    del sim

    # ---- stage 4: MM-GBSA on the saved frames ----------------------------
    traj = md.load(str(traj_path), top=str(complex_pdb))
    lig_sel = np.array(lig_idx)
    rec_sel = np.array(prot_idx)

    ctx_c = openmm.Context(sys_cplx, openmm.VerletIntegrator(0.001), platform, props)
    ctx_c.setParameter("k", 0.0)
    ctx_r = openmm.Context(sys_rec, openmm.VerletIntegrator(0.001), platform, props)
    ctx_l = openmm.Context(sys_lig, openmm.VerletIntegrator(0.001), platform, props)

    rows = []

    # Reference = the docked pose itself.  Energies must be evaluated on the
    # raw trajectory coordinates (they are rotation-invariant), but the pose
    # RMSD must be measured *after* rigid-body superposition of the receptor,
    # otherwise free tumbling of the whole complex in a non-periodic box shows
    # up as tens of angstroms of fictitious ligand drift.
    docked = md.load(str(complex_pdb))
    docked_lig = docked.xyz[0][lig_sel]
    lig_heavy = np.array([i for i in lig_sel
                          if traj.topology.atom(int(i)).element.symbol != "H"])
    bb = np.array(traj.topology.select("protein and backbone"))

    energies = []
    for i in range(traj.n_frames):
        xyz = traj.xyz[i]
        e_c = energy_of(ctx_c, xyz * unit.nanometer)
        e_r = energy_of(ctx_r, xyz[rec_sel] * unit.nanometer)
        e_l = energy_of(ctx_l, xyz[lig_sel] * unit.nanometer)
        energies.append((e_c, e_r, e_l))

    aligned = traj[:]
    if bb.size:
        aligned.superpose(docked, frame=0, atom_indices=bb, ref_atom_indices=bb)

    for i in range(traj.n_frames):
        e_c, e_r, e_l = energies[i]
        dg = e_c - e_r - e_l
        d = aligned.xyz[i][lig_heavy] - docked.xyz[0][lig_heavy]
        rmsd = float(np.sqrt((d ** 2).sum(axis=1).mean()) * 10.0)  # nm -> A

        rows.append({
            "frame": i,
            "time_ns": round((i + 1) * save_every * args.timestep / 1e6, 4),
            "E_complex_kcal": round(e_c, 3),
            "E_receptor_kcal": round(e_r, 3),
            "E_ligand_kcal": round(e_l, 3),
            "dG_MMGBSA_kcal": round(dg, 3),
            "ligand_rmsd_A": round(rmsd, 3),
        })

    del ctx_c, ctx_r, ctx_l

    with open(outdir / "frames.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    dgs = np.array([r["dG_MMGBSA_kcal"] for r in rows])
    rmsds = np.array([r["ligand_rmsd_A"] for r in rows])
    # drop the first 20% as additional equilibration
    cut = max(1, len(dgs) // 5)
    summary = {
        "tag": tag,
        "ligand": spec["ligand"],
        "receptor": spec["receptor"],
        "ligand_smiles": spec["ligand_smiles"],
        "ligand_formal_charge": spec["ligand_formal_charge"],
        "n_frames": len(rows),
        "production_ns": args.ns,
        "timestep_fs": args.timestep,
        "temperature_K": args.temperature,
        "E_initial_kcal": round(e0, 2),
        "E_minimised_kcal": round(e1, 2),
        "dG_MMGBSA_mean_kcal": round(float(dgs[cut:].mean()), 3),
        "dG_MMGBSA_sd_kcal": round(float(dgs[cut:].std(ddof=1)) if len(dgs[cut:]) > 1 else 0.0, 3),
        "dG_MMGBSA_sem_kcal": round(float(dgs[cut:].std(ddof=1) / math.sqrt(len(dgs[cut:])))
                                    if len(dgs[cut:]) > 1 else 0.0, 3),
        "ligand_rmsd_mean_A": round(float(rmsds[cut:].mean()), 3),
        "ligand_rmsd_max_A": round(float(rmsds.max()), 3),
        "ligand_rmsd_final_A": round(float(rmsds[-1]), 3),
        "pose_retained": bool(rmsds[cut:].mean() < args.rmsd_cut),
        "param_seconds": round(t_param, 1),
        "md_seconds": round(t_md, 1),
        "ns_per_day": round(args.ns / (t_md / 86400.0), 1) if t_md > 0 else None,
        "notes": spec.get("notes", []),
    }
    (outdir / "summary.json").write_text(json.dumps(summary, indent=2))
    return summary


# ----------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ns", type=float, default=2.0, help="production length in ns (default 2)")
    ap.add_argument("--frames", type=int, default=100, help="frames to save/analyse (default 100)")
    ap.add_argument("--timestep", type=float, default=4.0,
                    help="integration timestep in fs; 4 fs is safe with HBonds + hydrogen-mass "
                         "repartitioning (default 4)")
    ap.add_argument("--hydrogen-mass", type=float, default=3.0,
                    help="hydrogen mass in amu after repartitioning; 3 amu is the Amber "
                         "convention that makes a 4 fs step stable (default 3)")
    ap.add_argument("--temperature", type=float, default=300.0)
    ap.add_argument("--friction", type=float, default=1.0)
    ap.add_argument("--equil-ps", type=float, default=50.0,
                    help="restrained equilibration per stage, ps (default 50)")
    ap.add_argument("--min-steps", type=int, default=5000)
    ap.add_argument("--restraint-k", type=float, default=5.0,
                    help="backbone restraint force constant, kcal/mol/A^2")
    ap.add_argument("--rmsd-cut", type=float, default=2.5,
                    help="mean ligand RMSD below which the pose counts as retained (A)")
    ap.add_argument("--seed", type=int, default=20261229)
    ap.add_argument("--receptors", nargs="*", default=None)
    ap.add_argument("--ligands", nargs="*", default=None)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--benchmark", action="store_true",
                    help="run one system for 50 ps and report ns/day, then exit")
    args = ap.parse_args()

    mdc.require_core()

    specs = sorted(SYS_DIR.glob("*/spec.json"))
    if args.receptors:
        specs = [s for s in specs if any(r in s.parent.name for r in args.receptors)]
    if args.ligands:
        specs = [s for s in specs if any(l in s.parent.name for l in args.ligands)]
    if not specs:
        print(f"[ERROR] no prepared systems in {SYS_DIR}. Run MD4 first.")
        return 1

    if args.benchmark:
        args.ns = 0.05
        args.frames = 10
        args.equil_ps = 5.0
        specs = specs[:1]
        print("BENCHMARK MODE: 50 ps on one system\n")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cache = mdc.Cache(CACHE)
    results = []
    t_all = time.time()
    n_done = 0

    print(f"{len(specs)} prepared systems; "
          f"{args.ns} ns each at {args.timestep} fs, {args.frames} frames\n")

    for i, spec_path in enumerate(specs, 1):
        tag = spec_path.parent.name
        done_file = OUT_DIR / tag / "summary.json"
        if done_file.exists() and not args.force:
            print(f"[{i}/{len(specs)}] {tag}: cached")
            results.append(json.loads(done_file.read_text()))
            continue

        print(f"[{i}/{len(specs)}] {tag} ... ", end="", flush=True)
        try:
            s = run_one(spec_path, args)
            results.append(s)
            cache.set(tag, {"status": "done"})
            n_done += 1
            print(f"dG = {s['dG_MMGBSA_mean_kcal']:+.2f} +/- {s['dG_MMGBSA_sem_kcal']:.2f} kcal/mol, "
                  f"ligand RMSD {s['ligand_rmsd_mean_A']:.2f} A, "
                  f"{s['ns_per_day']} ns/day")
        except Exception as exc:
            print(f"FAILED: {type(exc).__name__}: {exc}")
            cache.set(tag, {"status": "fail", "reason": str(exc)})
            if args.benchmark:
                import traceback
                traceback.print_exc()

        if args.limit and n_done >= args.limit:
            print(f"\n--limit {args.limit} reached.")
            break

    if results and args.benchmark:
        # A benchmark is a 50 ps throwaway. It must never reach the aggregate
        # table, where its dG would be indistinguishable from a 2 ns result to
        # anything that does not check `production_ns`.
        print("\nBENCHMARK: results NOT written to tierA_results.csv "
              "(50 ps is not a production trajectory). Delete the run directory "
              f"{OUT_DIR / results[0]['tag']} if you do not want it on disk.")
    elif results:
        agg = OUT_DIR / "tierA_results.csv"
        keys = ["tag", "ligand", "receptor", "dG_MMGBSA_mean_kcal", "dG_MMGBSA_sd_kcal",
                "dG_MMGBSA_sem_kcal", "ligand_rmsd_mean_A", "ligand_rmsd_max_A",
                "ligand_rmsd_final_A", "pose_retained", "ligand_formal_charge",
                "n_frames", "production_ns", "ns_per_day", "ligand_smiles"]
        with open(agg, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for r in results:
                w.writerow(r)
        print(f"\nAggregate table: {agg}  ({len(results)} systems)")

    print(f"Total wall time: {mdc.human_time(time.time()-t_all)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
