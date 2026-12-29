#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
MD6_explicit_md.py -- tier-B dynamics: fully solvated, periodic MD.

Tier A (MD5) is a triage filter.  Tier B is the measurement.  Only the
complexes that survived tier A should come here, because each one costs hours
rather than minutes.

What it does per complex:

  1. solvate in a truncated-octahedron TIP3P box with `--padding` nm of water
     around the complex, neutralise and bring to 0.15 M NaCl,
  2. minimise,
  3. NVT heat-up to 300 K with 5 kcal/mol/A^2 restraints on protein heavy
     atoms and on the ligand,
  4. NPT equilibration, restraints released in three steps (5 -> 1 -> 0),
  5. unrestrained NPT production with a Monte-Carlo barostat,
  6. checkpoint every `--checkpoint-ps`, so a run that is interrupted (or a
     machine that reboots) resumes exactly where it stopped.

Hydrogen-mass repartitioning plus HBonds constraints allow a 4 fs timestep,
which is what makes a multi-complex campaign feasible on one consumer GPU.

Usage
-----
  python md/MD6_explicit_md.py --ns 20 --tags CDCBMM017__PYR1_3K3K2_DOCK
  python md/MD6_explicit_md.py --from-tierA 8 --ns 10
  python md/MD6_explicit_md.py --benchmark
"""

from __future__ import annotations

import argparse
import csv
import json
import os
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
TIERA_DIR = MD_DIR / "tierA_implicit"
OUT_DIR = MD_DIR / "tierB_explicit"
CACHE = MD_DIR / "caches" / "MD6_explicit_cache.json"

LIG_RESNAME = "LIG"


def solvate(complex_pdb: Path, off_lig, padding_nm, ionic_strength, out_pdb: Path,
            water_model="tip3p"):
    from openmm import app, unit

    pdb = app.PDBFile(str(complex_pdb))
    ff = mdc.make_forcefield([off_lig], implicit=False)
    model = app.Modeller(pdb.topology, pdb.positions)
    model.addSolvent(
        ff,
        model=water_model,
        padding=padding_nm * unit.nanometer,
        boxShape="dodecahedron",
        ionicStrength=ionic_strength * unit.molar,
        neutralize=True,
    )
    with open(out_pdb, "w") as fh:
        app.PDBFile.writeFile(model.topology, model.positions, fh, keepIds=False)
    return ff, model


def build_system(ff, topology, args):
    from openmm import app, unit
    import openmm

    system = ff.createSystem(
        topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=args.cutoff * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        hydrogenMass=args.hydrogen_mass * unit.amu,
        ewaldErrorTolerance=5e-4,
    )
    system.addForce(openmm.MonteCarloBarostat(
        args.pressure * unit.bar, args.temperature * unit.kelvin, 25))
    return system


def restrain(system, positions, indices, k):
    import openmm
    from openmm import unit

    f = openmm.CustomExternalForce("0.5*k_rest*periodicdistance(x, y, z, x0, y0, z0)^2")
    f.addGlobalParameter("k_rest", k * unit.kilocalorie_per_mole / unit.angstrom**2)
    f.addPerParticleParameter("x0")
    f.addPerParticleParameter("y0")
    f.addPerParticleParameter("z0")
    for i in indices:
        p = positions[i]
        f.addParticle(int(i), [p.x, p.y, p.z])
    system.addForce(f)
    return f


def run_one(spec_path: Path, args):
    from openmm import app, unit
    import openmm

    spec = json.loads(spec_path.read_text())
    tag = spec_path.parent.name
    outdir = OUT_DIR / tag
    outdir.mkdir(parents=True, exist_ok=True)

    complex_pdb = ROOT / spec["complex_pdb"]
    ligand_sdf = ROOT / spec["ligand_sdf"]
    solv_pdb = outdir / "solvated.pdb"
    chk = outdir / "checkpoint.chk"
    traj = outdir / "production.dcd"
    meta_path = outdir / "run_meta.json"

    from openff.toolkit import Molecule
    off_lig = Molecule.from_file(str(ligand_sdf), file_format="sdf", allow_undefined_stereo=True)
    if isinstance(off_lig, list):
        off_lig = off_lig[0]
    off_lig.assign_partial_charges(partial_charge_method="gasteiger")

    t0 = time.time()
    if solv_pdb.exists() and not args.force:
        ff = mdc.make_forcefield([off_lig], implicit=False)
        pdb = app.PDBFile(str(solv_pdb))
        topology, positions = pdb.topology, pdb.positions
    else:
        ff, model = solvate(complex_pdb, off_lig, args.padding, args.ionic_strength, solv_pdb)
        topology, positions = model.topology, model.positions
    n_atoms = topology.getNumAtoms()
    n_waters = sum(1 for r in topology.residues() if r.name in ("HOH", "WAT"))
    t_solv = time.time() - t0

    system = build_system(ff, topology, args)

    heavy = [a.index for a in topology.atoms()
             if a.residue.name not in ("HOH", "WAT", "NA", "CL")
             and a.element is not None and a.element.symbol != "H"]
    restraint = restrain(system, positions, heavy, args.restraint_k)

    integrator = openmm.LangevinMiddleIntegrator(
        args.temperature * unit.kelvin, args.friction / unit.picosecond,
        args.timestep * unit.femtoseconds)
    integrator.setRandomNumberSeed(args.seed)

    platform, props = mdc.pick_platform()
    sim = app.Simulation(topology, system, integrator, platform, props)

    resumed = False
    if chk.exists() and not args.force:
        try:
            sim.loadCheckpoint(str(chk))
            resumed = True
        except Exception:
            resumed = False

    steps_per_ps = int(round(1000.0 / args.timestep))
    n_prod = int(round(args.ns * 1000 * steps_per_ps))

    if not resumed:
        sim.context.setPositions(positions)
        print("\n    minimising ...", end="", flush=True)
        sim.minimizeEnergy(maxIterations=args.min_steps)
        print(" done", flush=True)

        print("    NVT heat-up ...", end="", flush=True)
        sim.context.setVelocitiesToTemperature(args.temperature * unit.kelvin, args.seed)
        sim.step(int(args.nvt_ps * steps_per_ps))
        print(" done", flush=True)

        print("    NPT equilibration, releasing restraints ...", end="", flush=True)
        for k in (args.restraint_k, args.restraint_k / 5.0, 0.0):
            sim.context.setParameter("k_rest",
                                     k * unit.kilocalorie_per_mole / unit.angstrom**2)
            sim.step(int(args.npt_ps / 3 * steps_per_ps))
        print(" done", flush=True)

        sim.saveCheckpoint(str(chk))
        done_steps = 0
    else:
        done_steps = int(sim.context.getStepCount())
        print(f"\n    resumed from checkpoint at step {done_steps}", flush=True)
        sim.context.setParameter("k_rest", 0.0 * unit.kilocalorie_per_mole / unit.angstrom**2)

    save_every = int(args.save_ps * steps_per_ps)
    sim.reporters.append(app.DCDReporter(str(traj), save_every, append=traj.exists() and resumed))
    sim.reporters.append(app.StateDataReporter(
        str(outdir / "production.log"), save_every, step=True, time=True,
        potentialEnergy=True, kineticEnergy=True, temperature=True, volume=True,
        density=True, speed=True, separator=",", append=resumed))
    sim.reporters.append(app.CheckpointReporter(
        str(chk), int(args.checkpoint_ps * steps_per_ps)))

    remaining = max(0, n_prod - done_steps)
    t_md0 = time.time()
    chunk = int(args.checkpoint_ps * steps_per_ps)
    produced = 0
    while produced < remaining:
        this = min(chunk, remaining - produced)
        sim.step(this)
        produced += this
        elapsed = time.time() - t_md0
        ns_done = produced * args.timestep / 1e6
        rate = ns_done / (elapsed / 86400.0) if elapsed > 0 else 0
        eta = (remaining - produced) * args.timestep / 1e6 / (rate / 86400.0) if rate else 0
        print(f"      {ns_done:6.2f} / {args.ns:.2f} ns   {rate:6.1f} ns/day   "
              f"ETA {mdc.human_time(eta)}", flush=True)
    t_md = time.time() - t_md0

    sim.saveCheckpoint(str(chk))
    with open(outdir / "final_state.pdb", "w") as fh:
        st = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
        app.PDBFile.writeFile(sim.topology, st.getPositions(), fh, keepIds=False)
    sim.saveState(str(outdir / "final_state.xml"))

    meta = {
        "tag": tag,
        "ligand": spec["ligand"],
        "receptor": spec["receptor"],
        "ligand_smiles": spec["ligand_smiles"],
        "ligand_formal_charge": spec["ligand_formal_charge"],
        "n_atoms_total": n_atoms,
        "n_waters": n_waters,
        "padding_nm": args.padding,
        "ionic_strength_M": args.ionic_strength,
        "timestep_fs": args.timestep,
        "hydrogen_mass_amu": args.hydrogen_mass,
        "temperature_K": args.temperature,
        "pressure_bar": args.pressure,
        "cutoff_nm": args.cutoff,
        "production_ns": args.ns,
        "save_interval_ps": args.save_ps,
        "solvation_seconds": round(t_solv, 1),
        "md_seconds": round(t_md, 1),
        "ns_per_day": round(args.ns / (t_md / 86400.0), 1) if t_md > 0 else None,
        "forcefields": {
            "protein": "amber14 ff14SB",
            "water": "TIP3P (amber14)",
            "ligand": mdc.DEFAULT_SMIRNOFF,
            "ligand_charges": "Gasteiger (AM1-BCC unavailable on Windows)",
        },
        "trajectory": str(traj.relative_to(ROOT)),
        "notes": spec.get("notes", []),
    }
    meta_path.write_text(json.dumps(meta, indent=2))
    return meta


def pick_from_tierA(n):
    """Return the n best tags by tier-A MM-GBSA among pose-retaining systems."""
    agg = TIERA_DIR / "tierA_results.csv"
    if not agg.exists():
        return []
    rows = []
    with open(agg, "r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            try:
                dg = float(r["dG_MMGBSA_mean_kcal"])
            except (KeyError, ValueError):
                continue
            retained = str(r.get("pose_retained", "")).lower() in ("true", "1", "yes")
            rows.append((dg, retained, r["tag"]))
    rows.sort(key=lambda x: (not x[1], x[0]))
    return [t for _dg, _ret, t in rows[:n]]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ns", type=float, default=10.0, help="production length, ns")
    ap.add_argument("--tags", nargs="*", default=None, help="explicit system tags to run")
    ap.add_argument("--from-tierA", type=int, default=0,
                    help="take the N best tier-A systems")
    ap.add_argument("--padding", type=float, default=1.0, help="solvent padding, nm")
    ap.add_argument("--ionic-strength", type=float, default=0.15, help="NaCl molarity")
    ap.add_argument("--cutoff", type=float, default=0.9, help="nonbonded cutoff, nm")
    ap.add_argument("--timestep", type=float, default=4.0)
    ap.add_argument("--hydrogen-mass", type=float, default=1.5)
    ap.add_argument("--temperature", type=float, default=300.0)
    ap.add_argument("--pressure", type=float, default=1.0)
    ap.add_argument("--friction", type=float, default=1.0)
    ap.add_argument("--min-steps", type=int, default=10000)
    ap.add_argument("--nvt-ps", type=float, default=200.0)
    ap.add_argument("--npt-ps", type=float, default=600.0)
    ap.add_argument("--restraint-k", type=float, default=5.0)
    ap.add_argument("--save-ps", type=float, default=10.0, help="trajectory save interval, ps")
    ap.add_argument("--checkpoint-ps", type=float, default=250.0)
    ap.add_argument("--seed", type=int, default=20261229)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--benchmark", action="store_true")
    args = ap.parse_args()

    mdc.require_core()

    if args.benchmark:
        args.ns = 0.1
        args.nvt_ps = 20
        args.npt_ps = 30
        args.save_ps = 10
        args.checkpoint_ps = 50
        args.force = True

    tags = args.tags or []
    if args.from_tierA:
        tags = pick_from_tierA(args.from_tierA)
        print(f"Selected from tier A: {', '.join(tags)}")
    specs = sorted(SYS_DIR.glob("*/spec.json"))
    if tags:
        specs = [s for s in specs if s.parent.name in set(tags)]
    if args.benchmark:
        specs = specs[:1]
    if not specs:
        print("[ERROR] nothing to run. Give --tags or --from-tierA, or run MD4/MD5 first.")
        return 1

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cache = mdc.Cache(CACHE)
    results = []
    t_all = time.time()
    n_done = 0

    print(f"\n{len(specs)} system(s) x {args.ns} ns explicit-solvent production\n")
    for i, spec_path in enumerate(specs, 1):
        tag = spec_path.parent.name
        meta_file = OUT_DIR / tag / "run_meta.json"
        if meta_file.exists() and not args.force:
            existing = json.loads(meta_file.read_text())
            if existing.get("production_ns", 0) >= args.ns:
                print(f"[{i}/{len(specs)}] {tag}: already has "
                      f"{existing['production_ns']} ns")
                results.append(existing)
                continue
        print(f"[{i}/{len(specs)}] {tag}", flush=True)
        try:
            m = run_one(spec_path, args)
            results.append(m)
            cache.set(tag, {"status": "done", "ns": args.ns})
            print(f"    done: {m['n_atoms_total']} atoms "
                  f"({m['n_waters']} waters), {m['ns_per_day']} ns/day")
            n_done += 1
        except Exception as exc:
            print(f"    FAILED: {type(exc).__name__}: {exc}")
            cache.set(tag, {"status": "fail", "reason": str(exc)})
            if args.benchmark:
                import traceback
                traceback.print_exc()
        if args.limit and n_done >= args.limit:
            break

    if results:
        out = OUT_DIR / "tierB_runs.csv"
        keys = ["tag", "ligand", "receptor", "n_atoms_total", "n_waters",
                "production_ns", "ns_per_day", "md_seconds", "ligand_formal_charge"]
        with open(out, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for r in results:
                w.writerow(r)
        print(f"\nRun table: {out}")
    print(f"Total wall time: {mdc.human_time(time.time()-t_all)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
