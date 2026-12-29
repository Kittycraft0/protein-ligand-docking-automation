#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
MD7_analyze.py -- turn trajectories into the numbers that decide a candidate.

Runs over tier-A (implicit) and/or tier-B (explicit) trajectories and reports,
per complex:

  structural stability
    * protein backbone RMSD and per-residue RMSF
    * ligand heavy-atom RMSD to the docked pose, measured after superposing
      the receptor, so it is pose drift and not box translation
    * fraction of frames the ligand stays inside the pocket

  mechanism
    * salt-bridge / H-bond occupancy to the invariant pocket lysine
      (PYR1 Lys59 and its paralogue equivalents, located by proximity rather
      than by hard-coded numbering so the same code works on all 13 structures)
    * H-bond occupancy to the gate serine
    * gate-latch closure distance, using the SGLPA / HRL motifs found by
      sequence search
    * per-residue contact frequency

  energetics
    * MM-GBSA on solvent-stripped frames (the standard end-point protocol)

and writes a ranked cross-complex table plus per-complex figures.

Usage
-----
  python md/MD7_analyze.py --tier B
  python md/MD7_analyze.py --tier A --no-mmgbsa
  python md/MD7_analyze.py --tier both --out reports/md
"""

from __future__ import annotations

import argparse
import csv
import json
import re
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
TIERB_DIR = MD_DIR / "tierB_explicit"

LIG_RESNAME = "LIG"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "CYX": "C",
}

GATE_MOTIF = re.compile(r"SG[LIVMF]P[AST]")
LATCH_MOTIF = re.compile(r"HR[LIVMF]")


# ----------------------------------------------------------------------------
# Pocket feature location (numbering-agnostic)
# ----------------------------------------------------------------------------


def chain_sequence(top, chain_index):
    residues = [r for r in top.chain(chain_index).residues]
    seq = "".join(AA3TO1.get(r.name.upper(), "X") for r in residues)
    return seq, residues


def find_motifs(top):
    """Locate gate (SGLPA) and latch (HRL) residues by sequence search."""
    gate, latch = [], []
    for ci in range(top.n_chains):
        seq, residues = chain_sequence(top, ci)
        for m in GATE_MOTIF.finditer(seq):
            gate.extend(residues[m.start():m.end()])
        for m in LATCH_MOTIF.finditer(seq):
            latch.extend(residues[m.start():m.end()])
    return gate, latch


def pocket_lysines(traj, lig_idx, cutoff_nm=0.80):
    """
    Lysine NZ atoms that start within `cutoff_nm` of the ligand.  In every
    PYR/PYL structure this picks out the invariant pocket lysine (Lys59 in
    PYR1) that anchors the ABA carboxylate.
    """
    top = traj.topology
    nz = [a.index for a in top.atoms if a.residue.name in ("LYS", "LYN") and a.name == "NZ"]
    if not nz or len(lig_idx) == 0:
        return []
    xyz0 = traj.xyz[0]
    out = []
    for i in nz:
        d = np.linalg.norm(xyz0[lig_idx] - xyz0[i], axis=1).min()
        if d <= cutoff_nm:
            out.append((i, float(d)))
    out.sort(key=lambda t: t[1])
    return [i for i, _d in out]


def anionic_ligand_atoms(ref_xyz, topology, lig_heavy, sdf_path, tol_nm=0.05):
    """
    Trajectory indices of the ligand's formally negative heavy atoms.

    The charges live in the posed ligand SDF, which the system builder wrote at
    pH 7.4, but the merged complex may order its atoms differently. Rather than
    trust the ordering, match each anionic SDF atom to the nearest atom of the
    same element in the *docked* complex — not in a production frame, where the
    ligand has already moved — since the SDF holds the coordinates the complex
    was built from and the match is then exact to within file rounding.
    A match further than `tol_nm` is discarded rather than guessed at.
    """
    if sdf_path is None or not Path(sdf_path).is_file() or len(lig_heavy) == 0:
        return np.array([], dtype=int)
    try:
        from rdkit import Chem
    except ImportError:
        return np.array([], dtype=int)

    supplier = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=False)
    mol = next((m for m in supplier if m is not None), None)
    if mol is None or mol.GetNumConformers() == 0:
        return np.array([], dtype=int)

    conf = mol.GetConformer()
    top = topology
    xyz0 = ref_xyz
    out = []
    for atom in mol.GetAtoms():
        if atom.GetFormalCharge() >= 0 or atom.GetSymbol() == "H":
            continue
        p = conf.GetAtomPosition(atom.GetIdx())
        target = np.array([p.x, p.y, p.z]) / 10.0  # SDF angstrom -> MDTraj nm
        same = [i for i in lig_heavy
                if top.atom(int(i)).element.symbol == atom.GetSymbol()]
        if not same:
            continue
        d = np.linalg.norm(xyz0[same] - target, axis=1)
        j = int(np.argmin(d))
        if d[j] <= tol_nm:
            out.append(int(same[j]))
    return np.array(sorted(set(out)), dtype=int)


def pocket_hydroxyls(traj, lig_idx, cutoff_nm=0.80):
    top = traj.topology
    og = [a.index for a in top.atoms
          if a.residue.name in ("SER", "THR", "TYR") and a.name in ("OG", "OG1", "OH")]
    xyz0 = traj.xyz[0]
    out = []
    for i in og:
        d = np.linalg.norm(xyz0[lig_idx] - xyz0[i], axis=1).min()
        if d <= cutoff_nm:
            out.append((i, float(d)))
    out.sort(key=lambda t: t[1])
    return [i for i, _d in out]


# ----------------------------------------------------------------------------
# Core analysis
# ----------------------------------------------------------------------------


def analyse_trajectory(traj_path: Path, top_path: Path, docked_pdb: Path, args,
                       sdf_path: Path | None = None):
    import mdtraj as md

    traj = md.load(str(traj_path), top=str(top_path))
    top = traj.topology

    lig_idx = np.array(top.select(f"resname {LIG_RESNAME}"))
    if lig_idx.size == 0:
        raise RuntimeError(f"no {LIG_RESNAME} residue in {top_path}")
    lig_heavy = np.array([i for i in lig_idx if top.atom(int(i)).element.symbol != "H"])
    prot_bb = np.array(top.select("protein and backbone"))
    prot_ca = np.array(top.select("protein and name CA"))

    # strip solvent for geometry work
    if args.strip_solvent:
        keep = np.array(sorted(set(top.select("protein").tolist()) | set(lig_idx.tolist())))
        traj = traj.atom_slice(keep)
        top = traj.topology
        remap = {int(old): new for new, old in enumerate(keep)}
        lig_idx = np.array([remap[int(i)] for i in lig_idx])
        lig_heavy = np.array([remap[int(i)] for i in lig_heavy])
        prot_bb = np.array([remap[int(i)] for i in prot_bb if int(i) in remap])
        prot_ca = np.array([remap[int(i)] for i in prot_ca if int(i) in remap])

    traj.image_molecules(inplace=True) if traj.unitcell_vectors is not None else None

    ref = md.load(str(docked_pdb))
    # match atom ordering: the docked complex.pdb and the stripped trajectory
    # share protein+ligand in the same order by construction
    n_common = min(ref.n_atoms, traj.n_atoms)

    # superpose on receptor backbone so ligand RMSD is pose drift
    traj.superpose(ref, frame=0, atom_indices=prot_bb, ref_atom_indices=prot_bb)

    res = {}

    # --- backbone RMSD / RMSF ---------------------------------------------
    bb_rmsd = md.rmsd(traj, ref, frame=0, atom_indices=prot_bb) * 10.0  # nm -> A
    res["backbone_rmsd_mean_A"] = float(bb_rmsd.mean())
    res["backbone_rmsd_final_A"] = float(bb_rmsd[-1])
    res["backbone_rmsd_max_A"] = float(bb_rmsd.max())

    rmsf = md.rmsf(traj, traj, 0, atom_indices=prot_ca) * 10.0
    res["ca_rmsf_mean_A"] = float(rmsf.mean())
    res["ca_rmsf_max_A"] = float(rmsf.max())

    # --- ligand pose drift -------------------------------------------------
    ref_lig = ref.xyz[0][lig_heavy] if ref.n_atoms > lig_heavy.max() else None
    lig_rmsd = np.sqrt(((traj.xyz[:, lig_heavy, :] - ref.xyz[0][lig_heavy]) ** 2)
                       .sum(axis=2).mean(axis=1)) * 10.0
    res["ligand_rmsd_mean_A"] = float(lig_rmsd.mean())
    res["ligand_rmsd_final_A"] = float(lig_rmsd[-1])
    res["ligand_rmsd_max_A"] = float(lig_rmsd.max())
    res["frac_frames_rmsd_under_2A"] = float((lig_rmsd < 2.0).mean())
    res["frac_frames_rmsd_under_3A"] = float((lig_rmsd < 3.0).mean())
    res["pose_retained"] = bool(lig_rmsd.mean() < args.rmsd_cut)

    # --- ligand stays buried ----------------------------------------------
    prot_heavy = np.array([a.index for a in top.atoms
                           if a.residue.is_protein and a.element.symbol != "H"])
    if prot_heavy.size and lig_heavy.size:
        pairs = np.array(np.meshgrid(lig_heavy, prot_heavy)).T.reshape(-1, 2)
        # too many pairs for a full matrix; use neighbour search per frame
        contacts = []
        for f in range(traj.n_frames):
            dmat = np.linalg.norm(
                traj.xyz[f][lig_heavy][:, None, :] - traj.xyz[f][prot_heavy][None, :, :],
                axis=2)
            contacts.append(int((dmat < 0.40).sum()))
        contacts = np.array(contacts)
        res["heavy_contacts_mean"] = float(contacts.mean())
        res["heavy_contacts_final"] = int(contacts[-1])
        res["frac_frames_in_pocket"] = float((contacts > 0).mean())

    # --- invariant lysine: polar contact, and the true salt bridge ---------
    lys = pocket_lysines(traj, lig_idx)
    res["n_pocket_lysines"] = len(lys)
    if lys:
        polar = np.array([i for i in lig_heavy
                          if top.atom(int(i)).element.symbol in ("O", "N")])
        key = lys[0]
        kres = top.atom(int(key)).residue
        res["pocket_lysine"] = f"{kres.name}{kres.resSeq}"
        if polar.size:
            d = np.linalg.norm(traj.xyz[:, polar, :] - traj.xyz[:, key, :][:, None, :],
                               axis=2).min(axis=1) * 10.0
            res["lys_contact_min_dist_mean_A"] = float(d.mean())
            res["lys_polar_contact_occupancy"] = float((d < 4.0).mean())
            res["lys_hbond_occupancy"] = float((d < 3.5).mean())

        # A salt bridge needs a *charged* partner. Measuring any ligand O or N
        # against the lysine NZ counts a neutral amine or an ester oxygen as an
        # ionic contact, which is exactly the distinction this project exists to
        # make. Restrict to formally anionic ligand atoms, read from the posed
        # ligand SDF and matched to the trajectory by position so atom ordering
        # between the SDF and the merged complex never matters.
        anion = anionic_ligand_atoms(ref.xyz[0], top, lig_heavy, sdf_path)
        res["n_ligand_anionic_atoms"] = int(anion.size)
        if anion.size:
            da = np.linalg.norm(traj.xyz[:, anion, :] - traj.xyz[:, key, :][:, None, :],
                                axis=2).min(axis=1) * 10.0
            res["lys_saltbridge_min_dist_mean_A"] = float(da.mean())
            res["lys_saltbridge_occupancy"] = float((da < 4.0).mean())
            res["lys_saltbridge_hbond_occupancy"] = float((da < 3.5).mean())
        else:
            # No anionic atom: there is no salt bridge to occupy. Zero is the
            # correct answer, not missing data.
            res["lys_saltbridge_min_dist_mean_A"] = float("nan")
            res["lys_saltbridge_occupancy"] = 0.0
            res["lys_saltbridge_hbond_occupancy"] = 0.0

    # --- gate hydroxyl H-bond ---------------------------------------------
    og = pocket_hydroxyls(traj, lig_idx)
    if og:
        accept = np.array([i for i in lig_heavy
                           if top.atom(int(i)).element.symbol in ("O", "N")])
        if accept.size:
            d = np.linalg.norm(traj.xyz[:, accept, :] - traj.xyz[:, og[0], :][:, None, :],
                               axis=2).min(axis=1) * 10.0
            ores = top.atom(int(og[0])).residue
            res["gate_hydroxyl"] = f"{ores.name}{ores.resSeq}"
            res["gate_hbond_min_dist_mean_A"] = float(d.mean())
            res["gate_hbond_occupancy"] = float((d < 3.5).mean())

    # --- gate / latch closure ---------------------------------------------
    gate_res, latch_res = find_motifs(top)
    if gate_res and latch_res:
        g = np.array([a.index for r in gate_res for a in r.atoms if a.name == "CA"])
        l = np.array([a.index for r in latch_res for a in r.atoms if a.name == "CA"])
        if g.size and l.size:
            gc = traj.xyz[:, g, :].mean(axis=1)
            lc = traj.xyz[:, l, :].mean(axis=1)
            d = np.linalg.norm(gc - lc, axis=1) * 10.0
            res["gate_latch_dist_mean_A"] = float(d.mean())
            res["gate_latch_dist_sd_A"] = float(d.std())
            res["gate_motif"] = "".join(AA3TO1.get(r.name, "X") for r in gate_res)
            res["latch_motif"] = "".join(AA3TO1.get(r.name, "X") for r in latch_res)

    # --- per-residue contact frequency ------------------------------------
    contact_freq = {}
    prot_residues = [r for r in top.residues if r.is_protein]
    for r in prot_residues:
        ridx = np.array([a.index for a in r.atoms if a.element.symbol != "H"])
        if ridx.size == 0:
            continue
        hit = 0
        for f in range(0, traj.n_frames, max(1, traj.n_frames // 50)):
            dm = np.linalg.norm(
                traj.xyz[f][lig_heavy][:, None, :] - traj.xyz[f][ridx][None, :, :], axis=2)
            if dm.min() < 0.40:
                hit += 1
        n_sampled = len(range(0, traj.n_frames, max(1, traj.n_frames // 50)))
        if hit:
            contact_freq[f"{r.name}{r.resSeq}{r.chain.index}"] = round(hit / n_sampled, 3)
    res["contact_residues"] = dict(sorted(contact_freq.items(),
                                          key=lambda kv: -kv[1])[:20])
    res["n_contact_residues"] = len(contact_freq)
    res["n_frames"] = int(traj.n_frames)

    series = {
        "backbone_rmsd_A": bb_rmsd.tolist(),
        "ligand_rmsd_A": lig_rmsd.tolist(),
    }
    return res, series, traj, (lig_idx, lig_heavy, prot_bb)


# ----------------------------------------------------------------------------
# MM-GBSA on stripped explicit frames
# ----------------------------------------------------------------------------


def mmgbsa_on_traj(spec, traj, lig_idx, args):
    """Single-trajectory MM-GBSA using the same parameters as MD5."""
    import openmm
    from openmm import app, unit
    from openff.toolkit import Molecule

    complex_pdb = ROOT / spec["complex_pdb"]
    ligand_sdf = ROOT / spec["ligand_sdf"]
    off = Molecule.from_file(str(ligand_sdf), file_format="sdf", allow_undefined_stereo=True)
    if isinstance(off, list):
        off = off[0]
    off.assign_partial_charges(partial_charge_method="gasteiger")

    pdb = app.PDBFile(str(complex_pdb))
    ff = mdc.make_forcefield([off], implicit=True)

    def make(topology):
        s = ff.createSystem(topology, nonbondedMethod=app.NoCutoff,
                            constraints=None, rigidWater=False, removeCMMotion=False)
        mdc.add_gbsa_obc(s, topology)
        return s

    sys_c = make(pdb.topology)
    m_rec = app.Modeller(pdb.topology, pdb.positions)
    m_rec.delete([r for r in m_rec.topology.residues() if r.name == LIG_RESNAME])
    sys_r = make(m_rec.topology)
    m_lig = app.Modeller(pdb.topology, pdb.positions)
    m_lig.delete([r for r in m_lig.topology.residues() if r.name != LIG_RESNAME])
    sys_l = make(m_lig.topology)

    platform, props = mdc.pick_platform()
    ctx_c = openmm.Context(sys_c, openmm.VerletIntegrator(0.001), platform, props)
    ctx_r = openmm.Context(sys_r, openmm.VerletIntegrator(0.001), platform, props)
    ctx_l = openmm.Context(sys_l, openmm.VerletIntegrator(0.001), platform, props)

    lig_set = set(int(i) for i in lig_idx)
    rec_sel = np.array([i for i in range(traj.n_atoms) if i not in lig_set])
    lig_sel = np.array(sorted(lig_set))

    n = traj.n_frames
    stride = max(1, n // args.mmgbsa_frames)
    vals = []
    for f in range(0, n, stride):
        xyz = traj.xyz[f]
        if xyz.shape[0] != sys_c.getNumParticles():
            raise RuntimeError(f"atom-count mismatch: traj {xyz.shape[0]} vs "
                               f"system {sys_c.getNumParticles()}")
        e_c = mdc.kcalmol(_pe(ctx_c, xyz))
        e_r = mdc.kcalmol(_pe(ctx_r, xyz[rec_sel]))
        e_l = mdc.kcalmol(_pe(ctx_l, xyz[lig_sel]))
        vals.append(e_c - e_r - e_l)

    del ctx_c, ctx_r, ctx_l
    v = np.array(vals)
    cut = max(1, len(v) // 5)
    v = v[cut:] if len(v) > 2 else v
    return {
        "mmgbsa_n_frames": int(len(v)),
        "dG_MMGBSA_mean_kcal": round(float(v.mean()), 3),
        "dG_MMGBSA_sd_kcal": round(float(v.std(ddof=1)) if len(v) > 1 else 0.0, 3),
        "dG_MMGBSA_sem_kcal": round(float(v.std(ddof=1) / np.sqrt(len(v)))
                                    if len(v) > 1 else 0.0, 3),
    }


def _pe(ctx, xyz_nm):
    from openmm import unit
    ctx.setPositions(xyz_nm * unit.nanometer)
    return ctx.getState(getEnergy=True).getPotentialEnergy()


# ----------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------


def plot_system(tag, series, res, outdir: Path, dt_ps):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    t = np.arange(len(series["ligand_rmsd_A"])) * dt_ps / 1000.0
    fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    ax[0].plot(t, series["backbone_rmsd_A"], color="#5f6368", lw=1.2)
    ax[0].set_ylabel("backbone RMSD (A)")
    ax[0].grid(alpha=0.3)
    ax[0].set_title(tag.replace("__", "  in  "))
    ax[1].plot(t, series["ligand_rmsd_A"], color="#1a73e8", lw=1.2)
    ax[1].axhline(res.get("rmsd_cut", 2.5), color="crimson", ls="--", lw=1,
                  label="pose-retention threshold")
    ax[1].set_ylabel("ligand RMSD to\ndocked pose (A)")
    ax[1].set_xlabel("time (ns)")
    ax[1].grid(alpha=0.3)
    ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    outdir.mkdir(parents=True, exist_ok=True)
    p = outdir / f"{tag}_stability.png"
    fig.savefig(p, dpi=150)
    plt.close(fig)
    return p


# ----------------------------------------------------------------------------


def collect(tier, args):
    base = TIERA_DIR if tier == "A" else TIERB_DIR
    rows = []
    runs = sorted(base.glob("*/production.dcd"))
    if not runs:
        print(f"  no tier-{tier} trajectories under {base}")
        return rows

    figdir = Path(args.out) / f"tier{tier}_figures"
    for traj_path in runs:
        tag = traj_path.parent.name
        spec_path = SYS_DIR / tag / "spec.json"
        if not spec_path.exists():
            continue
        # A run still in flight has a half-written DCD whose header MDTraj cannot
        # read. The per-run summary is written last, so its absence marks the
        # trajectory as incomplete: skip it quietly rather than report a failure.
        done_marker = traj_path.parent / ("run_meta.json" if tier == "B" else "summary.json")
        if not done_marker.exists():
            print(f"  {tag} ... still running, skipped")
            continue
        spec = json.loads(spec_path.read_text())
        docked = ROOT / spec["complex_pdb"]
        top_path = (traj_path.parent / "solvated.pdb") if tier == "B" else docked
        if not top_path.exists():
            top_path = docked

        print(f"  {tag} ... ", end="", flush=True)
        t0 = time.time()
        try:
            lig_sdf = ROOT / spec["ligand_sdf"] if spec.get("ligand_sdf") else None
            res, series, traj, idx = analyse_trajectory(traj_path, top_path, docked,
                                                        args, lig_sdf)
            res["rmsd_cut"] = args.rmsd_cut
            if args.mmgbsa:
                try:
                    res.update(mmgbsa_on_traj(spec, traj, idx[0], args))
                except Exception as exc:
                    res["mmgbsa_error"] = str(exc)
            meta_file = traj_path.parent / ("run_meta.json" if tier == "B" else "summary.json")
            dt_ps = 10.0
            if meta_file.exists():
                meta = json.loads(meta_file.read_text())
                dt_ps = meta.get("save_interval_ps") or (
                    meta.get("production_ns", 1) * 1000 / max(1, res.get("n_frames", 1)))
                res["production_ns"] = meta.get("production_ns")
                if tier == "A" and "dG_MMGBSA_mean_kcal" in meta and "dG_MMGBSA_mean_kcal" not in res:
                    res["dG_MMGBSA_mean_kcal"] = meta["dG_MMGBSA_mean_kcal"]
            plot_system(tag, series, res, figdir, dt_ps)
            res.update({"tag": tag, "tier": tier, "ligand": spec["ligand"],
                        "receptor": spec["receptor"],
                        "ligand_smiles": spec["ligand_smiles"]})
            (traj_path.parent / "analysis.json").write_text(json.dumps(res, indent=2))
            rows.append(res)
            print(f"ligand RMSD {res['ligand_rmsd_mean_A']:.2f} A, "
                  f"Lys occ {res.get('lys_saltbridge_occupancy', float('nan')):.2f} "
                  f"({mdc.human_time(time.time()-t0)})")
        except Exception as exc:
            print(f"FAILED: {type(exc).__name__}: {exc}")
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", choices=["A", "B", "both"], default="both")
    ap.add_argument("--out", default=str(ROOT / "reports" / "md"))
    ap.add_argument("--rmsd-cut", type=float, default=2.5)
    ap.add_argument("--mmgbsa", dest="mmgbsa", action="store_true", default=True)
    ap.add_argument("--no-mmgbsa", dest="mmgbsa", action="store_false")
    ap.add_argument("--mmgbsa-frames", type=int, default=100)
    ap.add_argument("--strip-solvent", dest="strip_solvent", action="store_true", default=True)
    args = ap.parse_args()

    mdc.require_core()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    for tier in (["A", "B"] if args.tier == "both" else [args.tier]):
        print(f"\nTier {tier}:")
        rows.extend(collect(tier, args))

    if not rows:
        print("\nNothing analysed.")
        return 1

    keys = ["tag", "tier", "ligand", "receptor", "production_ns", "n_frames",
            "dG_MMGBSA_mean_kcal", "dG_MMGBSA_sem_kcal",
            "ligand_rmsd_mean_A", "ligand_rmsd_final_A", "ligand_rmsd_max_A",
            "frac_frames_rmsd_under_2A", "pose_retained",
            "backbone_rmsd_mean_A", "ca_rmsf_mean_A",
            "pocket_lysine", "lys_saltbridge_occupancy",
            "lys_saltbridge_hbond_occupancy", "lys_saltbridge_min_dist_mean_A",
            "n_ligand_anionic_atoms", "lys_polar_contact_occupancy",
            "lys_hbond_occupancy", "lys_contact_min_dist_mean_A",
            "gate_hydroxyl", "gate_hbond_occupancy",
            "gate_latch_dist_mean_A", "gate_motif", "latch_motif",
            "heavy_contacts_mean", "n_contact_residues", "ligand_smiles"]
    path = out / f"md_analysis_tier{args.tier}.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda r: r.get("dG_MMGBSA_mean_kcal", 0)):
            w.writerow(r)
    (out / f"md_analysis_tier{args.tier}.json").write_text(json.dumps(rows, indent=2))

    print(f"\nWrote {path} ({len(rows)} complexes)")
    print(f"Figures in {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
