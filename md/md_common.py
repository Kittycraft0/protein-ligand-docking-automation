#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
md_common.py -- shared machinery for the OpenMM molecular-dynamics stage of
the ABA-analogue pipeline.

The docking stage of this project leaves two things on the table:

  * a Vina score, which is a rigid-receptor shape-complementarity estimate
    with ~2 kcal/mol RMSE, and
  * a single static pose, which may or may not survive thermal motion.

This module provides the pieces needed to answer the two questions docking
cannot: *does the pose hold up*, and *what is the binding energy once the
receptor, the ligand and the solvent are all allowed to move*.

Everything here is Windows-friendly: no AmberTools, no GROMACS, no tleap.
Protein parameters come from OpenMM's bundled ff14SB, ligand parameters come
from OpenFF Sage through SMIRNOFF, and implicit-solvent (GB-OBC2) terms are
constructed directly on the OpenMM System with mbondi radii, which is what
MMPBSA.py does internally anyway.

Author: Riley Mohr (pipeline), 2026
"""

from __future__ import annotations

import json
import os
import re
import sys
import warnings
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)

# ----------------------------------------------------------------------------
# Lazy / guarded imports so that `--help` works in a bare interpreter
# ----------------------------------------------------------------------------

_IMPORT_ERROR = None
try:
    import openmm
    from openmm import app, unit
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, rdFMCS
    RDLogger.DisableLog("rdApp.*")
    HAVE_CORE = True
except Exception as exc:  # pragma: no cover
    HAVE_CORE = False
    _IMPORT_ERROR = exc


def require_core():
    if not HAVE_CORE:
        print("\n[ERROR] The molecular-dynamics stage needs its own conda environment.")
        print("        Create it once with:\n")
        print("    conda env create -f md/environment.yml")
        print("    conda activate mdaba")
        print("    pip install --no-deps openmmforcefields\n")
        print(f"        (import failed with: {_IMPORT_ERROR})")
        sys.exit(1)


# ----------------------------------------------------------------------------
# Naming
# ----------------------------------------------------------------------------

_LIGKEY = re.compile(r"^([A-Z]{6})\.xaa_(\d+)")


def canonical_ligand_key(name: str) -> str:
    """'BDABMN.xaa_1686_model0' / 'BDABMN1686' -> 'BDABMN.xaa_1686'."""
    if not name:
        return ""
    name = name.strip()
    m = _LIGKEY.match(name)
    if m:
        return f"{m.group(1)}.xaa_{m.group(2)}"
    m = re.match(r"^([A-Z]{6})(\d+)$", name)
    if m:
        return f"{m.group(1)}.xaa_{m.group(2)}"
    return re.sub(r"_model_?\d+$", "", name)


def pricing_id(name: str) -> str:
    """Key used in the vendor pricing CSV: '<TRANCHE>.xaa_<n>_model0'."""
    k = canonical_ligand_key(name)
    return f"{k}_model0" if "." in k else k


def parse_pose_filename(stem: str):
    """
    Docked pose files are named
        <ligand-ish>_vs_<RECEPTOR>_DOCK
    Return (ligand_part, receptor) or (stem, None).
    """
    m = re.search(r"^(.*?)_vs_(.+?_DOCK)$", stem)
    if m:
        return m.group(1), m.group(2)
    return stem, None


# ----------------------------------------------------------------------------
# Hardware
# ----------------------------------------------------------------------------


def pick_platform(prefer=("CUDA", "OpenCL", "CPU"), precision="mixed"):
    """Return (Platform, properties) for the fastest available backend."""
    require_core()
    names = {openmm.Platform.getPlatform(i).getName()
             for i in range(openmm.Platform.getNumPlatforms())}
    for want in prefer:
        if want in names:
            plat = openmm.Platform.getPlatformByName(want)
            props = {}
            if want == "CUDA":
                props = {"Precision": precision, "DeterministicForces": "false"}
            elif want == "OpenCL":
                props = {"Precision": precision}
            elif want == "CPU":
                props = {"Threads": str(max(1, (os.cpu_count() or 2) - 1))}
            return plat, props
    raise RuntimeError(f"no usable OpenMM platform among {prefer}; have {names}")


# ----------------------------------------------------------------------------
# Protein preparation:  .pdbqt -> clean, protonated .pdb
# ----------------------------------------------------------------------------

# AutoDock atom types -> element symbol
_AD_ELEMENT = {
    "A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "OA": "O", "OS": "O",
    "SA": "S", "S": "S", "HD": "H", "HS": "H", "H": "H", "F": "F", "Cl": "Cl",
    "CL": "Cl", "Br": "Br", "BR": "Br", "I": "I", "P": "P", "Mg": "Mg",
    "MG": "Mg", "Zn": "Zn", "ZN": "Zn", "Ca": "Ca", "CA": "Ca", "Fe": "Fe",
    "FE": "Fe", "Mn": "Mn", "MN": "Mn", "Se": "Se", "SE": "Se",
}


STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    # protonation / tautomer variants that may already be assigned
    "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN", "TYM",
}

# Residues that mean "we could not identify this density".  Leaving them in a
# receptor is not harmless: PDBFixer has no template for UNK, so it either
# crashes or silently builds nonsense, and an UNL left in the pocket means the
# docking box was partly occupied by an unknown ligand.
JUNK_RESIDUES = {"UNK", "UNL", "UNX", "DUM", "ACE", "NME", "NH2"}


def pdbqt_to_pdb(pdbqt_path: Path, pdb_path: Path, keep_hydrogens=False,
                 drop_nonstandard=True, report=None) -> Path:
    """
    Convert a receptor .pdbqt back to a plain .pdb.

    A .pdbqt line is a PDB line with the occupancy/B-factor columns reused and
    two extra fields (partial charge, AutoDock type) appended.  Truncating at
    column 66 and re-deriving the element from the AD type recovers a valid
    PDB record.  Non-polar hydrogens were merged away during receptor prep, so
    by default we drop the remaining polar hydrogens too and let PDBFixer
    rebuild a consistent, pH-correct set.
    """
    out = []
    dropped = {}
    renamed_chains = 0
    fallback_chain = "Z"
    for line in pdbqt_path.read_text(errors="replace").splitlines():
        rec = line[:6]
        if rec not in ("ATOM  ", "HETATM"):
            continue
        resname = line[17:20].strip().upper()
        if drop_nonstandard and (resname in JUNK_RESIDUES or resname not in STANDARD_AA):
            dropped[resname] = dropped.get(resname, 0) + 1
            continue
        if line[21] == " ":
            line = line[:21] + fallback_chain + line[22:]
            renamed_chains += 1
        tail = line[66:].split()
        adtype = tail[-1] if tail else ""
        element = _AD_ELEMENT.get(adtype, "")
        if not element:
            # fall back to the atom-name heuristic
            name = line[12:16].strip()
            element = (name[0] if name and not name[0].isdigit() else
                       (name[1] if len(name) > 1 else "C"))
        if element == "H" and not keep_hydrogens:
            continue
        base = line[:66]
        if len(base) < 66:
            base = base.ljust(66)
        out.append(f"{base}          {element:>2}")
    out.append("END")
    pdb_path.parent.mkdir(parents=True, exist_ok=True)
    pdb_path.write_text("\n".join(out) + "\n")
    if report is not None:
        report["dropped_residues"] = dropped
        report["atoms_with_blank_chain_relabelled"] = renamed_chains
    return pdb_path


def prepare_receptor(pdbqt_path: Path, workdir: Path, ph=7.4, add_missing_loops=False,
                     force=False) -> Path:
    """
    Full receptor prep:  pdbqt -> pdb -> PDBFixer (missing heavy atoms, caps,
    protonation at `ph`) -> `<receptor>_prepared.pdb`.

    Returns the path to the prepared PDB.  Cached: a second call is a no-op.
    """
    require_core()
    from pdbfixer import PDBFixer

    workdir.mkdir(parents=True, exist_ok=True)
    stem = pdbqt_path.stem
    raw = workdir / f"{stem}_raw.pdb"
    prepared = workdir / f"{stem}_prepared.pdb"
    report = workdir / f"{stem}_prep.json"
    if prepared.exists() and not force:
        return prepared

    clean_report = {}
    pdbqt_to_pdb(pdbqt_path, raw, report=clean_report)

    # Some receptors come out of the PDB -> PDBQT conversion with several real
    # chains collapsed under one letter, each numbering its residues from 1.
    # A reader then merges, say, segment 1's residue 8 with segment 2's
    # residue 8 into one record carrying both side chains, PDBFixer "repairs"
    # the chimera, and the force field refuses the result with a message about
    # missing hydrogens that has nothing to do with hydrogens. Atom order still
    # carries the structure: every residue starts at its backbone nitrogen and
    # a chain break is a C-N distance far past a peptide bond. Repair before
    # PDBFixer sees the file, and only when the file is actually broken, so
    # healthy receptors keep their deposited numbering.
    from residue_names import looks_broken, resegment_pdb, drop_isolated_residues
    if looks_broken(raw):
        clean_report["resegmented"] = resegment_pdb(raw)
    # A lone residue with no peptide bond at either end is a crystallographic
    # scrap that no protein force field has a template for, and one of them is
    # enough to make the whole system unparameterisable.
    orphans = drop_isolated_residues(raw)
    if orphans:
        clean_report["isolated_residues_dropped"] = orphans

    fixer = PDBFixer(filename=str(raw))
    fixer.findMissingResidues()
    missing_res = dict(fixer.missingResidues)
    if not add_missing_loops:
        # Only rebuild internal gaps if explicitly asked; modelling a 12-residue
        # terminal tail de novo adds noise, not information.
        fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    nonstd = [(str(r), n) for r, n in fixer.nonstandardResidues]
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingAtoms()
    n_missing_atoms = sum(len(v) for v in fixer.missingAtoms.values())
    n_missing_term = sum(len(v) for v in fixer.missingTerminals.values())
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(ph)

    with open(prepared, "w") as fh:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)

    chains = [c.id for c in fixer.topology.chains()]
    report.write_text(json.dumps({
        "source_pdbqt": str(pdbqt_path),
        "ph": ph,
        "chains": chains,
        "n_residues": fixer.topology.getNumResidues(),
        "n_atoms": fixer.topology.getNumAtoms(),
        "missing_residue_gaps_detected": {str(k): len(v) for k, v in missing_res.items()},
        "missing_loops_rebuilt": bool(add_missing_loops),
        "missing_heavy_atoms_rebuilt": n_missing_atoms,
        "missing_terminal_atoms_rebuilt": n_missing_term,
        "nonstandard_residues": nonstd,
        **clean_report,
    }, indent=2))
    return prepared


# ----------------------------------------------------------------------------
# Ligand preparation:  docked .pdbqt pose + reference SMILES -> correct 3-D mol
# ----------------------------------------------------------------------------
#
# A .pdbqt pose has correct heavy-atom coordinates but no bond orders, no
# formal charges and no hydrogens.  Reading it directly gives a molecule that
# is chemically wrong.  The fix is to take the *chemistry* from the vendor /
# ZINC SMILES and the *geometry* from the pose, joined by a maximum common
# substructure match.  This is the same strategy as MD3 but packaged so the
# corrected molecule is saved, not just consumed.


def _fix_nitrogen_valency(mol):
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 7 and atom.GetExplicitValence() == 4 and atom.GetFormalCharge() == 0:
            atom.SetFormalCharge(1)
    Chem.SanitizeMol(mol)
    return mol


def mol_from_smiles_robust(smiles: str):
    """Parse SMILES, auto-repairing the common 4-coordinate-neutral-N case."""
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        raise ValueError(f"RDKit cannot parse SMILES: {smiles!r}")
    note = None
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        mol = _fix_nitrogen_valency(mol)
        note = "protonated-amine valency auto-repaired (+1 formal charge)"
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    if len(frags) > 1:
        mol = max(frags, key=lambda m: m.GetNumAtoms())
        Chem.SanitizeMol(mol)
        note = (note + "; " if note else "") + "counter-ion stripped"
    return mol, note


def pose_mol_from_pdbqt(pdbqt_path: Path, model=1):
    """
    Read heavy-atom coordinates of one MODEL out of a docked .pdbqt without
    trusting its connectivity.  Returns an RDKit mol with no bond orders.
    """
    lines = []
    current = 0
    started = False
    for line in pdbqt_path.read_text(errors="replace").splitlines():
        if line.startswith("MODEL"):
            current += 1
            started = (current == model)
            continue
        if line.startswith("ENDMDL"):
            if started:
                break
            continue
        if line[:6] in ("ATOM  ", "HETATM"):
            if current == 0 or started:
                tail = line[66:].split()
                adtype = tail[-1] if tail else ""
                el = _AD_ELEMENT.get(adtype, "")
                if el == "H":
                    continue
                if not el:
                    nm = line[12:16].strip()
                    el = nm[0] if nm else "C"
                base = line[:66]
                if len(base) < 66:
                    base = base.ljust(66)
                lines.append(f"{base}          {el:>2}")
    if not lines:
        raise ValueError(f"no atoms parsed from {pdbqt_path} model {model}")
    block = "\n".join(lines) + "\nEND\n"
    # proximityBonding is essential: a .pdbqt carries no CONECT records, and a
    # molecule with no bonds has no connected substructure for the MCS search
    # to match, so the alignment would silently collapse to a single atom.
    mol = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=True, proximityBonding=True)
    if mol is None:
        raise ValueError(f"RDKit could not read coordinates from {pdbqt_path}")
    return mol


# ----------------------------------------------------------------------------
# Protonation state at physiological pH
# ----------------------------------------------------------------------------
#
# Vendor and ZINC SMILES are usually written as the neutral species.  That is
# wrong for this target: the whole mechanism of PYR/PYL activation starts with
# an *anionic* anchor forming a salt bridge to the invariant Lys59, and ABA's
# carboxylate (pKa ~4.8) is >99.5% ionised at pH 7.4.  Simulating the neutral
# acid would delete the single most important interaction in the complex.
#
# These transformations cover the groups that actually occur in this hit list
# and are deliberately conservative: anilines, amides, sulfonamides adjacent to
# aryl groups and aromatic nitrogens are left alone because their pKa straddles
# physiological pH or sits well outside it.

_IONISE_ACIDS = [
    ("carboxylic acid", "[CX3](=O)[OX2H1]", "[CX3](=O)[O-]"),
    ("sulfonic acid", "[SX4](=O)(=O)[OX2H1]", "[SX4](=O)(=O)[O-]"),
    ("phosphonic acid", "[PX4](=O)([OX2H1])", "[PX4](=O)([O-])"),
    ("1H-tetrazole", "[nH]1nnnc1", "[n-]1nnnc1"),
    ("acyl sulfonamide", "[CX3](=O)[NX3H1][SX4](=O)(=O)", "[CX3](=O)[NX3-][SX4](=O)(=O)"),
]

_PROTONATE_BASES = [
    # aliphatic amines only: N must be sp3, not bonded to any sp2 carbon or
    # aromatic ring, and not already charged.
    ("aliphatic amine", "[NX3;H2,H1,H0;!$(N[#6]=[*]);!$(N[a]);!$(N[SX4]);!$(N=*);!$([N+])]([#6])"),
]


def adjust_protonation(mol, ph=7.4, verbose_notes=None):
    """
    Return (mol, notes) with the dominant microspecies at `ph`.

    Only pH 7.4 is implemented; the argument exists so callers can record the
    assumption.  Acidic groups are deprotonated, aliphatic amines protonated.
    """
    notes = []
    mol = Chem.RWMol(mol)
    Chem.SanitizeMol(mol)

    for label, smarts_from, _smarts_to in _IONISE_ACIDS:
        patt = Chem.MolFromSmarts(smarts_from)
        if patt is None:
            continue
        hits = mol.GetSubstructMatches(patt)
        n = 0
        for hit in hits:
            # the acidic O/N is the one carrying the hydrogen
            for idx in hit:
                atom = mol.GetAtomWithIdx(idx)
                if atom.GetSymbol() in ("O", "N") and atom.GetTotalNumHs() >= 1 \
                        and atom.GetFormalCharge() == 0:
                    atom.SetFormalCharge(-1)
                    atom.SetNumExplicitHs(max(0, atom.GetTotalNumHs() - 1))
                    atom.SetNoImplicit(True)
                    n += 1
                    break
        if n:
            notes.append(f"deprotonated {n} x {label} (pH {ph})")

    for label, smarts in _PROTONATE_BASES:
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            continue
        seen = set()
        n = 0
        for hit in mol.GetSubstructMatches(patt):
            idx = hit[0]
            if idx in seen:
                continue
            atom = mol.GetAtomWithIdx(idx)
            if atom.GetSymbol() != "N" or atom.GetFormalCharge() != 0:
                continue
            if atom.GetTotalValence() >= 4:
                continue
            atom.SetFormalCharge(1)
            atom.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
            atom.SetNoImplicit(True)
            seen.add(idx)
            n += 1
        if n:
            notes.append(f"protonated {n} x {label} (pH {ph})")

    out = mol.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception as exc:
        return Chem.MolFromSmiles(Chem.MolToSmiles(mol)), [f"protonation skipped: {exc}"]
    if verbose_notes is not None:
        verbose_notes.extend(notes)
    return out, notes


def build_posed_ligand(smiles: str, pdbqt_path: Path, model=1, seed=0xA17A, ph=7.4):
    """
    Produce a fully-specified 3-D ligand that sits in the docked pose.

    Returns (mol_with_H, notes:list[str]).
    """
    require_core()
    ref, note = mol_from_smiles_robust(smiles)
    notes = [note] if note else []

    if ph is not None:
        ref, pnotes = adjust_protonation(ref, ph=ph)
        notes.extend(pnotes)

    ref = Chem.AddHs(ref)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(ref, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(ref, params) != 0:
            raise ValueError("3-D embedding failed")
    try:
        AllChem.MMFFOptimizeMolecule(ref, maxIters=500)
    except Exception:
        AllChem.UFFOptimizeMolecule(ref, maxIters=500)

    pose = pose_mol_from_pdbqt(pdbqt_path, model=model)

    mcs = rdFMCS.FindMCS(
        [ref, pose],
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        matchValences=False,
        ringMatchesRingOnly=False,
        completeRingsOnly=False,
        timeout=20,
    )
    patt = Chem.MolFromSmarts(mcs.smartsString)
    if patt is None:
        raise ValueError("no common substructure between SMILES and pose")

    ref_match = ref.GetSubstructMatch(patt, useChirality=True)
    pose_match = pose.GetSubstructMatch(patt, useChirality=True)
    if not ref_match or not pose_match:
        ref_match = ref.GetSubstructMatch(patt, useChirality=False)
        pose_match = pose.GetSubstructMatch(patt, useChirality=False)
        if ref_match and pose_match:
            notes.append("stereocentre mismatch: aligned ignoring chirality")
        else:
            raise ValueError("MCS matched neither reference nor pose")

    n_heavy = ref.GetNumHeavyAtoms()
    coverage = len(ref_match) / n_heavy if n_heavy else 0.0
    if len(ref_match) < n_heavy:
        notes.append(f"pose covers {len(ref_match)}/{n_heavy} heavy atoms "
                     f"({coverage:.0%}); remainder rebuilt by constrained minimisation")
    if coverage < 0.6:
        raise ValueError(f"pose covers only {coverage:.0%} of the heavy atoms; "
                         "SMILES and docked structure probably disagree")

    # Transplant the docked geometry atom-for-atom.  A rigid-body AlignMol
    # cannot reproduce the pose's torsions -- it would leave 1-3 A of residual
    # error and hand the simulation a conformer the docking never generated --
    # so the matched heavy atoms are *set* to the pose coordinates instead.
    ref_conf = ref.GetConformer()
    pose_conf = pose.GetConformer()
    fixed = []
    for ri, pi in zip(ref_match, pose_match):
        ref_conf.SetAtomPosition(ri, pose_conf.GetAtomPosition(pi))
        fixed.append(ri)

    # Relax everything that was not pinned (hydrogens, any unmatched heavy
    # atoms) while holding the docked frame rigid.
    try:
        props = AllChem.MMFFGetMoleculeProperties(ref)
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(ref, props)
        else:
            ff = AllChem.UFFGetMoleculeForceField(ref)
        for idx in fixed:
            ff.AddFixedPoint(idx)
        ff.Initialize()
        ff.Minimize(maxIts=2000)
    except Exception as exc:
        notes.append(f"constrained relaxation skipped ({exc})")

    # Residual error of the pinned frame against the pose: should be ~0.
    dev = []
    for ri, pi in zip(ref_match, pose_match):
        a = np.array(list(ref_conf.GetAtomPosition(ri)))
        b = np.array(list(pose_conf.GetAtomPosition(pi)))
        dev.append(float(np.linalg.norm(a - b)))
    rmsd = float(np.sqrt(np.mean(np.square(dev)))) if dev else float("nan")
    notes.append(f"pose fidelity RMSD {rmsd:.3f} A over {len(ref_match)} matched heavy atoms")
    if rmsd > 0.15:
        notes.append("WARNING: pose fidelity worse than 0.15 A -- inspect this system")

    return ref, notes


def write_ligand_files(mol, out_prefix: Path):
    """Save the posed ligand as .sdf (chemistry + coords) and .pdb (for OpenMM)."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    sdf = out_prefix.with_suffix(".sdf")
    w = Chem.SDWriter(str(sdf))
    w.write(mol)
    w.close()
    pdb = out_prefix.with_suffix(".pdb")
    Chem.MolToPDBFile(mol, str(pdb), flavor=4)
    return sdf, pdb


# ----------------------------------------------------------------------------
# Force fields
# ----------------------------------------------------------------------------

DEFAULT_SMIRNOFF = "openff-2.2.0.offxml"
PROTEIN_FF = ["amber14/protein.ff14SB.xml"]
WATER_FF = "amber14/tip3p.xml"


def openff_molecule(mol, charge_method="gasteiger"):
    """RDKit mol -> OpenFF Molecule with partial charges assigned."""
    require_core()
    from openff.toolkit import Molecule

    off = Molecule.from_rdkit(mol, allow_undefined_stereo=True)
    # AM1-BCC needs AmberTools or OpenEye, neither of which installs on
    # Windows; Gasteiger is the honest fallback and is documented as such in
    # every report this pipeline emits.
    off.assign_partial_charges(partial_charge_method=charge_method)
    return off


def make_forcefield(off_mols, implicit=False, smirnoff=DEFAULT_SMIRNOFF):
    """
    Build an OpenMM ForceField that knows ff14SB, TIP3P and the given ligands.
    """
    require_core()
    from openmmforcefields.generators import SMIRNOFFTemplateGenerator

    gen = SMIRNOFFTemplateGenerator(molecules=list(off_mols), forcefield=smirnoff)
    files = list(PROTEIN_FF)
    if not implicit:
        files.append(WATER_FF)
    ff = app.ForceField(*files)
    ff.registerTemplateGenerator(gen.generator)
    return ff


# ----------------------------------------------------------------------------
# Implicit solvent (GB-OBC2) built directly on an OpenMM System
# ----------------------------------------------------------------------------

# mbondi radii (nm) and OBC scale factors, as used by AmberTools/MMPBSA.py.
_MBONDI_RADIUS = {
    "H": 0.120, "C": 0.170, "N": 0.155, "O": 0.150, "F": 0.150, "P": 0.185,
    "S": 0.180, "Cl": 0.170, "Br": 0.185, "I": 0.198, "Na": 0.133, "Mg": 0.100,
    "K": 0.176, "Ca": 0.100, "Zn": 0.110, "Se": 0.190, "B": 0.180,
}
_OBC_SCALE = {
    "H": 0.85, "C": 0.72, "N": 0.79, "O": 0.85, "F": 0.88, "P": 0.86,
    "S": 0.96, "Cl": 0.80, "Br": 0.80, "I": 0.80, "Se": 0.80,
}


def add_gbsa_obc(system, topology, solvent_dielectric=78.5, solute_dielectric=1.0,
                 surface_area_energy=2.25936):
    """
    Attach an OBC2 generalised-Born term (with an SA term) to an existing
    System, taking charges from its NonbondedForce and radii from the mbondi
    set.  Hydrogens bonded to N get the mbondi H-on-N radius of 1.3 A.

    `surface_area_energy` is in kJ/mol/nm^2 and corresponds to the usual
    0.0054 kcal/mol/A^2 nonpolar surface tension.
    """
    require_core()
    nb = None
    for i in range(system.getNumForces()):
        f = system.getForce(i)
        if isinstance(f, openmm.NonbondedForce):
            nb = f
            break
    if nb is None:
        raise RuntimeError("System has no NonbondedForce; cannot derive charges")

    atoms = list(topology.atoms())
    # which hydrogens hang off nitrogen (mbondi convention)
    h_on_n = set()
    for bond in topology.bonds():
        a, b = bond.atom1, bond.atom2
        for h, heavy in ((a, b), (b, a)):
            if h.element is not None and h.element.symbol == "H" and \
               heavy.element is not None and heavy.element.symbol == "N":
                h_on_n.add(h.index)

    gb = openmm.GBSAOBCForce()
    gb.setSolventDielectric(solvent_dielectric)
    gb.setSoluteDielectric(solute_dielectric)
    gb.setSurfaceAreaEnergy(surface_area_energy)
    gb.setNonbondedMethod(openmm.GBSAOBCForce.NoCutoff)

    for i in range(system.getNumParticles()):
        charge, _sigma, _eps = nb.getParticleParameters(i)
        sym = "C"
        if i < len(atoms) and atoms[i].element is not None:
            sym = atoms[i].element.symbol
        radius = _MBONDI_RADIUS.get(sym, 0.150)
        if sym == "H" and i in h_on_n:
            radius = 0.130
        scale = _OBC_SCALE.get(sym, 0.80)
        gb.addParticle(charge, radius, scale)

    system.addForce(gb)
    return gb


# ----------------------------------------------------------------------------
# System assembly
# ----------------------------------------------------------------------------


@dataclass
class SystemSpec:
    ligand: str
    receptor: str
    complex_pdb: str
    ligand_sdf: str
    ligand_pdb: str
    receptor_pdb: str
    n_protein_atoms: int
    n_ligand_atoms: int
    ligand_formal_charge: int
    ligand_smiles: str
    notes: list

    def save(self, path: Path):
        Path(path).write_text(json.dumps(asdict(self), indent=2))


def merge_complex(receptor_pdb: Path, ligand_pdb: Path, out_pdb: Path,
                  ligand_resname="LIG"):
    """
    Concatenate a prepared receptor and a posed ligand into one Modeller
    topology and write it out.  The ligand becomes its own chain so that
    downstream selections ('resname LIG') are unambiguous.
    """
    require_core()
    rec = app.PDBFile(str(receptor_pdb))
    lig = app.PDBFile(str(ligand_pdb))

    # rename ligand residue(s)
    for res in lig.topology.residues():
        res.name = ligand_resname

    model = app.Modeller(rec.topology, rec.positions)
    model.add(lig.topology, lig.positions)

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    with open(out_pdb, "w") as fh:
        app.PDBFile.writeFile(model.topology, model.positions, fh, keepIds=True)
    return model, rec.topology.getNumAtoms(), lig.topology.getNumAtoms()


def ligand_indices(topology, resname="LIG"):
    return [a.index for a in topology.atoms() if a.residue.name == resname]


def protein_indices(topology, resname="LIG"):
    skip = {resname, "HOH", "WAT", "NA", "CL", "Na+", "Cl-"}
    return [a.index for a in topology.atoms() if a.residue.name not in skip]


# ----------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------


def kjmol(q):
    return q.value_in_unit(unit.kilojoule_per_mole)


def kcalmol(q):
    return q.value_in_unit(unit.kilocalorie_per_mole)


KJ_PER_KCAL = 4.184


def human_time(seconds: float) -> str:
    seconds = int(seconds)
    h, rem = divmod(seconds, 3600)
    m, s = divmod(rem, 60)
    if h:
        return f"{h}h{m:02d}m"
    if m:
        return f"{m}m{s:02d}s"
    return f"{s}s"


class Cache:
    """Dead-simple resumable key/value cache backed by a JSON file."""

    def __init__(self, path: Path):
        self.path = Path(path)
        self.data = {}
        if self.path.exists():
            try:
                self.data = json.loads(self.path.read_text())
            except Exception:
                self.data = {}

    def get(self, key, default=None):
        return self.data.get(key, default)

    def set(self, key, value):
        self.data[key] = value
        self.flush()

    def done(self, key):
        return bool(self.data.get(key, {}).get("status") == "done")

    def flush(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.data, indent=2))
        os.replace(tmp, self.path)
