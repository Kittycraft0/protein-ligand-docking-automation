#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
MD4_prepare_systems.py -- turn docked poses into simulation-ready complexes.

Stage 4 of the molecular-dynamics arm.  MD1 collected the poses, MD2 ordered
them by cost, MD3 proved that the ligand chemistry can be reconstructed.  This
stage does the thing none of them did: it builds an actual protein-ligand
complex that an MD engine will accept.

For every (ligand, receptor) pair found under Molecular_Dynamics/ligands it:

  1. rebuilds the receptor from its docking .pdbqt -- back to PDB, missing
     heavy atoms replaced, hydrogens added at pH 7.4 (PDBFixer),
  2. rebuilds the ligand with correct bond orders, formal charges and
     hydrogens by transplanting the docked heavy-atom geometry onto a
     SMILES-derived molecule via maximum-common-substructure matching,
  3. writes receptor + ligand as one complex.pdb plus a spec.json recording
     every repair that was applied, so the provenance of each system is
     auditable.

Nothing here runs dynamics; that is MD5 (implicit) and MD6 (explicit).

Usage
-----
  python md/MD4_prepare_systems.py                      # everything
  python md/MD4_prepare_systems.py --receptors PYR1_3K3K2_DOCK
  python md/MD4_prepare_systems.py --limit 3 --force
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import md_common as mdc  # noqa: E402

ROOT = HERE.parent
MD_DIR = ROOT / "Molecular_Dynamics"
LIG_DIR = MD_DIR / "ligands"
PROT_DIR = MD_DIR / "proteins"
SYS_DIR = MD_DIR / "systems"
PREP_DIR = MD_DIR / "prepared_receptors"
CACHE = MD_DIR / "caches" / "MD4_prepare_cache.json"

ABA_SMILES = r"OC(=O)/C=C(C)/C=C/[C@@]1(O)C(C)=CC(=O)CC1(C)C"

PRICING_CANDIDATES = [
    ROOT / "pricingfinder" / "MASTER_PRICING_SORTED_UNCULLED.csv",
    ROOT / "pricingfinder" / "MASTER_PRICING_SORTED.csv",
    ROOT.parent / "docking-files" / "results-12-12-2025 pricing" / "MASTER_OMNI_PRICING.csv",
]


#   The vendor pricing tables use Original_ID / Ligand_SMILES; the triage
#   tables from analysis/aba_triage.py use ligand / smiles and cover hits that
#   no vendor quoted.  Accept both so a candidate never drops out of the
#   campaign merely because nobody sells it yet.
_ID_COLUMNS = ("Original_ID", "ligand", "Ligand", "ligand_id", "id")
_SMILES_COLUMNS = ("Ligand_SMILES", "smiles_canonical", "smiles", "SMILES")


def load_smiles_map(extra_csvs=()):
    """ligand key -> SMILES, from pricing and/or triage tables, plus ABA."""
    out = {}
    for path in list(PRICING_CANDIDATES) + [Path(p) for p in extra_csvs]:
        if not path.exists():
            continue
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            reader = csv.DictReader(fh)
            cols = reader.fieldnames or []
            id_col = next((c for c in _ID_COLUMNS if c in cols), None)
            smi_col = next((c for c in _SMILES_COLUMNS if c in cols), None)
            if not id_col or not smi_col:
                print(f"  [warn] {path.name}: no id/SMILES columns recognised "
                      f"(saw {cols[:6]})")
                continue
            n = 0
            for row in reader:
                key = mdc.canonical_ligand_key(row.get(id_col, ""))
                smi = (row.get(smi_col) or "").strip()
                if key and smi and key not in out:
                    out[key] = smi
                    n += 1
            if n:
                print(f"  {path.name}: {n} structures ({id_col} / {smi_col})")
    out["ligand_ABA"] = ABA_SMILES
    out["docked_ligand_ABA"] = ABA_SMILES
    return out


def discover_pairs(receptors_filter=None, ligands_filter=None):
    """
    Walk Molecular_Dynamics/ligands and yield
      (ligand_folder_name, receptor_name, pose_pdbqt_path)
    """
    pairs = []
    if not LIG_DIR.exists():
        return pairs
    order_file = MD_DIR / "execution_order.txt"
    if order_file.exists():
        order = [l.strip() for l in order_file.read_text().splitlines() if l.strip()]
    else:
        order = sorted(p.name for p in LIG_DIR.iterdir() if p.is_dir())

    for folder_name in order:
        folder = LIG_DIR / folder_name
        if not folder.is_dir():
            continue
        if ligands_filter and not any(f in folder_name for f in ligands_filter):
            continue
        for pdbqt in sorted(folder.glob("*.pdbqt")):
            _lig_part, receptor = mdc.parse_pose_filename(pdbqt.stem)
            if receptor is None:
                continue
            if receptors_filter and receptor not in receptors_filter:
                continue
            pairs.append((folder_name, receptor, pdbqt))
    return pairs


def resolve_smiles(folder_name, pose_path, smiles_map):
    key = mdc.canonical_ligand_key(folder_name)
    if key in smiles_map:
        return smiles_map[key], key
    if "ABA" in folder_name.upper():
        return ABA_SMILES, "ligand_ABA"
    m = re.search(r"([A-Z]{6}\.xaa_\d+)", pose_path.name)
    if m and m.group(1) in smiles_map:
        return smiles_map[m.group(1)], m.group(1)
    return None, key


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--receptors", nargs="*", default=None,
                    help="only these receptor names (e.g. PYR1_3K3K2_DOCK)")
    ap.add_argument("--ligands", nargs="*", default=None,
                    help="only ligand folders containing these substrings")
    ap.add_argument("--limit", type=int, default=0, help="stop after N systems")
    ap.add_argument("--ph", type=float, default=7.4,
                    help="protonation pH for the receptor (default 7.4)")
    ap.add_argument("--model", type=int, default=1,
                    help="which MODEL of the docked pose to use (default 1 = best)")
    ap.add_argument("--smiles-csv", nargs="*", default=[],
                    help="additional CSVs with Original_ID / Ligand_SMILES columns")
    ap.add_argument("--force", action="store_true", help="rebuild even if cached")
    ap.add_argument("--rebuild-loops", action="store_true",
                    help="let PDBFixer model missing loops as well as missing atoms")
    args = ap.parse_args()

    mdc.require_core()

    smiles_map = load_smiles_map(args.smiles_csv)
    pairs = discover_pairs(args.receptors, args.ligands)
    if not pairs:
        print("[ERROR] no (ligand, receptor) pairs found under "
              f"{LIG_DIR}. Run MD1/MD2 first.")
        return 1

    print(f"Found {len(pairs)} docked (ligand, receptor) pairs.")
    print(f"SMILES available for {len(smiles_map)} ligand keys.")
    SYS_DIR.mkdir(parents=True, exist_ok=True)
    cache = mdc.Cache(CACHE)

    # --- receptors first (expensive, shared) ------------------------------
    receptors = sorted({r for _, r, _ in pairs})
    prepared = {}
    for rec in receptors:
        src = PROT_DIR / f"{rec}.pdbqt"
        if not src.exists():
            alt = ROOT / "dock" / "proteins" / f"{rec}.pdbqt"
            src = alt if alt.exists() else src
        if not src.exists():
            print(f"  [warn] receptor {rec}: no .pdbqt found, skipping")
            continue
        t0 = time.time()
        try:
            prepared[rec] = mdc.prepare_receptor(src, PREP_DIR, ph=args.ph,
                                                 add_missing_loops=args.rebuild_loops,
                                                 force=args.force)
            info = json.loads((PREP_DIR / f"{rec}_prep.json").read_text())
            print(f"  receptor {rec}: {info['n_residues']} residues, "
                  f"{info['n_atoms']} atoms, chains {','.join(info['chains'])}, "
                  f"{info['missing_heavy_atoms_rebuilt']} heavy atoms rebuilt "
                  f"({mdc.human_time(time.time()-t0)})")
        except Exception as exc:
            print(f"  [FAIL] receptor {rec}: {exc}")

    # --- then each complex -------------------------------------------------
    n_ok = n_skip = n_fail = 0
    t_start = time.time()
    for i, (folder_name, receptor, pose) in enumerate(pairs, 1):
        tag = f"{folder_name}__{receptor}"
        outdir = SYS_DIR / tag
        spec_path = outdir / "spec.json"

        if spec_path.exists() and not args.force:
            n_skip += 1
            continue
        if receptor not in prepared:
            n_fail += 1
            continue

        print(f"[{i}/{len(pairs)}] {tag}")
        smiles, key = resolve_smiles(folder_name, pose, smiles_map)
        if not smiles:
            print(f"    [FAIL] no SMILES for key '{key}'")
            cache.set(tag, {"status": "fail", "reason": f"no SMILES for {key}"})
            n_fail += 1
            continue

        try:
            mol, notes = mdc.build_posed_ligand(smiles, pose, model=args.model)
            outdir.mkdir(parents=True, exist_ok=True)
            sdf, ligpdb = mdc.write_ligand_files(mol, outdir / "ligand")
            model_obj, n_prot, n_lig = mdc.merge_complex(
                prepared[receptor], ligpdb, outdir / "complex.pdb")

            from rdkit import Chem
            spec = mdc.SystemSpec(
                ligand=folder_name,
                receptor=receptor,
                complex_pdb=str((outdir / "complex.pdb").relative_to(ROOT)),
                ligand_sdf=str(sdf.relative_to(ROOT)),
                ligand_pdb=str(ligpdb.relative_to(ROOT)),
                receptor_pdb=str(prepared[receptor].relative_to(ROOT)),
                n_protein_atoms=n_prot,
                n_ligand_atoms=n_lig,
                ligand_formal_charge=Chem.GetFormalCharge(mol),
                ligand_smiles=Chem.MolToSmiles(Chem.RemoveHs(mol)),
                notes=notes,
            )
            spec.save(spec_path)
            print(f"    ok: {n_prot} protein + {n_lig} ligand atoms, "
                  f"charge {spec.ligand_formal_charge:+d}")
            for n in notes:
                print(f"       - {n}")
            cache.set(tag, {"status": "done"})
            n_ok += 1
        except Exception as exc:
            print(f"    [FAIL] {type(exc).__name__}: {exc}")
            cache.set(tag, {"status": "fail", "reason": str(exc)})
            n_fail += 1

        if args.limit and n_ok >= args.limit:
            print(f"\n--limit {args.limit} reached.")
            break

    print(f"\nPrepared {n_ok} new systems, skipped {n_skip} already present, "
          f"{n_fail} failed, in {mdc.human_time(time.time()-t_start)}.")
    print(f"Systems live in {SYS_DIR}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
