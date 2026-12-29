#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
MD1b_queue_from_triage.py -- put the *promising* compounds into the MD queue.

The original MD1/MD2 pair fills Molecular_Dynamics/ligands from whatever
happened to be in dock/results and orders it by vendor price.  That answers
"what can I buy today", which is a real question, but it is not the same
question as "what should I simulate".  Price-first ordering put sixteen cheap
amines into the queue and left every carboxylic-acid hit -- the only chemotype
with a plausible route to receptor activation -- out of it entirely.

This script closes that loop.  It reads the ranked candidate table produced by
`analysis/aba_triage.py`, finds each candidate's docked poses in an archived
results tree, and copies them into Molecular_Dynamics/ligands so MD4 can pick
them up.  The existing price-ranked entries are kept: the two sets answer
different questions and both belong in the campaign.

Usage
-----
  python md/MD1b_queue_from_triage.py --ranked reports/trial4/candidates_ranked.csv \
      --results ../docking-files/results-12-12-2025-run3trial4 --top 12
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import md_common as mdc  # noqa: E402

ROOT = HERE.parent
MD_DIR = ROOT / "Molecular_Dynamics"
LIG_DIR = MD_DIR / "ligands"

PRIMARY_PANEL = [
    "PYR1_3K3K2_DOCK",
    "PYL1_3JRS2-1_DOCK",
    "PYL2_3KDI2_DOCK",
    "PYL3_4DS82_DOCK",
    "PYL5_4JDL2_DOCK",
]


def folder_name_for(ligand_key: str) -> str:
    """'DEABMM.xaa_082' -> 'DEABMM082', matching MD1's convention."""
    m = re.match(r"^([A-Z]{6})\.xaa_(\d+)$", ligand_key)
    return f"{m.group(1)}{m.group(2)}" if m else ligand_key.replace(".", "_")


def find_poses(results_root: Path, ligand_key: str, receptors):
    """Locate <ligand>_model0_vs_<receptor>.pdbqt under results/docked_ligands."""
    docked = results_root / "results" / "docked_ligands"
    if not docked.exists():
        docked = results_root / "docked_ligands"
    if not docked.exists():
        return []
    tranche = ligand_key.split(".")[0]
    candidates = [docked / f"docked_{tranche}", docked / f"docked_{ligand_key}",
                  docked / f"docked_{ligand_key}_model0"]
    found = []
    for folder in candidates:
        if not folder.is_dir():
            continue
        for p in folder.glob(f"{re.escape(ligand_key).replace(chr(92), '')}*_vs_*.pdbqt"):
            _lig, rec = mdc.parse_pose_filename(p.stem)
            if rec and (not receptors or rec in receptors):
                found.append(p)
    # de-duplicate by (receptor)
    seen = {}
    for p in found:
        _lig, rec = mdc.parse_pose_filename(p.stem)
        seen.setdefault(rec, p)
    return list(seen.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ranked", required=True, help="candidates_ranked.csv from aba_triage.py")
    ap.add_argument("--results", required=True, help="archived results tree with docked poses")
    ap.add_argument("--top", type=int, default=12, help="how many candidates to queue")
    ap.add_argument("--names", nargs="*", default=None,
                    help="queue these ligands by name instead of taking the top N. "
                         "Accepts either the triage key ('CEABMM.xaa_094'), the MD "
                         "folder name ('CEABMM094') or a ZINC id, and ignores --top. "
                         "Use it to simulate a specific set -- the purchasable "
                         "compounds, say -- rather than the highest-ranked ones.")
    ap.add_argument("--receptors", nargs="*", default=PRIMARY_PANEL,
                    help="receptor structures to queue (default: one per paralogue)")
    ap.add_argument("--all-receptors", action="store_true",
                    help="queue every receptor present, not just the primary panel")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    ranked = Path(args.ranked)
    if not ranked.exists():
        print(f"[ERROR] {ranked} not found; run analysis/aba_triage.py first.")
        return 1
    results_root = Path(args.results)
    receptors = None if args.all_receptors else set(args.receptors)

    with open(ranked, "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if args.names:
        wanted = {n.strip() for n in args.names if n.strip()}
        folders = {folder_name_for(n) for n in wanted}
        picked, seen_keys = [], set()
        for r in rows:
            key = r["ligand"]
            if key in seen_keys:
                continue
            if (key in wanted or folder_name_for(key) in folders
                    or r.get("zinc_id", "") in wanted):
                picked.append(r)
                seen_keys.add(key)
        missing = wanted - {r["ligand"] for r in picked} \
                         - {folder_name_for(r["ligand"]) for r in picked} \
                         - {r.get("zinc_id", "") for r in picked}
        for m in sorted(missing):
            print(f"  [WARN] {m} is not in {ranked.name} -- skipped")
        rows = picked
        if not rows:
            print("[ERROR] none of the requested names are in the ranked table.")
            return 1
        print(f"Queueing {len(rows)} named candidates from {ranked.name}\n")
    else:
        rows = rows[: args.top]
        if not rows:
            print("[ERROR] ranked table is empty.")
            return 1
        print(f"Queueing the top {len(rows)} triage candidates from {ranked.name}\n")
    total_poses = 0
    queued = []
    for r in rows:
        key = r["ligand"]
        folder = folder_name_for(key)
        poses = find_poses(results_root, key, receptors)
        if not poses:
            print(f"  {key:22s} -> no poses found in {results_root}")
            continue
        dest = LIG_DIR / folder
        if not args.dry_run:
            dest.mkdir(parents=True, exist_ok=True)
        for p in poses:
            if not args.dry_run:
                shutil.copy2(p, dest / p.name)
        total_poses += len(poses)
        queued.append(folder)
        score = r.get("promise_score", "?")
        anchor = r.get("pharm_anchor_class", "?")
        print(f"  {key:22s} -> {folder:14s} {len(poses)} poses "
              f"(promise {score}, anchor {anchor})")

    # refresh execution_order.txt: triage candidates first (they are the
    # scientific priority), then whatever was already queued by price.
    order_file = MD_DIR / "execution_order.txt"
    existing = []
    if order_file.exists():
        existing = [l.strip() for l in order_file.read_text().splitlines() if l.strip()]
    # always simulate the native hormone first: it is the reference every
    # other number in the campaign is measured against
    ref = [e for e in existing if "ABA" in e.upper()]
    rest = [e for e in existing if "ABA" not in e.upper() and e not in queued]
    new_order = ref + queued + rest
    if not args.dry_run:
        order_file.write_text("\n".join(new_order) + "\n")

    print(f"\n{total_poses} pose files copied into {LIG_DIR}")
    print(f"execution_order.txt now has {len(new_order)} entries "
          f"({len(ref)} reference, {len(queued)} triage, {len(rest)} price-ranked)")
    print("\nNext:  python md/MD4_prepare_systems.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
