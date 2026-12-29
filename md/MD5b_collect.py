#!/usr/bin/env python3
"""Rebuild the tier-A results table from the per-run summaries.

MD5 writes `tierA_results.csv` only when its loop finishes. A campaign of a
couple of hundred complexes does not finish in one sitting — it gets interrupted,
resumed, and extended — so the aggregate goes stale while perfectly good runs
pile up beside it. Each run writes its own `summary.json` the moment it
completes, so the table can always be rebuilt from those.

    python md/MD5b_collect.py                 # tier A
    python md/MD5b_collect.py --tier B
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

KEYS = ["tag", "ligand", "receptor", "dG_MMGBSA_mean_kcal", "dG_MMGBSA_sd_kcal",
        "dG_MMGBSA_sem_kcal", "ligand_rmsd_mean_A", "ligand_rmsd_max_A",
        "ligand_rmsd_final_A", "pose_retained", "ligand_formal_charge",
        "n_frames", "production_ns", "ns_per_day", "ligand_smiles"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", choices=["A", "B"], default="A")
    ap.add_argument("--dir", default=None, help="override the run directory")
    ap.add_argument("--out", default=None, help="override the output CSV")
    args = ap.parse_args()

    base = Path(args.dir) if args.dir else (
        ROOT / "Molecular_Dynamics" / ("tierA_implicit" if args.tier == "A"
                                       else "tierB_explicit"))
    name = "run_meta.json" if args.tier == "B" else "summary.json"
    out = Path(args.out) if args.out else base / f"tier{args.tier}_results.csv"

    rows = []
    for p in sorted(base.glob(f"*/{name}")):
        try:
            s = json.loads(p.read_text())
        except Exception as exc:
            print(f"  [warn] {p.parent.name}: {type(exc).__name__}: {exc}")
            continue
        s.setdefault("tag", p.parent.name)
        rows.append(s)

    if not rows:
        print(f"no completed tier-{args.tier} runs under {base}")
        return 0

    keys = list(KEYS)
    for r in rows:  # keep any extra fields a newer run writes
        for k in r:
            if k not in keys:
                keys.append(k)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda d: d.get("dG_MMGBSA_mean_kcal", 0.0)):
            w.writerow(r)

    held = sum(1 for r in rows if r.get("pose_retained"))
    print(f"wrote {out}  ({len(rows)} completed runs, {held} retained the docked pose)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
