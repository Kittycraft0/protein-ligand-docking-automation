#!/usr/bin/env python
"""
Cross-paralogue MD panel: does a hit hold its pose in more than one receptor?

Docking breadth (`breadth_primary`) counts paralogues where a compound scores
better than ABA. That is a static, single-pose criterion. This script asks the
dynamical version of the same question from the tier A trajectories: in how many
paralogues does the compound still occupy its docked pose after 2 ns?

Why it matters
--------------
MM-GBSA ranked `CFABMN1262` first on PYR1 3K3K at -52.4 kcal/mol. Across five
paralogues it retains the docked pose in **none** of them. `CFABMM359`, ranked
mid-pack on energy, retains it in three. A rank built on one receptor's binding
energy is not the same quantity as a rank built on dynamical persistence, and
this table is what separates them.

A caution the table cannot express
----------------------------------
Absolute MM-GBSA is **not** rigorously comparable between different receptors:
the pockets differ, the GB surface differs, and no entropy term is included.
Compare energies *down* a column (ligands within one receptor) and compare pose
retention *across* a row. The honest cross-receptor quantity here is the RMSD
and the retention count, not the kcal/mol.

Usage
-----
    python analysis/md_paralogue_panel.py
    python analysis/md_paralogue_panel.py --out reports/md/paralogue_panel.md
"""

from __future__ import annotations

import argparse
import collections
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CSV = ROOT / "Molecular_Dynamics" / "tierA_implicit" / "tierA_results.csv"

# the five primary-panel receptors, in paralogue order
PANEL = [
    ("PYR1_3K3K2_DOCK", "PYR1"),
    ("PYL1_3JRS2-1_DOCK", "PYL1"),
    ("PYL2_3KDI2_DOCK", "PYL2"),
    ("PYL3_4DS82_DOCK", "PYL3"),
    ("PYL5_4JDL2_DOCK", "PYL5"),
]


def say(text: str = "", sink: list | None = None) -> None:
    enc = sys.stdout.encoding or "utf-8"
    try:
        print(text.encode(enc, errors="replace").decode(enc, errors="replace"))
    except Exception:
        print(text.encode("ascii", errors="replace").decode("ascii"))
    if sink is not None:
        sink.append(text)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=str(DEFAULT_CSV),
                    help="tier A aggregate CSV (default Molecular_Dynamics/tierA_implicit/tierA_results.csv)")
    ap.add_argument("--rmsd-cut", type=float, default=2.5,
                    help="mean ligand RMSD below which a pose counts as retained (A)")
    ap.add_argument("--min-receptors", type=int, default=2,
                    help="only show ligands simulated against at least this many receptors")
    ap.add_argument("--out", default=None, help="write a markdown table here")
    args = ap.parse_args()

    path = Path(args.results)
    if not path.is_file():
        say(f"[ERROR] no results table at {path}")
        return 2

    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    if not rows:
        say(f"[ERROR] {path} is empty")
        return 2

    # drop anything that is not a full-length production run
    production, short = [], []
    for r in rows:
        try:
            ns = float(r.get("production_ns") or 0)
        except ValueError:
            ns = 0.0
        (production if ns >= 1.0 else short).append(r)

    by_lig: dict[str, dict[str, dict]] = collections.defaultdict(dict)
    for r in production:
        by_lig[r["ligand"]][r["receptor"]] = r

    multi = {k: v for k, v in by_lig.items() if len(v) >= args.min_receptors}

    lines: list[str] = []
    say(f"{len(production)} production trajectories "
        f"({len(short)} sub-1 ns run(s) excluded), "
        f"{len(multi)} ligands on >= {args.min_receptors} receptors", lines)
    if short:
        say(f"  excluded: {', '.join(sorted(r['tag'] for r in short))}", lines)
    say("", lines)

    say("| ligand | " + " | ".join(s for _, s in PANEL) + " | receptors | poses held |", lines)
    say("|---|" + "---|" * (len(PANEL) + 2), lines)

    ranked = sorted(
        multi.items(),
        key=lambda kv: (-sum(1 for rec, _ in PANEL
                             if rec in kv[1]
                             and float(kv[1][rec]["ligand_rmsd_mean_A"]) < args.rmsd_cut),
                        -len(kv[1])),
    )

    for lig, per_rec in ranked:
        cells, held = [], 0
        for rec, _short in PANEL:
            r = per_rec.get(rec)
            if r is None:
                cells.append("-")
                continue
            dg = float(r["dG_MMGBSA_mean_kcal"])
            rmsd = float(r["ligand_rmsd_mean_A"])
            retained = rmsd < args.rmsd_cut
            held += retained
            cell = f"{dg:.1f} / {rmsd:.1f}"
            cells.append(f"**{cell}**" if retained else cell)
        say(f"| `{lig}` | " + " | ".join(cells) + f" | {len(per_rec)} | {held} |", lines)

    say("", lines)
    say(f"Each cell is MM-GBSA (kcal/mol) / mean ligand RMSD (A). **Bold** marks a "
        f"retained pose, RMSD < {args.rmsd_cut} A.", lines)
    say("", lines)
    say("Absolute MM-GBSA is not comparable between different receptors -- different "
        "pocket, different GB surface, no entropy term. Compare energy down a column "
        "and pose retention across a row.", lines)
    say("", lines)

    full = [(lig, v) for lig, v in multi.items() if len(v) >= 3]
    if full:
        say("### Cross-paralogue spread", lines)
        say("", lines)
        say("| ligand | receptors | MM-GBSA range | spread | RMSD range | poses held |", lines)
        say("|---|---:|---|---:|---|---:|", lines)
        for lig, v in sorted(full, key=lambda kv: kv[0]):
            dgs = [float(r["dG_MMGBSA_mean_kcal"]) for r in v.values()]
            rms = [float(r["ligand_rmsd_mean_A"]) for r in v.values()]
            held = sum(1 for x in rms if x < args.rmsd_cut)
            say(f"| `{lig}` | {len(v)} | {min(dgs):.1f} to {max(dgs):.1f} | "
                f"{max(dgs) - min(dgs):.1f} | {min(rms):.1f} to {max(rms):.1f} | {held} |", lines)
        say("", lines)

    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("# Cross-paralogue MD panel\n\n"
                       "Generated by `analysis/md_paralogue_panel.py` from the tier A "
                       "aggregate. Pose retention across paralogues, which is the "
                       "dynamical counterpart of the docking breadth term.\n\n"
                       + "\n".join(lines) + "\n", encoding="utf-8")
        say(f"wrote {out}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
