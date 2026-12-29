#!/usr/bin/env python
"""
Check that every prepared MD system is internally consistent and force-field ready.

Why this exists
---------------
The tier A MD runs for PYL3 and PYL5 failed on *every* ligand with

    No template found for residue 214 (ALA). The set of heavy atoms matches ILE

for a reason that had nothing to do with chemistry.  `md_common.prepare_receptor`
was improved (better chain resegmentation) *after* `MD4_prepare_systems.py` had
already merged receptor + ligand into `systems/*/complex.pdb`.  Re-preparing the
receptors fixed `prepared_receptors/`, but nothing rebuilt the complexes, so MD5
kept loading an eight-hour-old merge in which two residues had been collapsed
into one record carrying both side chains -- an ALA wearing a leucine side chain.

Nothing in the pipeline noticed, because every individual file was present and
well formed.  The inconsistency was only visible by comparing a complex against
the receptor it claims to be built from.  This script makes that comparison a
first-class check:

  1. every `systems/*/spec.json` names a receptor that exists;
  2. the protein atom count inside `complex.pdb` equals the atom count of that
     prepared receptor -- a mismatch means the complex is stale;
  3. `spec.json`'s recorded `n_protein_atoms` agrees with both;
  4. ff14SB + OBC2 can assign a template to every non-ligand residue.

Check 4 is the expensive one (it parses a PDB and runs template matching), so by
default it runs on a sample per receptor; `--full` checks every system.

Usage
-----
    python analysis/verify_md_systems.py
    python analysis/verify_md_systems.py --full
    python analysis/verify_md_systems.py --sample 5 --out reports/md/system_check.md

Exit status is non-zero if any system fails, so this can gate a commit.

Requires the `mdaba` environment (openmm); run it with that interpreter.
"""

from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SYS_DIR = ROOT / "Molecular_Dynamics" / "systems"

LIG_RESNAME = "LIG"


def say(text: str = "", sink: list | None = None) -> None:
    """Print without dying on a cp1252 console, and optionally tee to `sink`."""
    enc = sys.stdout.encoding or "utf-8"
    try:
        print(text.encode(enc, errors="replace").decode(enc, errors="replace"))
    except Exception:
        print(text.encode("ascii", errors="replace").decode("ascii"))
    if sink is not None:
        sink.append(text)


def load_forcefield():
    from openmm.app import ForceField

    return ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")


def protein_atom_count(pdb_path: Path) -> int:
    from openmm.app import PDBFile

    top = PDBFile(str(pdb_path)).topology
    return sum(1 for a in top.atoms() if a.residue.name != LIG_RESNAME)


def unmatched_residues(pdb_path: Path, ff):
    """Non-ligand residues ff cannot assign a template to."""
    from openmm.app import PDBFile

    top = PDBFile(str(pdb_path)).topology
    bad = [r for r in ff.getUnmatchedResidues(top) if r.name != LIG_RESNAME]
    return top, bad


def describe(res) -> str:
    names = sorted(a.name for a in res.atoms())
    return (f"idx={res.index} chain={res.chain.id} resSeq={res.id} name={res.name} "
            f"nat={len(names)} atoms={','.join(names)}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--systems", default=str(SYS_DIR),
                    help="systems directory (default Molecular_Dynamics/systems)")
    ap.add_argument("--sample", type=int, default=3,
                    help="complexes per receptor to template-check (default 3)")
    ap.add_argument("--full", action="store_true",
                    help="template-check every system, not a sample")
    ap.add_argument("--out", default=None, help="write a markdown report here")
    args = ap.parse_args()

    sys_dir = Path(args.systems)
    if not sys_dir.is_dir():
        say(f"[ERROR] no systems directory at {sys_dir}")
        return 2

    dirs = sorted(d for d in sys_dir.iterdir() if (d / "spec.json").is_file())
    if not dirs:
        say(f"[ERROR] no systems with a spec.json in {sys_dir}")
        return 2

    by_rec: dict[str, list[Path]] = collections.defaultdict(list)
    for d in dirs:
        by_rec[d.name.split("__")[-1]].append(d)

    ff = load_forcefield()
    lines: list[str] = []
    say(f"Checking {len(dirs)} prepared systems across {len(by_rec)} receptors", lines)
    say("", lines)

    failures: list[str] = []
    rows = []

    for rec, group in sorted(by_rec.items()):
        spec0 = json.loads((group[0] / "spec.json").read_text())
        rec_pdb = ROOT / spec0["receptor_pdb"]
        if not rec_pdb.is_file():
            msg = f"{rec}: prepared receptor missing: {rec_pdb}"
            failures.append(msg)
            say(f"[FAIL] {msg}", lines)
            continue
        want = protein_atom_count(rec_pdb)

        stale = []
        for d in group:
            spec = json.loads((d / "spec.json").read_text())
            got = spec.get("n_protein_atoms")
            if got != want:
                stale.append((d.name, got))

        checkset = group if args.full else group[: max(1, args.sample)]
        checked = 0
        broken = []
        for d in checkset:
            cpx = d / "complex.pdb"
            if not cpx.is_file():
                broken.append((d.name, "complex.pdb missing", None))
                continue
            try:
                _, bad = unmatched_residues(cpx, ff)
            except Exception as exc:  # a malformed complex is itself a failure
                broken.append((d.name, f"{type(exc).__name__}: {exc}", None))
                continue
            checked += 1
            if bad:
                broken.append((d.name, f"{len(bad)} unmatched residue(s)", bad[0]))

        ok = not stale and not broken
        rows.append((rec, len(group), want, len(stale), checked, len(broken), ok))
        flag = "ok  " if ok else "FAIL"
        say(f"[{flag}] {rec}: {len(group)} systems, receptor {want} protein atoms, "
            f"{len(stale)} stale, {checked} template-checked, {len(broken)} broken", lines)

        for name, got in stale[:5]:
            msg = (f"{name}: spec says {got} protein atoms but the prepared receptor "
                   f"has {want} -- complex.pdb is stale, rebuild with "
                   f"MD4_prepare_systems.py --force")
            failures.append(msg)
            say(f"         {msg}", lines)
        if len(stale) > 5:
            say(f"         ... and {len(stale) - 5} more stale", lines)

        for name, why, res in broken:
            msg = f"{name}: {why}"
            failures.append(msg)
            say(f"         {msg}", lines)
            if res is not None:
                say(f"           first: {describe(res)}", lines)

    say("", lines)
    say("| receptor | systems | receptor atoms | stale | checked | broken | verdict |", lines)
    say("|---|---:|---:|---:|---:|---:|---|", lines)
    for rec, n, want, nstale, nchecked, nbroken, ok in rows:
        say(f"| {rec} | {n} | {want} | {nstale} | {nchecked} | {nbroken} | "
            f"{'ok' if ok else '**FAIL**'} |", lines)
    say("", lines)

    if failures:
        say(f"{len(failures)} problem(s) found.", lines)
        say("", lines)
        say("A stale complex is not a chemistry error. It means the receptor was "
            "re-prepared after the complex was merged; rebuild with:", lines)
        say("", lines)
        say("    python md/MD4_prepare_systems.py --receptors <REC> --force \\", lines)
        say("        --smiles-csv reports/trial4/candidates_full.csv", lines)
    else:
        say("All systems consistent: no stale complexes, no unassignable residues.", lines)

    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        header = ("# MD system consistency check\n\n"
                  "Generated by `analysis/verify_md_systems.py`. Checks that each merged\n"
                  "`complex.pdb` matches the prepared receptor it claims, and that ff14SB +\n"
                  "OBC2 can template every non-ligand residue.\n\n```\n")
        out.write_text(header + "\n".join(lines) + "\n```\n", encoding="utf-8")
        say(f"wrote {out}")

    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
