#!/usr/bin/env python
"""Confirm every docking receptor is the protein its filename claims.

A PDBQT carries no identity beyond its filename.  A wrong PDB code, or a chain
extracted from the wrong entry, produces a file that docks perfectly happily and
yields a column of numbers that mean something other than what the report says
they mean.  Nothing else in this pipeline would notice.

This script reads the sequence back out of each receptor and tests it against
sequence signatures for what the filename asserts:

* every PYR/PYL receptor must carry the **gate** (`SGLPA`) and **latch** (`HRL`)
  motifs, the two loops whose closure is the activation mechanism this whole
  project is about;
* each paralogue must match its own N-terminal signature;
* an anti-target must match the protein it is named for.

It was written after the off-target receptor named `KCNH2_7CNOB_DOCK.pdbqt`
turned out to be alpha-tubulin: PDB 7CNO is the T2R-TTL tubulin complex, not the
hERG channel.  See section 3.4 of the report.

Usage
-----
    python analysis/verify_receptors.py
    python analysis/verify_receptors.py --dir dock/proteins --dir dock/proteins/screenagainst

Exits non-zero if any receptor fails its signature.
"""

from __future__ import annotations

import argparse
import collections
import sys
from pathlib import Path

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
    # protonation and disulphide variants
    "HID": "H", "HIE": "H", "HIP": "H", "CYX": "C", "CYM": "C", "ASH": "D",
    "GLH": "E", "LYN": "K",
}

# Motifs every ABA receptor must have.  These are the functional signature, not
# just an identity check: a PYR/PYL structure without a gate and a latch cannot
# support the mechanism the screen filters on.
ABA_RECEPTOR_MOTIFS = {
    "gate (SGLPA)": "SGLPA",
    "latch (HRL)": "HRL",
}

# Per-paralogue N-terminal signatures, taken from the structures themselves and
# cross-checked against the expected A. thaliana sequences.  A short, highly
# specific fragment is used so a construct boundary or a missing loop does not
# cause a false failure.
PARALOGUE_SIGNATURES = {
    "PYR1": ["SELTPEERSELKNSIAEFHTYQL"],
    "PYL1": ["DEFTQLSQSIAEFHTYQLGNGRCSSLLAQRIHAP"],
    "PYL2": ["TLEPVIKTYHQFEPDPTTCTSLITQRIHAP"],
    "PYL3": ["DEFSTLDSIIRTHHTFPRSPNTCTSLIAHRVDAP"],
    "PYL5": ["CCSSVVQMIHAPPESVWALVRRFDNPKVYKNFIRQCRIVQ"],
}

# Anti-targets, and how to recognise them.  Each entry gives fragments that must
# be present, and fragments that must NOT be -- the latter is what catches a file
# holding the wrong protein entirely.
ANTITARGET_SIGNATURES = {
    "KCNH2": {
        "must_contain": [
            # hERG N-terminal PAS domain, UniProt Q12809
            "MPVRRGHVAPQNTFLDTIIRKFEGQSRKFIIANARVENCAVIYCNDGFCELCGYSRAEV",
            # pore helix / selectivity filter
            "SGFALFSLE",
        ],
        "must_not_contain": [
            # alpha-tubulin N-terminus: PDB 7CNO is the T2R-TTL tubulin complex
            ("MREIVHIQAGQCGNQIGAKFWEVISDEHGID", "alpha-tubulin"),
            # beta-tubulin
            ("DDSFNTFFSETGAGKHVPRAVFVDLEPTVIDEVRTG", "beta-tubulin"),
        ],
    },
}


def sequences(path: Path) -> dict[str, str]:
    """One-letter sequence per chain, in residue-number order."""
    chains: dict[str, dict[str, str]] = collections.defaultdict(dict)
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            resname = line[17:20].strip()
            chain = line[21]
            resnum = line[22:27].strip()
            chains[chain][resnum] = resname
    out = {}
    for chain, residues in chains.items():
        def _key(k: str) -> int:
            digits = "".join(c for c in k if c.isdigit() or c == "-")
            return int(digits) if digits else 0
        ordered = sorted(residues, key=_key)
        out[chain] = "".join(THREE_TO_ONE.get(residues[k], "X") for k in ordered)
    return out


def fuzzy_in(needle: str, haystack: str, tolerate: int = 2) -> bool:
    """Is `needle` present, allowing a few unknown ('X') or mutated positions?

    Receptors carry engineered mutations and unparsed residues; an exact match is
    too brittle, while a similarity score over the whole chain is too loose.
    """
    if needle in haystack:
        return True
    n = len(needle)
    for i in range(len(haystack) - n + 1):
        window = haystack[i:i + n]
        mismatches = sum(1 for a, b in zip(needle, window) if a != b and b != "X")
        if mismatches <= tolerate:
            return True
    return False


def check(path: Path) -> tuple[bool, list[str]]:
    seqs = sequences(path)
    joined = "|".join(seqs.values())
    total = sum(len(s) for s in seqs.values())
    notes = [f"{len(seqs)} chain(s), {total} residues"]
    problems: list[str] = []
    stem = path.stem.upper()

    anti = next((k for k in ANTITARGET_SIGNATURES if k in stem), None)
    if anti:
        spec = ANTITARGET_SIGNATURES[anti]
        for frag, name in spec["must_not_contain"]:
            if fuzzy_in(frag, joined, tolerate=3):
                problems.append(
                    f"claims to be {anti} but the sequence is {name}")
        if not any(fuzzy_in(f, joined, tolerate=3) for f in spec["must_contain"]):
            problems.append(
                f"no {anti} sequence signature found in any chain")
        else:
            notes.append(f"{anti} signature present")
        return (not problems), notes + problems

    paralogue = next((k for k in PARALOGUE_SIGNATURES if stem.startswith(k)), None)
    if paralogue is None:
        notes.append("no signature registered for this name; not checked")
        return True, notes

    for label, motif in ABA_RECEPTOR_MOTIFS.items():
        if motif not in joined:
            problems.append(f"missing the {label} motif")
    if not any(fuzzy_in(sig, joined, tolerate=3)
               for sig in PARALOGUE_SIGNATURES[paralogue]):
        problems.append(f"no {paralogue} N-terminal signature found")
    else:
        notes.append(f"{paralogue} signature present, gate and latch present")
    return (not problems), notes + problems


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", action="append", default=None,
                    help="directory of receptor PDBQTs; repeatable")
    args = ap.parse_args()
    dirs = [Path(d) for d in (args.dir or
                              ["dock/proteins", "dock/proteins/screenagainst"])]

    files: list[Path] = []
    for d in dirs:
        if d.exists():
            files.extend(sorted(d.glob("*.pdbqt")))
        else:
            print(f"note: {d} does not exist, skipped")
    if not files:
        print("no receptor files found")
        return 1

    n_fail = 0
    for path in files:
        ok, notes = check(path)
        status = "ok  " if ok else "FAIL"
        if not ok:
            n_fail += 1
        print(f"[{status}] {path.as_posix()}")
        for note in notes:
            print(f"         {note}")
    print(f"\n{len(files)} receptor(s) checked, {n_fail} failing")
    if n_fail:
        print("\nA receptor that is not the protein its name claims produces a "
              "column of\nnumbers that mean something other than what the report "
              "says. Fix the file\nor withdraw the claim; do not relabel the "
              "column and move on.")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
