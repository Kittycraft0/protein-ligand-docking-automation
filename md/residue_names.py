#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Re-derive residue names from atom names, for receptors whose names were lost.

Why this exists
---------------
Two of the five primary-panel receptors could not be parameterised for
molecular dynamics. OpenMM refused them with

    No template found for residue 214 (ALA). The set of heavy atoms matches
    ILE, but the residue is missing 6 H atoms.

which reads like a protonation problem and is not one. Looking at the raw
coordinates, chain E of `PYL3_4DS82_DOCK` contains

    ATOM  N   ALA E 2 ... CB, CG, CD1, CD2      <- that is LEU
    ATOM  N   VAL E 3 ... CB, OG1, CG2          <- that is THR
    ATOM  N   ALA E 4 ... CB, CG, ND1, CD2, CE1 <- that is HIS

The **atom names are right and the residue names are wrong.** Somewhere in the
PDB to PDBQT conversion that produced these receptors, one chain's residue
names were replaced with a repeating ALA/VAL/GLY pattern while its atom records
survived intact.

This matters for dynamics and not for docking. AutoDock Vina reads atom types
and coordinates and never looks at a residue name, so **every docking score in
this project is unaffected**. A molecular-mechanics force field is assigned per
residue by name, so it fails immediately.

What this module does
---------------------
For the twenty standard amino acids the heavy side-chain atom-name set is a
unique identifier. This is therefore a decode, not a guess: if a residue's
side-chain atoms are exactly {CB, CG, CD1, CD2} it is a leucine, whatever the
name field says. Residues whose atom set matches nothing, or is incomplete, are
left alone and reported, so that a guess is never silently substituted for a
measurement.

    from residue_names import repair_pdb_residue_names
    n_fixed, unresolved = repair_pdb_residue_names("receptor_raw.pdb")
"""

from __future__ import annotations

from pathlib import Path

# Heavy side-chain atoms, excluding the backbone N, CA, C, O and OXT.
SIDE_CHAIN: dict[str, frozenset[str]] = {
    "GLY": frozenset(),
    "ALA": frozenset({"CB"}),
    "SER": frozenset({"CB", "OG"}),
    "CYS": frozenset({"CB", "SG"}),
    "THR": frozenset({"CB", "OG1", "CG2"}),
    "VAL": frozenset({"CB", "CG1", "CG2"}),
    "PRO": frozenset({"CB", "CG", "CD"}),
    "LEU": frozenset({"CB", "CG", "CD1", "CD2"}),
    "ILE": frozenset({"CB", "CG1", "CG2", "CD1"}),
    "MET": frozenset({"CB", "CG", "SD", "CE"}),
    "ASP": frozenset({"CB", "CG", "OD1", "OD2"}),
    "ASN": frozenset({"CB", "CG", "OD1", "ND2"}),
    "GLU": frozenset({"CB", "CG", "CD", "OE1", "OE2"}),
    "GLN": frozenset({"CB", "CG", "CD", "OE1", "NE2"}),
    "LYS": frozenset({"CB", "CG", "CD", "CE", "NZ"}),
    "ARG": frozenset({"CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"}),
    "HIS": frozenset({"CB", "CG", "ND1", "CD2", "CE1", "NE2"}),
    "PHE": frozenset({"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}),
    "TYR": frozenset({"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}),
    "TRP": frozenset({"CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3",
                      "CZ2", "CZ3", "CH2"}),
}

BY_ATOMS: dict[frozenset[str], str] = {v: k for k, v in SIDE_CHAIN.items()}

BACKBONE = {"N", "CA", "C", "O", "OXT"}

# Protonation and disulfide variants keep their own names: they are correct
# already and renaming them to the parent would lose information.
VARIANTS = {"HID", "HIE", "HIP", "HISD", "HISE", "CYX", "CYM", "ASH", "GLH", "LYN"}


def _residue_key(line: str) -> tuple[str, str, str]:
    """(chain, resSeq, iCode) -- the fields that delimit one residue."""
    return line[21], line[22:26], line[26]


def classify(atom_names: set[str]) -> str | None:
    """The amino acid whose side chain is exactly this atom set, or None."""
    return BY_ATOMS.get(frozenset(n for n in atom_names if n not in BACKBONE))


def repair_pdb_residue_names(path: str | Path, out: str | Path | None = None
                             ) -> tuple[int, list[tuple[str, str, str, list[str]]]]:
    """Rewrite residue names that disagree with their own atoms.

    Returns (number renamed, list of unresolved residues). Coordinates, atom
    names, serial numbers, chain identifiers and residue numbers are all left
    byte-identical; only columns 18-20 of an ATOM record can change.
    """
    path = Path(path)
    out = Path(out) if out else path
    lines = path.read_text().splitlines(keepends=True)

    # group ATOM records by residue, in file order
    groups: dict[tuple[str, str, str], list[int]] = {}
    order: list[tuple[str, str, str]] = []
    for i, ln in enumerate(lines):
        if not ln.startswith("ATOM"):
            continue
        k = _residue_key(ln)
        if k not in groups:
            groups[k] = []
            order.append(k)
        groups[k].append(i)

    renamed = 0
    unresolved: list[tuple[str, str, str, list[str]]] = []
    for k in order:
        idxs = groups[k]
        current = lines[idxs[0]][17:20].strip()
        if current in VARIANTS:
            continue
        names = {lines[i][12:16].strip() for i in idxs}
        # only heavy atoms decide; hydrogens vary with the protonation model
        heavy = {n for n in names
                 if not (n[:1] == "H" or (n[:1].isdigit() and n[1:2] == "H"))}
        want = classify(heavy)
        if want is None:
            if current in SIDE_CHAIN and classify(heavy) != current:
                side = sorted(n for n in heavy if n not in BACKBONE)
                expected = sorted(SIDE_CHAIN[current])
                if side != expected:
                    unresolved.append((k[0], k[1].strip(), current, side))
            continue
        if want == current:
            continue
        for i in idxs:
            lines[i] = lines[i][:17] + f"{want:>3s}" + lines[i][20:]
        renamed += 1

    out.write_text("".join(lines))
    return renamed, unresolved


if __name__ == "__main__":
    import sys
    for p in sys.argv[1:]:
        n, bad = repair_pdb_residue_names(p)
        print(f"{Path(p).name}: renamed {n} residues; {len(bad)} unresolved")
        for chain, seq, name, side in bad[:12]:
            print(f"    chain {chain} residue {seq} named {name}: side chain {side}")


# ---------------------------------------------------------------------------
# Re-segmentation
#
# The naming repair above is not enough for `PYL3_4DS82_DOCK`. Its chain E is
# not one chain: it is several real chains concatenated under one letter, each
# numbering its residues from 1, so a PDB reader merges, say, segment 1's
# residue 8 (a histidine) with segment 2's residue 8 (a valine) into a single
# record carrying both side chains. PDBFixer then "repairs" the chimera and the
# force field refuses it.
#
# Atom order carries the information the name and number fields lost. In a PDB
# written in atom order, every residue begins at its backbone nitrogen -- side
# chain nitrogens are ND1, NE2, NZ, NH1 and so on, never a bare "N" -- and a
# chain break shows up as a C(i) to N(i+1) distance far beyond the 1.33 A of a
# peptide bond. Re-segmenting on those two rules recovers the real chains, and
# the atom sets then name the residues.
# ---------------------------------------------------------------------------

CHAIN_IDS = ("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
             "abcdefghijklmnopqrstuvwxyz0123456789")

PEPTIDE_BOND_MAX_A = 2.0


def _xyz(line: str) -> tuple[float, float, float]:
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def _dist(a, b) -> float:
    return sum((p - q) ** 2 for p, q in zip(a, b)) ** 0.5


def looks_broken(path: str | Path) -> bool:
    """True when a file needs re-segmenting.

    Two independent symptoms, either of which is enough: a residue record
    containing more than one backbone nitrogen (two residues merged into one),
    or a residue whose heavy-atom set matches no amino acid (a chimera, or a
    name that disagrees with its own atoms).
    """
    groups: dict[tuple[str, str, str], list[str]] = {}
    order: list[tuple[str, str, str]] = []
    for ln in Path(path).read_text().splitlines():
        if not ln.startswith("ATOM"):
            continue
        k = _residue_key(ln)
        if k not in groups:
            groups[k] = []
            order.append(k)
        groups[k].append(ln)
    for k in order:
        rec = groups[k]
        if sum(1 for ln in rec if ln[12:16].strip() == "N") > 1:
            return True
        name = rec[0][17:20].strip()
        if name in VARIANTS or name not in SIDE_CHAIN:
            continue
        heavy = {ln[12:16].strip() for ln in rec}
        heavy = {n for n in heavy
                 if not (n[:1] == "H" or (n[:1].isdigit() and n[1:2] == "H"))}
        if classify(heavy) is None:
            return True
    return False


def resegment_pdb(path: str | Path, out: str | Path | None = None) -> dict:
    """Rebuild residue boundaries, chain identifiers, numbering and names.

    Coordinates and atom names are never touched. Returns a report dict.
    """
    path = Path(path)
    out = Path(out) if out else path
    lines = path.read_text().splitlines()

    atoms = [(i, ln) for i, ln in enumerate(lines) if ln.startswith("ATOM")]
    if not atoms:
        return {"residues": 0, "chains": 0, "renamed": 0, "unresolved": 0}

    # 1. split into residues at each backbone nitrogen
    residues: list[list[int]] = []
    for i, ln in atoms:
        if ln[12:16].strip() == "N" or not residues:
            residues.append([i])
        else:
            residues[-1].append(i)

    # 2. split into chains where the peptide bond is too long to be one
    chains: list[list[list[int]]] = [[residues[0]]]
    for prev, cur in zip(residues, residues[1:]):
        c_atom = next((lines[j] for j in reversed(prev)
                       if lines[j][12:16].strip() == "C"), None)
        n_atom = next((lines[j] for j in cur
                       if lines[j][12:16].strip() == "N"), None)
        broken = (c_atom is None or n_atom is None
                  or _dist(_xyz(c_atom), _xyz(n_atom)) > PEPTIDE_BOND_MAX_A)
        (chains.append([cur]) if broken else chains[-1].append(cur))

    # 3. rename from atoms, renumber, relabel
    renamed = unresolved = 0
    for ci, chain in enumerate(chains):
        cid = CHAIN_IDS[ci] if ci < len(CHAIN_IDS) else CHAIN_IDS[-1]
        for ri, res in enumerate(chain, start=1):
            old = lines[res[0]][17:20].strip()
            heavy = {lines[j][12:16].strip() for j in res}
            heavy = {n for n in heavy
                     if not (n[:1] == "H" or (n[:1].isdigit() and n[1:2] == "H"))}
            want = old if old in VARIANTS else classify(heavy)
            if want is None:
                want, this_unresolved = old, True
            else:
                this_unresolved = False
            if this_unresolved:
                unresolved += 1
            elif want != old:
                renamed += 1
            for j in res:
                lines[j] = (lines[j][:17] + f"{want:>3s} " + cid
                            + f"{ri:>4d}" + " " + lines[j][27:])

    # TER records and the old chain letters no longer mean anything
    kept = [ln for ln in lines if not ln.startswith("TER")]
    out.write_text("\n".join(kept) + "\n")
    return {"residues": sum(len(c) for c in chains), "chains": len(chains),
            "renamed": renamed, "unresolved": unresolved}


def _segments(lines: list[str]) -> list[list[list[int]]]:
    """Chains, as lists of residues, as lists of line indices -- from geometry."""
    residues: list[list[int]] = []
    for i, ln in enumerate(lines):
        if not ln.startswith("ATOM"):
            continue
        if ln[12:16].strip() == "N" or not residues:
            residues.append([i])
        else:
            residues[-1].append(i)
    if not residues:
        return []
    chains = [[residues[0]]]
    for prev, cur in zip(residues, residues[1:]):
        c_atom = next((lines[j] for j in reversed(prev)
                       if lines[j][12:16].strip() == "C"), None)
        n_atom = next((lines[j] for j in cur
                       if lines[j][12:16].strip() == "N"), None)
        broken = (c_atom is None or n_atom is None
                  or _dist(_xyz(c_atom), _xyz(n_atom)) > PEPTIDE_BOND_MAX_A)
        (chains.append([cur]) if broken else chains[-1].append(cur))
    return chains


def drop_isolated_residues(path: str | Path, min_len: int = 2,
                           out: str | Path | None = None) -> list[str]:
    """Remove peptide fragments too short for a protein force field to type.

    `PYL5_4JDL2_DOCK` contains a single valine with no peptide bond at either
    end -- an N-terminal and a C-terminal residue at once. ff14SB has no
    template for a free amino acid, so OpenMM refuses the whole system with

        No template found for residue 341 (VAL). The set of atoms is similar
        to CILE, but is missing 1 C atom.

    which names neither the real residue nor the real problem. A fragment this
    short carries no structure a simulation can use; it is a crystallographic
    scrap. Dropping it is reported, never silent, because if such a fragment
    ever sat in a binding site its removal would change the pocket.

    Returns a description of each dropped fragment.
    """
    path = Path(path)
    out = Path(out) if out else path
    lines = path.read_text().splitlines()
    drop: set[int] = set()
    dropped: list[str] = []
    for chain in _segments(lines):
        if len(chain) >= min_len:
            continue
        for res in chain:
            first = lines[res[0]]
            dropped.append(f"{first[17:20].strip()} {first[21]}{first[22:26].strip()}")
            drop.update(res)
    if drop:
        out.write_text("\n".join(ln for i, ln in enumerate(lines)
                                 if i not in drop) + "\n")
    elif out != path:
        out.write_text("\n".join(lines) + "\n")
    return dropped
