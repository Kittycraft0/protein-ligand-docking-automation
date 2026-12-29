#!/usr/bin/env python3
"""Strip non-standard residues from a receptor PDBQT, keeping everything else byte-identical.

Two receptors in this project (PYL3 4DSC and PYL5 4JDL) carried `UNK`/`UNL`
residues — unmodelled or unidentified density left in the deposited coordinates —
through receptor preparation and into docking. Re-preparing the receptor from
scratch would also change every real atom's Vina type and Gasteiger charge, which
would make the new scores incomparable with the rest of the campaign. This script
instead removes only the junk residues and renumbers nothing, so the surviving
atoms are bit-for-bit what they were.

It also reports whether the removed atoms fell inside the docking search box,
which is what decides whether a re-dock can change any score at all.

    python analysis/clean_receptor_pdbqt.py dock/proteins/PYL5_4JDL2_DOCK.pdbqt \
        --config dock/config/config_PYL5_4JDL2_DOCK.txt \
        --out dock/proteins/PYL5_4JDL2_DOCKC.pdbqt
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    # common protonation / tautomer variants emitted by receptor-prep tools
    "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN", "TYM",
    "MSE", "SEC", "PYL",
}

_KV = re.compile(r"^\s*(\w+)\s*=\s*([-\d.]+)")


def read_box(path: Path) -> dict[str, float]:
    box: dict[str, float] = {}
    for line in path.read_text().splitlines():
        if line.lstrip().startswith("#"):
            continue
        m = _KV.match(line)
        if m:
            box[m.group(1)] = float(m.group(2))
    need = {"center_x", "center_y", "center_z", "size_x", "size_y", "size_z"}
    missing = need - box.keys()
    if missing:
        raise SystemExit(f"{path}: config is missing {sorted(missing)}")
    return box


def in_box(x: float, y: float, z: float, box: dict[str, float]) -> bool:
    return all(
        abs(v - box[f"center_{a}"]) <= box[f"size_{a}"] / 2.0
        for v, a in ((x, "x"), (y, "y"), (z, "z"))
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("receptor", help="input PDBQT")
    ap.add_argument("--out", required=True, help="output PDBQT")
    ap.add_argument("--config", default=None,
                    help="Vina config for this receptor; enables the in-box report")
    ap.add_argument("--keep", nargs="*", default=[],
                    help="extra residue names to treat as standard")
    args = ap.parse_args()

    keep = STANDARD_AA | {k.upper() for k in args.keep}
    box = read_box(Path(args.config)) if args.config else None

    src = Path(args.receptor)
    kept: list[str] = []
    dropped: dict[str, int] = {}
    dropped_in_box: dict[str, int] = {}

    for line in src.read_text().splitlines(keepends=True):
        if line.startswith(("ATOM", "HETATM")):
            res = line[17:20].strip().upper()
            if res not in keep:
                dropped[res] = dropped.get(res, 0) + 1
                if box is not None:
                    try:
                        x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                    except ValueError:
                        pass
                    else:
                        if in_box(x, y, z, box):
                            dropped_in_box[res] = dropped_in_box.get(res, 0) + 1
                continue
        kept.append(line)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("".join(kept))

    n_atoms = sum(1 for l in kept if l.startswith(("ATOM", "HETATM")))
    print(f"{src.name} -> {out.name}")
    print(f"  kept    {n_atoms} atoms")
    if not dropped:
        print("  dropped nothing: no non-standard residues present")
    for res, n in sorted(dropped.items(), key=lambda kv: -kv[1]):
        inb = dropped_in_box.get(res, 0)
        tail = f"  ({inb} inside the search box)" if box is not None else ""
        print(f"  dropped {n:5d} atoms of {res}{tail}")
    if box is not None:
        total_in = sum(dropped_in_box.values())
        if total_in:
            print(f"  => {total_in} removed atoms were inside the box: "
                  f"scores from the old receptor are not trustworthy, re-dock")
        elif dropped:
            print("  => no removed atom was inside the box: "
                  "the old scores are unaffected, re-docking is a formality")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
