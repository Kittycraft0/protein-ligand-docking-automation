#!/usr/bin/env python
"""Structural stability-liability scan over the screened set.

The project's surviving claim is that its candidates should outlast ABA in the
field.  ABA has two well-characterised failure modes:

  * UV photoisomerisation of its **acyclic conjugated diene** side chain
    (2-cis,4-trans -> 2-trans,4-trans, which is biologically inactive);
  * 8'-hydroxylation by CYP707A at the **cyclohexenone ring**, the committed
    step of ABA catabolism.

"None of our compounds has ABA's diene" is a weak form of the claim, because it
only says the candidates fail in some *other* way.  This script asks the harder
question: does the set carry stability liabilities of its own, and do they
concentrate in the compounds the screen likes most?

It is deliberately a *structural* scan, not a prediction of rate.  A SMARTS hit
is a flag for the UV/oxidative stability bench work in
``reports/validation_protocol.md`` stage 1, not a verdict.  Several of these
motifs are perfectly developable in a crop-protection context; the point is that
they must be measured rather than assumed.

Usage
-----
    python analysis/stability_motifs.py \
        --candidates reports/trial4/candidates_full.csv \
        --gate-passing reports/trial4/gate_passing_all.csv \
        --purchase reports/trial4/purchase_list.csv \
        --out reports/trial4/stability_motifs.csv

Exits non-zero if the reference molecule (ABA) fails to match the two motifs
that define its own failure modes, which is the scan's internal positive
control.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ABA_SMILES = r"CC1=CC(=O)CC([C@]1(/C=C/C(=C\C(=O)O)/C)O)(C)C"

# The compounds carried into molecular dynamics as the leading set, keyed by
# the MD folder name used in Molecular_Dynamics/.  Kept here so the scan can
# report on them without re-deriving the MD ranking.
#
# DEABMN0937 (ZINC000079413688) is deliberately absent: it is the same molecule
# as DEABMN0938 (ZINC000079413683) under a second ZINC id, and was simulated
# twice.  See analysis/score_reproducibility.py section 3b, which uses that pair
# as the project's only MD replicate.
MD_LEADERS = {
    "CFABMN0888": "ZINC000257271678",
    "CFABMN1262": "ZINC000072224432",
    "CDABMN1326": "ZINC000107755682",
    "DEABMN0938": "ZINC000079413683",
    "CDABMM801": "ZINC000237653229",
    "DDABMM195": "ZINC000000211088",
    "CFABMN1258": "ZINC000072222351",
    "CFABMM359": "ZINC000001704484",
}

# motif -> (SMARTS, why it matters, which failure mode it maps onto)
MOTIFS: dict[str, tuple[str, str, str]] = {
    "aba_acyclic_diene": (
        "[C;!R]=[C;!R]-[C;!R]=[C;!R]",
        "ABA's own photoisomerisable side chain; free rotation permits E/Z "
        "interconversion under UV",
        "photochemical",
    ),
    "aba_cyclohexenone_ring": (
        "[C;R]1(=O)[C;R]=[C;R][C;R][C;R][C;R]1",
        "the ring CYP707A hydroxylates at the 8' position; the committed step "
        "of ABA catabolism",
        "metabolic",
    ),
    "dihydropyridine": (
        "[#6;R]1=[#6;R][#6;R]=[#6;R][#7;R][#6;R]1",
        "aromatises on exposure to air; the classic oxidative-instability "
        "motif of the nifedipine series",
        "oxidative",
    ),
    "cyclic_enamine": (
        "[N;R;!$(N-C=O);!$(N-S=O);!$(n)]-[C;R]=[C;R]",
        "hydrolyses to the carbonyl under aqueous acid and oxidises readily",
        "oxidative / hydrolytic",
    ),
    "enamine_any": (
        "[N;!$(N-C=O);!$(N-S=O);!$(n)]-[C]=[C]",
        "as cyclic_enamine, including acyclic cases",
        "oxidative / hydrolytic",
    ),
    "michael_acceptor": (
        "[CX3]=[CX3]-[CX3]=[OX1]",
        "alpha,beta-unsaturated carbonyl; conjugate addition of thiols, a "
        "covalent-reactivity and glutathione-depletion flag",
        "reactive",
    ),
    "cyclic_thiourea": (
        "[#7]~[#6](=[#16X1])~[#7]",
        "oxidative desulfurisation; thioureas are also a frequent assay "
        "interference class",
        "oxidative",
    ),
    "thiocarbonyl": (
        "[#6]=[#16X1]",
        "any C=S; oxidises more readily than the corresponding C=O",
        "oxidative",
    ),
    "aminal": (
        "[N;!$(N-C=O)]-[CX4]-[N;!$(N-C=O)]",
        "hydrolyses to aldehyde plus two amines in water",
        "hydrolytic",
    ),
    "catechol": (
        "c1cc(O)c(O)cc1",
        "air-oxidises to the quinone; also chelates and interferes with assays",
        "oxidative",
    ),
    "stilbenoid": (
        "[c]-[CX3]=[CX3]",
        "aryl-conjugated alkene; photoisomerises, the same class of failure as "
        "ABA's diene",
        "photochemical",
    ),
    "n_o_single_bond": (
        "[NX3]-[OX2]",
        "weak N-O bond, homolysis and reduction; a Brenk alert in its own right",
        "reactive",
    ),
}


def compile_motifs() -> dict[str, Chem.Mol]:
    out = {}
    for name, (smarts, _why, _mode) in MOTIFS.items():
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:  # pragma: no cover - a typo in the table
            raise SystemExit(f"SMARTS for {name!r} does not compile: {smarts}")
        out[name] = patt
    return out


def positive_control(pats: dict[str, Chem.Mol]) -> list[str]:
    """ABA must match the two motifs that describe its own failure modes."""
    aba = Chem.MolFromSmiles(ABA_SMILES)
    if aba is None:
        raise SystemExit("the hard-coded ABA SMILES does not parse")
    problems = []
    for expected in ("aba_acyclic_diene", "aba_cyclohexenone_ring"):
        if not aba.HasSubstructMatch(pats[expected]):
            problems.append(expected)
    return problems


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", default="reports/trial4/candidates_full.csv")
    ap.add_argument("--gate-passing", default="reports/trial4/gate_passing_all.csv")
    ap.add_argument("--purchase", default="reports/trial4/purchase_list.csv")
    ap.add_argument("--out", default="reports/trial4/stability_motifs.csv")
    args = ap.parse_args()

    pats = compile_motifs()
    failed = positive_control(pats)
    if failed:
        print("POSITIVE CONTROL FAILED: ABA does not match " + ", ".join(failed),
              file=sys.stderr)
        return 1
    print("positive control: ABA matches aba_acyclic_diene and "
          "aba_cyclohexenone_ring, as it must")

    df = pd.read_csv(args.candidates)
    gate = set()
    if Path(args.gate_passing).exists():
        gate = set(pd.read_csv(args.gate_passing)["zinc_id"])
    purch = set()
    if Path(args.purchase).exists():
        purch = set(pd.read_csv(args.purchase)["zinc_id"])
    leaders = set(MD_LEADERS.values())
    by_zinc = {v: k for k, v in MD_LEADERS.items()}

    records = []
    unparsed = 0
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(str(row["smiles"]))
        if mol is None:
            unparsed += 1
            continue
        rec = {
            "zinc_id": row["zinc_id"],
            "md_tag": by_zinc.get(row["zinc_id"], ""),
            "promise_score": row.get("promise_score"),
            "gate_pass": row["zinc_id"] in gate,
            "md_leader": row["zinc_id"] in leaders,
            "on_order_list": row["zinc_id"] in purch,
            "smiles": row["smiles"],
        }
        hits = []
        for name, patt in pats.items():
            hit = bool(mol.HasSubstructMatch(patt))
            rec[name] = hit
            if hit:
                hits.append(name)
        rec["n_liabilities"] = len(hits)
        rec["liabilities"] = ";".join(hits)
        records.append(rec)

    out = pd.DataFrame(records)
    n = len(out)
    print(f"parsed {n} of {len(df)} shortlisted compounds "
          f"({unparsed} unparseable SMILES)")

    print("\n== prevalence ==")
    print(f"{'motif':26s} {'all':>5s} {'gate':>5s} {'MD9':>5s} {'order8':>7s}  failure mode")
    for name in MOTIFS:
        col = out[name]
        print(f"{name:26s} {int(col.sum()):5d} "
              f"{int((col & out['gate_pass']).sum()):5d} "
              f"{int((col & out['md_leader']).sum()):5d} "
              f"{int((col & out['on_order_list']).sum()):7d}"
              f"  {MOTIFS[name][2]}")

    print("\n== the molecular-dynamics leaders ==")
    lead = out[out["md_leader"]].sort_values("promise_score", ascending=False)
    for _, r in lead.iterrows():
        label = r["liabilities"] if r["liabilities"] else "clean on this panel"
        print(f"  {r['md_tag']:11s} {r['zinc_id']}  promise "
              f"{float(r['promise_score']):5.1f}  {label}")
    n_flagged = int((lead["n_liabilities"] > 0).sum())
    print(f"  -> {n_flagged} of {len(lead)} leaders carry at least one flag")

    print("\n== the order list ==")
    ol = out[out["on_order_list"]].sort_values("promise_score", ascending=False)
    for _, r in ol.iterrows():
        label = r["liabilities"] if r["liabilities"] else "clean on this panel"
        print(f"  {r['zinc_id']}  promise {float(r['promise_score']):5.1f}  {label}")
    n_flag_ol = int((ol["n_liabilities"] > 0).sum())
    print(f"  -> {n_flag_ol} of {len(ol)} compounds on the order list carry a flag")

    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(outp, index=False)
    print(f"\nwrote {outp} ({n} rows, {len(MOTIFS)} motif columns)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
