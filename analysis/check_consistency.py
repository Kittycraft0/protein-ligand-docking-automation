#!/usr/bin/env python3
"""Check that the documents still agree with the data, and with each other.

This script exists because the same class of error happened three times in one
afternoon.  The purchasable-compound count was stated as four in six different
documents when the data said eight.  The stated word counts on two abstracts
were both wrong by more than twenty per cent.  Section 3.8 of the report quoted
eighteen trajectories while the table under it listed thirty-seven.

Every one of those is the same failure: a number was computed once, written into
prose, and then the data moved.  Prose does not recompute itself, so something
has to check it.

What this does
--------------
  1. Recomputes the headline numbers from the CSVs that are the source of truth.
  2. Scans the markdown documents for numeric claims it knows how to verify and
     reports any that disagree.
  3. Counts the words in every abstract that declares its own word count, and
     checks the declaration.
  4. Checks that every relative link in the documents points at a file that
     exists, and that every image referenced by a report is present.

It is deliberately conservative: it only checks claims it can tie to a specific
computation.  A silent pass does not mean the prose is right, it means none of
the things this script knows about are wrong.

Usage
-----
    python analysis/check_consistency.py
    python analysis/check_consistency.py --quiet     # only failures
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

TRIAGE = ROOT / "reports" / "trial4" / "candidates_full.csv"
PURCHASE = ROOT / "reports" / "trial4" / "purchase_list.csv"
MD_TABLE = ROOT / "reports" / "md" / "md_vs_triage.csv"

DOCS = [
    ROOT / "README.md",
    ROOT / "reports" / "ABA_analogue_screening_report.md",
    ROOT / "reports" / "validation_protocol.md",
    ROOT / "reports" / "submission" / "README.md",
    ROOT / "reports" / "submission" / "abstract_conference.md",
    ROOT / "reports" / "submission" / "abstract_undergraduate.md",
    ROOT / "reports" / "submission" / "poster_outline.md",
    ROOT / "reports" / "submission" / "preprint_cover_letter.md",
    ROOT / "reports" / "submission" / "venues.md",
]

OK, WARN, FAIL = "ok", "warn", "FAIL"
results: list[tuple[str, str, str]] = []


def record(status: str, check: str, detail: str) -> None:
    results.append((status, check, detail))


# ---------------------------------------------------------------- the truth ---

def _n_distinct(frame) -> int:
    """How many distinct compounds a table holds.

    Counts distinct canonical SMILES, plus one for each row whose SMILES will
    not parse -- such a row cannot be shown to duplicate anything, so counting
    it separately is the conservative choice and keeps the total honest about
    what is actually known.
    """
    if "smiles" not in frame.columns:
        return len(frame)
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
    except ImportError:          # pragma: no cover - rdkit is a hard dep elsewhere
        return len(frame)
    canon, unparsed = set(), 0
    for smiles in frame["smiles"]:
        mol = Chem.MolFromSmiles(str(smiles)) if pd.notna(smiles) else None
        if mol is None:
            unparsed += 1
        else:
            canon.add(Chem.MolToSmiles(mol))
    return len(canon) + unparsed


def compute_truth() -> dict:
    """Recompute the headline numbers from the data files."""
    truth: dict[str, object] = {}

    if TRIAGE.exists():
        d = pd.read_csv(TRIAGE)
        # A row is a docked ligand file, not necessarily a compound: the
        # ligand-prep step emitted some molecules more than once under different
        # names.  aba_triage.py now collapses those, but the check stays so the
        # two can never silently diverge again.
        #
        # Distinctness is judged on canonical structure, not on the ZINC id:
        # ZINC issues one id to several protonation and tautomer records, so an
        # id can legitimately cover two distinct structures, and separate ids
        # can cover one.
        truth["n_shortlist_rows"] = len(d)
        truth["n_shortlist"] = _n_distinct(d)
        truth["n_shortlist_dup_rows"] = truth["n_shortlist_rows"] - truth["n_shortlist"]
        if "gate_pass" in d:
            gp = d[d["gate_pass"].astype(bool)]
            truth["n_gate_pass_rows"] = int(len(gp))
            truth["n_gate_pass"] = _n_distinct(gp)
            truth["n_gate_pass_dup_rows"] = (truth["n_gate_pass_rows"]
                                             - truth["n_gate_pass"])
        if "pharm_anchor_class" in d:
            vc = d["pharm_anchor_class"].fillna("unresolved").value_counts()
            truth["anchor_counts"] = vc.to_dict()
            truth["n_with_anchor"] = int(vc.get("anionic", 0) + vc.get("anion_mimic", 0))
            truth["n_no_anchor"] = int(vc.get("none", 0))
        if "score_best" in d:
            truth["score_best_min"] = float(d["score_best"].min())
            truth["score_best_max"] = float(d["score_best"].max())
            truth["score_spread"] = truth["score_best_max"] - truth["score_best_min"]
        if "delta_mean_primary" in d:
            truth["best_delta"] = float(d["delta_mean_primary"].min())

    if PURCHASE.exists():
        p = pd.read_csv(PURCHASE)
        truth["n_purchasable"] = len(p)
        col = "price_per_gram_gramscale_usd"
        if col in p:
            truth["purchase_total_usd"] = float(p[col].sum())

    if MD_TABLE.exists():
        m = pd.read_csv(MD_TABLE)
        truth["n_trajectories"] = len(m)
        if "lys_saltbridge_occupancy" in m:
            held = m["lys_saltbridge_occupancy"] >= 0.25
            truth["n_bridge_held"] = int(held.sum())
        if "dG_MMGBSA_mean_kcal" in m:
            truth["dG_min"] = float(m["dG_MMGBSA_mean_kcal"].min())
            truth["dG_max"] = float(m["dG_MMGBSA_mean_kcal"].max())

    return truth


# -------------------------------------------------------------- doc checks ---

def check_numeric_claims(truth: dict) -> None:
    """Look for specific phrasings whose number we can verify."""
    patterns = [
        # (regex with one numeric group, truth key, human name, tolerance)
        # Each regex must capture a number that is a claim about a WHOLE set.
        # "three of the four purchasable compounds" is a claim about a subset and
        # must not be flagged, so every pattern here excludes a preceding "of".
        (r"(?<!of )(?<!of the )\b(\d+)\s+(?:compounds?\s+)?(?:that\s+)?clear(?:s)? every gate",
         "n_gate_pass", "gate-passing count", 0),
        (r"left\s+(\d+)\s+candidates", "n_gate_pass", "gate-passing count", 0),
        (r"(\d+)\s+of\s+539\s+compounds\s+\(62%\)", "n_no_anchor",
         "compounds with no anchor", 0),
        (r"(?<!of )(?<!of the )\b(\d+)\s+(?:gate-passing\s+)?compounds?\s+"
         r"(?:are\s+|can be\s+)?purchasab", "n_purchasable", "purchasable count", 0),
        # Size of the shortlist, however it is phrased.  "A screen of 485
        # compounds", "485 compounds were docked", "the 485-compound shortlist".
        (r"(?:screen(?:ed)?|docking|docked)\s+of\s+(\d+)\s+compounds",
         "n_shortlist", "shortlist size", 0),
        (r"\b(\d+)\s+compounds?\s+were\s+docked", "n_shortlist", "shortlist size", 0),
        (r"\b(\d+)-compound\s+(?:shortlist|hit list)", "n_shortlist",
         "shortlist size", 0),
    ]
    words = {"four": 4, "five": 5, "six": 6, "seven": 7, "eight": 8, "nine": 9,
             "ten": 10, "eleven": 11, "twelve": 12}

    for doc in DOCS:
        if not doc.exists():
            record(WARN, "document present", f"{doc.relative_to(ROOT)} is missing")
            continue
        text = doc.read_text(encoding="utf-8", errors="replace")
        rel = str(doc.relative_to(ROOT))

        for rx, key, name, _tol in patterns:
            if key is None or key not in truth:
                continue
            for m in re.finditer(rx, text, flags=re.I):
                # A report that corrects itself has to be able to state the old
                # number.  "in what had been reported as a 539-compound
                # shortlist" is a correction, not a stale claim.
                before = text[max(0, m.start() - 90):m.start()]
                if re.search(r"\b(had been|previously|earlier|formerly|"
                             r"was reported|used to be|before de-duplication|"
                             r"pre-de-duplication)\b", before, re.I):
                    continue
                claimed = int(m.group(1))
                actual = int(truth[key])
                if claimed != actual:
                    record(FAIL, name,
                           f"{rel}: says {claimed}, data says {actual} "
                           f"(\u2026{text[max(0, m.start()-40):m.end()+20].strip()[:90]}\u2026)")

        # spelled-out purchasable count
        if "n_purchasable" in truth:
            for m in re.finditer(
                    r"(?<!of )(?<!of the )\b(four|five|six|seven|eight|nine|ten)\s+"
                    r"(?:gate-passing\s+)?(?:compounds?|of them|of which)[^.\n]{0,30}"
                    r"purchasab", text, flags=re.I):
                claimed = words[m.group(1).lower()]
                if claimed != int(truth["n_purchasable"]):
                    record(FAIL, "purchasable count (spelled out)",
                           f"{rel}: says {m.group(1)}, data says {truth['n_purchasable']}")

        # Row counts published as compound counts.  The shortlist and the
        # gate-passing table both contain molecules twice, under two ligand
        # file names, so len(table) overstates the number of compounds.  A
        # document is allowed to quote the row count, but only where it says
        # "rows" or "docked ligands" -- never "compounds".
        for row_key, uniq_key, label in (
                ("n_shortlist_rows", "n_shortlist", "shortlist"),
                ("n_gate_pass_rows", "n_gate_pass", "gate-passing set")):
            if row_key not in truth or uniq_key not in truth:
                continue
            if truth[row_key] == truth[uniq_key]:
                continue
            bad = re.compile(
                r"\b%d\s+(?:unique\s+)?compounds?\b" % truth[row_key], re.I)
            for m in bad.finditer(text):
                snippet = text[max(0, m.start() - 50):m.end() + 30]
                if re.search(r"\brows?\b|docked ligand|ligand files?", snippet, re.I):
                    continue
                record(FAIL, f"{label}: row count quoted as compounds",
                       f"{rel}: says {truth[row_key]} compounds, but that is the "
                       f"row count; {truth[uniq_key]} distinct compounds "
                       f"({truth[row_key] - truth[uniq_key]} duplicated rows) "
                       f"(\u2026{snippet.strip()[:90]}\u2026)")

        # trajectory count
        if "n_trajectories" in truth:
            # Only a claim about the WHOLE campaign counts. "over the 28
            # trajectories whose compounds are in the triage table" and "it was
            # +0.16 at 23 trajectories" are subset claims and are left alone.
            traj_rx = re.compile(
                r"(?<!the )(?<!at )(?<!over )(?<!of )\b(\d+)\s+(?:completed\s+)?"
                r"trajectories(?!\s+whose)(?!\s+in\s)", re.I)
            for m in traj_rx.finditer(text):
                claimed = int(m.group(1))
                if claimed != int(truth["n_trajectories"]):
                    record(FAIL, "trajectory count",
                           f"{rel}: says {claimed}, md_vs_triage.csv has "
                           f"{truth['n_trajectories']}")


def check_word_counts() -> None:
    """Any heading of the form '## X (N words)' must be telling the truth."""
    rx = re.compile(r"^(#+\s+[^\n(]*?)\((\d+)\s+words?[^)]*\)\s*$", re.M)
    for doc in DOCS:
        if not doc.exists():
            continue
        text = doc.read_text(encoding="utf-8", errors="replace")
        rel = str(doc.relative_to(ROOT))
        for m in rx.finditer(text):
            claimed = int(m.group(2))
            start = text.index("\n", m.end()) + 1
            nxt = text.find("\n---", start)
            nxt_h = text.find("\n## ", start)
            end = min(x for x in (nxt, nxt_h, len(text)) if x > 0)
            body = re.sub(r"[*_`]", "", text[start:end]).strip()
            actual = len(body.split())
            if actual == 0:
                continue
            if abs(actual - claimed) > 2:
                record(FAIL, "declared word count",
                       f"{rel}: '{m.group(1).strip()}' claims {claimed}, is {actual}")
            else:
                record(OK, "declared word count",
                       f"{rel}: {m.group(1).strip()} {actual} words")


def check_links() -> None:
    """Every relative markdown link and image must resolve to a real file."""
    rx = re.compile(r"!?\[[^\]]*\]\(([^)\s]+)\)")
    for doc in DOCS:
        if not doc.exists():
            continue
        text = doc.read_text(encoding="utf-8", errors="replace")
        rel = str(doc.relative_to(ROOT))
        for m in rx.finditer(text):
            target = m.group(1)
            if target.startswith(("http://", "https://", "#", "mailto:")):
                continue
            # SMILES strings inside tables look like markdown links to this
            # regex -- "[C@H](C(=O)O)" and friends. A real link has a path
            # separator or a file extension; anything else is chemistry.
            if "/" not in target and not re.search(r"\.[A-Za-z0-9]{1,5}$", target):
                continue
            path = (doc.parent / target.split("#")[0]).resolve()
            if not path.exists():
                record(FAIL, "broken link", f"{rel} -> {target}")


# -------------------------------------------------------------------- main ---

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quiet", action="store_true", help="print only failures")
    args = ap.parse_args()

    truth = compute_truth()
    if not truth:
        print("[ERROR] no data files found; run the triage first.")
        return 2

    print("Recomputed from the data:")
    for k in sorted(truth):
        v = truth[k]
        if isinstance(v, float):
            print(f"  {k:24s} {v:.3f}")
        else:
            print(f"  {k:24s} {v}")
    print()

    check_numeric_claims(truth)
    check_word_counts()
    check_links()

    fails = [r for r in results if r[0] == FAIL]
    warns = [r for r in results if r[0] == WARN]

    for status, check, detail in results:
        if args.quiet and status == OK:
            continue
        mark = {OK: "  ok  ", WARN: " warn ", FAIL: " FAIL "}[status]
        print(f"[{mark}] {check}: {detail}")

    print(f"\n{len(fails)} failed, {len(warns)} warnings, "
          f"{len(results) - len(fails) - len(warns)} passed.")
    if fails:
        print("\nThe documents disagree with the data. Fix the prose, not the data.")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
