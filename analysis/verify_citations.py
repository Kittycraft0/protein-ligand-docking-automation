#!/usr/bin/env python
"""Check every reference in the report against Crossref.

A reference list is the one part of a report a reader cannot check without
leaving it, and a plausible-looking citation to a paper that does not exist is
worse than no citation at all. This script parses the numbered reference list out
of the report and, for each entry, asks Crossref whether a work by that title
exists and whether the journal, year, volume and first-author surname printed in
the report match the registered metadata.

It does not judge whether a reference *supports* the sentence citing it -- only
that the work exists and is described correctly. A PASS means the bibliographic
details are real. Structural references (PDB entries) and anything Crossref does
not index are reported as UNCHECKED rather than silently passed.

Usage
-----
    python analysis/verify_citations.py
    python analysis/verify_citations.py --report reports/ABA_analogue_screening_report.md \
                                        --out reports/citations.md

Exits non-zero if any reference comes back MISMATCH or NOT-FOUND.
"""

from __future__ import annotations

import argparse
import difflib
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

CROSSREF = "https://api.crossref.org/works"
# Crossref asks automated clients to identify themselves.  A generic client name
# only -- no user, project or contact details go to an external service.
HEADERS = {"User-Agent": "citation-check/1.0 (automated bibliographic check)"}

REF_RX = re.compile(r"^(\d+)\.\s+(.*)$")


def strip_markup(text: str) -> str:
    text = re.sub(r"\*+", "", text)
    text = re.sub(r"\s+", " ", text)
    return text.strip()


def parse_references(report: Path) -> list[tuple[int, str]]:
    lines = report.read_text(encoding="utf-8").splitlines()
    try:
        start = next(i for i, l in enumerate(lines)
                     if re.match(r"^##\s+\d+\.\s+References", l))
    except StopIteration:
        raise SystemExit("could not find a '## N. References' heading")
    out = []
    for line in lines[start + 1:]:
        if line.startswith("---") or line.startswith("## "):
            break
        m = REF_RX.match(line.strip())
        if m:
            out.append((int(m.group(1)), strip_markup(m.group(2))))
    return out


def extract_fields(ref: str) -> dict:
    """Pull the checkable fields out of a reference string."""
    year = None
    m = re.search(r"\((\d{4})\)", ref)
    if m:
        year = int(m.group(1))
    # Title: between the author block and the italicised journal.  The authors
    # end at the first '.' followed by a capitalised word that is not an initial.
    title = None
    m = re.search(r"(?:et al\.|&\s+[A-Z][a-z\-]+(?:\s+[A-Z]\.)*)\s*(.+?)\.\s", ref)
    if m:
        title = m.group(1)
    else:
        # "Surname A. B. Title here. Journal ..."
        m = re.match(r"^(?:[A-Z][A-Za-z\-\u2019']+(?:\s+[A-Z]\.?-?[A-Z]?\.?)+[,.]?\s*)+(.+?)\.\s", ref)
        if m:
            title = m.group(1)
    first_author = None
    m = re.match(r"^([A-Z][A-Za-z\-\u2019']+)", ref)
    if m:
        first_author = m.group(1)
    doi = None
    m = re.search(r"doi:([^\s]+)", ref, re.I)
    if m:
        doi = m.group(1).rstrip(".")
    # "PDB 7CNO", "PDB entry 7CNO", "Protein Data Bank entry 7CNO".  Markup is
    # already stripped, but the word "entry" may sit between.
    pdb = re.search(
        r"\b(?:PDB|Protein Data Bank)\s+(?:entry\s+)?([0-9][A-Za-z0-9]{3})\b", ref)
    volume = None
    m = re.search(r"\b(\d{1,4})\s*,\s*(?:e?\d|[A-Za-z]*\d)", ref)
    if m:
        volume = m.group(1)
    return {"year": year, "title": title, "first_author": first_author,
            "doi": doi, "pdb": pdb.group(1) if pdb else None, "volume": volume}


# References this script cannot reach, each with how it *was* verified.  An
# entry here still prints as a separate status, never as a Crossref PASS, so the
# distinction between "a machine checked this" and "a person read this" survives
# in the output.
MANUAL = {
    "10.3303/CET1649023": (
        "verified by reading the publisher's PDF at aidic.it/cet/16/49/023.pdf: "
        "title, four authors, journal, volume 49, pages 133-138 and this DOI are "
        "all printed on the article; CET registers DOIs outside Crossref"),
}


def check_pdb(code: str) -> tuple[bool, str]:
    """Confirm a PDB entry exists, via the RCSB public API."""
    url = f"https://data.rcsb.org/rest/v1/core/entry/{code.lower()}"
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=30) as fh:
            data = json.load(fh)
    except Exception as exc:
        return False, f"RCSB lookup for {code} failed: {exc}"
    title = (data.get("struct") or {}).get("title", "")
    method = [m.get("method") for m in (data.get("exptl") or [])]
    released = ((data.get("rcsb_accession_info") or {})
                .get("initial_release_date", ""))[:10]
    return True, f"RCSB {code.upper()}: \"{title}\" ({'; '.join(m for m in method if m)}, released {released})"


def crossref_by_doi(doi: str) -> dict | None:
    url = f"{CROSSREF}/{urllib.parse.quote(doi)}"
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=30) as fh:
            return json.load(fh)["message"]
    except Exception:
        return None


# Crossref indexes post-publication commentary whose title embeds the original
# paper's title, which otherwise scores as a near-perfect match and masks the
# real article.
COMMENTARY_RX = re.compile(
    r"^(faculty opinions recommendation of|correction to|erratum|"
    r"comment on|reply to|retraction)", re.I)


def crossref_by_title(title: str) -> tuple[dict | None, float]:
    """Best Crossref match for a title, with its similarity score.

    A reference list often abbreviates a long title, so a report title that is a
    clean prefix of the registered one is treated as a match: the score is taken
    over the overlapping portion rather than the whole string.
    """
    q = urllib.parse.urlencode({"query.bibliographic": title, "rows": 5})
    try:
        req = urllib.request.Request(f"{CROSSREF}?{q}", headers=HEADERS)
        with urllib.request.urlopen(req, timeout=30) as fh:
            items = json.load(fh)["message"]["items"]
    except Exception:
        return None, 0.0
    best, best_score = None, 0.0
    want = title.lower().rstrip(". ")
    for it in items:
        cand = (it.get("title") or [""])[0]
        if not cand or COMMENTARY_RX.match(cand):
            continue
        low = cand.lower()
        full = difflib.SequenceMatcher(None, want, low).ratio()
        # Reward a clean prefix: "AutoDock Vina: improving the speed and accuracy
        # of docking" is a faithful short form of the registered title.
        prefix = difflib.SequenceMatcher(None, want, low[:len(want)]).ratio()
        score = max(full, prefix)
        if score > best_score:
            best, best_score = it, score
    return (best, best_score) if best_score >= 0.72 else (None, best_score)


def year_of(msg: dict) -> int | None:
    for key in ("published-print", "published-online", "issued", "created"):
        parts = (msg.get(key) or {}).get("date-parts") or []
        if parts and parts[0] and parts[0][0]:
            return int(parts[0][0])
    return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--report", default="reports/ABA_analogue_screening_report.md")
    ap.add_argument("--out", default="reports/citations.md")
    ap.add_argument("--sleep", type=float, default=0.4,
                    help="pause between Crossref calls, to stay polite")
    args = ap.parse_args()

    refs = parse_references(Path(args.report))
    print(f"parsed {len(refs)} references from {args.report}\n")

    rows = []
    for num, ref in refs:
        f = extract_fields(ref)
        if f["pdb"] and not f["doi"]:
            ok, detail = check_pdb(f["pdb"])
            time.sleep(args.sleep)
            rows.append((num, ref, "PASS" if ok else "NOT-FOUND", detail, detail))
            print(f"[{num:2d}] {'PASS' if ok else 'NOT-FOUND':9s} via RCSB        "
                  f"PDB {f['pdb']}")
            continue
        if f["doi"] and f["doi"] in MANUAL:
            rows.append((num, ref, "MANUAL", MANUAL[f["doi"]], ""))
            print(f"[{num:2d}] MANUAL     read by hand   {f['doi']}")
            continue
        msg = crossref_by_doi(f["doi"]) if f["doi"] else None
        how = "DOI" if msg else ""
        title_score = 1.0 if msg else 0.0
        if msg is None and f["title"]:
            msg, title_score = crossref_by_title(f["title"])
            how = "title search" if msg else ""
        time.sleep(args.sleep)
        if msg is None:
            # A DOI the report prints but Crossref will not resolve is a
            # different situation from a title nothing matches: some publishers
            # register DOIs elsewhere.  Say which it is.
            if f["doi"]:
                rows.append((num, ref, "UNCHECKED",
                             f"DOI {f['doi']} printed in the report is not "
                             f"resolvable through Crossref; verify at the "
                             f"publisher", ""))
                print(f"[{num:2d}] UNCHECKED  DOI not in Crossref: {f['doi']}")
            else:
                rows.append((num, ref, "NOT-FOUND",
                             f"no Crossref record matched this title "
                             f"(best similarity {title_score:.2f})", ""))
                print(f"[{num:2d}] NOT-FOUND  {(f['title'] or ref)[:70]}")
            continue

        got_title = (msg.get("title") or [""])[0]
        got_journal = (msg.get("container-title") or [""])[0]
        got_year = year_of(msg)
        got_vol = msg.get("volume")
        got_first = ""
        if msg.get("author"):
            got_first = msg["author"][0].get("family", "") or ""

        problems = []
        if f["year"] and got_year and abs(f["year"] - got_year) > 1:
            problems.append(f"year {f['year']} vs {got_year}")
        if f["volume"] and got_vol and f["volume"] != str(got_vol):
            problems.append(f"volume {f['volume']} vs {got_vol}")
        if f["first_author"] and got_first and \
                f["first_author"].lower() not in got_first.lower() and \
                got_first.lower() not in f["first_author"].lower():
            problems.append(f"first author {f['first_author']} vs {got_first}")

        # A title that is neither the registered title nor a clean short form of
        # it is the failure mode that matters most: it is how a citation to a
        # real paper acquires a description of a paper that does not exist.
        if f["title"] and title_score < 0.90 and how == "title search":
            problems.append(
                f"printed title differs from the registered title "
                f"(similarity {title_score:.2f}): registered as \"{got_title}\"")

        status = "MISMATCH" if problems else "PASS"
        detail = "; ".join(problems) if problems else "title, author, year and volume agree"
        found = f"{got_first} et al., *{got_title}*, {got_journal} {got_vol} ({got_year}), doi:{msg.get('DOI')}"
        rows.append((num, ref, status, detail, found))
        print(f"[{num:2d}] {status:9s} via {how:13s} {got_title[:60]}")

    n_pass = sum(1 for r in rows if r[2] == "PASS")
    n_bad = sum(1 for r in rows if r[2] in ("MISMATCH", "NOT-FOUND"))
    n_manual = sum(1 for r in rows if r[2] == "MANUAL")
    n_unchecked = sum(1 for r in rows if r[2] == "UNCHECKED")

    lines = [
        "# Citation verification",
        "",
        "Generated by `analysis/verify_citations.py`, which queries Crossref for",
        "every numbered reference in `ABA_analogue_screening_report.md` and compares",
        "the registered metadata against what the report prints.",
        "",
        "It checks that a cited work **exists and is described correctly**. It does",
        "not check that the work supports the sentence citing it; that remains a",
        "reading task. Structural database entries are not indexed by Crossref and",
        "are checked against the RCSB API instead. A reference this script cannot",
        "reach at all is marked `read by hand` only where someone has read the",
        "article itself, with the note saying what was read -- never as a PASS.",
        "",
        f"**{n_pass} machine-verified, {n_manual} verified by reading the "
        f"article, {n_bad} failing, {n_unchecked} unchecked, "
        f"{len(rows)} total.**",
        "",
        "| # | status | as printed in the report | what Crossref holds |",
        "|---:|---|---|---|",
    ]
    for num, ref, status, detail, found in rows:
        mark = {"PASS": "**PASS**", "MISMATCH": "**MISMATCH**",
                "NOT-FOUND": "**NOT FOUND**", "UNCHECKED": "unchecked",
                "MANUAL": "read by hand"}[status]
        shown = ref if len(ref) < 180 else ref[:177] + "..."
        lines.append(f"| {num} | {mark} | {shown} | {found or detail} |")
    lines += ["", f"Last run: {time.strftime('%Y-%m-%d')}.", ""]

    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text("\n".join(lines), encoding="utf-8")
    print(f"\n{n_pass} machine-verified, {n_manual} read by hand, "
          f"{n_bad} failing, {n_unchecked} unchecked")
    print(f"wrote {outp}")
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())
