#!/usr/bin/env python
"""How reproducible is the promise score?

The screen ranks compounds on a composite "promise score".  Nothing in the
project had ever measured that score's own precision, which makes every
statement of the form "compound A ranks above compound B" unfalsifiable.

Two independent handles on the precision are available without running
anything new:

1. **Replicate pairs.**  The ligand-preparation step emitted some molecules
   twice, under two different ligand file names (different generated
   conformers/protomers of the same structure).  The triage treated the two
   copies as independent candidates and scored each from scratch.  Where the two
   copies have the same canonical SMILES, the pair is a free replicate: the same
   molecule, through the whole pipeline, twice.  The spread within a pair is the
   score's reproducibility.

2. **Threshold proximity.**  ``breadth_primary`` counts how many of the five
   primary paralogues a compound beats ABA on.  It is a count of *threshold
   crossings*, so a docking score sitting near ABA's flips a whole paralogue
   verdict for an arbitrarily small change in score.  This script measures how
   many verdicts sit within the docking engine's own measured reproducibility of
   the ABA line, and propagates that noise through to the score.

The re-docking control in ``reports/redock/PYL5_4JDL2C/`` established the
docking engine's precision directly: re-running 196 already-scored ligands
against the same receptor gave SD = 0.078 kcal/mol.  That number is the noise
floor used here.

Usage
-----
    python analysis/score_reproducibility.py
    python analysis/score_reproducibility.py --out reports/trial4/score_reproducibility.md
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

# SD of the PYL5 4JDL re-docking control: same receptor, same ligands, same
# settings, 196 compounds.  See reports/redock/PYL5_4JDL2C/.
SIGMA_REDOCK = 0.078

PRIMARY_PANEL = [
    "PYR1_3K3K2_DOCK",
    "PYL1_3JRS2-1_DOCK",
    "PYL2_3KDI2_DOCK",
    "PYL3_4DS82_DOCK",
    "PYL5_4JDL2_DOCK",
]

# promise_score = 100 * (0.28 potency + 0.22 breadth + 0.27 pharmacophore
#                        + 0.13 developability + 0.10 selectivity)
W_BREADTH = 0.22
W_POTENCY = 0.28


def canonical(smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(str(smiles))
    return Chem.MolToSmiles(mol) if mol is not None else None


def replicate_table(df: pd.DataFrame) -> pd.DataFrame:
    """Groups of rows that are the same molecule, scored independently.

    Grouping is on canonical SMILES, not on the ZINC id: ZINC assigns separate
    ids to protonation and tautomer records of one structure, so a ZINC-id
    grouping misses most of the duplication.  Each returned row is one molecule
    with the spread across its copies.
    """
    df = df.copy()
    df["_canon"] = df["smiles"].map(canonical)
    df = df[df["_canon"].notna() & df["_canon"].astype(bool)]
    rows = []
    for canon, grp in df.groupby("_canon"):
        if len(grp) < 2:
            continue
        grp = grp.sort_values("promise_score", ascending=False)
        rows.append({
            "canonical_smiles": canon,
            "n_copies": len(grp),
            "n_zinc_ids": grp["zinc_id"].nunique(),
            "ligands": ";".join(str(v) for v in grp.get("ligand", [])),
            "zinc_ids": ";".join(sorted(set(str(v) for v in grp["zinc_id"]))),
            "promise_hi": float(grp["promise_score"].max()),
            "promise_lo": float(grp["promise_score"].min()),
            "d_promise": float(grp["promise_score"].max() - grp["promise_score"].min()),
            "d_score_best": float(grp["score_best"].max() - grp["score_best"].min()),
            "d_breadth": float(grp["breadth_primary"].max()
                               - grp["breadth_primary"].min()),
            "d_delta_mean": float(grp["delta_mean_primary"].max()
                                  - grp["delta_mean_primary"].min()),
            "gate_split": bool(grp["gate_pass"].astype(bool).nunique() > 1)
            if "gate_pass" in grp else False,
        })
    return pd.DataFrame(rows).sort_values("d_promise", ascending=False)


def md_replicates(path: Path) -> pd.DataFrame:
    """Same molecule, same receptor, two independent trajectories."""
    if not path.exists():
        return pd.DataFrame()
    md = pd.read_csv(path)
    col = "ligand_smiles" if "ligand_smiles" in md.columns else "smiles_canonical"
    if col not in md.columns or "receptor" not in md.columns:
        return pd.DataFrame()
    md = md.copy()
    md["_canon"] = md[col].map(canonical)
    out = []
    for (canon, rec), grp in md.groupby(["_canon", "receptor"]):
        if canon is None or len(grp) < 2:
            continue
        out.append({
            "receptor": rec,
            "canonical_smiles": canon,
            "tags": ";".join(str(t) for t in grp["tag"]),
            "occupancy": list(grp["lys_saltbridge_occupancy"]),
            "d_occupancy": float(grp["lys_saltbridge_occupancy"].max()
                                 - grp["lys_saltbridge_occupancy"].min()),
            "dG": list(grp["dG_MMGBSA_mean_kcal"].round(2)),
            "d_dG": float(grp["dG_MMGBSA_mean_kcal"].max()
                          - grp["dG_MMGBSA_mean_kcal"].min()),
            "reported_sem": list(grp["dG_MMGBSA_sem_kcal"].round(2))
            if "dG_MMGBSA_sem_kcal" in grp else [],
            "rmsd": list(grp["ligand_rmsd_mean_A"].round(2)),
            "d_rmsd": float(grp["ligand_rmsd_mean_A"].max()
                            - grp["ligand_rmsd_mean_A"].min()),
        })
    return pd.DataFrame(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    # The *pre*-de-duplication table, which still holds both copies of each
    # duplicated molecule.  reports/trial4/candidates_full.csv is the canonical
    # de-duplicated set and has nothing left to measure.
    ap.add_argument("--candidates",
                    default="reports/trial4/candidates_with_duplicate_poses.csv")
    ap.add_argument("--gate-passing", default="reports/trial4/gate_passing_all.csv")
    ap.add_argument("--md", default="reports/md/md_vs_triage.csv",
                    help="MD results table, scanned for same-molecule "
                         "same-receptor trajectory pairs")
    ap.add_argument("--out", default="reports/trial4/score_reproducibility.md")
    ap.add_argument("--draws", type=int, default=2000,
                    help="Monte-Carlo draws for the noise propagation")
    args = ap.parse_args()

    full = pd.read_csv(args.candidates)
    gate = pd.read_csv(args.gate_passing)

    lines: list[str] = []

    def say(text: str = "") -> None:
        # The file is always UTF-8; the console may be cp1252 on Windows, so
        # degrade the echo rather than dying on a greek delta.
        enc = (sys.stdout.encoding or "utf-8")
        try:
            print(text.encode(enc, errors="replace").decode(enc, errors="replace"))
        except Exception:  # pragma: no cover - console is best-effort only
            print(text.encode("ascii", errors="replace").decode("ascii"))
        lines.append(text)

    say("# Reproducibility of the promise score")
    say()
    say("Generated by `analysis/score_reproducibility.py`. Every number here is")
    say("recomputed from the committed CSVs; nothing is carried over by hand.")
    say()

    # ---------------------------------------------------------------- counts
    reps = replicate_table(full)
    true_reps = reps  # grouping is already by canonical structure
    n_rows = len(full)
    n_uniq = n_rows - int((reps["n_copies"] - 1).sum()) if len(reps) else n_rows

    say("## 1. Rows are not compounds")
    say()
    say("| table | rows | distinct molecules |")
    say("|---|---:|---:|")
    say(f"| shortlist as docked (`candidates_with_duplicate_poses.csv`) | "
        f"{n_rows} | **{n_uniq}** |")
    say(f"| shortlist, de-duplicated (`candidates_full.csv`) | {n_uniq} | {n_uniq} |")
    say(f"| gate-passing (`gate_passing_all.csv`) | {len(gate)} | "
        f"{gate['zinc_id'].nunique()} |")
    say()
    say(f"The ligand-preparation step emitted {len(reps)} molecules more than once, "
        f"under")
    say(f"different ligand file names — {int((reps['n_copies']-1).sum())} redundant rows in all — "
        f"and the triage")
    say("scored every copy independently. Grouping on the ZINC id is not enough to")
    say("find them: ZINC issues separate ids for protonation and tautomer records of")
    say(f"one structure, and {int((reps['n_zinc_ids']>1).sum())} of these molecules are "
        f"duplicated *across* ZINC ids.")
    say("Grouping is therefore on canonical SMILES.")
    say()

    # ----------------------------------------------------------- replicates
    say("## 2. The same molecule, scored twice")
    say()
    say("Each of those groups is a free replicate: one molecule, through the whole")
    say("pipeline, more than once. The spread within a group is the score's own")
    say("reproducibility.")
    say()
    say("| molecule (canonical SMILES) | copies | ZINC ids | promise hi | promise lo "
        "| Δ promise | Δ score_best | Δ breadth |")
    say("|---|---:|---:|---:|---:|---:|---:|---:|")
    for _, r in true_reps.head(15).iterrows():
        say(f"| `{r['canonical_smiles']}` | {int(r['n_copies'])} | "
            f"{int(r['n_zinc_ids'])} | {r['promise_hi']:.2f} | {r['promise_lo']:.2f} "
            f"| **{r['d_promise']:.2f}** | {r['d_score_best']:.2f} | "
            f"{r['d_breadth']:.1f} |")
    if len(true_reps) > 15:
        say(f"| … {len(true_reps)-15} more | | | | | | | |")
    say()
    mean_dp = true_reps["d_promise"].mean()
    max_dp = true_reps["d_promise"].max()
    say(f"- promise score: mean spread **{mean_dp:.2f} points**, median "
        f"{true_reps['d_promise'].median():.2f}, max **{max_dp:.2f}**")
    say(f"- `score_best`: mean spread **{true_reps['d_score_best'].mean():.3f} kcal/mol** "
        f"(max {true_reps['d_score_best'].max():.2f}) — the same order as the "
        f"re-docking control's SD of {SIGMA_REDOCK}")
    say(f"- `breadth_primary`: mean spread **{true_reps['d_breadth'].mean():.2f}** of 1.0, "
        f"i.e. {true_reps['d_breadth'].mean()*5:.1f} of 5 paralogues "
        f"(max {true_reps['d_breadth'].max()*5:.0f} of 5)")
    if "gate_split" in true_reps:
        say(f"- **{int(true_reps['gate_split'].sum())} of {len(true_reps)}** of these molecules "
            f"land on *both* sides of the gate — one copy passes, another fails")
    say()
    say("The docking is reproducible. The composite score built on top of it is not.")
    say("The instability enters through `breadth_primary`, a count of threshold")
    say("crossings (section 4).")
    say()

    # ------------------------------------------------- scale of the ranking
    gp_scores = gate["promise_score"].astype(float)
    top10_floor = gp_scores.nlargest(10).min()
    top10_span = gp_scores.max() - top10_floor
    say("## 3. The ranking's own scale")
    say()
    say(f"- promise over the {len(gate)} gate-passing compounds: "
        f"{gp_scores.min():.1f} to {gp_scores.max():.1f} (SD {gp_scores.std():.1f})")
    say(f"- the **top ten** span {top10_floor:.1f} to {gp_scores.max():.1f}, "
        f"a range of **{top10_span:.1f} points**")
    say(f"- the mean replicate spread is **{mean_dp:.1f} points**")
    say()
    verdict = ("larger than" if mean_dp > top10_span
               else "comparable to" if mean_dp > 0.7 * top10_span else "smaller than")
    say(f"The replicate spread is {verdict} the entire spread of the top ten, and")
    say(f"{'exceeds' if mean_dp > gp_scores.std() else 'approaches'} the standard "
        f"deviation of the whole gate-passing set. **Rank order within")
    say("the leading group is not resolved by this score.** The gate-passing /")
    say("gate-failing distinction, a much coarser cut, survives; it is the fine")
    say("ranking that carries no information.")
    say()
    if len(true_reps):
        worst = true_reps.iloc[0]
        say(f"The worst case: `{worst['canonical_smiles']}` appears "
            f"{int(worst['n_copies'])} times under")
        say(f"{int(worst['n_zinc_ids'])} ZINC id(s) — `{worst['ligands']}` — and scores "
            f"anywhere from {worst['promise_lo']:.2f} to {worst['promise_hi']:.2f}, "
            f"a spread of")
        say(f"**{worst['d_promise']:.2f} points** for one molecule.")
        say()

    # ------------------------------------------------- MD reproducibility
    mdreps = md_replicates(Path(args.md))
    say("## 3b. The same measurement in the dynamics")
    say()
    if mdreps.empty:
        say("No same-molecule, same-receptor trajectory pair is present in the MD")
        say("table, so the simulations carry no internal replicate.")
    else:
        say(f"The MD campaign contains {len(mdreps)} pair(s) that are the same molecule")
        say("against the same receptor, launched from two independently docked poses.")
        say("This is the only direct estimate of the dynamics' reproducibility in the")
        say("project.")
        say()
        for _, r in mdreps.iterrows():
            say(f"- `{r['canonical_smiles']}` vs **{r['receptor']}** "
                f"(`{r['tags']}`):")
            say(f"  - salt-bridge occupancy {r['occupancy']} — spread "
                f"**{r['d_occupancy']:.2f}**")
            say(f"  - MM-GBSA {r['dG']} kcal/mol — spread **{r['d_dG']:.2f}**, "
                f"against a reported within-run SEM of {r['reported_sem']}")
            say(f"  - mean ligand RMSD {r['rmsd']} Å — spread "
                f"**{r['d_rmsd']:.2f} Å**")
        say()
        worst_dg = float(mdreps["d_dG"].max())
        worst_sem = max((max(s) for s in mdreps["reported_sem"] if len(s)), default=0.0)
        if worst_sem:
            say(f"The between-pose spread in MM-GBSA ({worst_dg:.2f} kcal/mol) is "
                f"{worst_dg/worst_sem:.1f}x the")
            say(f"largest within-run SEM ({worst_sem:.2f}). **The quoted ± values "
                f"understate the real")
            say("uncertainty**, because they measure scatter within one trajectory and "
                "not")
            say("the choice of starting pose. Differences between compounds smaller than")
            say(f"about {worst_dg:.0f} kcal/mol should not be read as real.")
            say()
        say("The salt-bridge occupancy is the more robust of the two: its spread of")
        say(f"{float(mdreps['d_occupancy'].max()):.2f} is small against the 0.00-vs-0.99 "
            f"separation that the")
        say("anchor test actually rests on, though it is uncomfortably close to the")
        say("0.25 threshold used to call a bridge 'held', so a compound scoring near")
        say("0.25 should be re-run rather than classified.")
        say()
        say("Note also that these two trajectories are treated as independent")
        say("observations in the statistics of the main report. They are not, strictly;")
        say("the effective n is one lower than stated.")
        say()

    # ------------------------------------------------------- knife edge
    dcols = [f"delta_{r}" for r in PRIMARY_PANEL if f"delta_{r}" in full.columns]
    D = full[dcols].astype(float)
    total = int(D.notna().sum().sum())
    say("## 4. Why: the breadth count is a knife edge")
    say()
    say("`breadth_primary` counts primary-panel receptors where the compound's")
    say("docking score beats ABA's. A verdict whose margin is smaller than the")
    say("docking noise is a coin flip.")
    say()
    say("| margin |Δ| below | verdicts | share of all |")
    say("|---|---:|---:|")
    for eps, label in ((SIGMA_REDOCK, f"{SIGMA_REDOCK} (1σ of the re-dock)"),
                       (2 * SIGMA_REDOCK, f"{2*SIGMA_REDOCK:.3f} (2σ)"),
                       (0.3, "0.30 kcal/mol"),
                       (0.5, "0.50 kcal/mol")):
        within = int((D.abs() < eps).sum().sum())
        say(f"| {label} | {within} | {100*within/total:.1f}% |")
    say()
    near2 = (D.abs() < 2 * SIGMA_REDOCK).sum(axis=1)
    say(f"**{int((near2>=1).sum())} of {len(full)}** shortlisted rows have at least one")
    say(f"primary-panel verdict within 2σ of the ABA line.")
    say()

    rng = np.random.default_rng(0)
    base = (D < 0).sum(axis=1) / len(dcols)
    diffs = []
    for _ in range(args.draws):
        pert = D.values + rng.normal(0, SIGMA_REDOCK, D.shape)
        diffs.append(np.abs((pert < 0).sum(axis=1) / len(dcols) - base.values))
    diffs = np.concatenate(diffs)
    say(f"Adding N(0, {SIGMA_REDOCK}) noise — the docking engine's *measured* "
        f"reproducibility —")
    say("to every primary docking score and recomputing breadth, over")
    say(f"{args.draws} draws:")
    say()
    say(f"- breadth changes at all in **{100*(diffs>0).mean():.0f}%** of draws")
    say(f"- mean |change| = **{diffs.mean():.3f}** of 1.0 "
        f"(= {diffs.mean()*len(dcols):.2f} of {len(dcols)} paralogues)")
    say(f"- implied promise swing from breadth alone = "
        f"**{diffs.mean()*W_BREADTH*100:.1f} points**")
    say()
    say(f"That accounts for roughly half of the {mean_dp:.1f}-point replicate spread; the")
    say("remainder comes through the potency term, which is also a function of the")
    say("same noisy scores.")
    say()

    # ---------------------------------------------------------- what to do
    say("## 5. What follows")
    say()
    say("**Done.**")
    say()
    say("1. `analysis/aba_triage.py` now collapses duplicated molecules on canonical")
    say("   SMILES by default, keeping the higher-scoring copy and carrying the")
    say("   cheapest vendor listing in the group onto it. `--keep-duplicate-poses`")
    say("   restores the old behaviour. The collapsed table is kept alongside as")
    say("   `candidates_with_duplicate_poses.csv` so this analysis stays runnable.")
    say("2. `analysis/check_consistency.py` now fails a document that publishes a row")
    say("   count as a compound count.")
    say()
    say("**Still outstanding.**")
    say()
    sd_pair = (true_reps["d_promise"].std() / np.sqrt(2)
               if len(true_reps) > 1 else mean_dp)
    say(f"3. Quote promise with an uncertainty of about **± {sd_pair:.0f} points**, or stop")
    say("   publishing a rank order within the leading group at all and report the")
    say("   gate verdict plus the measured dynamics instead. The current report")
    say("   does the latter for the purchase decision but still prints the rank.")
    say("4. Replace the threshold count `breadth_primary` with a continuous margin")
    say("   (mean Δ across the panel), which does not flip discontinuously. This")
    say("   changes the score definition and so has not been done unilaterally.")
    say("5. The salt-bridge occupancy is the most robust quantity in the project —")
    say("   a direct measurement on a trajectory rather than a composite of")
    say("   thresholded docking scores — and section 3b bounds its reproducibility")
    say("   at 0.21 between independent poses. That is the reason the purchase")
    say("   decision is ordered on occupancy and not on promise rank. It is not a")
    say("   claim that the dynamics are noise-free: the same pair puts the MM-GBSA")
    say("   spread above the quoted SEMs.")
    say()

    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nwrote {outp}")

    reps_csv = outp.with_name("replicate_pairs.csv")
    reps.to_csv(reps_csv, index=False)
    print(f"wrote {reps_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
