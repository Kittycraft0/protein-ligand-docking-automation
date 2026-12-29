#!/usr/bin/env python3
"""Test the triage's central claim against the molecular dynamics.

The triage asserts that a compound without an acidic or anion-mimetic group
cannot engage the invariant pocket lysine, and so has no route to receptor
activation however well it docks. That is a structural argument, not a measured
one. A trajectory can check it: compute what fraction of frames each ligand
spends salt-bridged to the pocket lysine, and see whether it tracks the anchor
class the triage assigned from the molecule's SMILES alone.

    python analysis/md_vs_triage.py \
        --md reports/md/md_analysis_tierA.csv \
        --triage reports/trial4/candidates_full.csv \
        --out reports/md
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# The project accumulated four spellings of the same compound. MD folder names
# drop the ".xaa_" infix entirely: CDABMM.xaa_302 -> CDABMM302.
_TRIAGE_KEY = re.compile(r"^([A-Z]{6})\.xaa_(?:model_)?(\d+)")
_MD_KEY = re.compile(r"^([A-Z]{6})(\d+)$")

INK = "#191919"
S1, S2, S3, S4 = "#257de0", "#f47230", "#00b894", "#f2a600"
GOOD, CRIT = "#0aac23", "#dc3c3d"

ANCHOR_COLOUR = {
    "anionic": S1,
    "anion_mimic": S3,
    "weak_mimic": S4,
    "none": S2,
}
ANCHOR_LABEL = {
    "anionic": "anionic (carboxylate / tetrazole)",
    "anion_mimic": "anion mimic (sulfonamide)",
    "weak_mimic": "weak mimic (amide / ester)",
    "none": "no anchor",
}


def key_from_triage(name: str) -> str | None:
    m = _TRIAGE_KEY.match(str(name).strip())
    return f"{m.group(1)}{int(m.group(2))}" if m else None


def key_from_md(name: str) -> str | None:
    m = _MD_KEY.match(str(name).strip())
    return f"{m.group(1)}{int(m.group(2))}" if m else None


def spearman_p(rho: float, n: int) -> float:
    """
    Two-sided p for a Spearman rho, via the t approximation
    t = rho * sqrt((n-2) / (1 - rho^2)) on n-2 degrees of freedom.

    The t distribution's tail is evaluated from the regularised incomplete beta
    function, computed by its continued fraction, because scipy is not in this
    project's environment. Accurate to well under the precision anyone should
    read into a correlation of two dozen points.
    """
    from math import sqrt, lgamma, exp, inf

    if n < 3 or abs(rho) >= 1.0:
        return 0.0 if abs(rho) >= 1.0 else 1.0
    df = n - 2
    tt = rho * sqrt(df / (1.0 - rho * rho))
    x = df / (df + tt * tt)
    a, b = df / 2.0, 0.5

    def betacf(a, b, x, itmax=300, eps=3e-16):
        qab, qap, qam = a + b, a + 1.0, a - 1.0
        c, d = 1.0, 1.0 - qab * x / qap
        if abs(d) < 1e-300:
            d = 1e-300
        d = 1.0 / d
        h = d
        for m in range(1, itmax + 1):
            m2 = 2 * m
            aa = m * (b - m) * x / ((qam + m2) * (a + m2))
            d = 1.0 + aa * d
            c = 1.0 + aa / c
            if abs(d) < 1e-300:
                d = 1e-300
            if abs(c) < 1e-300:
                c = 1e-300
            d = 1.0 / d
            h *= d * c
            aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
            d = 1.0 + aa * d
            c = 1.0 + aa / c
            if abs(d) < 1e-300:
                d = 1e-300
            if abs(c) < 1e-300:
                c = 1e-300
            d = 1.0 / d
            delta = d * c
            h *= delta
            if abs(delta - 1.0) < eps:
                break
        return h

    if x <= 0.0:
        ib = 0.0
    elif x >= 1.0:
        ib = 1.0
    else:
        lbeta = lgamma(a) + lgamma(b) - lgamma(a + b)
        front = exp(a * __import__("math").log(x) + b * __import__("math").log(1 - x) - lbeta)
        ib = (front * betacf(a, b, x) / a if x < (a + 1) / (a + b + 2)
              else 1.0 - exp(b * __import__("math").log(1 - x) + a * __import__("math").log(x) - lbeta)
              * betacf(b, a, 1 - x) / b)
    return float(min(1.0, max(0.0, ib)))


def fisher_one_sided(a: int, b: int, c: int, d: int) -> float:
    """
    One-sided Fisher exact p for the 2x2

        [[a, b],
         [c, d]]

    under the null that engagement is independent of carrying an anchor,
    against the alternative that anchor-bearing compounds engage more often.
    Sums the hypergeometric probability of `a` and of every more extreme table
    with the same margins.
    """
    from math import comb

    r1, r2 = a + b, c + d
    c1, n = a + c, a + b + c + d
    if min(r1, r2, c1, n - c1) == 0:
        return 1.0
    total = comb(n, c1)
    p = 0.0
    for k in range(a, min(r1, c1) + 1):
        p += comb(r1, k) * comb(r2, c1 - k) / total
    return float(min(1.0, p))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--md", required=True)
    ap.add_argument("--triage", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tierA", default="Molecular_Dynamics/tierA_implicit",
                    help="tier-A run directory, for the simulated net charge")
    ap.add_argument("--occupancy-cut", type=float, default=0.25,
                    help="fraction of frames salt-bridged to call the anchor engaged")
    args = ap.parse_args()

    md = pd.read_csv(args.md)
    tri = pd.read_csv(args.triage)

    md["key"] = md["ligand"].map(key_from_md)
    tri["key"] = tri["ligand"].map(key_from_triage)

    cols = ["key", "pharm_anchor_class", "formal_charge", "promise_score",
            "delta_mean_primary", "n_beat_aba_primary", "gate_pass", "zinc_id",
            "smiles_canonical",
            "price_per_gram_gramscale_usd", "vendor_gramscale"]
    cols = [c for c in cols if c in tri.columns]
    m = md.merge(tri[cols].drop_duplicates("key"), on="key", how="left")

    matched = int(m["pharm_anchor_class"].notna().sum())
    print(f"{len(m)} trajectories, {matched} matched to the triage table")

    # Most of the first MD queue was ordered by price and never entered the
    # 539-compound shortlist, so the join alone leaves the table mostly empty.
    # The anchor class is a property of the molecule, not of the shortlist, so
    # derive it for the rest from each trajectory's own SMILES using the triage's
    # own pharmacophore definition — the point of the test is that the class is
    # predictable from structure before any simulation is run.
    if m["pharm_anchor_class"].isna().any() and "ligand_smiles" in m.columns:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        from aba_triage import Pharmacophore

        pharm = Pharmacophore()
        n_derived = 0
        for i, r in m.iterrows():
            if pd.notna(r.get("pharm_anchor_class")):
                continue
            smi = r.get("ligand_smiles")
            if not isinstance(smi, str) or not smi.strip():
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            m.at[i, "pharm_anchor_class"] = pharm.evaluate(mol)["pharm_anchor_class"]
            n_derived += 1
        print(f"  derived the anchor class from SMILES for {n_derived} more")

    # The charge that matters is the one actually simulated — the pH 7.4
    # microspecies the MD pipeline built, not the neutral form in the catalogue
    # SMILES. Each run records it.
    sim_q: dict[str, float] = {}
    sim_dg: dict[str, tuple] = {}
    for sp in Path(args.tierA).glob("*/summary.json"):
        try:
            s = json.loads(sp.read_text())
        except Exception:
            continue
        q = s.get("ligand_formal_charge")
        if q is not None:
            sim_q[sp.parent.name] = q
        dg = s.get("dG_MMGBSA_mean_kcal")
        if dg is not None:
            sim_dg[sp.parent.name] = (dg, s.get("dG_MMGBSA_sem_kcal"))
    # MD7 may have been run with --no-mmgbsa to keep the GPU free for the
    # campaign; the energies are in each run's own summary either way.
    if sim_dg:
        for col, j in (("dG_MMGBSA_mean_kcal", 0), ("dG_MMGBSA_sem_kcal", 1)):
            filled = m["tag"].map(lambda k, j=j: sim_dg.get(k, (None, None))[j])
            m[col] = m[col].fillna(filled) if col in m.columns else filled
    if sim_q:
        m["simulated_charge"] = m["tag"].map(sim_q)
        print(f"  simulated net charge recovered for "
              f"{int(m['simulated_charge'].notna().sum())} runs")

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    m.to_csv(outdir / "md_vs_triage.csv", index=False)

    occ = "lys_saltbridge_occupancy"
    ok = m[m["pharm_anchor_class"].notna() & m[occ].notna()].copy()
    if ok.empty:
        print("nothing matched; no figure written")
        return 0

    # --- the test ---------------------------------------------------------
    anionic = ok["pharm_anchor_class"].isin(["anionic", "anion_mimic"])
    engaged = ok[occ] >= args.occupancy_cut
    tab = pd.crosstab(anionic.map({True: "anchor present", False: "no anchor"}),
                      engaged.map({True: "salt bridge held", False: "not held"}))
    print("\nAnchor class (from SMILES) against salt-bridge occupancy (from MD):")
    print(tab.to_string())

    stats = {
        "n_trajectories": int(len(ok)),
        "occupancy_cut": args.occupancy_cut,
        "with_anchor": int(anionic.sum()),
        "with_anchor_engaged": int((anionic & engaged).sum()),
        "without_anchor": int((~anionic).sum()),
        "without_anchor_engaged": int((~anionic & engaged).sum()),
        "mean_occupancy_with_anchor": float(ok.loc[anionic, occ].mean()) if anionic.any() else None,
        "mean_occupancy_without_anchor": float(ok.loc[~anionic, occ].mean()) if (~anionic).any() else None,
    }
    qcol = "simulated_charge" if "simulated_charge" in ok.columns else "formal_charge"
    if qcol in ok.columns and ok[qcol].notna().any():
        neg = ok[qcol] <= 0
        stats["charge_column"] = qcol
        stats["mean_occupancy_charge_le_0"] = (
            float(ok.loc[neg, occ].mean()) if neg.any() else None)
        stats["mean_occupancy_charge_gt_0"] = (
            float(ok.loc[~neg, occ].mean()) if (~neg).any() else None)
        stats["n_charge_le_0"] = int(neg.sum())
        stats["n_charge_gt_0"] = int((~neg).sum())
    # Fisher's exact test on the 2x2. Computed from first principles rather
    # than pulled from scipy, which is not in this project's environment, and
    # exact is the right test at this sample size anyway.
    a = int((anionic & engaged).sum())
    b = int((anionic & ~engaged).sum())
    c = int((~anionic & engaged).sum())
    d = int((~anionic & ~engaged).sum())
    stats["contingency"] = {"anchor_engaged": a, "anchor_not_engaged": b,
                            "none_engaged": c, "none_not_engaged": d}
    stats["fisher_exact_p_one_sided"] = fisher_one_sided(a, b, c, d)
    # Does the promise score, computed before any simulation, predict the
    # dynamical outcome? Spearman rather than Pearson: the question is whether
    # the ranking carries information, not whether the relationship is linear.
    have_promise = ok["promise_score"].notna()
    for target, label in (("lys_saltbridge_occupancy", "occupancy"),
                          ("dG_MMGBSA_mean_kcal", "dG")):
        if target not in ok.columns:
            continue
        sub = ok[have_promise & ok[target].notna()]
        if len(sub) >= 6:
            rho = float(sub["promise_score"].corr(sub[target], method="spearman"))
            stats[f"spearman_promise_vs_{label}"] = rho
            stats[f"spearman_promise_vs_{label}_p"] = spearman_p(rho, len(sub))
            stats[f"n_promise_vs_{label}"] = int(len(sub))
    # Docking's own prediction, for comparison: if the docking delta ranks the
    # dynamical outcome as well as the promise score does, the triage added
    # nothing.
    if "delta_mean_primary" in ok.columns:
        sub = ok[ok["delta_mean_primary"].notna() & ok[occ].notna()]
        if len(sub) >= 6:
            rho_d = float(sub["delta_mean_primary"].corr(sub[occ], method="spearman"))
            stats["spearman_dockingdelta_vs_occupancy"] = rho_d
            stats["spearman_dockingdelta_vs_occupancy_p"] = spearman_p(rho_d, len(sub))
            stats["n_dockingdelta_vs_occupancy"] = int(len(sub))
    (outdir / "md_vs_triage_stats.json").write_text(json.dumps(stats, indent=2))
    print("\n" + json.dumps(stats, indent=2))

    # --- figure 1: polar contact against true salt bridge -----------------
    # One bar of salt-bridge occupancy and twelve zeros hides the finding. The
    # informative contrast is between any polar contact with the lysine, which
    # neutral ligands make freely, and an ionic one, which only an anion can
    # make. The gap between the two bars for a given compound is the point.
    pol = "lys_polar_contact_occupancy"
    has_pol = pol in ok.columns
    s = ok.sort_values([pol if has_pol else occ, occ], ascending=True)
    y = np.arange(len(s))
    h = 0.36
    fig, ax = plt.subplots(figsize=(9.6, max(3.4, 0.56 * len(s) + 1.8)))
    if has_pol:
        ax.barh(y + h / 2 + 0.02, s[pol], height=h, color="#c9d9ef",
                edgecolor="white", linewidth=1.4,
                label="any ligand O or N within 4 Å (polar contact)")
    ax.barh(y - h / 2 - 0.02, s[occ], height=h, color=S1,
            edgecolor="white", linewidth=1.4,
            label="a formally anionic ligand atom within 4 Å (salt bridge)")
    labels = []
    for _, r in s.iterrows():
        cls = r["pharm_anchor_class"]
        mark = "●" if cls in ("anionic", "anion_mimic") else "○"
        name = str(r["tag"]).split("__")[0]
        if "ABA" in name.upper():
            name = "(+)-ABA  \u2014 reference"
        labels.append(f"{mark}  {name}")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlim(0, 1.06)
    ax.set_xlabel("fraction of the 2 ns trajectory")
    for yi, (_, r) in zip(y, s.iterrows()):
        if has_pol and r[pol] > 0.005:
            ax.text(r[pol] + 0.012, yi + h / 2 + 0.02, f"{r[pol]:.2f}",
                    va="center", fontsize=8.2, color="#5a5a5a")
        ax.text(max(r[occ], 0) + 0.012, yi - h / 2 - 0.02, f"{r[occ]:.2f}",
                va="center", fontsize=8.2, color=INK,
                weight="bold" if r[occ] > 0 else "normal")
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    ax.set_title("A contact with the pocket lysine is not a salt bridge",
                 fontsize=12.5, color=INK, pad=34, loc="left")
    ax.text(0, 1.008, "● carries an anionic or anion-mimetic group        "
                      "○ does not", transform=ax.transAxes,
            fontsize=8.8, color="#6a6a6a", va="bottom")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(axis="x", alpha=0.22)
    ax.set_axisbelow(True)
    fig.tight_layout()
    p1 = outdir / "fig_md_lys_occupancy.png"
    fig.savefig(p1, dpi=170)
    plt.close(fig)
    print(f"\nwrote {p1}")

    # --- figure 2: MM-GBSA against pose retention, sized by occupancy -----
    if "dG_MMGBSA_mean_kcal" in ok.columns and ok["dG_MMGBSA_mean_kcal"].notna().any():
        fig, ax = plt.subplots(figsize=(7.4, 5.2))
        for cls, grp in ok.groupby("pharm_anchor_class"):
            ax.scatter(grp["ligand_rmsd_mean_A"], grp["dG_MMGBSA_mean_kcal"],
                       s=40 + 260 * grp[occ].fillna(0),
                       color=ANCHOR_COLOUR.get(cls, "#9a9a9a"),
                       edgecolor="white", linewidth=1.6, alpha=0.9,
                       label=ANCHOR_LABEL.get(cls, str(cls)), zorder=3)
        for _, r in ok.iterrows():
            if r[occ] >= args.occupancy_cut:
                ax.annotate(str(r["ligand"]),
                            (r["ligand_rmsd_mean_A"], r["dG_MMGBSA_mean_kcal"]),
                            textcoords="offset points", xytext=(9, 5),
                            fontsize=8.5, color=INK)
        ax.axvline(2.5, color="#9a9a9a", lw=1, ls="--")
        ax.text(2.56, ax.get_ylim()[1], "pose lost →", fontsize=8.5,
                color="#6a6a6a", va="top")
        ax.set_xlabel("mean ligand RMSD from the docked pose (Å)")
        ax.set_ylabel("MM-GBSA ΔG (kcal/mol)")
        ax.set_title("Marker size is salt-bridge occupancy", fontsize=11,
                     color="#5a5a5a", loc="left")
        ax.legend(frameon=False, fontsize=9, loc="best")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.grid(alpha=0.22)
        ax.set_axisbelow(True)
        fig.suptitle("Molecular dynamics separates compounds docking scored alike",
                     fontsize=12.5, color=INK, x=0.02, ha="left")
        fig.tight_layout()
        p2 = outdir / "fig_md_energy_vs_pose.png"
        fig.savefig(p2, dpi=170)
        plt.close(fig)
        print(f"wrote {p2}")

    # --- markdown table ---------------------------------------------------
    s2 = ok.sort_values(occ, ascending=False)
    lines = ["| ligand | ZINC | receptor | anchor (predicted) | net charge (simulated) | "
             "Lys occupancy | ligand RMSD (Å) | ΔG (kcal/mol) |",
             "|---|---|---|---|---:|---:|---:|---:|"]
    for _, r in s2.iterrows():
        q = r.get("simulated_charge", r.get("formal_charge"))
        dg = r.get("dG_MMGBSA_mean_kcal")
        sem = r.get("dG_MMGBSA_sem_kcal")
        # MD7 copies the mean across from the run summary but not the standard
        # error, so a missing SEM must not blank out a perfectly good energy.
        if pd.isna(dg):
            dgs = "—"
        elif pd.isna(sem):
            dgs = f"{dg:.1f}"
        else:
            dgs = f"{dg:.1f} ± {sem:.1f}"
        zinc = r.get("zinc_id")
        zinc = f"`{zinc}`" if isinstance(zinc, str) and zinc.strip() and zinc != "nan" else "—"
        qs = "—" if pd.isna(q) else ("0" if int(q) == 0 else f"{int(q):+d}")
        lines.append(
            f"| {r['ligand']} | {zinc} "
            f"| {str(r['receptor']).replace('_DOCK', '')} "
            f"| {ANCHOR_LABEL.get(r['pharm_anchor_class'], '—')} "
            f"| {qs} "
            f"| **{r[occ]:.2f}** | {r['ligand_rmsd_mean_A']:.2f} | {dgs} |")
    (outdir / "md_vs_triage_table.md").write_text("\n".join(lines) + "\n",
                                                  encoding="utf-8")
    print(f"wrote {outdir / 'md_vs_triage_table.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
