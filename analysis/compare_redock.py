#!/usr/bin/env python3
"""Compare a re-docked receptor column against the original, and say whether it matters.

Two receptors in this project were docked against while unmodelled `UNK`/`UNL`
residues were still in the coordinates. The question a re-dock has to answer is
not "did the numbers change" — they always change a little, docking is
stochastic — but "did any conclusion change": does the compound still beat ABA,
and does its breadth across paralogues still hold.

    python analysis/compare_redock.py \
        --redock reports/redock/PYL5_4JDL2C/scores.csv \
        --triage reports/trial4/candidates_full.csv \
        --column score_PYL5_4JDL2_DOCK \
        --out reports/redock/PYL5_4JDL2C
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK = "#191919"
S1, S2 = "#257de0", "#f47230"
GOOD, CRIT = "#0aac23", "#dc3c3d"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--redock", required=True)
    ap.add_argument("--triage", required=True)
    ap.add_argument("--column", required=True, help="the original score column")
    ap.add_argument("--out", required=True)
    ap.add_argument("--reference", default="ligand_ABA")
    args = ap.parse_args()

    new = pd.read_csv(args.redock)
    tri = pd.read_csv(args.triage)
    if args.column not in tri.columns:
        raise SystemExit(f"{args.column} is not a column of {args.triage}")

    ref_rows = new[new["ligand"] == args.reference]
    if ref_rows.empty:
        raise SystemExit(f"the re-dock has no {args.reference} reference score")
    aba_new = float(ref_rows["score_kcal"].iloc[0])

    new = new[new["ligand"] != args.reference]
    m = new.merge(tri[["ligand", args.column, "gate_pass", "zinc_id",
                       "pharm_anchor_class", "promise_score"]],
                  on="ligand", how="inner")
    m = m.rename(columns={"score_kcal": "score_new", args.column: "score_old"})
    m = m.dropna(subset=["score_old", "score_new"])
    if m.empty:
        raise SystemExit("no ligand is present in both the re-dock and the triage table")

    # ABA in the original run, inferred from the delta column if present
    dcol = args.column.replace("score_", "delta_", 1)
    aba_old = None
    if dcol in tri.columns:
        d = tri[[args.column, dcol]].dropna()
        if not d.empty:
            aba_old = float((d[args.column] - d[dcol]).median())

    m["delta_new"] = m["score_new"] - aba_new
    if aba_old is not None:
        m["delta_old"] = m["score_old"] - aba_old
    m["shift"] = m["score_new"] - m["score_old"]

    stats = {
        "n_compared": int(len(m)),
        "aba_new": aba_new,
        "aba_old": aba_old,
        "mean_shift_kcal": float(m["shift"].mean()),
        "median_shift_kcal": float(m["shift"].median()),
        "sd_shift_kcal": float(m["shift"].std()),
        "max_abs_shift_kcal": float(m["shift"].abs().max()),
        "pearson_r": float(m[["score_old", "score_new"]].corr().iloc[0, 1]),
    }
    if aba_old is not None:
        beat_old = m["delta_old"] < 0
        beat_new = m["delta_new"] < 0
        stats.update({
            "beat_aba_before": int(beat_old.sum()),
            "beat_aba_after": int(beat_new.sum()),
            "verdict_flipped": int((beat_old != beat_new).sum()),
            "lost_their_win": int((beat_old & ~beat_new).sum()),
            "gained_a_win": int((~beat_old & beat_new).sum()),
        })
        g = m[m["gate_pass"].astype(bool)]
        if len(g):
            stats["gate_passing_compared"] = int(len(g))
            stats["gate_passing_verdict_flipped"] = int(
                ((g["delta_old"] < 0) != (g["delta_new"] < 0)).sum())

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    m.to_csv(outdir / "redock_comparison.csv", index=False)
    (outdir / "redock_comparison_stats.json").write_text(json.dumps(stats, indent=2))
    print(json.dumps(stats, indent=2))

    # --- figure -----------------------------------------------------------
    # name the receptor in the title: two of these figures sit side by side in
    # the report and an untitled pair is impossible to tell apart.
    receptor_label = (args.column.replace("score_", "").replace("_DOCK", "")
                      .replace("2-", " site ").replace("2_", " ").replace("_", " "))

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11.4, 5.2),
                                  gridspec_kw={"width_ratios": [1.25, 1]})

    gate = m["gate_pass"].astype(bool)
    ax.scatter(m.loc[~gate, "score_old"], m.loc[~gate, "score_new"], s=22,
               color="#c3c3c3", edgecolor="white", linewidth=0.7,
               label="fails a gate", zorder=2)
    ax.scatter(m.loc[gate, "score_old"], m.loc[gate, "score_new"], s=42,
               color=S1, edgecolor="white", linewidth=1.1,
               label="clears every gate", zorder=3)
    lo = float(min(m["score_old"].min(), m["score_new"].min())) - 0.2
    hi = float(max(m["score_old"].max(), m["score_new"].max())) + 0.2
    ax.plot([lo, hi], [lo, hi], color="#9a9a9a", lw=1, ls="--", zorder=1)
    if aba_old is not None:
        ax.axvline(aba_old, color=S2, lw=1, ls=":")
        ax.axhline(aba_new, color=S2, lw=1, ls=":")
        ax.text(aba_old, hi, " ABA", color=S2, fontsize=8.5, va="top")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("score against the original receptor (kcal/mol)")
    ax.set_ylabel("score against the cleaned receptor (kcal/mol)")
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.set_title("Every point on the dashed line is a score the junk residues "
                 "did not change", fontsize=9.5, color="#5a5a5a", loc="left")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(alpha=0.22)
    ax.set_axisbelow(True)

    ax2.hist(m["shift"], bins=28, color=S1, edgecolor="white", linewidth=0.8)
    ax2.axvline(0, color="#9a9a9a", lw=1, ls="--")
    ax2.axvline(stats["mean_shift_kcal"], color=S2, lw=1.6)
    ax2.text(stats["mean_shift_kcal"], ax2.get_ylim()[1],
             f"  mean {stats['mean_shift_kcal']:+.2f}", color=S2, fontsize=9,
             va="top")
    ax2.set_xlabel("cleaned minus original (kcal/mol)")
    ax2.set_ylabel("compounds")
    for sp in ("top", "right"):
        ax2.spines[sp].set_visible(False)
    ax2.grid(axis="y", alpha=0.22)
    ax2.set_axisbelow(True)

    fig.suptitle(f"Re-docking the cleaned receptor \u2014 {receptor_label}", fontsize=13, color=INK,
                 x=0.015, ha="left")
    fig.tight_layout()
    p = outdir / "fig_redock_comparison.png"
    fig.savefig(p, dpi=170)
    plt.close(fig)
    print(f"\nwrote {p}")
    print(f"wrote {outdir / 'redock_comparison.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
