#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
make_candidate_figures.py -- publication figures for the triage output.

Renders:
  * fig_candidate_grid.png      2-D structures of the top N candidates, each
                                annotated with ID, promise score, score
                                advantage over ABA, and gram-scale price
  * fig_reference_agonists.png  ABA, quinabactin and opabactin drawn the same
                                way, with the Lys59 anchor highlighted, so a
                                reader can see the shared pharmacophore
  * fig_anchor_breakdown.png    how the hit list splits by anchor chemotype
  * fig_property_space.png      MW / cLogP / TPSA of the hit list against the
                                reference agonists
  * fig_funnel.png              the cascade from library to shortlist

Usage
-----
  python analysis/make_candidate_figures.py --ranked reports/trial4/candidates_ranked.csv \
      --full reports/trial4/candidates_full.csv --out reports/trial4/figures --top 12
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from rdkit import Chem, RDLogger
from rdkit.Chem import Draw, AllChem, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

# RDKit's legacy 2-D layout collapses fused/bridged systems onto themselves for
# some of these hits; CoordGen (the Schrodinger layout engine bundled with
# RDKit) handles them correctly and is what the depictions below rely on.
rdDepictor.SetPreferCoordGen(True)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrow  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from aba_triage import ABA_SMILES, REFERENCE_AGONISTS, ANCHOR_SMARTS  # noqa: E402

INK = "#202124"
MUTED = "#5f6368"
ACCENT = "#1a73e8"
WARM = "#c5221f"
GREEN = "#188038"
GREY = "#dadce0"


def anchor_atoms(mol):
    """Atom indices belonging to any Lys59-anchor group."""
    hits = set()
    for smarts in ANCHOR_SMARTS.values():
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            continue
        for match in mol.GetSubstructMatches(patt):
            hits.update(match)
    return sorted(hits)


def draw_grid(records, out_path, mols_per_row=4, sub=(330, 290), title=None):
    mols, legends, highlights = [], [], []
    for r in records:
        mol = Chem.MolFromSmiles(r["smiles"])
        if mol is None:
            continue
        rdDepictor.Compute2DCoords(mol)
        rdDepictor.StraightenDepiction(mol)
        mols.append(mol)
        legends.append(r["legend"])
        highlights.append(anchor_atoms(mol))

    if not mols:
        return None

    n_rows = math.ceil(len(mols) / mols_per_row)
    width = sub[0] * mols_per_row
    height = sub[1] * n_rows
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height, sub[0], sub[1])
    opts = drawer.drawOptions()
    opts.legendFontSize = 15
    opts.legendFraction = 0.22
    opts.bondLineWidth = 2
    opts.addStereoAnnotation = True
    drawer.DrawMolecules(
        mols, legends=legends,
        highlightAtoms=highlights,
        highlightAtomColors=[{i: (1.0, 0.85, 0.4) for i in h} for h in highlights],
    )
    drawer.FinishDrawing()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(drawer.GetDrawingText())
    return out_path


def fmt_price(row):
    for col, label in (("price_per_gram_gramscale_usd", ""),
                       ("price_per_gram_usd", "*")):
        v = row.get(col)
        if pd.notna(v):
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            if v < 10:
                return f"${v:.2f}/g{label}"
            if v < 10000:
                return f"${v:,.0f}/g{label}"
            return f"${v:,.0f}/g{label}"
    return "no quote"


def candidate_grid(ranked, outdir, top):
    recs = []
    for _, r in ranked.head(top).iterrows():
        if not isinstance(r.get("smiles"), str) or not r["smiles"]:
            continue
        d = r.get("delta_mean_primary")
        dtxt = f"{d:+.2f}" if pd.notna(d) else "n/a"
        sel = r.get("selectivity_margin_kcal")
        seltxt = f"{sel:+.1f}" if pd.notna(sel) else "n/a"
        legend = (f"{r['ligand']}   promise {r['promise_score']:.0f}\n"
                  f"{r.get('zinc_id','')}\n"
                  f"dScore vs ABA {dtxt} kcal/mol  ({int(r.get('n_beat_aba_primary',0))}/5 paralogues)\n"
                  f"MW {r.get('mw',float('nan')):.0f}  cLogP {r.get('clogp',float('nan')):.1f}  "
                  f"selectivity {seltxt}\n{fmt_price(r)}")
        recs.append({"smiles": r["smiles"], "legend": legend})
    return draw_grid(recs, outdir / "fig_candidate_grid.png", mols_per_row=4,
                     sub=(340, 320))


def reference_grid(outdir):
    recs = []
    notes = {
        "ABA": "abscisic acid - the native hormone\ncarboxylate anchors Lys59",
        "quinabactin": "quinabactin (Okamoto 2013)\nsulfonamide replaces the carboxylate",
        "opabactin": "opabactin / OP (Vaidya 2019)\nhigher-potency sulfonamide successor",
    }
    for name, smi in REFERENCE_AGONISTS.items():
        recs.append({"smiles": smi, "legend": f"{name}\n{notes.get(name,'')}"})
    return draw_grid(recs, outdir / "fig_reference_agonists.png", mols_per_row=3,
                     sub=(380, 330))


def anchor_breakdown(full, outdir):
    counts = full["pharm_anchor_class"].fillna("unresolved").value_counts()
    order = ["anionic", "anion_mimic", "weak_mimic", "none", "unresolved"]
    counts = counts.reindex([o for o in order if o in counts.index])
    labels = {
        "anionic": "carboxylate / tetrazole\n(ABA-like)",
        "anion_mimic": "sulfonamide, acyl sulfonamide,\nphosphonate (quinabactin-like)",
        "weak_mimic": "weak mimic\n(N-substituted sulfonamide, imide)",
        "none": "no Lys59 anchor\n(binder at best, not an agonist)",
        "unresolved": "structure unresolved",
    }
    colors = {"anionic": GREEN, "anion_mimic": ACCENT, "weak_mimic": "#f9ab00",
              "none": GREY, "unresolved": "#9aa0a6"}

    fig, ax = plt.subplots(figsize=(9, 4.6))
    ypos = np.arange(len(counts))[::-1]
    ax.barh(ypos, counts.values, color=[colors.get(i, GREY) for i in counts.index],
            height=0.62)
    for y, v, idx in zip(ypos, counts.values, counts.index):
        ax.text(v + max(counts.values) * 0.012, y, f"{v}  ({v/len(full):.0%})",
                va="center", fontsize=10, color=INK)
    ax.set_yticks(ypos)
    ax.set_yticklabels([labels.get(i, i) for i in counts.index], fontsize=9.5)
    ax.set_xlabel("ligands in the hit list")
    ax.set_xlim(0, max(counts.values) * 1.22)
    ax.set_title("Only a small fraction of high-scoring hits can actually activate the receptor",
                 fontsize=12, color=INK, pad=12)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", alpha=0.25)
    ax.set_axisbelow(True)
    fig.tight_layout()
    p = outdir / "fig_anchor_breakdown.png"
    fig.savefig(p, dpi=170)
    plt.close(fig)
    return p


def property_space(full, ranked, outdir):
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

    refs = {}
    for name, smi in REFERENCE_AGONISTS.items():
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        refs[name] = (Descriptors.MolWt(m), Crippen.MolLogP(m),
                      rdMolDescriptors.CalcTPSA(m))

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    sub = full.dropna(subset=["mw", "clogp", "tpsa"])
    rk = ranked.dropna(subset=["mw", "clogp", "tpsa"])

    for ax, (xk, yk, xl, yl) in zip(axes, [
        ("mw", "clogp", "molecular weight (Da)", "cLogP"),
        ("tpsa", "clogp", "topological polar surface area (A$^2$)", "cLogP"),
    ]):
        ax.scatter(sub[xk], sub[yk], s=16, color=GREY, alpha=0.85,
                   label=f"hit list (n={len(sub)})", edgecolor="none")
        ax.scatter(rk[xk], rk[yk], s=48, color=ACCENT, alpha=0.9,
                   edgecolor="white", linewidth=0.6,
                   label=f"gate-passing (n={len(rk)})")
        for name, (mw, logp, tpsa) in refs.items():
            x = mw if xk == "mw" else tpsa
            ax.scatter([x], [logp], s=160, marker="*", color=WARM, zorder=5,
                       edgecolor="white", linewidth=0.8)
            ax.annotate(name, (x, logp), textcoords="offset points",
                        xytext=(8, 6), fontsize=9, color=WARM, weight="bold")
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        ax.grid(alpha=0.25)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.suptitle("Candidate property space against the validated agonists",
                 fontsize=13, color=INK)
    fig.tight_layout()
    p = outdir / "fig_property_space.png"
    fig.savefig(p, dpi=170)
    plt.close(fig)
    return p


def funnel(stages, outdir):
    fig, ax = plt.subplots(figsize=(9.5, 5))
    n = len(stages)
    maxv = max(v for _l, v in stages)
    for i, (label, value) in enumerate(stages):
        w = 0.82 * (np.log10(max(value, 1)) / np.log10(maxv)) if maxv > 1 else 0.82
        y = n - i - 1
        ax.barh([y], [w], height=0.62, color=ACCENT, alpha=0.25 + 0.6 * (i / max(1, n - 1)),
                edgecolor="none")
        ax.text(w + 0.015, y, f"{value:,}", va="center", fontsize=11,
                color=INK, weight="bold")
        ax.text(-0.02, y, label, va="center", ha="right", fontsize=10, color=INK)
    ax.set_xlim(-0.55, 1.0)
    ax.set_ylim(-0.6, n - 0.4)
    ax.axis("off")
    ax.set_title("Screening cascade (bar length is log-scaled)", fontsize=12,
                 color=INK, pad=14)
    fig.tight_layout()
    p = outdir / "fig_funnel.png"
    fig.savefig(p, dpi=170)
    plt.close(fig)
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ranked", required=True)
    ap.add_argument("--full", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--top", type=int, default=12)
    ap.add_argument("--funnel", nargs="*", default=[],
                    help="cascade stages as 'label=count'")
    args = ap.parse_args()

    ranked = pd.read_csv(args.ranked)
    full = pd.read_csv(args.full)
    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    made = []
    for fn, arg in (
        (candidate_grid, (ranked, outdir, args.top)),
        (reference_grid, (outdir,)),
        (anchor_breakdown, (full, outdir)),
        (property_space, (full, ranked, outdir)),
    ):
        try:
            p = fn(*arg)
            if p:
                made.append(p)
                print(f"  wrote {p}")
        except Exception as exc:
            print(f"  [warn] {fn.__name__}: {type(exc).__name__}: {exc}")

    if args.funnel:
        stages = []
        for item in args.funnel:
            if "=" in item:
                lab, val = item.rsplit("=", 1)
                try:
                    stages.append((lab, int(val.replace(",", ""))))
                except ValueError:
                    pass
        if stages:
            p = funnel(stages, outdir)
            made.append(p)
            print(f"  wrote {p}")

    print(f"\n{len(made)} figures in {outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
