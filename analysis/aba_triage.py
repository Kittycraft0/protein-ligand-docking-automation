#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
aba_triage.py -- Consensus triage of the ABA-analogue virtual screen.

Takes the raw per-receptor AutoDock Vina score tables produced by `dock.py`,
joins them to vendor pricing and ZINC identity, computes physicochemical and
medicinal-chemistry descriptors with RDKit, applies an explicit
PYR1/PYL-agonist pharmacophore model, and emits a single ranked candidate
table plus human-readable reports.

Why this exists
---------------
A raw Vina score is a weak discriminator: the spread across a 500-compound
hit list is ~1.5 kcal/mol, which is inside Vina's own error bar (~2 kcal/mol
RMSE).  Ranking on the single best score therefore mostly ranks noise and
molecular weight.  This script replaces that with four orthogonal axes:

  1. POTENCY     - score advantage over the native ligand (ABA), averaged
                   over receptors, so the comparison is internally
                   controlled against a reference that was docked in the
                   exact same boxes with the exact same settings.
  2. BREADTH     - how many of the 13 receptor structures the compound beats
                   ABA in.  A real pan-agonist must hit several PYR/PYL
                   paralogues; a compound that only wins on one structure is
                   usually exploiting one soft pocket.
  3. PHARMACOPHORE - does the molecule actually carry the chemistry that is
                   required to activate the receptor (acidic/polar anchor for
                   the conserved Lys59 salt bridge + a hydrophobic core that
                   fills the pocket + an acceptor able to engage the gate).
                   This is the filter the score-only pipeline was missing.
  4. DEVELOPABILITY - leadlikeness, PAINS/Brenk liability, and $/g from real
                   vendor quotes, because the end use is gram-scale seed
                   pretreatment in a plant-science lab, not a 10 mg assay.

Outputs (written to reports/):
  candidates_full.csv        every ligand with every computed field
  candidates_ranked.csv      filter-passing ligands, ranked
  triage_summary.md          narrative summary with top-table
  figures/*.png              diagnostic plots

Usage
-----
  python analysis/aba_triage.py --results <dir containing results/scores>
                                [--pricing a.csv b.csv ...]
                                [--smiles-dir <dir of .smi>]
                                [--out reports]

Author: Riley Mohr (pipeline), 2026
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors
    from rdkit.Chem import FilterCatalog
    from rdkit.Chem.FilterCatalog import FilterCatalogParams

    RDLogger.DisableLog("rdApp.*")
    _HAVE_RDKIT = True
except ImportError:  # pragma: no cover
    _HAVE_RDKIT = False


# ----------------------------------------------------------------------------
# Reference data
# ----------------------------------------------------------------------------

# Abscisic acid, the native hormone and our internal reference ligand.
ABA_SMILES = r"OC(=O)/C=C(C)/C=C/[C@@]1(O)C(C)=CC(=O)CC1(C)C"

# Known synthetic PYR/PYL agonists, used as positive controls for the
# pharmacophore model (all are experimentally validated receptor agonists).
REFERENCE_AGONISTS = {
    # Cutler lab sulfonamide agonist (ABA mimic), Okamoto 2013 PNAS
    "quinabactin": "CC1=CC=C(C=C1)S(=O)(=O)NC1CCCCC1C(=O)NC1=CC=CC=C1",
    # Opabactin / OP, Vaidya 2019 Science -- higher-potency successor
    "opabactin": "CC1=CC(=NO1)S(=O)(=O)NC1CCCC(C1)C(=O)NC1=CC=C(F)C=C1",
    # ABA itself
    "ABA": ABA_SMILES,
}

# Receptor structures in the sweep, with the paralogue they represent.
RECEPTOR_META = {
    "PYR1_3K3K2_DOCK": ("PYR1", "3K3K", "ABA-bound dimer, canonical receptor"),
    "PYR1_3QN12_DOCK": ("PYR1", "3QN1", "apo/alternate PYR1 conformer"),
    "PYL1_3JRS2-1_DOCK": ("PYL1", "3JRS", "ABA+HAB1 ternary, site 1"),
    "PYL1_3JRS2-2_DOCK": ("PYL1", "3JRS", "ABA+HAB1 ternary, site 2"),
    "PYL1_3JRS2-3_DOCK": ("PYL1", "3JRS", "ABA+HAB1 ternary, site 3"),
    "PYL2_3KDI2_DOCK": ("PYL2", "3KDI", "ABA-bound PYL2"),
    "PYL2_4LG52_DOCK": ("PYL2", "4LG5", "agonist-bound PYL2"),
    "PYL2_4LGA2_DOCK": ("PYL2", "4LGA", "agonist-bound PYL2"),
    "PYL2_4LGB2_DOCK": ("PYL2", "4LGB", "agonist-bound PYL2"),
    "PYL3_4DS82_DOCK": ("PYL3", "4DS8", "ABA-bound PYL3"),
    "PYL3_4DSC2-1_DOCK": ("PYL3", "4DSC", "PYL3+HAB1, site 1"),
    "PYL3_4DSC2-2_DOCK": ("PYL3", "4DSC", "PYL3+HAB1, site 2"),
    "PYL5_4JDL2_DOCK": ("PYL5", "4JDL", "ABA-bound PYL5"),
}

# Receptors we treat as the "primary panel" for breadth scoring: one
# structure per paralogue, so a paralogue with 3 crystal forms in the sweep
# does not get triple weight.
PRIMARY_PANEL = [
    "PYR1_3K3K2_DOCK",
    "PYL1_3JRS2-1_DOCK",
    "PYL2_3KDI2_DOCK",
    "PYL3_4DS82_DOCK",
    "PYL5_4JDL2_DOCK",
]


# ----------------------------------------------------------------------------
# Pharmacophore model for PYR1/PYL agonism
# ----------------------------------------------------------------------------
#
# Structural basis (3K3K, 3JRS, 4LG5, 4JDL + Okamoto 2013 / Vaidya 2019):
#
#   * The ABA carboxylate forms a buried, water-mediated and direct salt
#     bridge with the invariant Lys (K59 in PYR1 numbering) at the bottom of
#     the START-domain pocket.  Every validated agonist carries an anion or a
#     strong anion mimic here: carboxylate (ABA), sulfonamide (quinabactin,
#     opabactin), tetrazole, acyl sulfonamide.
#   * The cyclohexenone ring packs against the hydrophobic floor; the ring
#     ketone accepts a water-mediated H-bond to the gate serine.
#   * Gate (SGLPA) / latch (HRL) closure is driven by stacking against a
#     conserved Tyr/Phe -- so an aromatic or saturated-carbocyclic core of the
#     right size is required.
#
# A compound failing the anchor test can still be a *binder* and can still
# score well in Vina (which rewards shape complementarity and buried
# hydrophobic surface) but has no plausible route to receptor activation.
# Those compounds are kept in the table and flagged, not silently dropped.

ANCHOR_SMARTS = {
    "carboxylic_acid": "[CX3](=O)[OX2H1,OX1-]",
    "tetrazole": "c1nnn[nH]1",
    "sulfonamide_NH": "[SX4](=O)(=O)[NX3;H1,H2]",
    "sulfonamide_N": "[SX4](=O)(=O)[NX3]",
    "acyl_sulfonamide": "[CX3](=O)[NX3][SX4](=O)(=O)",
    "phosphonate": "[PX4](=O)([OX2H1,OX1-])",
    "sulfonic_acid": "[SX4](=O)(=O)[OX2H1,OX1-]",
    "hydroxamic_acid": "[CX3](=O)[NX3][OX2H1]",
    "acidic_NH_imide": "[NX3;H1](C=O)C=O",
}

CORE_SMARTS = {
    "aromatic_ring": "c1ccccc1",
    "aromatic_heteroring": "[a;!c]1[a][a][a][a]1",
    "fused_bicyclic": "[R2]",
    "aliphatic_ring6": "[CX4;R]1[CX4;R][CX4;R][CX4;R][CX4;R][CX4;R]1",
    "cyclohexenone": "O=C1C=C([CX4])C([CX4])([CX4])C[CX4]1",
}

GATE_ACCEPTOR_SMARTS = {
    "ketone": "[#6][CX3](=O)[#6]",
    "amide_C=O": "[CX3](=O)[NX3]",
    "ester_C=O": "[CX3](=O)[OX2][#6]",
    "ring_N_acceptor": "[nX2,NX2;R]",
    "sulfonyl_O": "[SX4](=O)(=O)",
    "hydroxyl": "[OX2H]",
}


# ----------------------------------------------------------------------------
# Reactive / toxicophore liabilities that matter for a field agrochemical
# ----------------------------------------------------------------------------
#
# The generic PAINS catalogue is tuned for biochemical HTS artefacts and misses
# most of what disqualifies a compound sprayed on a crop or soaked into a seed.
# These are the groups that would stop a candidate at the first regulatory or
# safety conversation, ranked roughly by how fatal they are:
#
#   nitroaromatic      - nitroreductase activation -> mutagenicity (Ames); the
#                        classic reason an agrochemical lead is abandoned
#   hydrazine/hydrazone- genotoxic and metabolically labile
#   epoxide, aziridine - direct alkylators
#   Michael acceptor   - non-specific covalent reactivity with thiols
#   acyl halide, alkyl halide on sp3 - hydrolytic/alkylating instability
#   azide, diazo, N-oxide of N-N  - energetic / unstable
#   thiourea, isothiocyanate      - thyroid toxicity, protein cross-linking
#   anhydride, imine (acyclic)    - hydrolyse before they reach the receptor
#   peroxide, disulfide           - redox instability in planta

LIABILITY_SMARTS = {
    # both the pentavalent and the charge-separated nitro form; vendor SMILES
    # use the charge-separated one and a SMARTS for only one of them silently
    # lets every nitroarene in the catalogue through
    "nitroaromatic": "[a][$([NX3](=O)=O),$([NX3+](=O)[O-])]",
    "nitroaliphatic": "[CX4][$([NX3](=O)=O),$([NX3+](=O)[O-])]",
    "hydrazine": "[NX3;!$(NC=O)][NX3;!$(NC=O)]",
    "hydrazone": "[CX3]=[NX2][NX3]",
    "epoxide": "C1OC1",
    "aziridine": "C1NC1",
    "michael_acceptor": "[CX3]=[CX3][CX3]=[OX1]",
    "acyl_halide": "[CX3](=O)[F,Cl,Br,I]",
    "alkyl_halide": "[CX4;!$(C(F)(F)F)][Cl,Br,I]",
    "azide": "[NX1]~[NX2]~[NX2]",
    "diazo": "[#6]=[NX2+]=[NX1-]",
    "isothiocyanate": "[NX2]=[CX2]=[SX1]",
    "thiourea": "[NX3][CX3](=[SX1])[NX3]",
    "thiocarbonyl": "[#6]=[SX1]",
    "anhydride": "[CX3](=O)[OX2][CX3](=O)",
    "peroxide": "[OX2][OX2]",
    "disulfide": "[SX2][SX2]",
    "aldehyde": "[CX3H1](=O)[#6]",
    "quinone": "O=C1C=CC(=O)C=C1",
}

# Which of those are an outright stop, rather than something to note.
FATAL_LIABILITIES = {
    "nitroaromatic", "nitroaliphatic", "hydrazine", "epoxide", "aziridine",
    "acyl_halide", "azide", "diazo", "isothiocyanate", "anhydride",
    "peroxide", "quinone",
}


def _compile(d):
    out = {}
    for k, s in d.items():
        m = Chem.MolFromSmarts(s)
        if m is not None:
            out[k] = m
    return out


class Pharmacophore:
    """Scores a molecule against the PYR/PYL agonist pharmacophore."""

    def __init__(self):
        self.anchors = _compile(ANCHOR_SMARTS)
        self.cores = _compile(CORE_SMARTS)
        self.gates = _compile(GATE_ACCEPTOR_SMARTS)

    def evaluate(self, mol):
        hits_anchor = [k for k, p in self.anchors.items() if mol.HasSubstructMatch(p)]
        hits_core = [k for k, p in self.cores.items() if mol.HasSubstructMatch(p)]
        hits_gate = [k for k, p in self.gates.items() if mol.HasSubstructMatch(p)]

        # Weight the anchor types by how well they are precedented.
        if any(a in hits_anchor for a in ("carboxylic_acid", "tetrazole")):
            anchor_class = "anionic"
            anchor_pts = 2.0
        elif any(
            a in hits_anchor
            for a in ("sulfonamide_NH", "acyl_sulfonamide", "sulfonic_acid", "phosphonate", "hydroxamic_acid")
        ):
            anchor_class = "anion_mimic"
            anchor_pts = 2.0
        elif "sulfonamide_N" in hits_anchor or "acidic_NH_imide" in hits_anchor:
            anchor_class = "weak_mimic"
            anchor_pts = 1.0
        else:
            anchor_class = "none"
            anchor_pts = 0.0

        core_pts = 1.0 if hits_core else 0.0
        gate_pts = 1.0 if hits_gate else 0.0

        return {
            "pharm_anchor_class": anchor_class,
            "pharm_anchor_groups": ";".join(hits_anchor) if hits_anchor else "",
            "pharm_core_groups": ";".join(hits_core) if hits_core else "",
            "pharm_gate_groups": ";".join(hits_gate) if hits_gate else "",
            "pharm_score": anchor_pts + core_pts + gate_pts,  # 0..4
            "pharm_pass": anchor_pts >= 2.0 and core_pts > 0 and gate_pts > 0,
        }


# ----------------------------------------------------------------------------
# SMILES repair
# ----------------------------------------------------------------------------

# Organic-subset elements, for which SMILES can infer hydrogen count from
# valence and square brackets are therefore unnecessary.
_ORGANIC_SUBSET = {"B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"}

# A bracket atom that is *only* an element, optionally with an explicit H
# count: [C], [N], [NH], [CH2], [Cl].  Charged ([O-]), isotopic ([13C]),
# aromatic-lowercase ([nH]) and stereo ([C@H]) brackets are left alone,
# because in those cases the brackets carry real information.
_BRACKET_ATOM = re.compile(r"\[([A-Z][a-z]?)(H\d?)?\]")


def repair_pdbqt_smiles(smi: str):
    """
    Open Babel writes SMILES from a .pdbqt with every atom in square brackets,
    e.g. `[C]1([C][C][C][NH]1...)C(=O)[O]`.  A bracketed atom means "exactly
    the hydrogens written here", so the molecule parses as a poly-radical: it
    will not match any vendor database, its descriptors are wrong, and RDKit
    often refuses it outright.

    Strip the brackets for plain organic-subset atoms so the implicit-hydrogen
    rules apply again, then re-canonicalise.  Falls back to the original
    string if the repair does not parse.
    """
    if not smi:
        return None

    def _sub(m):
        el = m.group(1)
        return el if el in _ORGANIC_SUBSET else m.group(0)

    cleaned = _BRACKET_ATOM.sub(_sub, smi)
    for cand in (cleaned, smi):
        mol = Chem.MolFromSmiles(cand)
        if mol is not None and mol.GetNumHeavyAtoms() > 0:
            return Chem.MolToSmiles(mol)
    return None


def largest_fragment(mol):
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    if len(frags) <= 1:
        return mol
    return max(frags, key=lambda m: m.GetNumHeavyAtoms())


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------

# Five naming conventions accumulated across the sweeps, all meaning the same
# compound.  Pose-extraction in run 3 trial 1 inserted 'model_' before the
# index, so a key built without this alternative silently fails to join the
# anti-target table to the on-target table.
LIGAND_KEY = re.compile(r"^([A-Z]{6})\.xaa_(?:model_)?(\d+)")


def canonical_ligand_key(name: str) -> str:
    """
    Collapse the naming conventions used across the pipeline to one key:
      'BDABMN.xaa_1686_model0', 'BDABMN.xaa_1686', 'BDABMN1686',
      'BDABMN.xaa_model_1686'   all -> 'BDABMN.xaa_1686'.
    """
    if not name:
        return ""
    name = name.strip()
    m = LIGAND_KEY.match(name)
    if m:
        return f"{m.group(1)}.xaa_{m.group(2)}"
    m = re.match(r"^([A-Z]{6})(\d+)$", name)
    if m:
        return f"{m.group(1)}.xaa_{m.group(2)}"
    # reference ligand / anything else
    return re.sub(r"_model_?\d+$", "", name)


# ----------------------------------------------------------------------------
# Pack size
# ----------------------------------------------------------------------------

_PACK = re.compile(r"([\d.]+)\s*(mg|g|kg|mmol|mol|ug|µg)", re.I)
_TO_GRAM = {"ug": 1e-6, "µg": 1e-6, "mg": 1e-3, "g": 1.0, "kg": 1e3}


def pack_size_grams(text: str):
    """
    Parse '500 g', '250 mg', '5 mmol' -> grams, or None.

    This matters more than it looks.  A $/g computed from a 1 mg research
    sample ($60 000/g is a real row in this data) says nothing about what a
    gram-scale seed-treatment experiment would cost; it is a catalogue
    artefact.  Quotes are therefore split into gram-scale and sample-scale and
    only the former is used for affordability.
    """
    if not text:
        return None
    m = _PACK.search(str(text))
    if not m:
        return None
    try:
        val = float(m.group(1))
    except ValueError:
        return None
    unit = m.group(2).lower()
    if unit in _TO_GRAM:
        return val * _TO_GRAM[unit]
    # a molar amount cannot be converted without the MW; treat as unknown
    return None


def load_scores(scores_dir: Path):
    """Read scores_<receptor>.csv -> {receptor: {ligand_key: best_score}}."""
    table = {}
    for csv_path in sorted(scores_dir.glob("scores_*_DOCK.csv")):
        receptor = csv_path.stem.replace("scores_", "")
        best = {}
        with open(csv_path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#") or line.lower().startswith("score,"):
                    continue
                parts = line.split(",")
                if len(parts) < 2:
                    continue
                try:
                    score = float(parts[0])
                except ValueError:
                    continue
                key = canonical_ligand_key(parts[1])
                if not key:
                    continue
                if key not in best or score < best[key]:
                    best[key] = score
        if best:
            table[receptor] = best
    return table


def load_reference_scores(scores_dir: Path, name="ligand_ABA"):
    """Read the comparison-ligand score file -> {receptor: score}."""
    path = scores_dir / "comparison_ligands" / f"scores_{name}.txt"
    ref = {}
    if not path.exists():
        return ref
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 2:
                try:
                    ref[parts[1]] = float(parts[0])
                except ValueError:
                    pass
    return ref


def load_pricing(paths, gram_scale_min=0.1):
    """
    Merge vendor pricing CSVs -> {ligand_key: dict}.

    Two prices are tracked per compound:
      * the cheapest quote of any size (useful for a first assay), and
      * the cheapest quote at >= `gram_scale_min` grams, which is the only
        number relevant to a seed-treatment experiment.
    """
    best = {}
    for p in paths:
        p = Path(p)
        if not p.exists():
            print(f"  [warn] pricing file not found: {p}")
            continue
        with open(p, "r", encoding="utf-8", errors="replace") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                key = canonical_ligand_key(row.get("Original_ID", ""))
                if not key or key.startswith("Unknown"):
                    continue
                try:
                    ppg = float(str(row.get("Price_Per_Gram", "")).replace("$", "").replace(",", ""))
                except (TypeError, ValueError):
                    continue
                if ppg <= 0:
                    continue
                pack = row.get("Pack_Size", "")
                grams = pack_size_grams(pack)
                rec = best.setdefault(key, {
                    "price_per_gram_usd": None,
                    "price_usd": "",
                    "pack_size": "",
                    "vendor": "",
                    "vendor_id": "",
                    "smiles_vendor": "",
                    "price_per_gram_gramscale_usd": None,
                    "pack_size_gramscale": "",
                    "vendor_gramscale": "",
                    "n_vendor_quotes": 0,
                })
                rec["n_vendor_quotes"] += 1
                if not rec["smiles_vendor"]:
                    rec["smiles_vendor"] = (row.get("Ligand_SMILES") or "").strip()
                vendor = row.get("Vendor_Name", "") or row.get("Source", "")
                if rec["price_per_gram_usd"] is None or ppg < rec["price_per_gram_usd"]:
                    rec.update({
                        "price_per_gram_usd": ppg,
                        "price_usd": row.get("Price_USD", ""),
                        "pack_size": pack,
                        "vendor": vendor,
                        "vendor_id": row.get("Vendor_ID", ""),
                    })
                if grams is not None and grams >= gram_scale_min:
                    if rec["price_per_gram_gramscale_usd"] is None or \
                            ppg < rec["price_per_gram_gramscale_usd"]:
                        rec.update({
                            "price_per_gram_gramscale_usd": ppg,
                            "pack_size_gramscale": pack,
                            "vendor_gramscale": vendor,
                        })
    return best


def load_antitarget(paths):
    """
    Read anti-target (off-target) score tables.

    Returns ({ligand_key: {target: score}}, {target: reference_score}).

    The anti-target sweep in this project was run against a receptor file named
    ``KCNH2_7CNOB_DOCK`` in the belief that it was the hERG channel.  It is not:
    sequence read back out of that file is **alpha-tubulin**, chain B of PDB
    7CNO, which is the T2R-TTL tubulin complex and not a potassium channel at
    all.  See ``analysis/verify_receptors.py``, which now checks this, and
    section 3.4 of the report.

    The column is therefore a genuine off-target margin against alpha-tubulin --
    itself a reasonable anti-target, since colchicine-site binders are
    antimitotic and broadly cytotoxic -- but it is **not** a cardiac-safety
    screen, and must not be described as one.  Any claim of hERG selectivity
    based on it has been withdrawn.
    """
    scores = {}
    refs = {}
    for p in paths:
        p = Path(p)
        if not p.exists():
            continue
        if p.is_dir():
            files = sorted(p.glob("scores_*_DOCK.csv"))
            comp = p / "comparison_ligands"
        else:
            files = [p]
            comp = p.parent / "comparison_ligands"
        for f in files:
            target = f.stem.replace("scores_", "")
            with open(f, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    line = line.strip()
                    if not line or line.startswith("#") or line.lower().startswith("score,"):
                        continue
                    parts = line.split(",")
                    if len(parts) < 2:
                        continue
                    try:
                        s = float(parts[0])
                    except ValueError:
                        continue
                    key = canonical_ligand_key(parts[1])
                    if not key:
                        continue
                    d = scores.setdefault(key, {})
                    if target not in d or s < d[target]:
                        d[target] = s
        if comp.exists():
            for cf in comp.glob("scores_*.txt"):
                for line in cf.read_text(errors="replace").splitlines():
                    bits = line.split()
                    if len(bits) >= 2 and not line.startswith("#"):
                        try:
                            refs[bits[1]] = float(bits[0])
                        except ValueError:
                            pass
    return scores, refs


def load_smiles_dir(smiles_dir: Path):
    """Read the per-pose .smi dump -> {ligand_key: (smiles, zinc_id)}."""
    out = {}
    if not smiles_dir or not smiles_dir.exists():
        return out
    for smi_path in smiles_dir.glob("*.smi"):
        key = canonical_ligand_key(smi_path.name)
        if not key or key in out:
            continue
        try:
            with open(smi_path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    bits = line.strip().split()
                    if not bits:
                        continue
                    fixed = repair_pdbqt_smiles(bits[0])
                    if fixed:
                        zinc = bits[1] if len(bits) > 1 else ""
                        out[key] = (fixed, zinc)
                        break
        except OSError:
            continue
    return out


def load_zinc_ids(smiles_dir: Path):
    out = {}
    if not smiles_dir or not smiles_dir.exists():
        return out
    for smi_path in smiles_dir.glob("*.smi"):
        key = canonical_ligand_key(smi_path.name)
        if key in out:
            continue
        try:
            with open(smi_path, "r", encoding="utf-8", errors="replace") as fh:
                first = fh.readline().strip().split()
            if len(first) > 1:
                out[key] = first[1]
        except OSError:
            continue
    return out


# ----------------------------------------------------------------------------
# Descriptors
# ----------------------------------------------------------------------------


class DescriptorEngine:
    def __init__(self):
        params = FilterCatalogParams()
        params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
        self.pains = FilterCatalog.FilterCatalog(params)
        bparams = FilterCatalogParams()
        bparams.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
        self.brenk = FilterCatalog.FilterCatalog(bparams)
        self.pharm = Pharmacophore()
        self.liabilities = _compile(LIABILITY_SMARTS)

    def compute(self, smiles: str):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        mol = largest_fragment(mol)
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            return None

        d = {
            "smiles_canonical": Chem.MolToSmiles(mol),
            "mw": Descriptors.MolWt(mol),
            "heavy_atoms": mol.GetNumHeavyAtoms(),
            "clogp": Crippen.MolLogP(mol),
            "tpsa": rdMolDescriptors.CalcTPSA(mol),
            "hbd": rdMolDescriptors.CalcNumHBD(mol),
            "hba": rdMolDescriptors.CalcNumHBA(mol),
            "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "rings": rdMolDescriptors.CalcNumRings(mol),
            "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
            "fsp3": rdMolDescriptors.CalcFractionCSP3(mol),
            "stereocenters": len(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)),
            "qed": QED.qed(mol),
            "formal_charge": Chem.GetFormalCharge(mol),
        }

        pains_hit = self.pains.GetFirstMatch(mol)
        brenk_hit = self.brenk.GetFirstMatch(mol)
        d["pains_alert"] = pains_hit.GetDescription() if pains_hit else ""
        d["brenk_alert"] = brenk_hit.GetDescription() if brenk_hit else ""

        # Lipinski / Veber style leadlikeness for an agrochemical, which is a
        # looser box than an oral drug: we mainly care that the compound is
        # small enough to reach the receptor after a seed soak.
        viol = 0
        viol += d["mw"] > 500
        viol += d["clogp"] > 5
        viol += d["hbd"] > 5
        viol += d["hba"] > 10
        d["lipinski_violations"] = int(viol)
        d["veber_pass"] = bool(d["rotb"] <= 10 and d["tpsa"] <= 140)

        found = [k for k, p in self.liabilities.items() if mol.HasSubstructMatch(p)]
        fatal = [k for k in found if k in FATAL_LIABILITIES]
        d["liability_groups"] = ";".join(found)
        d["liability_fatal"] = ";".join(fatal)
        d["n_liabilities"] = len(found)

        d.update(self.pharm.evaluate(mol))
        return d


# ----------------------------------------------------------------------------
# Scoring
# ----------------------------------------------------------------------------


def build_frame(scores, ref_scores, pricing, smiles_map, zinc_map, engine, aba_key="ligand_ABA",
                anti_scores=None, anti_refs=None):
    receptors = sorted(scores.keys())
    ligands = set()
    for r in receptors:
        ligands.update(scores[r].keys())
    ligands = sorted(k for k in ligands if not k.startswith("ligand_"))

    rows = []
    for key in ligands:
        row = {"ligand": key}
        per_rec = {}
        deltas = []
        prim_deltas = []
        prim_wins = 0
        prim_n = 0
        for r in receptors:
            s = scores[r].get(key)
            row[f"score_{r}"] = s
            if s is None:
                continue
            per_rec[r] = s
            ref = ref_scores.get(r)
            if ref is None:
                continue
            delta = s - ref  # negative == better than ABA
            row[f"delta_{r}"] = round(delta, 3)
            deltas.append(delta)
            if r in PRIMARY_PANEL:
                prim_n += 1
                prim_deltas.append(delta)
                if delta <= 0:
                    prim_wins += 1

        if not per_rec:
            continue

        vals = np.array(list(per_rec.values()), dtype=float)
        row["n_receptors"] = len(vals)
        row["score_best"] = float(vals.min())
        row["score_mean"] = float(vals.mean())
        row["score_sd"] = float(vals.std(ddof=0))
        row["score_worst"] = float(vals.max())

        if deltas:
            da = np.array(deltas)
            row["delta_mean"] = float(da.mean())
            row["delta_best"] = float(da.min())
            row["n_beat_aba"] = int((da <= 0).sum())
            row["frac_beat_aba"] = float((da <= 0).mean())
        if prim_deltas:
            row["delta_mean_primary"] = float(np.mean(prim_deltas))
            row["n_primary"] = prim_n
            row["n_beat_aba_primary"] = prim_wins
            row["breadth_primary"] = prim_wins / prim_n if prim_n else 0.0

        pr = pricing.get(key)
        if pr:
            row.update(pr)

        # --- anti-target counter-screen -----------------------------------
        if anti_scores:
            at = anti_scores.get(key, {})
            for target, s in at.items():
                row[f"anti_{target}"] = s
            if at:
                worst = min(at.values())  # most negative == strongest off-target binding
                worst_t = min(at, key=lambda t: at[t])
                row["antitarget_best_score"] = worst
                row["antitarget_name"] = worst_t
                ref_at = (anti_refs or {}).get(worst_t)
                if ref_at is not None:
                    row["antitarget_delta_vs_aba"] = round(worst - ref_at, 3)
                # selectivity margin: how much better the compound binds the
                # intended receptor than the anti-target.  Positive == selective.
                on = row.get("score_mean")
                if on is not None:
                    row["selectivity_margin_kcal"] = round(worst - on, 3)

        smi = None
        if pr and pr.get("smiles_vendor"):
            m = Chem.MolFromSmiles(pr["smiles_vendor"])
            if m is not None:
                smi = pr["smiles_vendor"]
        if smi is None and key in smiles_map:
            smi = smiles_map[key][0]
        row["smiles"] = smi or ""
        row["zinc_id"] = zinc_map.get(key, "") or (smiles_map.get(key, ("", ""))[1])

        if smi:
            desc = engine.compute(smi)
            if desc:
                row.update(desc)
        rows.append(row)

    return pd.DataFrame(rows), receptors


def add_promise_score(df: pd.DataFrame) -> pd.DataFrame:
    """
    Composite 0-100 promise score.  Deliberately transparent and linear --
    with ~550 compounds and a noisy objective, anything fancier is false
    precision.  Weights are stated in the report so a reviewer can re-weight.
    """
    out = df.copy()

    def norm(series, lo, hi, invert=False):
        v = (series.astype(float) - lo) / (hi - lo)
        v = v.clip(0, 1)
        return 1 - v if invert else v

    # 1. Potency vs ABA on the primary panel: -1.5 kcal/mol better -> 1.0
    pot = norm(out.get("delta_mean_primary", pd.Series(0, index=out.index)).fillna(0), 0.0, -1.5, invert=False)
    pot = pot.where(out.get("delta_mean_primary").notna(), 0.0)
    # (delta is negative when better; normalise so more-negative -> 1)
    dmp = out.get("delta_mean_primary", pd.Series(np.nan, index=out.index)).astype(float)
    pot = ((0.0 - dmp) / 1.5).clip(0, 1).fillna(0)

    # 2. Breadth across paralogues
    breadth = out.get("breadth_primary", pd.Series(0, index=out.index)).astype(float).fillna(0)

    # 3. Pharmacophore compliance (0..4 -> 0..1)
    pharm = (out.get("pharm_score", pd.Series(0, index=out.index)).astype(float).fillna(0) / 4.0)

    # 4. Developability: QED + clean alerts + affordable
    qed = out.get("qed", pd.Series(0.3, index=out.index)).astype(float).fillna(0.3)
    clean = ((out.get("pains_alert", pd.Series("", index=out.index)).fillna("") == "").astype(float) * 0.5
             + (out.get("brenk_alert", pd.Series("", index=out.index)).fillna("") == "").astype(float) * 0.5)
    # prefer the gram-scale quote; fall back to any quote
    ppg_gram = out.get("price_per_gram_gramscale_usd", pd.Series(np.nan, index=out.index)).astype(float)
    ppg_any = out.get("price_per_gram_usd", pd.Series(np.nan, index=out.index)).astype(float)
    ppg = ppg_gram.fillna(ppg_any)
    # log-scaled affordability: <= $1/g -> 1.0, >= $1000/g -> 0.0
    afford = ((3.0 - np.log10(ppg.clip(lower=0.01))) / 3.0).clip(0, 1)
    afford = afford.fillna(0.0)
    dev = 0.4 * qed + 0.3 * clean + 0.3 * afford

    # 5. Selectivity against the off-target panel.  A compound that binds the
    #    anti-target as hard as it binds the receptor is not a lead.  Note that
    #    the anti-target actually docked here is alpha-tubulin, not hERG: see
    #    load_antitarget().  The term is kept because an off-target margin is
    #    still informative, but it carries no cardiac-safety meaning.
    sel_raw = out.get("selectivity_margin_kcal", pd.Series(np.nan, index=out.index)).astype(float)
    # 0 kcal/mol margin -> 0.0, >= 2 kcal/mol in favour of the receptor -> 1.0
    sel = (sel_raw / 2.0).clip(0, 1)
    has_sel = sel_raw.notna()
    sel = sel.fillna(0.5)  # unscreened compounds get the neutral middle, not a free pass

    out["axis_potency"] = pot.round(4)
    out["axis_breadth"] = breadth.round(4)
    out["axis_pharmacophore"] = pharm.round(4)
    out["axis_developability"] = dev.round(4)
    out["axis_selectivity"] = sel.round(4)
    out["antitarget_screened"] = has_sel

    out["promise_score"] = (
        100.0 * (0.28 * pot + 0.22 * breadth + 0.27 * pharm + 0.13 * dev + 0.10 * sel)
    ).round(2)
    return out


def apply_gates(df: pd.DataFrame) -> pd.DataFrame:
    """Hard go/no-go gates; adds boolean columns + a reason string."""
    out = df.copy()
    reasons = []
    gate_pass = []
    for _, r in out.iterrows():
        bad = []
        if not r.get("smiles"):
            bad.append("no structure resolved")
        if pd.notna(r.get("mw")) and r.get("mw", 0) > 500:
            bad.append(f"MW {r['mw']:.0f} > 500")
        if pd.notna(r.get("clogp")) and r.get("clogp", 0) > 5.5:
            bad.append(f"cLogP {r['clogp']:.1f} > 5.5")
        if r.get("pains_alert"):
            bad.append(f"PAINS: {r['pains_alert']}")
        if r.get("liability_fatal"):
            bad.append(f"reactive/toxicophore: {r['liability_fatal']}")
        if not r.get("pharm_pass", False):
            bad.append(f"no Lys59 anchor ({r.get('pharm_anchor_class','?')})")
        if pd.notna(r.get("n_beat_aba_primary")) and r.get("n_beat_aba_primary", 0) < 2:
            bad.append("beats ABA on <2 paralogues")
        sm = r.get("selectivity_margin_kcal")
        if pd.notna(sm) and sm < -0.5:
            bad.append(f"binds anti-target {abs(sm):.1f} kcal/mol harder than receptor")
        reasons.append("; ".join(bad))
        gate_pass.append(len(bad) == 0)
    out["gate_pass"] = gate_pass
    out["gate_fail_reasons"] = reasons
    return out


# ----------------------------------------------------------------------------
# Reporting
# ----------------------------------------------------------------------------


def make_figures(df, receptors, ref_scores, outdir: Path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  [warn] matplotlib unavailable; skipping figures")
        return []

    figdir = outdir / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    made = []

    # 1. Score distribution per receptor with ABA marked
    fig, ax = plt.subplots(figsize=(11, 5))
    data, labels = [], []
    for r in receptors:
        col = f"score_{r}"
        if col in df:
            vals = df[col].dropna().values
            if len(vals) > 5:
                data.append(vals)
                labels.append(RECEPTOR_META.get(r, (r,))[0] + "\n" + r.split("_")[1])
    if data:
        bp = ax.violinplot(data, showmedians=True, widths=0.85)
        for b in bp["bodies"]:
            b.set_alpha(0.55)
        for i, r in enumerate(receptors):
            if f"score_{r}" in df and ref_scores.get(r) is not None:
                ax.plot([i + 0.6, i + 1.4], [ref_scores[r]] * 2, color="crimson", lw=2)
        ax.set_xticks(range(1, len(labels) + 1))
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("Vina score (kcal/mol)")
        ax.set_title("Hit-list score distribution per receptor structure\n(red bar = abscisic acid reference)")
        ax.grid(axis="y", alpha=0.3)
        fig.tight_layout()
        p = figdir / "score_distributions.png"
        fig.savefig(p, dpi=160)
        made.append(p)
    plt.close(fig)

    # 2. Potency vs breadth, coloured by pharmacophore pass
    if {"delta_mean_primary", "breadth_primary"}.issubset(df.columns):
        fig, ax = plt.subplots(figsize=(7.5, 6))
        sub = df.dropna(subset=["delta_mean_primary", "breadth_primary"])
        ok = sub[sub.get("pharm_pass", False) == True]  # noqa: E712
        no = sub[sub.get("pharm_pass", False) != True]  # noqa: E712
        ax.scatter(no["delta_mean_primary"], no["breadth_primary"] + np.random.normal(0, 0.012, len(no)),
                   s=14, alpha=0.35, color="#9aa0a6", label="no Lys59 anchor")
        ax.scatter(ok["delta_mean_primary"], ok["breadth_primary"] + np.random.normal(0, 0.012, len(ok)),
                   s=34, alpha=0.9, color="#1a73e8", edgecolor="white", linewidth=0.4,
                   label="pharmacophore pass")
        ax.axvline(0, color="crimson", ls="--", lw=1.2)
        ax.set_xlabel("mean score advantage over ABA, primary panel (kcal/mol)\n<- better")
        ax.set_ylabel("fraction of paralogues beating ABA")
        ax.set_title("Potency vs breadth")
        ax.legend(frameon=False, fontsize=9)
        ax.grid(alpha=0.3)
        fig.tight_layout()
        p = figdir / "potency_vs_breadth.png"
        fig.savefig(p, dpi=160)
        made.append(p)
        plt.close(fig)

    # 3. Price vs promise
    if {"price_per_gram_usd", "promise_score"}.issubset(df.columns):
        sub = df.dropna(subset=["price_per_gram_usd", "promise_score"])
        if len(sub) > 3:
            fig, ax = plt.subplots(figsize=(7.5, 5.5))
            colors = np.where(sub.get("gate_pass", False) == True, "#188038", "#9aa0a6")  # noqa: E712
            ax.scatter(sub["price_per_gram_usd"], sub["promise_score"], s=28, c=colors, alpha=0.8,
                       edgecolor="white", linewidth=0.4)
            ax.set_xscale("log")
            ax.set_xlabel("cheapest vendor price (USD/g, log scale)")
            ax.set_ylabel("composite promise score")
            ax.set_title("Promise vs cost of goods\n(green = passes all go/no-go gates)")
            ax.grid(alpha=0.3)
            fig.tight_layout()
            p = figdir / "promise_vs_price.png"
            fig.savefig(p, dpi=160)
            made.append(p)
            plt.close(fig)

    return made


def write_summary(df, ranked, receptors, ref_scores, outdir: Path, figures):
    md = []
    a = md.append
    a("# ABA-analogue virtual screen: consensus triage\n")
    a(f"Generated automatically by `analysis/aba_triage.py`.\n")
    a("## 1. What was screened\n")
    a(f"- **{len(df)}** unique ligands carried a docking score in this results set.")
    a(f"- **{len(receptors)}** receptor structures covering "
      f"{len(set(RECEPTOR_META.get(r,('?',))[0] for r in receptors))} PYR/PYL paralogues.")
    if ref_scores:
        vals = list(ref_scores.values())
        a(f"- Reference ligand **abscisic acid** scored {min(vals):.1f} to {max(vals):.1f} kcal/mol "
          f"(mean {np.mean(vals):.2f}) in the identical boxes.\n")

    a("## 2. Why raw score is not enough\n")
    if "score_best" in df:
        a(f"- Best-score spread over the whole hit list is "
          f"{df['score_best'].min():.1f} to {df['score_best'].max():.1f} kcal/mol "
          f"({df['score_best'].max()-df['score_best'].min():.1f} kcal/mol total), which is comparable to "
          "AutoDock Vina's own reported RMSE (~2 kcal/mol). Ranking on score alone therefore ranks largely noise.")
    if "mw" in df and df["mw"].notna().sum() > 10:
        sub = df.dropna(subset=["mw", "score_best"])
        if len(sub) > 10:
            r = np.corrcoef(sub["mw"], sub["score_best"])[0, 1]
            a(f"- Score correlates with molecular weight at r = {r:.2f} across this set: a large part of the "
              "apparent ranking is just buried surface area, not specificity.")
    npass = int(df.get("pharm_pass", pd.Series(dtype=bool)).fillna(False).sum())
    a(f"- Only **{npass} of {len(df)}** ligands carry the acidic/anion-mimic group needed for the conserved "
      "Lys59 salt bridge that every validated PYR/PYL agonist uses. The rest can be binders but have no "
      "plausible activation mechanism.\n")

    a("## 3. Go / no-go gates applied\n")
    a("| gate | rule | rationale |")
    a("| --- | --- | --- |")
    a("| structure | SMILES must resolve | cannot reason about an unresolved hit |")
    a("| size | MW <= 500 | uptake after seed/foliar application |")
    a("| lipophilicity | cLogP <= 5.5 | solubility in an aqueous soak |")
    a("| assay interference | no PAINS alert | avoids false positives in downstream germination assays |")
    a("| chemical safety | no nitroarene, hydrazine, epoxide, acyl halide, azide, isothiocyanate, anhydride, peroxide or quinone | these stop an agrochemical lead at the first Ames test or stability study, and the generic PAINS catalogue does not catch them |")
    a("| mechanism | acidic or anion-mimic anchor + hydrophobic core + H-bond acceptor | Lys59 salt bridge and gate closure |")
    a("| reproducibility | beats ABA on >= 2 paralogues | a single-structure win is usually a soft-pocket artefact |")
    a("| selectivity | anti-target score not >0.5 kcal/mol stronger than the receptor mean | an off-target margin separates genuine complementarity from plain greasiness. NOTE: the anti-target docked was alpha-tubulin (PDB 7CNO chain B), not hERG as previously labelled; this is not a cardiac-safety screen |")
    a("")
    a(f"**{int(df.get('gate_pass', pd.Series(dtype=bool)).fillna(False).sum())} of {len(df)}** ligands clear all gates.\n")

    a("## 4. Composite promise score\n")
    a("```\npromise = 100 x (0.28*potency + 0.22*breadth + 0.27*pharmacophore\n"
      "                 + 0.13*developability + 0.10*selectivity)\n```")
    a("- *potency*: mean score advantage over ABA on the one-structure-per-paralogue primary panel, "
      "normalised so -1.5 kcal/mol = 1.0")
    a("- *breadth*: fraction of the primary panel where the compound beats ABA")
    a("- *pharmacophore*: anchor + core + gate-acceptor features present (0-4, normalised)")
    a("- *developability*: 0.4 QED + 0.3 alert-free + 0.3 log-scaled $/g affordability, "
      "using the cheapest **gram-scale** quote (a $/g figure derived from a 1 mg research sample "
      "is a catalogue artefact, not a cost of goods)")
    a("- *selectivity*: receptor-minus-anti-target score margin, saturating at 2 kcal/mol; "
      "compounds never counter-screened get the neutral middle rather than a free pass. "
      "The anti-target is alpha-tubulin (PDB 7CNO chain B), not hERG\n")

    if "selectivity_margin_kcal" in df.columns and df["selectivity_margin_kcal"].notna().any():
        s = df["selectivity_margin_kcal"].dropna()
        a("### Anti-target counter-screen\n")
        a(f"- {len(s)} of {len(df)} ligands carry an anti-target score "
          f"({df['antitarget_name'].dropna().unique().tolist()}).")
        a(f"- Selectivity margin (receptor minus anti-target): median "
          f"{s.median():+.2f} kcal/mol, range {s.min():+.2f} to {s.max():+.2f}.")
        a(f"- {(s < -0.5).sum()} ligands bind the anti-target more than 0.5 kcal/mol harder "
          "than the receptor panel and are gated out on that basis alone.\n")

    a("## 5. Ranked candidates\n")
    cols = ["ligand", "zinc_id", "promise_score", "delta_mean_primary", "n_beat_aba_primary",
            "pharm_anchor_class", "selectivity_margin_kcal", "mw", "clogp", "tpsa", "qed",
            "price_per_gram_gramscale_usd", "vendor_gramscale"]
    cols = [c for c in cols if c in ranked.columns]
    head = ranked.head(25)[cols]
    a("| " + " | ".join(cols) + " |")
    a("| " + " | ".join("---" for _ in cols) + " |")
    for _, r in head.iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, float) and not math.isnan(v):
                cells.append(f"{v:.2f}" if abs(v) < 1000 else f"{v:.0f}")
            elif pd.isna(v):
                cells.append("-")
            else:
                cells.append(str(v))
        a("| " + " | ".join(cells) + " |")
    a("")

    if figures:
        a("## 6. Figures\n")
        for p in figures:
            a(f"![{p.stem}](figures/{p.name})\n")

    (outdir / "triage_summary.md").write_text("\n".join(md), encoding="utf-8")


# ----------------------------------------------------------------------------


def collapse_duplicate_poses(df):
    """Collapse rows that are the same molecule docked more than once.

    The ligand-preparation step emits some molecules twice, under two different
    ligand file names (two generated conformers or protomers of one structure).
    Scored independently, the two copies land at different promise scores -- by
    as much as ten points -- so without this step a single compound occupies two
    ranks in the published table and every headline count is inflated.

    Rows are grouped on canonical SMILES where one can be computed, falling back
    to the ZINC id.  The higher-scoring copy is kept, which is the conservative
    choice for a shortlist whose purpose is to nominate compounds for purchase,
    and the discarded copy's ligand name and promise score are retained in
    ``duplicate_of`` / ``duplicate_promise_spread`` so the collapse is auditable
    and so the spread remains available as a measure of the score's own
    precision (see ``analysis/score_reproducibility.py``).
    """
    if "zinc_id" not in df.columns:
        return df

    def _canon(smiles):
        if not _HAVE_RDKIT or not smiles:
            return ""
        mol = Chem.MolFromSmiles(str(smiles))
        return Chem.MolToSmiles(mol) if mol is not None else ""

    work = df.copy()
    work["_canon"] = work.get("smiles", pd.Series("", index=work.index)).map(_canon)
    # Fall back to the ZINC id when the SMILES will not parse, so unparseable
    # rows are still de-duplicated rather than silently kept twice.
    work["_key"] = np.where(work["_canon"].astype(bool),
                            work["_canon"], "zinc:" + work["zinc_id"].astype(str))
    # An empty ZINC id and an unparseable SMILES together identify nothing;
    # leave those rows alone rather than merging unrelated compounds.
    unidentified = (~work["_canon"].astype(bool)) & (work["zinc_id"].astype(str).str.len() == 0)
    work.loc[unidentified, "_key"] = ["__row%d__" % i for i in range(int(unidentified.sum()))]

    work = work.sort_values("promise_score", ascending=False)
    grouped = work.groupby("_key", sort=False)
    sizes = grouped.size()
    dup_keys = sizes[sizes > 1].index

    if len(dup_keys) == 0:
        print("      duplicate poses: none found")
        return df.drop(columns=[c for c in ("_canon", "_key") if c in df.columns])

    # Price columns are facts about availability, not scores, so the group's
    # best (lowest) listing is carried onto the kept row.  Different ZINC ids
    # for one molecule -- protonation or tautomer records -- can have different
    # vendor listings, and in a project whose whole question is cost it would be
    # wrong to discard the cheapest one as a side effect of de-duplication.
    price_cols = [c for c in ("price_per_gram_usd", "price_per_gram_gramscale_usd")
                  if c in work.columns]
    vendor_for = {"price_per_gram_usd": "vendor",
                  "price_per_gram_gramscale_usd": "vendor_gramscale"}

    spread = {}
    dropped_names = {}
    price_moves = 0
    best_price = {c: {} for c in price_cols}
    best_vendor = {c: {} for c in price_cols}
    for key in dup_keys:
        grp = grouped.get_group(key)
        keep = grp.index[0]
        spread[keep] = float(grp["promise_score"].max() - grp["promise_score"].min())
        others = grp.iloc[1:]
        name_col = "ligand" if "ligand" in grp.columns else "zinc_id"
        dropped_names[keep] = ";".join(str(v) for v in others[name_col])
        for col in price_cols:
            vals = pd.to_numeric(grp[col], errors="coerce").dropna()
            if vals.empty:
                continue
            lo = float(vals.min())
            kept_val = pd.to_numeric(pd.Series([grp.at[keep, col]]),
                                     errors="coerce").iloc[0]
            if pd.isna(kept_val) or lo < float(kept_val):
                best_price[col][keep] = lo
                vcol = vendor_for.get(col)
                if vcol and vcol in grp.columns:
                    best_vendor[col][keep] = grp.loc[vals.idxmin(), vcol]
                price_moves += 1

    out = work.drop_duplicates("_key", keep="first").copy()
    out["duplicate_of"] = out.index.map(lambda i: dropped_names.get(i, ""))
    out["duplicate_promise_spread"] = out.index.map(lambda i: spread.get(i, np.nan))
    for col in price_cols:
        if best_price[col]:
            out[col] = [best_price[col].get(i, v) for i, v in zip(out.index, out[col])]
            vcol = vendor_for.get(col)
            if vcol and vcol in out.columns and best_vendor[col]:
                out[vcol] = [best_vendor[col].get(i, v)
                             for i, v in zip(out.index, out[vcol])]
    if price_moves:
        print(f"      duplicate poses: carried a cheaper vendor listing onto "
              f"{price_moves} kept row(s) from a collapsed twin")
    out = out.drop(columns=["_canon", "_key"])

    n_before, n_after = len(df), len(out)
    worst = max(spread.values()) if spread else 0.0
    print(f"      duplicate poses: collapsed {n_before - n_after} row(s) across "
          f"{len(dup_keys)} molecule(s); {n_before} rows -> {n_after} compounds")
    print(f"      promise spread within a duplicated molecule: "
          f"mean {np.mean(list(spread.values())):.2f}, max {worst:.2f} points "
          f"(pass --keep-duplicate-poses to disable)")
    return out.sort_values("promise_score", ascending=False)


def main():
    if not _HAVE_RDKIT:
        print("ERROR: RDKit is required.  pip install rdkit")
        return 1

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True,
                    help="directory containing results/scores (or the scores dir itself)")
    ap.add_argument("--pricing", nargs="*", default=[], help="vendor pricing CSV(s)")
    ap.add_argument("--smiles-dir", default=None, help="directory of per-pose .smi files")
    ap.add_argument("--out", default="reports", help="output directory")
    ap.add_argument("--reference", default="ligand_ABA", help="comparison-ligand basename")
    ap.add_argument("--antitarget", nargs="*", default=[],
                    help="score CSV(s) or a scores/ directory for off-target receptors "
                         "(note: the file named KCNH2_7CNOB in this project is "
                         "alpha-tubulin, not hERG -- see load_antitarget)")
    ap.add_argument("--keep-duplicate-poses", action="store_true",
                    help="do NOT collapse rows that are the same molecule docked "
                         "twice under different ligand file names. The default is "
                         "to collapse them, keeping the higher-scoring copy, "
                         "because otherwise one compound occupies two ranks and "
                         "every headline count is inflated.")
    args = ap.parse_args()

    res = Path(args.results)
    scores_dir = res if res.name == "scores" else (res / "results" / "scores" if (res / "results" / "scores").exists()
                                                  else res / "scores")
    if not scores_dir.exists():
        print(f"ERROR: could not find a scores directory under {res}")
        return 1
    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"[1/6] reading scores from {scores_dir}")
    scores = load_scores(scores_dir)
    if not scores:
        print("ERROR: no scores_*_DOCK.csv files found")
        return 1
    print(f"      {len(scores)} receptors, "
          f"{len(set().union(*[set(v) for v in scores.values()]))} unique ligands")

    ref = load_reference_scores(scores_dir, args.reference)
    print(f"[2/6] reference '{args.reference}': {len(ref)} receptor scores")

    pricing = load_pricing(args.pricing)
    print(f"[3/6] pricing records: {len(pricing)}")

    smi_dir = Path(args.smiles_dir) if args.smiles_dir else None
    smiles_map = load_smiles_dir(smi_dir) if smi_dir else {}
    zinc_map = load_zinc_ids(smi_dir) if smi_dir else {}
    print(f"[4/6] structures from .smi dump: {len(smiles_map)}  (ZINC ids: {len(zinc_map)})")

    anti_scores, anti_refs = load_antitarget(args.antitarget)
    if anti_scores:
        print(f"      anti-target records: {len(anti_scores)} ligands, "
              f"reference scores {anti_refs}")

    print("[5/6] computing descriptors + pharmacophore")
    engine = DescriptorEngine()
    df, receptors = build_frame(scores, ref, pricing, smiles_map, zinc_map, engine, args.reference,
                                anti_scores=anti_scores, anti_refs=anti_refs)
    df = add_promise_score(df)

    if not args.keep_duplicate_poses:
        # Collapse first, choosing the copy to keep on the pre-merge score, then
        # re-score: the merge can carry a cheaper vendor listing onto the kept
        # row, and the affordability term has to see it.
        df = df.sort_values("promise_score", ascending=False)
        df = collapse_duplicate_poses(df)
        df = add_promise_score(df)

    df = apply_gates(df)
    df = df.sort_values("promise_score", ascending=False)

    ranked = df[df["gate_pass"]].copy()

    full_path = outdir / "candidates_full.csv"
    ranked_path = outdir / "candidates_ranked.csv"
    df.to_csv(full_path, index=False)
    ranked.to_csv(ranked_path, index=False)

    print("[6/6] figures + summary")
    figs = make_figures(df, receptors, ref, outdir)
    write_summary(df, ranked, receptors, ref, outdir, figs)

    print(f"\nDone.")
    print(f"  all ligands   : {full_path}  ({len(df)} rows)")
    print(f"  gate-passing  : {ranked_path}  ({len(ranked)} rows)")
    print(f"  summary       : {outdir/'triage_summary.md'}")
    if len(ranked):
        print("\nTop 10 by promise score:")
        show = ["ligand", "promise_score", "delta_mean_primary", "n_beat_aba_primary",
                "pharm_anchor_class", "mw", "price_per_gram_usd"]
        show = [c for c in show if c in ranked.columns]
        print(ranked.head(10)[show].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
