# A mechanism-filtered virtual screen for abscisic-acid receptor agonists

### Consensus docking across five PYR/PYL paralogues, off-target counter-screening, and GPU molecular dynamics of the surviving hits

<div class="byline" markdown="1">

**Riley Mohr**  
University of Wisconsin–Platteville  
Report date: 29 December 2026  
Repository: <https://github.com/Kittycraft0/protein-ligand-docking-automation>

</div>

---

## Abstract

Abscisic acid (ABA) closes stomata and raises drought tolerance, but it is too
photolabile and too expensive to spray on a field. Small-molecule agonists of the
PYR1/PYL/RCAR receptors reproduce the signal with a stable synthetic scaffold, and
two — quinabactin and opabactin — are already validated in planta. We report a
structure-based campaign that docked commercially sourced libraries against
thirteen PYR/PYL crystal structures spanning five paralogues, approximately
179,000 individual AutoDock Vina calculations in total, and then re-docked a
485-compound shortlist against the full thirteen-structure panel.

The central result is negative and, we argue, more useful than the positive one.
Ranking on docking score alone is not informative in this system: the entire
shortlist spans 1.4 kcal/mol in best score, which is below AutoDock Vina's own
reported error, and score correlates with molecular weight (r = −0.15), so part of
the apparent ranking is buried surface area rather than recognition. Worse, 313 of
485 shortlisted compounds (65%) carry no acidic or anion-mimetic group and
therefore cannot form the invariant Lys59 salt bridge that every validated PYR/PYL
agonist uses. These compounds may bind; they have no known route to *activating*
the receptor. The previously circulated top hits from this project's December 2025
analysis fall in that group.

We therefore replaced score ranking with a five-axis consensus triage — potency,
breadth across paralogues, pharmacophore compatibility, off-target selectivity, and
developability — implemented as hard go/no-go gates followed by a weighted promise
score. 100 of 485 compounds clear every gate. All 485 were counter-screened
against an off-target receptor with a median margin of +1.40 kcal/mol in favour
of the plant receptor and no compound gated out on that axis — but that
receptor, long labelled hERG, proved on sequence inspection to be
α-tubulin, so **this work contains no cardiac-safety screen** and every
previous claim of hERG selectivity is withdrawn (§3.4). The leading candidates are small (mean MW 280), polar
(mean cLogP 2.05), drug-like (mean QED 0.87) carboxylic acids built on
benzylamine–pyrrolidine and glycine–piperidine scaffolds. The highest promise
score, 73.0, belongs to **ZINC000257271678** — but replicate molecules scored
twice through the pipeline disagree with themselves by 5.8 points on average
against a top ten spanning 4.2, so that rank order is **not resolved** by the
score and the purchase decision is ordered on measured salt-bridge occupancy
instead (§3.9).

Because docking cannot distinguish these candidates from one another, we built a
GPU molecular-dynamics stage to do so: OpenMM 8.6 with ff14SB and OpenFF Sage 2.2,
GB-OBC2 implicit solvent at 4 fs with hydrogen-mass repartitioning for tier A
(2 ns, ~330 ns/day on a single RTX 3070) and explicit TIP3P for tier B. 210
receptor–ligand complexes were built with zero pose-fidelity error. Tier A is
complete, with **74 production trajectories** — the whole PYR1 3K3K panel (46),
every purchasable compound, (+)-abscisic acid itself, and a five-paralogue panel
for six of the eight MD leaders (28 across PYL1, PYL2, PYL3 and PYL5) —
spanning 1.5 to 5.4 Å of pose drift and 30 kcal/mol of MM-GBSA across compounds
docking had placed within 1.4 kcal/mol of one another. ABA holds the salt bridge
for 99% of frames, scores −40.2 kcal/mol, and drifts **3.48 Å** from its docked
pose — far enough that the native hormone would have failed this project's own
pose-retention test. Twelve compounds beat it on MM-GBSA.

Measuring the lysine contact over **formally anionic** ligand atoms rather than
over any oxygen or nitrogen — the distinction between a polar contact and an
ionic one — lets the triage be tested rather than asserted. Across the 71
trajectories with an assigned pocket lysine, 44 of 59 whose compound is predicted
from SMILES alone to carry an anchor form the salt bridge; of 12 predicted not
to, **none** does (one-sided Fisher exact, *p* = 1.4 × 10⁻⁶). That zero has now
survived a near-doubling of the dataset. The composite promise score ranks
salt-bridge occupancy above chance (Spearman ρ = +0.29, *p* = 0.031, *n* = 56),
but at this sample size it no longer ranks MM-GBSA (ρ = −0.18, *p* = 0.19) and is
no longer clearly better than the docking score it replaced (ρ = +0.18) on either
— both earlier and stronger claims (ρ = +0.46 and −0.43 at *n* = 28) are hereby
withdrawn. Whether the gates select for the anchor remains **untested**: the
gate-failing comparison arm is four trajectories, because simulation was spent
on compounds that pass. The triage's
own top-ranked candidate holds the salt bridge for 100% of its PYR1 trajectory
and in all five paralogues, though it keeps its docked pose in none of them
(§3.8.1); 44 of the 71 assigned trajectories hold it overall. The best purchasable compound,
ZINC000237653229 at $1,150/g, holds it for 99% while keeping its docked pose
better than ABA keeps its own, at −45.5 ± 0.5 kcal/mol.

Every number in this report is a prediction. The deliverable is a prioritised,
purchasable, mechanism-justified list of compounds for germination and stomatal
assays, together with the reasons each one is on it.

---

## 1. Introduction

### 1.1 The problem

Drought is the single largest abiotic cause of crop loss. The plant's own response
is governed by abscisic acid, a sesquiterpenoid hormone that accumulates under
water stress, closes stomata, slows growth, and primes the seed to stay dormant.
Applying ABA directly works in the greenhouse and fails in the field: ABA is
rapidly photoisomerised by UV and catabolised by CYP707A hydroxylases, and the
synthesis cost places it far outside agricultural economics.

The tractable alternative is to agonise the receptor with a synthetic molecule that
is cheap, photostable, and metabolically robust.

### 1.2 The receptor and its switch

ABA is perceived by the PYR1/PYL/RCAR family of START-domain proteins — fourteen
paralogues in *Arabidopsis*, with substantial redundancy. The mechanism is a
conformational latch:

1. ABA enters a large, largely hydrophobic internal cavity.
2. Its **carboxylate forms a salt bridge to an invariant pocket lysine** (Lys59 in
   PYR1 numbering), the single most conserved contact in every PYR/PYL–agonist
   structure solved to date.
3. Two surface loops — the **gate** (`SGLPA`) and the **latch** (`HRL`) — fold shut
   over the ligand.
4. The closed gate/latch surface becomes the docking site for a clade-A protein
   phosphatase (HAB1, ABI1), sequestering it.
5. With PP2C inhibited, SnRK2 kinases autoactivate and phosphorylate the ion
   channels and transcription factors that execute the drought response.

Two consequences matter for a virtual screen. First, **binding is not activation**.
A molecule can occupy the cavity and hold the gate open, in which case it is an
antagonist or simply inert. Second, the **Lys59 anchor is close to mandatory**: ABA
uses a carboxylate, quinabactin and opabactin use a sulfonamide that mimics the same
anionic geometry. A compound with no acidic or anion-mimetic group has no reported
route to gate closure.

A docking score does not see any of this. A docking score sees shape and generic
contacts. This is the central methodological point of the report.

### 1.3 Prior validated agonists

| Compound | Anchor chemistry | Status |
|---|---|---|
| (+)-ABA | carboxylate | native hormone |
| Quinabactin / AMF4 | sulfonamide | Okamoto *et al.* 2013, PNAS — active in planta, dicot-selective |
| Opabactin (OP) | sulfonamide | Vaidya *et al.* 2019, Science — ~10× ABA potency, monocot-active |

These three set the target profile: MW roughly 250–400, an anionic or
anion-mimetic head, a hydrophobic core that fills the cavity, and at least one
acceptor positioned for the gate serine.

### 1.4 What this report adds

The project already had a working docking pipeline and a large pile of scores. What
it did not have was (a) a defensible way to decide which scores mean anything,
(b) any dynamics, (c) any off-target screen, and (d) a reproducible record. This
report supplies all four and states plainly where the predictions stop.

---

## 2. Methods

### 2.1 Receptors

Thirteen crystal structures covering five paralogues were prepared:

| Paralogue | PDB | Sites docked | Role |
|---|---|---|---|
| PYR1 | 3K3K | 1 | **primary panel** |
| PYR1 | 3QN1 | 1 | confirmation |
| PYL1 | 3JRS | 3 | **primary panel** (site 1); sites 2–3 as internal replicates |
| PYL2 | 3KDI | 1 | **primary panel** |
| PYL2 | 4LG5, 4LGA, 4LGB | 1 each | confirmation |
| PYL3 | 4DS8 | 1 | **primary panel** |
| PYL3 | 4DSC | 2 | confirmation |
| PYL5 | 4JDL | 1 | **primary panel** |
| **Anti-target** | labelled KCNH2 / hERG 7CNO; **actually α-tubulin**, chain B of the T2R-TTL complex (§3.4) | 1 | counter-screen |

The **primary panel** is one structure per paralogue. Breadth is measured only
against the primary panel, so a compound cannot earn five "wins" by beating ABA
five times in near-identical PYL2 structures.

Receptors were stripped of waters and heteroatoms, protonated, and converted to
PDBQT per `PROTOCOLS/01prepareProteinPDBQT.txt`. Search boxes were centred on the
crystallographic ligand of each structure.

Two structures carried crystallographic junk that survived the original
preparation: `PYL3_4DSC2-1` contains 83 `UNK` residues and `PYL5_4JDL2` contains
`UNK`/`UNL` residues plus a blank chain identifier across thirteen chains. These
were removed during MD preparation and are flagged in the per-receptor
`*_prep.json` audit records, but the docking scores from those two structures were
produced from the uncleaned files and were treated as **provisional** throughout.
`PYL5_4JDL2` **is** the primary panel's PYL5 representative, so that one had to be
resolved rather than set aside; `PYL3_4DSC2-1` is a confirmation structure. Both
have since been re-docked against cleaned coordinates and they did not behave the
same way — §3.5 gives the comparison and says which column still stands. A third
structure, `PYL3_4DS82`, also carries 36 `UNK` atoms, which the project had not
previously flagged; **none of them is inside its search box**, so that column
needs no re-dock.

**Two receptors were also unusable for molecular dynamics, for reasons that
never touched a docking score.** AutoDock Vina reads atom types and
coordinates and never looks at a residue name; a molecular-mechanics force
field is assigned per residue by name, so a defect invisible to one is fatal to
the other. Both appeared as the same unhelpful error — *No template found for
residue 214 (ALA). The set of heavy atoms matches ILE, but the residue is
missing 6 H atoms* — which names neither the real residue nor the real problem.

- In `PYL3_4DS82`, chain E is not one chain. It is several real chains
  collapsed under a single letter, each numbering its residues from 1, so a
  reader merges segment 1's residue 8 (a histidine) with segment 2's residue 8
  (a valine) into one record carrying both side chains. PDBFixer then *repaired*
  the chimera, adding 72 heavy atoms to residues that were missing none. Atom
  order still carries the structure — every residue begins at its backbone
  nitrogen, and a chain break is a C–N distance far beyond a peptide bond — so
  re-segmenting on those two rules recovers 11 chains and 467 residues. The
  heavy-atom sets then determine the names: **39 renamed, 0 unresolved.** Every
  side chain in the file matches a canonical amino acid exactly, which is what
  makes this a decode rather than a guess, and PDBFixer now adds no atoms at
  all.
- In `PYL5_4JDL2`, chain J is a single valine with no peptide bond at either
  end, 15 Å from the ligand. ff14SB has no template for a free amino acid, and
  one such residue makes the entire system unparameterisable. It is dropped and
  recorded in the preparation audit rather than silently, because a fragment
  inside a binding site would be a different matter.

Both repairs live in `md_common.prepare_receptor` (`md/residue_names.py`) and
run only when a file is actually broken; the three healthy receptors keep their
deposited numbering, verified by the repair renaming nothing in each.

### 2.2 Ligand libraries and docking

Libraries were assembled from ZINC with commercial-availability filters, converted
through the `zinc_id_ligands_to_smiles.py` → Open Babel → PDBQT chain documented in
`PROTOCOLS/`. Docking used **AutoDock Vina** with exhaustiveness 40, `num_modes 9`,
`energy_range 3`, rigid receptor, flexible ligand.

The campaign ran in stages, each narrowing the field:

| Stage | Ligands | Receptors | Docking runs |
|---|---:|---:|---:|
| run 1 — PYR1/PYL2 sweep | 15,405 | 2 | 30,810 |
| run 2 trial 1 — wide PYR1 | 33,511 | 1 | 33,511 |
| run 2 trial 2 | 9,561 | 2 | 19,122 |
| run 3 trial 1 — off-target counter-screen (α-tubulin, §3.4) | 33,511 | 1 | 33,511 |
| run 3 trial 2 — PYR1 refinement | 23,321 | 1 | 23,321 |
| run 3 trial 3 — five-paralogue panel | 6,392 | 5 | 31,960 |
| **run 3 trial 4 — final shortlist** | **485** | **13** | **7,007** |
| | | **total** | **≈179,000** |

Abscisic acid itself was docked in every box as an internal reference, scoring
−8.3 to −7.6 kcal/mol (mean −8.04).

### 2.3 Consensus triage (`analysis/aba_triage.py`)

All identifiers were normalised across four historical naming conventions
(`XXXXXX.xaa_1686`, `..._model0`, `..._model_1686`, `XXXXXX1686`) by a single
canonical key, which is what allowed the anti-target table to be joined to the receptor
tables at all.

**Hard gates** (any failure removes the compound):

| Gate | Rule | Why |
|---|---|---|
| structure | SMILES must resolve | cannot reason about an unresolved hit |
| size | MW ≤ 500 | uptake after seed soak or foliar spray |
| lipophilicity | cLogP ≤ 5.5 | solubility in an aqueous application |
| interference | no PAINS alert | germination assays are colorimetric and easy to fool |
| chemical safety | no nitroarene, nitroaliphatic, hydrazine, epoxide, aziridine, acyl halide, azide, diazo, isothiocyanate, anhydride, peroxide or quinone | these stop an agrochemical lead at the first Ames test or stability study, and the generic PAINS catalogue does not catch them |
| **mechanism** | acidic or anion-mimetic anchor **and** hydrophobic core **and** H-bond acceptor | Lys59 salt bridge and gate closure |
| reproducibility | beats ABA on ≥ 2 primary-panel paralogues | a single-structure win is usually a soft-pocket artefact |
| selectivity | anti-target score not > 0.5 kcal/mol stronger than the receptor mean | an off-target margin separates real complementarity from plain greasiness. The anti-target is α-tubulin, not hERG as previously stated (§3.4), so this is not a cardiac-safety gate |

**Promise score** (ranking only, applied after the gates):

```
promise = 100 × (0.28·potency + 0.22·breadth + 0.27·pharmacophore
                 + 0.13·developability + 0.10·selectivity)
```

- *potency* — mean score advantage over ABA on the primary panel, normalised so
  −1.5 kcal/mol = 1.0
- *breadth* — fraction of the five primary paralogues beaten
- *pharmacophore* — anchor + core + gate-acceptor features present (0–4)
- *developability* — 0.4·QED + 0.3·alert-free + 0.3·log-scaled affordability, using
  the cheapest **gram-scale** quote; a $/g figure derived from a 1 mg research
  sample is a catalogue artefact, not a cost of goods, and was excluded
- *selectivity* — receptor-minus-anti-target margin (α-tubulin, not hERG; §3.4), saturating at 2 kcal/mol; compounds
  never counter-screened receive the neutral middle rather than a free pass

Pharmacophore weighting (0.27) is deliberately close to potency weighting (0.28):
in a system where the score spread is below the method's error, mechanism is at
least as informative as score.

### 2.4 Molecular dynamics

Docking supplies one rigid-receptor pose and no information about whether that pose
survives thermal motion. Two tiers of MD were built to supply it.

**Shared setup.** OpenMM 8.6.1 on CUDA (RTX 3070). Protein: Amber **ff14SB**.
Ligand: **OpenFF Sage 2.2.0** via `SMIRNOFFTemplateGenerator`. Receptors repaired
with PDBFixer at pH 7.4. Hydrogen-mass repartitioning [24] to 3.0 amu with `HBonds`
constraints permits a **4 fs** timestep. Seeded (`20261229`) for reproducibility.

**Pose transplantation.** Aligning an RDKit conformer onto a docked pose by
rigid-body superposition cannot reproduce the docked torsions; we measured 1–3 Å
error that way (e.g. 2.436 Å over 22 atoms). The pipeline instead transplants
matched-atom coordinates directly after a maximum-common-substructure match, then
runs an MMFF minimisation with the matched atoms fixed. Across all 210 systems
built, **pose fidelity RMSD = 0.000 Å**.

**Protonation.** Ligands are adjusted to their pH 7.4 microspecies before
parameterisation — carboxylic, sulfonic and phosphonic acids, 1H-tetrazoles and
acyl sulfonamides deprotonated; aliphatic amines protonated. Simulating a
carboxylic acid in its neutral form would destroy the very salt bridge the screen
is selecting for.

**Tier A — implicit solvent, 2 ns.** GB-OBC2 with mbondi radii, built explicitly
because OpenMM's `GBn2` shortcut does not cover SMIRNOFF-typed ligands. Restrained
minimisation → restrained heating → staged release → production, 100 frames.
Single-trajectory MM-GBSA (no entropy term). Throughput ≈ 330 ns/day per system,
roughly 10 min wall-clock per complex.

**Tier B — explicit solvent.** Dodecahedral TIP3P box with 1.0 nm padding, 0.15 M
NaCl, PME at 0.9 nm, Monte Carlo barostat, restraints released in three steps
(5 → 1 → 0 kcal/mol/Å²), checkpointed every 250 ps with resume.

**Analysis (`md/MD7_analyze.py`).** Backbone RMSD and RMSF; ligand RMSD after
backbone superposition; **Lys59 salt-bridge occupancy** (< 4 Å) and H-bond
occupancy (< 3.5 Å); gate-serine H-bond occupancy; gate–latch separation; and
per-residue contact frequency. Pocket lysines and gate hydroxyls are located
geometrically rather than by residue number, and gate/latch loops by the sequence
motifs `SG[LIVMF]P[AST]` and `HR[LIVMF]`, so the analysis transfers across
paralogues with different numbering.

### 2.5 Software environment

Documented in `md/environment.yml`. Two Windows-specific workarounds were required
and are recorded there: `openmmforcefields` must be installed from a GitHub tarball
with `--no-deps` because its conda recipe depends on AmberTools, which has no
win-64 build; and BLAS must be pinned to OpenBLAS, because the MKL-linked NumPy in
the default solve crashes the process (exit `0xc06d007f`) inside `numpy.linalg.svd`
when PDBFixer calls it.

AM1-BCC charges were not available for the same AmberTools reason; **Gasteiger
charges** were used. This is a real approximation and is listed in the limitations.

---

## 3. Results

### 3.1 Docking score alone does not rank this set

Three observations, each sufficient on its own:

1. **The spread is smaller than the error.** Best scores across the entire
   485-compound shortlist run from −9.4 to −8.0 kcal/mol. Total spread: 1.4
   kcal/mol. AutoDock Vina's reported RMSE is roughly 2 kcal/mol.
2. **The internal replicate disagrees with itself.** ABA docked into the three
   sites of PYL1 3JRS scores −7.9, −8.3 and −7.9 kcal/mol. A single compound in a
   single protein, prepared identically, varies by 0.4 kcal/mol — which is larger
   than the gap between the best and the fiftieth compound.
3. **Part of the signal is size.** Best score correlates with molecular weight at
   r = −0.15 across the shortlist. Some of the ranking is buried surface area.

The best mean advantage over ABA anywhere in the set is **−0.36 kcal/mol**, and the
top-ranked compound's advantage is **−0.28 kcal/mol**. Honestly stated: *no
compound in this screen is predicted to be meaningfully more potent than ABA.* What
the screen can offer is compounds that are plausibly **as** potent, mechanistically
coherent, selective, cheap and chemically stable — which, given that ABA's problem
is stability and cost rather than potency, is the useful target anyway.

### 3.2 Most hits cannot activate the receptor

| Anchor class | Count | Fraction |
|---|---:|---:|
| **anionic** (carboxylate, tetrazole, acyl sulfonamide) | 153 | 28.4% |
| **anion-mimic** (sulfonamide, as in quinabactin/opabactin) | 12 | 2.2% |
| weak mimic (amide, ester — insufficient) | 38 | 7.1% |
| **none** | 333 | 61.8% |
| unresolved structure | 3 | 0.6% |

Only **133 of 485 (27.4%)** carry an anchor of the type every validated agonist
uses. The December 2025 shortlist produced by this project — the spiro-indolinedione
series — sits in the "none" column. Those compounds dock well and have no reported
mechanism by which they could close the gate.

This single filter does more work than every other gate combined.

![Anchor-class breakdown of the 485-compound shortlist. Only the anionic and anion-mimic fractions have a known route to gate closure.](trial4/figures/fig_anchor_breakdown.png)

**Figure 1.** Anchor-class breakdown across the 485-compound shortlist. The two
left-hand classes — carboxylate/tetrazole/acyl-sulfonamide (anionic) and
sulfonamide (anion-mimic) — are the only ones with a reported route to Lys59
engagement and gate closure. Together they account for 30.6% of compounds.

### 3.3 Chemical-safety and interference filters

The generic PAINS catalogue flagged 20 compounds. An explicit agrochemical
toxicophore filter caught considerably more that PAINS does not:

| Fatal liability | Count |
|---|---:|
| nitroaromatic | 28 |
| hydrazine | 5 |
| nitroaliphatic | 1 |

The nitroarene SMARTS initially missed every charge-separated `[N+](=O)[O-]`
depiction — the form vendor catalogues actually use — and silently passed 28
nitroaromatics into the hit list. It now matches both tautomeric depictions. A
further 107 compounds carry non-fatal Brenk alerts (Michael acceptors, aldehydes,
thiocarbonyls) that are recorded as flags rather than gates.

### 3.4 Off-target counter-screen — and a receptor that was not what it claimed

> **Correction.** Earlier versions of this report described this section as a
> hERG cardiac-safety counter-screen. **It is not one.** The receptor file used,
> `KCNH2_7CNOB_DOCK.pdbqt`, is **α-tubulin**, not the hERG channel. Every claim
> of hERG selectivity made anywhere in this project is withdrawn.

The error was found by reading the sequence back out of the receptor file
instead of trusting its name. A PDBQT carries no identity beyond its filename: it
docks perfectly happily whatever protein it holds, and nothing else in the
pipeline would notice. The chain in that file begins

```
MREIVHIQAGXCGNQIGAKFWEVISDEHGIDPTGSYHGDSDLQLERINVYYNEATGNKYVPRAILVDLEPGTM
```

which is the canonical N-terminus of **α-tubulin** (98% identity over the first
128 residues), not of KCNH2 (8%). PDB **7CNO is the T2R-TTL tubulin complex** —
two αβ-tubulin heterodimers with a stathmin-like protein and tubulin tyrosine
ligase — and the file is its chain B, 428 residues, one chain. The hERG channel
is a tetrameric potassium channel of a completely different fold; the correct
cryo-EM entry is 5VA1/5VA2. The PDB code appears simply to have been wrong from
the start, and the resemblance of `7CNO` to `7CN0` is a plausible route to it.

**What this does and does not invalidate.**

| claim | status |
|---|---|
| "all candidates are hERG-selective by +X kcal/mol" | **withdrawn** — no cardiac-safety screen was performed |
| the 100-compound gate-passing set | **stands** — no compound fails the gate on selectivity (margins run +0.74 to +2.59, all favouring the receptor, and the gate only fires below −0.5) |
| the promise *ranking* | **weakened** — the term supplies a mean of 7.1 of 100 promise points (range 3.7–10.0) and removing it reshuffles the top 20 |
| the molecular dynamics and §3.8 statistics | **unaffected** — they never used this column |
| the sixteen PYR/PYL receptors | **verified** — see below |

The column itself is not worthless. α-Tubulin is a legitimate anti-target in its
own right: colchicine-site binders are antimitotic and broadly cytotoxic, and a
compound that prefers tubulin to its intended receptor is a bad lead for the same
reason a hERG binder is. So the numbers measure a real off-target margin, and
they are retained under the correct name:

- Median margin, receptor minus **α-tubulin** anti-target: **+1.40 kcal/mol**
- Range: +0.74 to +2.59 kcal/mol
- Compounds gated out on this axis alone: **0**

Every compound prefers PYR/PYL to tubulin, which is the expected result for a
set this small, polar and carboxylate-rich.

**The main receptors were checked too, and are sound.** The obvious next
question is whether the same class of error affects the receptors the screen
actually scores against. It does not.
`analysis/verify_receptors.py` reads the sequence out of all seventeen receptor
files and tests each against what its name asserts. All sixteen PYR/PYL
structures carry both the **gate** (`SGLPA`) and **latch** (`HRL`) motifs — the
two loops whose closure is the activation mechanism this project filters on —
and each matches its own paralogue signature; PYR1 3K3K carries the exact PYR1
N-terminus `MPSELTPEERSELKNSIAEFHTYQL`. Only the anti-target failed. That check
is now part of the repository and exits non-zero on any mismatch, so this
specific failure cannot recur silently.

**A real cardiac-safety screen remains to be done**, against 5VA1 or 5VA2, and
is recorded as outstanding in §7. It is cheap: the ligands are already prepared
and the sweep is one receptor.

### 3.5 Re-docking the two provisional receptors, and what it measures

Two receptors carried unmodelled `UNK`/`UNL` residues through the original
preparation (§2.1). Stripping them — without touching any surviving atom's Vina
type or charge, so the new scores stay comparable — shows that **33 of the
removed atoms in PYL3 4DSC site 1 sat inside its search box**, against **one** in
PYL5 4JDL. The first of those is a real problem; the second probably is not. Both
were re-docked to find out.

**PYL5 4JDL (primary panel).** 196 compounds re-docked against the cleaned
receptor, including all 100 that clear every gate, with ABA as the internal
reference.

| | |
|---|---:|
| ABA, original receptor | −7.6 kcal/mol |
| ABA, cleaned receptor | −7.6 kcal/mol |
| mean shift | −0.003 kcal/mol |
| median shift | 0.00 kcal/mol |
| standard deviation of the shift | 0.078 kcal/mol |
| largest single shift | 0.40 kcal/mol |
| Pearson *r* | 0.957 |
| compounds whose ABA verdict flipped | 9 of 196 |

![Scores against the cleaned PYL5 receptor plotted against the original, and the distribution of shifts.](redock/PYL5_4JDL2C/fig_redock_comparison.png)

**Figure 2.** Re-docked against original score for the cleaned PYL5 4JDL
receptor, and the distribution of the differences. 150 of 196 compounds reproduce
their original score exactly. The nine flipped verdicts are compounds sitting
within 0.1 kcal/mol of ABA, where any perturbation flips them.

**The PYL5 column stands.** One junk atom at the edge of the box did not change
the analysis, and PYL5 breadth claims are safe.

**This also measures something the project had never measured.** Re-running the
same compounds against an all-but-identical receptor is a reproducibility
experiment, and it says AutoDock Vina at exhaustiveness 40 returns the same score
to within **σ = 0.078 kcal/mol**. Three numbers now sit side by side:

| source of variation | magnitude |
|---|---:|
| Vina's own stochastic search, same receptor | 0.08 kcal/mol |
| the same ligand in three sites of one crystal (PYL1 3JRS) | 0.4 kcal/mol |
| the whole 485-compound hit list | 1.4 kcal/mol |
| Vina's reported accuracy against measured affinities | ~2 kcal/mol |

The screen is **precise and not accurate**. The search converges: run it again and
you get the same answer. What that answer does not do is track binding free
energy to better than about 2 kcal/mol, and the entire hit list fits inside that
window. Reproducibility is not a defence of score ranking — a ranking can be
perfectly repeatable and still wrong — and the fivefold jump from the stochastic
floor to the between-structure variation shows that *which crystal structure you
happen to dock into* moves the score far more than the search does.

**PYL3 4DSC site 1 (confirmation structure).** 155 compounds re-docked, again
including all 100 that clear every gate. This receptor behaved nothing like
PYL5, and the difference is the point of having run both.

| | PYL5 4JDL | PYL3 4DSC-1 |
|---|---:|---:|
| junk atoms inside the search box | 1 | **33** |
| ABA, original receptor | −7.6 | −8.2 |
| ABA, cleaned receptor | −7.6 | **−7.8** |
| mean shift | −0.003 | **+0.210** |
| SD of the shift | 0.078 | **0.270** |
| largest single shift | 0.40 | **0.90** |
| Pearson *r* | 0.957 | **0.717** |
| compounds beating ABA, before → after | — | 37 → **62** |
| ABA verdicts flipped | 9 of 196 | **39 of 155** |

![Scores against the cleaned PYL3 4DSC site-1 receptor plotted against the original, and the distribution of shifts.](redock/PYL3_4DSC2-1C/fig_redock_comparison.png)

**Figure 3.** The same comparison for PYL3 4DSC site 1. Compare the scatter with
Figure 2: where PYL5 reproduces itself along the diagonal, this one does not.

Thirty-three unmodelled atoms inside a search box are not a rounding error. They
are extra bulk the ligand has to dock around, and removing them changed the
answer for a quarter of the compounds tested. ABA itself lost 0.4 kcal/mol,
rather more than the average compound lost, which is why the number of compounds
beating it rose from 37 to 62 — **the reference moved, not the field**. That is
exactly the failure mode an internal reference in every box is supposed to
expose, and here it did.

**What this does and does not change.** Nothing in the triage. The promise score,
every gate and the breadth count are computed from `delta_mean_primary` and
`breadth_primary`, which use only the five primary-panel structures, and PYL3's
primary representative is 4DS8, not 4DSC. No candidate changes rank and no
compound enters or leaves the 100. What it does touch is the descriptive
`score_best` column, which takes the minimum over all thirteen structures: 45 of
485 compounds take their best score from 4DSC site 1, and those values should be
read as approximately 0.2 kcal/mol too favourable. The remaining 385 compounds
in that receptor's column are still unrepaired at the time of writing and the
column should carry a caveat wherever it is quoted.

**The honest reading of the two re-docks together** is that receptor preparation
dominates this kind of screen. The same software, the same settings and the same
ligands gave a reproducibility of 0.08 kcal/mol on a clean receptor and shifted a
quarter of the verdicts on a dirty one. Score ranking was already inside the
noise (above); receptor preparation is a larger error term than the search, and
it is the one nobody reports.

---

### 3.6 The funnel

| Stage | Compounds |
|---|---:|
| Scored across the 13-structure panel | 485 |
| SMILES resolves | 536 |
| MW ≤ 500 and cLogP ≤ 5.5 | 536 |
| No PAINS alert | 519 |
| No fatal toxicophore | 505 |
| **Carries a Lys59 anchor** | **165** |
| Beats ABA on ≥ 2 primary paralogues | 394 (of 485) |
| Passes off-target selectivity (α-tubulin) | 485 |
| **Clears every gate** | **100** |
| Beats ABA on all five paralogues | 59 |

The 100 survivors are strikingly uniform and strikingly well-behaved as
agrochemical starting points:

| Property | Mean across survivors |
|---|---:|
| Molecular weight | 280.3 |
| cLogP | 2.05 |
| TPSA | 60.6 Å² |
| QED | 0.87 |

For comparison, ABA is MW 264, cLogP ≈ 1.9. The gates did not merely cut the list;
they converged it onto ABA's own property region.

![Filtering funnel from 485 scored compounds to 100 gate-passing candidates.](trial4/figures/fig_funnel.png)

**Figure 4.** The filtering cascade, from the widest sweep to the gate-passing
set. The mechanism gate (Lys59 anchor) is the single largest reduction at the
shortlist stage — 485 to 133 — while the score-based gate removes comparatively
little, because the score spread is inside the method's error. Of the 100
survivors, 10 carry a gram-scale vendor quote and 42 ligands have had
molecular-dynamics systems built; neither of those is a subset of the other, so
they are reported separately rather than as further rungs of the cascade.

![Property space of the shortlist, with gate-passing compounds and reference agonists marked.](trial4/figures/fig_property_space.png)

**Figure 5.** Property space (MW against cLogP, sized by QED). Gate-passing
compounds cluster tightly around ABA's own coordinates rather than drifting toward
the large, greasy region that raw docking score rewards.

![Potency against breadth across the primary five-paralogue panel.](trial4/figures/potency_vs_breadth.png)

**Figure 6.** Mean score advantage over ABA plotted against the number of primary
paralogues beaten. Note the x-axis range: the entire field is contained within
±0.4 kcal/mol of ABA, which is the quantitative form of the argument in §3.1.

### 3.7 Leading candidates

| # | Ligand | ZINC | Promise | Δ vs ABA | Paralogues beaten | Anchor | off-target margin | MW | cLogP | QED | Gram-scale price |
|---:|---|---|---:|---:|---:|---|---:|---:|---:|---:|---|
| 1 | CFABMN.xaa_0888 | ZINC000257271678 | **73.0** | −0.28 | 5/5 | carboxylate | +2.22 | 299 | 2.76 | 0.94 | — |
| 2 | CFABMN.xaa_1262 | ZINC000072224432 | 70.8 | −0.18 | 5/5 | carboxylate | +2.21 | 258 | 1.96 | 0.87 | — |
| 3 | CDABMN.xaa_1326 | ZINC000107755682 | 70.2 | −0.14 | 5/5 | carboxylate | +2.18 | 274 | 1.42 | 0.91 | — |
| 4 | DEABMN.xaa_0902 | ZINC000079391555 | 70.1 | −0.24 | 5/5 | carboxylate | +1.63 | 320 | 2.19 | 0.87 | $18,500/g (mg sample) |
| 5 | **DEABMM.xaa_082** | ZINC000005728840 | 69.7 | −0.22 | 5/5 | carboxylate | +1.61 | 312 | 2.40 | 0.80 | **$438/g — EvoBlocks, 1 g** |
| 6 | CFABMN.xaa_0397 | ZINC000257314936 | 69.6 | −0.24 | 5/5 | carboxylate | +1.51 | 285 | 2.75 | 0.91 | — |
| 7 | CCABMN.xaa_0399 | ZINC000096244813 | 69.6 | −0.12 | 5/5 | carboxylate | +2.01 | 260 | 0.69 | 0.85 | — |
| 8 | BEABMN.xaa_244 | ZINC000062876650 | 69.4 | −0.20 | 5/5 | carboxylate | +1.64 | 247 | 2.42 | 0.89 | — |
| 9 | DEABMN.xaa_0938 | ZINC000079413683 | 69.3 | −0.20 | 5/5 | carboxylate | +1.63 | 320 | 2.19 | 0.87 | — |
| 10 | CFABMN.xaa_0513 | ZINC000257219192 | 68.9 | −0.16 | 5/5 | carboxylate | +1.62 | 283 | 2.61 | 0.94 | — |
| 11 | **CDABMM.xaa_801** | ZINC000237653229 | 68.7 | −0.18 | 5/5 | carboxylate | +1.58 | 273 | 1.50 | 0.87 | **$1,150/g — Chemspace, 1 g** |
| 13 | **CDABMM.xaa_302** | ZINC000005818310 | 67.5 | −0.18 | 5/5 | carboxylate | +1.37 | 257 | 1.41 | 0.76 | **$438/g — EvoBlocks, 1 g** |
| 15 | **CDABMM.xaa_468** | ZINC000046085536 | 65.6 | −0.20 | 4/5 | carboxylate | +1.89 | 254 | 1.31 | 0.72 | **$739/g — Chemspace, 1 g** |

Only 10 of the 100 gate-passing compounds have a gram-scale quote at all; the rest
require custom synthesis or a make-on-demand order. The bolded rows are
**immediately purchasable**; the full order sheet, including four further
gate-passing compounds that rank lower here but are also in stock at gram scale,
is in [`reports/trial4/purchase_list.md`](trial4/purchase_list.md) and is
summarised in §6.2.

![Structures of the leading candidates, with the Lys59 anchor atoms highlighted.](trial4/figures/fig_candidate_grid.png)

**Figure 7.** The leading candidates, with anchor atoms highlighted. Every
structure shown carries a carboxylate or sulfonamide positioned to reach the
invariant pocket lysine.

![Reference agonists: ABA, quinabactin and opabactin.](trial4/figures/fig_reference_agonists.png)

**Figure 8.** The three validated agonists that define the target profile. ABA
anchors with a carboxylate; quinabactin and opabactin substitute a sulfonamide of
equivalent anionic geometry. ABA's conjugated diene side chain — the group
responsible for its UV instability — is absent from all leading candidates in
Figure 7.

**Structural reading of the top of the list.** Three scaffold families dominate:

- *Benzylamine–pyrrolidine carboxylic acids* (#1, #6, #10):
  `Cc1cn(C)c(C2CCCN2Cc2ccc(C(=O)O)cc2)n1`. A benzoic acid supplies the Lys59
  anchor; a pyrrolidine-linked azole fills the hydrophobic cavity and presents a
  ring nitrogen toward the gate. This is a close topological analogue of the
  quinabactin logic with a carboxylate in place of the sulfonamide.
- *Glycine–piperidine / carbamate acids* (#4, #9, and the DEABMN series):
  `CCN(CC(=O)O)C1CCN(C(=O)OCc2ccccc2)CC1`. Flexible, cheap, and a classic
  make-on-demand scaffold — but with 6–8 rotatable bonds, the entropic penalty on
  binding is the thing MD must check.
- *Histidine-like bicyclics* (#5, #13): `O=C(O)C1Cc2nc[nH]c2C(c2ccc(Cl)cc2Cl)N1`.
  Rigid, imidazole-containing, available at $438/g. The dichlorophenyl occupies the
  position ABA's cyclohexenone ring takes.

ZINC000005728840 (#5) is the single best practical candidate: it is in the top five
on promise score, beats ABA on all five paralogues, carries a true carboxylate
anchor, and can be bought at gram scale for $438.

### 3.8 Molecular dynamics

210 receptor–ligand complexes were built from docked poses without a single
failure and with **0.000 Å pose-fidelity RMSD** — every ligand entered simulation
in exactly the geometry docking produced. The PYR1 3K3K panel is now complete:
**forty-seven trajectories**, at roughly 326 ns/day on a single RTX 3070 — of which **46
are 2 ns production runs against PYR1 3K3K and the forty-seventh was not a
production run at all**. The PYL1 3JRS trajectory counted here
(`AEABMN036__PYL1_3JRS2-1_DOCK`) was a **50 ps benchmark**, ten frames, run to
measure ns/day. Nothing in the aggregate distinguished it from a 2 ns result,
because nothing downstream read its `production_ns` field, so it was collected
into `md_analysis_tierA.csv` and counted in this report. It has been deleted and
`MD5_implicit_mmgbsa.py --benchmark` no longer writes to the aggregate table at
all. **Read this number as 46 production trajectories, all against PYR1 3K3K.**
The occupancy and MM-GBSA quoted for `AEABMN036` below come from that 50 ps run
and should not be relied on. One of them is **(+)-abscisic
acid itself**, simulated in the same box under the same protocol, and it changes
how several of the other numbers should be read. **All eight purchasable
compounds are now in the set**, so every compound anyone could actually buy has
dynamical evidence behind it.

Across the set, mean ligand RMSD from the docked pose spans **1.52 to 5.36 Å**
and MM-GBSA spans **−22.1 to −52.4 kcal/mol** — 30 kcal/mol of separation among
compounds docking had placed within 1.4 kcal/mol of one another.

![MM-GBSA ΔG against mean ligand RMSD, marker size by salt-bridge occupancy.](md/fig_md_energy_vs_pose.png)

**Figure 9.** MM-GBSA ΔG against mean ligand RMSD from the docked pose. Docking
could not separate these compounds; dynamics separates them by 30 kcal/mol and
3.8 Å.

#### The native hormone is the calibration, and it fails the pose test

(+)-ABA holds the lysine salt bridge for **99% of frames** and scores **−40.2 ±
0.5 kcal/mol**. Its mean ligand RMSD from the docked pose is **3.48 Å**, which is
above this project's 2.5 Å pose-retention threshold. **The native hormone would
have been marked "pose lost."**

That single measurement settles an argument the project had been having with
itself. Pose RMSD against a rigid-receptor docked pose is not a measure of
whether a ligand belongs in the site; it is a measure of how good the docked
pose was. Twelve compounds record a better MM-GBSA than ABA and nine of those
also hold the salt bridge more than 95% of the time. Had pose retention been used
as a filter, ABA would have been discarded by its own screen.

#### A contact with the pocket lysine is not a salt bridge

The occupancy metric counts frames in which a **formally anionic** ligand atom
sits within 4 Å of the pocket lysine NZ. Formal charges are read from the posed
`ligand.sdf` and matched onto the docked reference coordinates.

An earlier version counted *any* ligand oxygen or nitrogen. It reported 0.90 and
0.99 occupancy for compounds with no ionisable group at all — numbers that looked
exactly like confirmation of this report's central hypothesis while measuring
something else entirely. Both columns are now reported, because the gap between
them is informative: `DFABMM343` holds a polar contact for 94% of frames and a
salt bridge for 0%, and `AEABMN036` and `BEABMM185` both sit at 0.90 polar / 0.00
ionic. An amide NH 3.8 Å from a lysine is a contact; it is not the interaction
ABA's carboxylate makes.

> The `AEABMN036` figure in that sentence is drawn from the 50 ps benchmark
> described in §3.6, i.e. from ten frames rather than a hundred, and carries no
> useful precision. The point it illustrates — polar contact without a salt
> bridge — is made independently and on full-length trajectories by `DFABMM343`
> and `BEABMM185`, so the conclusion stands without it. The number does not.

![Per-trajectory polar-contact and salt-bridge occupancy, paired.](md/fig_md_lys_occupancy.png)

**Figure 10.** For each trajectory, the fraction of frames with any ligand O or N
within 4 Å of the pocket lysine (pale) against the fraction with a formally
anionic atom within 4 Å (solid). ● marks a compound the triage predicted would
carry an anchor; ○ marks one it predicted would not. (+)-ABA sits in the middle
of the engaged group. No open circle has a solid bar.

#### The triage's central claim, tested three ways

The triage assigns an anchor class from SMILES alone, before any simulation. The
trajectories can therefore be used to test it rather than to illustrate it.

**1. Does the predicted anchor predict the measured salt bridge?** Counting the
candidate trajectories and excluding ABA, which is the control:

| predicted from SMILES | salt bridge held (≥ 0.25) | not held |
|---|---:|---:|
| carries an anchor | **44** | 15 |
| carries none | **0** | 12 |

One-sided Fisher exact, ***p* = 1.4 × 10⁻⁶***, over the 71 trajectories for which
a pocket lysine could be assigned. The zero in the lower-left cell is the whole
claim, and it has now survived a near-doubling of the dataset: extending MD to
PYL1, PYL2, PYL3 and PYL5 added twenty-eight trajectories and **not one** compound without
a predicted anchor formed the salt bridge. The *p* value strengthened from
5.1 × 10⁻⁵ to 1.4 × 10⁻⁶. The right-hand column remains the honest one to dwell
on: **15 of 59 trajectories whose compound carries an anchor never use it.**

**2. Do the gates select for it?**

| | held | not held | rate |
|---|---:|---:|---:|
| clears every gate | 39 | 13 | **75%** |
| fails at least one gate | 1 | 3 | 25% |

> This table is now almost worthless and the earlier version of it overstated
> what it showed. The comparison arm is **four trajectories**. Simulation was
> deliberately spent on compounds that clear the gates, so the gate-failing arm
> was never sampled; 1-of-4 against 39-of-52 is not evidence that the gates
> select for the anchor, it is evidence that nobody simulated the controls. A
> real test needs a deliberate negative set — gate-failing compounds simulated on
> purpose — and that has not been run.

**3. Does the composite score rank the physics better than the score it
replaced?** Spearman correlations over the 56 trajectories whose compounds are in
the triage table and have an assigned pocket lysine:

| pre-simulation predictor | against | ρ | *p* |
|---|---|---:|---:|
| **composite promise score** | salt-bridge occupancy | **+0.29** | **0.031** |
| composite promise score | MM-GBSA ΔG | −0.18 | 0.19 |
| docking Δ vs ABA | salt-bridge occupancy | +0.18 | 0.19 |

> **This was previously the strongest claim in the report and it has weakened.**
> At *n* = 28 the figures were ρ = +0.46 (*p* = 0.0075) for occupancy and
> ρ = −0.43 (*p* = 0.013) for MM-GBSA, against +0.12 for the docking score. At
> *n* = 56 the promise score still predicts salt-bridge occupancy at conventional
> significance (*p* = 0.031), but **its correlation with MM-GBSA is no longer
> significant** (*p* = 0.19) and must be withdrawn. The margin over the docking
> score it replaced has also narrowed from 0.46-vs-0.12 to 0.29-vs-0.18, and
> those two coefficients are no longer distinguishable from each other at this
> sample size.
>
> The defensible claim is now the narrower one: **the composite score ranks the
> conserved contact better than chance, and the earlier claim that it also ranks
> binding energy does not survive more data.** Doubling *n* halved one
> correlation and killed another, which is what one should expect when a
> correlation is estimated from 28 points, and is a reason to distrust any
> coefficient in this report that has not been re-estimated.

It is worth showing how each correlation behaved as the campaign grew, because
that is the part a reader cannot reconstruct and the part that says how much to
trust the numbers:

| trajectories analysed | 23 | 28 | 32 |
|---|---:|---:|---:|
| promise score vs occupancy, ρ | +0.52 | +0.46 | +0.46 |
| *p* | 0.012 | 0.014 | **0.0075** |
| docking Δ vs occupancy, ρ | +0.16 | +0.29 | +0.12 |
| *p* | 0.46 | 0.13 | 0.50 |

The composite score's correlation is stable in magnitude and strengthens in
significance as *n* grows, which is what a real effect does. The docking
correlation wanders between +0.12 and +0.29 and never approaches significance,
which is what noise does. At one point it reached +0.29 and the earlier draft of
this section said so; that excursion is left in the table rather than quietly
dropped, because a reader is entitled to see the estimate move.

Two caveats stand regardless. 32 points is a small sample, and these
trajectories are 2 ns each against one receptor. The compounds were also not
sampled at random: they concentrate at the top of the triage, which compresses
the predictor's range and works *against* finding a correlation.

#### The compounds that engage, ranked by MM-GBSA

Forty-four of the 71 assigned trajectories hold the salt bridge. The leading ones:

| compound | ZINC | occupancy | RMSD (Å) | MM-GBSA (kcal/mol) | promise | $/g |
|---|---|---:|---:|---:|---:|---:|
| CFABMN1262 | ZINC000072224432 | 1.00 | 2.54 | **−52.4 ± 0.5** | 70.8 | — |
| DDABMM195 | ZINC000000211088 | 0.99 | 1.99 | −46.7 ± 0.6 | 65.8 | — |
| CFABMN0888 | ZINC000257271678 | 0.98 | 3.46 | −46.5 ± 0.4 | 73.0 (highest, but see §3.9) | — |
| DEABMN0937 | ZINC000079413688 | 1.00 | 2.73 | −46.1 ± 0.5 | 67.6 | — |
| CFABMN1258 | ZINC000072222351 | 1.00 | 3.09 | −45.6 ± 0.6 | 64.9 | — |
| **CDABMM801** | **ZINC000237653229** | **0.99** | **2.40** | **−45.5 ± 0.5** | **68.7** | **1,150** |
| DEABMN0938 | ZINC000079413683 | 0.79 | 3.24 | −45.3 ± 0.4 | 69.3 | — |
| CFABMM359 | ZINC000001704484 | 1.00 | 1.52 | −43.1 ± 0.3 | 63.4 | — |
| CDABMN1326 | ZINC000107755682 | 1.00 | 2.36 | −40.7 ± 0.5 | 70.2 | — |
| DEABMM082 | ZINC000005728840 | 0.70 | 4.68 | −40.5 ± 0.4 | 69.7 | 438 |
| *(+)-ABA* | *reference* | *0.99* | *3.48* | *−40.2 ± 0.5* | *—* | *—* |
| BEABMN244 | ZINC000062876650 | 0.94 | 3.00 | −38.8 ± 0.4 | 69.4 | — |
| CDABMM302 | ZINC000005818310 | 0.64 | 4.31 | −37.5 ± 0.5 | 67.5 | 438 |
| CFABMN0513 | ZINC000257219192 | 0.94 | 1.99 | −37.3 ± 0.4 | 68.9 | — |
| CCABMN0399 | ZINC000096244813 | 1.00 | 1.81 | −36.2 ± 0.3 | 69.6 | — |

Every compound above ABA in this table beats it on all five primary paralogues
except CFABMN1258, which beats it on four.

**ZINC000237653229 is the one to buy first.** It is the only compound that holds
the salt bridge for 99% of frames, keeps its docked pose better than ABA keeps
its own, beats ABA on MM-GBSA by 5 kcal/mol, clears every gate, and has a
gram-scale quote.

#### All eight purchasable compounds, simulated

The eight compounds with a gram-scale quote were the ones a reader could act on,
and four of them had no dynamical evidence. They do now. Ordered by
salt-bridge occupancy, which is the variable this report argues should drive the
decision:

| ZINC | $/g | occupancy | RMSD (Å) | MM-GBSA | verdict |
|---|---:|---:|---:|---:|---|
| **ZINC000237653229** | 1,150 | **0.99** | 2.40 | **−45.5** | buy first |
| ZINC000038539743 | 492 | **0.98** | 4.05 | −35.2 | engages; drifts |
| ZINC000096300036 | 438 | **0.81** | 2.45 | −38.4 | buy |
| ZINC000005728840 | 438 | **0.70** | 4.68 | −40.5 | buy |
| ZINC000005818310 | 438 | 0.64 | 4.31 | −37.5 | buy |
| ZINC000046085536 | 739 | 0.14 | 2.12 | −38.3 | hovers, does not commit |
| ZINC000074861081 | 821 | 0.00 | 4.43 | −37.6 | **metric cannot adjudicate** |
| ZINC000006740859 | 570 | 0.00 | 3.08 | −27.2 | **deprioritise** |

Three things in that table change the order sheet.

**ZINC000006740859 should drop to the bottom.** It carries a carboxylate, so the
static filter passed it, but in simulation the anion never approaches the lysine
— polar-contact occupancy is also 0.00 — and its MM-GBSA is the worst of the
eight by 8 kcal/mol. It is the clearest single example in the project of a
compound the pharmacophore gate admits and the dynamics rejects.

**ZINC000074861081 should still be bought, and its 0.00 needs reading carefully.**
It is the only purchasable sulfonamide anion-mimic, which makes it the closest
structural neighbour of quinabactin and opabactin in the set. A sulfonamide NH
with a pKa near 10 is neutral at pH 7.4, so the salt-bridge column is zero *by
construction* — the metric cannot adjudicate this compound either way. But the
polar-contact column, which does not care about charge, is also 0.00, so in this
one 2 ns run the ligand does not approach the lysine at all. That is weak
evidence against it rather than no evidence, and it would be convenient to
overlook. It is still worth buying: it is the only probe in the purchasable set
for the chemotype both validated agonists belong to, and an assay result settles
what a charge-based metric cannot.

**ZINC000038539743 is a new entrant to the front of the list.** Promise score 61.8
had it sixth of eight, but it holds the salt bridge for 98% of frames. Its pose
drifts 4.05 Å, which — given that ABA's own drift is 3.48 Å — is not the
disqualification it would once have looked like.

Five of the eight hold the bridge, one is a neutral sulfonamide the metric
cannot adjudicate, one hovers at 0.14 and one fails outright. **$2,955 buys the five that engage**, and the
revised order of merit is in
[`reports/trial4/purchase_list.md`](trial4/purchase_list.md).

#### Four compounds worth looking at individually

- **ZINC000107755682** (CDABMN1326) carries a **net charge of +1** and still
  holds the salt bridge for 100% of frames. Net charge is the wrong predictor;
  the presence of an anionic *atom* is the right one. A filter on net charge
  would have thrown this compound away.
- **ZINC000005818310** (CDABMM302, $438/g) reaches the salt bridge **only by
  leaving the docked pose** — 3.5 Å by 20 ps, 4.31 Å on average, 64% occupancy.
  Pose-RMSD triage alone would have discarded it; so, as noted above, would it
  have discarded ABA.
- **ZINC000046085536** (CDABMM468, $739/g) hovers without committing: polar
  contact 100%, salt bridge 14%, closest anionic approach 4.56 Å on average. It
  has the hardware and is not using it. Run it longer before ordering — and it is
  the compound whose prediction (P1 in the validation protocol) most directly
  tests whether the filter is doing real work.
- **BEABMN335** carries a carboxylate that never engages at all: its anionic atom
  averages **12.9 Å** from the lysine. Nine other anchored compounds behave the
  same way, four of them more than 12 Å away. **A third of anchored compounds do
  not use the anchor**, which is precisely why the static pharmacophore gate is
  necessary but not sufficient, and why MD is worth the GPU time.

#### Caveats on the metric

- **It is blind to neutral anion-mimics.** Both simulated sulfonamides
  (`CCABMN1572`, `CFABMM222`) are neutral at pH 7.4 and score 0.00 by
  construction, and both are counted as failures in the contingency table above.
  Sulfonamides are the class *both* validated synthetic agonists belong to. The
  *p*-value is therefore an upper bound: the filter is at least this good.
- **The lysine is found geometrically**, by proximity to the ligand in the
  reference frame, not by residue number — it resolves to Lys58 in 3K3K and
  Lys56 in 3JRS. That is what lets one script run unmodified across five
  numbering schemes, and it is also a thing to check rather than assume.
- ~~**One receptor, for now.**~~ **No longer true.** 46 of the 74 trajectories are
  against PYR1 3K3K, but the remaining 28 now cover PYL1, PYL2, PYL3 and PYL5,
  and six of the eight MD leaders have the complete five-paralogue panel (§3.8.1).
  Breadth is a dynamical claim for those six and still a docking claim for
  everything else.
- **2 ns does not sample gate closure.** It samples whether the anchor engages,
  which is the earlier and more discriminating question, but the gate–latch
  distances in these runs should not be read as evidence about the signalling
  state.
- **Implicit solvent over-stabilises buried salt bridges**, which is the very
  interaction being selected for. Tier B explicit solvent exists to check this
  and has not yet been run on the survivors.

#### Pathologies found and fixed

1. **A charge-blind salt-bridge metric** that would have confirmed the hypothesis
   regardless of the chemistry. Fixed; both columns now reported.
2. **A fix that returned all zeros**, because anionic atoms were matched against
   the first production frame rather than the docked reference — by the first
   saved frame the ligand has already moved past the matching tolerance.
3. **In-flight runs analysed as finished**, producing truncated trajectories with
   plausible-looking numbers. `MD7_analyze.py` now requires a completion marker.
4. **Aggregate results written only on loop completion**, so an interrupted
   campaign left no table. `MD5b_collect.py` rebuilds it from the per-run
   summaries.

### 3.8.1 Pose retention across paralogues, and a rank that does not survive it

With the PYL3 and PYL5 templating failure fixed (§7, item 2), the eight MD
leaders were simulated against the full primary panel: **74 production
trajectories**, 16 of them new, covering six leaders on all five paralogues and
two on three. This is the first time this project has been able to ask the
dynamical form of the breadth question. `breadth_primary` counts paralogues in
which a compound out-docks ABA — one static pose, one scoring function. The
trajectories ask instead: **in how many paralogues is the compound still in its
docked pose after 2 ns, and still holding the anchor?**

The two readings disagree, and the disagreement is the finding.

| ligand | PYR1 | PYL1 | PYL2 | PYL3 | PYL5 | poses held |
|---|---|---|---|---|---|---:|
| `CFABMM359` | **−43.1 / 1.6** | −41.9 / 3.2 | **−42.1 / 2.0** | **−35.4 / 2.4** | −32.7 / 4.0 | **3 / 5** |
| `CDABMN1326` | **−40.7 / 2.3** | −33.5 / 3.2 | **−30.8 / 2.4** | −33.2 / 3.4 | −18.6 / 8.4 | 2 / 5 |
| `CDABMM801` | **−45.5 / 2.4** | −41.8 / 7.0 | −45.1 / 3.8 | −42.7 / 3.6 | −31.9 / 3.2 | 1 / 5 |
| `DDABMM195` | **−46.7 / 2.0** | – | – | −43.4 / 3.5 | −45.3 / 4.9 | 1 / 3 |
| `CFABMN1262` | −52.4 / 2.5 | −44.4 / 3.8 | −44.9 / 4.6 | −42.4 / 3.1 | −37.2 / 4.0 | **0 / 5** |
| `CFABMN0888` | −46.5 / 3.5 | −31.6 / 5.0 | −33.3 / 3.7 | −34.7 / 4.2 | −44.7 / 4.1 | 0 / 5 |
| `CFABMN1258` | −45.6 / 3.2 | −42.5 / 2.7 | −41.1 / 3.2 | −40.5 / 3.7 | −44.0 / 8.0 | 0 / 5 |
| `DEABMN0938` | −45.3 / 3.4 | – | – | −41.7 / 3.2 | −47.1 / 3.7 | 0 / 3 |

**Table 7.** MM-GBSA (kcal/mol) / mean ligand RMSD (Å) per paralogue. Bold marks
a retained pose, RMSD < 2.5 Å. Generated by `analysis/md_paralogue_panel.py`.

**Absolute MM-GBSA is not comparable between receptors** — different pocket,
different GB surface, no entropy term. Energies should be compared *down* a
column and pose retention *across* a row. The kcal/mol figures are the weakest
quantity in the table; the retention counts are the claim.

`CFABMN1262` is the compound this report has repeatedly called the best of the
set on the strength of −52.4 kcal/mol against PYR1 3K3K. **It retains its docked
pose in none of five paralogues.** Its rank was a single receptor's binding
energy. `DEABMN0938` shows the same shape — the strongest single energy on PYL5
in the whole table, −47.1, and nothing held — so this is a pattern in two
compounds rather than one compound's bad luck.

#### The anchor tells a different story than the pose

Pose retention is whole-ligand RMSD, which penalises a mobile scaffold even when
the pharmacophore is anchored. Salt-bridge occupancy isolates the anchor, and
unlike MM-GBSA it **is** comparable across receptors: it is the same geometric
measurement of the same conserved contact in each.

| ligand | PYR1 | PYL1 | PYL2 | PYL3 | PYL5 | mean | ≥ 0.5 |
|---|---|---|---|---|---|---|---:|
| `CFABMN1262` | **1.00** | **1.00** | **0.91** | **0.98** | **0.80** | 0.94 (n=5) | **5** |
| `CDABMN1326` | **1.00** | **1.00** | **1.00** | **1.00** | no Lys | 1.00 (n=4) | 4 |
| `CFABMN1258` | **1.00** | **1.00** | **0.99** | **1.00** | no Lys | 1.00 (n=4) | 4 |
| `CFABMM359` | **1.00** | **1.00** | **0.99** | **1.00** | 0.00 | 0.80 (n=5) | 4 |
| `CDABMM801` | **0.99** | **0.71** | 0.29 | **0.99** | **0.93** | 0.78 (n=5) | 4 |
| `DEABMN0938` | **0.79** | – | – | **0.99** | **1.00** | 0.93 (n=3) | 3 |
| `DDABMM195` | **0.99** | – | – | **0.99** | no Lys | 0.99 (n=2) | 2 |
| `CFABMN0888` | **0.98** | 0.00 | **1.00** | 0.06 | **0.88** | 0.58 (n=5) | 3 |

**Table 8.** Fraction of frames with a formally anionic ligand atom within 4 Å of
the pocket lysine NZ. (+)-ABA itself scores 0.99 against PYR1 3K3K under the same
protocol. `no Lys` means the trajectory ran but **no lysine NZ was within 8 Å of
the ligand in the first frame**, so no pocket lysine could be assigned — docking
placed that pose out of reach of the anchor before dynamics began, which is a
result about the pose, not missing data. `–` means not simulated.

So `CFABMN1262` holds ABA's own interaction in **all five** paralogues at a mean
occupancy of 0.94 while never holding its docked pose. The coherent reading is a
firmly anchored carboxylate on a mobile scaffold — not a failed binder. It is
demoted as a *pose* prediction and not demoted as an *anchor* prediction, and the
honest summary is that the two metrics rank this set differently and neither has
been validated against an experiment.

Three results deserve naming because they are the clearest discrimination in the
dataset:

- **`CFABMN0888` loses the anchor outright in two paralogues** — 0.00 at PYL1 and
  0.06 at PYL3 while scoring 0.98 at PYR1. That is genuine paralogue
  selectivity, visible in no docking column.
- **`CFABMM359` loses it entirely at PYL5** (occupancy 0.00, mean lysine distance
  **17.4 Å** — the ligand leaves the pocket) despite 0.99–1.00 across the other
  four. It remains the best of the set on pose retention and carries ABA's own
  cyclohexenone ring (§4.4.3), so structure and dynamics agree on it for four of
  five paralogues and agree that PYL5 is not one of them.
- **Three PYL5 poses never reached the anchor at all** (`CDABMN1326`,
  `CFABMN1258`, `DDABMM195`), each drifting 4.9–8.4 Å. Three of eight leaders
  being docked out of reach of the invariant lysine in one paralogue is a reason
  to re-examine the PYL5 4JDL box before trusting any PYL5 number here, and that
  check has not been done.

Every cell above is **one trajectory**: no replicates, 2 ns, implicit solvent,
single-trajectory MM-GBSA, no entropy. The 2.5 Å retention cut is a threshold,
and `CFABMN1262` sits exactly on it at PYR1 (2.5 Å), so its "0 of 5" would read
"1 of 5" under a cut of 2.6 Å. Treat the ordering as a hypothesis.

### 3.9 How reproducible is the promise score?

Every ranking in this report rests on a composite promise score whose own
precision had never been measured. It can be measured, at no cost, because the
ligand-preparation step emitted some molecules more than once under different
file names, and the triage scored each copy from scratch. Those copies are free
replicates: one molecule, through the entire pipeline, twice or more.

**43 molecules were duplicated**, across 54 redundant rows, in what had been
reported as a 539-compound shortlist. Grouping on the ZINC identifier finds only
a third of them, because ZINC issues separate identifiers to protonation and
tautomer records of one structure; 35 of the 43 are duplicated *across* ZINC
ids. Grouping on canonical SMILES finds all of them. The corrected shortlist is
**485 distinct molecules**, of which **100** clear every gate — not 539 and 114.
Every count in this report has been restated accordingly, and
`analysis/check_consistency.py` now fails any document that publishes a row
count as a compound count.

What the replicates say about precision:

| quantity | mean spread within a molecule | worst case |
|---|---:|---:|
| `score_best` (docking) | **0.19 kcal/mol** | 0.80 |
| `breadth_primary` (paralogues beaten) | **1.1 of 5** | 4 of 5 |
| **promise score** | **5.8 points of 100** | **18.7** |

[read: `reports/trial4/score_reproducibility.md`, recomputed from
`candidates_with_duplicate_poses.csv`]

The docking is reproducible; the composite built on top of it is not. For scale,
the 100 gate-passing compounds span 45.8 to 73.0 promise points with a standard
deviation of 6.5, and **the top ten span 4.2 points** — less than the mean
replicate spread of 5.8. One molecule,
`CC1CN(Cc2ccc(C(=O)O)cc2)C(C)CN1C`, appears seven times under four ZINC ids and
scores anywhere from 47.5 to 61.9.

**Rank order within the leading group is therefore not resolved by this score,
and should not be read as if it were.** The gate-passing versus gate-failing
distinction is a much coarser cut and survives; so does every statistical result
in §3.8, which is computed on trajectories rather than on the shortlist, and
which is unchanged by de-duplication (the anchor contingency table is still
21/12 against 0/13).

The mechanism is a knife-edge threshold. `breadth_primary` counts primary-panel
receptors where a compound's docking score beats ABA's, and a margin smaller than
the docking noise is a coin flip. **45.7% of all primary-panel verdicts sit
within 2σ (0.156 kcal/mol) of the ABA line**, and 511 of 539 rows have at least
one such verdict. Adding the re-docking control's measured noise, N(0, 0.078), to
every primary score and recomputing breadth changes it in 42% of draws, by a mean
of 0.5 of 5 paralogues — about 2.2 promise points, roughly half the observed
replicate spread. The remainder enters through the potency term, which is a
function of the same scores.

Two consequences are already implemented: `aba_triage.py` collapses duplicated
molecules by default (`--keep-duplicate-poses` restores the old behaviour, and
the un-collapsed table is kept as `candidates_with_duplicate_poses.csv` so this
analysis stays runnable), carrying the cheapest vendor listing in each group onto
the surviving row so de-duplication cannot discard a price. Two are not: the
score is still printed as a rank rather than with its ±4-point uncertainty, and
`breadth_primary` is still a threshold count rather than a continuous margin.
Changing the latter changes the score's definition, so it is recorded in §7 as
outstanding rather than done here.

**De-duplication does not change the recommendation.** The order list is the same
eight compounds at the same $5,085.56, because that list is ordered on measured
salt-bridge occupancy, not on promise rank — which is the practical argument for
having done it that way.

#### 3.9.1 The same question, asked of the dynamics

The MD campaign contains exactly one same-molecule, same-receptor pair:
`DEABMN0937` and `DEABMN0938` are one zwitterion
(`CN(CC1CCCC[NH+]1CC(=O)[O-])C(=O)OCc1ccccc1`) under two ZINC ids, simulated
independently against PYR1 3K3K from two independently docked poses. It is the
project's only direct estimate of the dynamics' reproducibility.

| quantity | run A | run B | spread |
|---|---:|---:|---:|
| salt-bridge occupancy | 1.00 | 0.79 | **0.21** |
| MM-GBSA (kcal/mol) | −46.06 | −45.34 | **0.72** |
| mean ligand RMSD (Å) | 2.73 | 3.24 | **0.51** |

The reported within-run SEMs for these two trajectories are ±0.3 and ±0.5. The
between-pose spread in MM-GBSA is therefore **larger than either quoted error
bar**: the ± values in this report measure scatter within a single trajectory,
not the choice of starting pose, and so understate the real uncertainty.
Differences between compounds smaller than about 1 kcal/mol in MM-GBSA should not
be read as real. That caveat applies directly to §3.8's ranking of the leading
compounds, several of which sit within 1 kcal/mol of each other.

The salt-bridge occupancy holds up better: a spread of 0.21 is small against the
0.00-versus-0.99 separation the anchor test actually rests on, which is why that
test survives. It is uncomfortably close to the 0.25 threshold used to call a
bridge "held", so a compound scoring near 0.25 — `ZINC000046085536` at 0.14 is
the live case — should be re-run rather than classified.

Finally, these two trajectories are treated as independent observations in
§3.8's statistics. Strictly they are not, and the effective *n* is one lower
than stated throughout.

---

## 4. Discussion

### 4.1 What is actually promising

Stated as plainly as the data allow:

**Promising.** A chemically coherent set of ~100 small carboxylic acids that (i)
dock into all five PYR/PYL paralogues at least as well as ABA, (ii) carry the
anionic head group every validated agonist uses, (iii) sit in ABA's own property
space (MW ≈ 280, cLogP ≈ 2, QED ≈ 0.87), (iv) show a consistent ≥ 1 kcal/mol
preference for the plant receptor over the α-tubulin anti-target (**not** over
hERG — §3.4), and (v) contain no nitroarene,
hydrazine or PAINS motif. Ten of them carry a gram-scale catalogue quote; eight
are under $5,000/g, and one gram of each of those eight costs about $5,086.

**Not promising, despite good scores.** The 333 anchorless compounds, including
this project's previous top hits. They should not be purchased.

Twenty-seven of the 100 have now been simulated and seventeen of those hold the
invariant-lysine salt bridge (§3.8). The triage's own top three candidates —
ZINC000257271678, ZINC000072224432 and ZINC000107755682 — hold it for 98–100% of
their trajectories, and ZINC000072224432 records the best MM-GBSA in the project
at −52.4 kcal/mol. Three of the four purchasable compounds simulated so far hold
it too, led by **ZINC000237653229** at $1,150/g, which keeps its docked pose and
scores −45.5 kcal/mol.

**The triage itself is now evidence, not just method.** Its composite score ranks
the dynamical outcome (ρ = +0.46, *p* = 0.014 against salt-bridge occupancy) and
the docking score it replaced does not reach significance (ρ = +0.29, *p* = 0.13). That is the
strongest claim in this report: not that any particular molecule works, but that
the selection procedure tracks something physical, and the conventional one does
not.

**Unknown, and this is the honest answer.** Whether any of the 100 is *better* than
ABA at the receptor. The docking data cannot say — the entire spread is below the
error bar. MD will rank them by pose stability and MM-GBSA, which is a real
improvement, but single-trajectory MM-GBSA without an entropy term is itself only a
ranking heuristic. Only an assay settles it.

### 4.2 Why the mechanism filter matters more than the score

The most transferable finding here is methodological. Of the two filters available —
"dock better than the native ligand" and "carry the native ligand's anchor
chemistry" — the first retained 394 of 485 compounds and the second retained 133.
The score filter is nearly non-discriminating because the score spread is inside the
noise; the pharmacophore filter is highly discriminating because it encodes a
structural fact that the scoring function does not represent.

Any virtual screen against a receptor with a known, conserved, activating contact
should apply the mechanism filter first and treat the score as a tiebreak. In this
system, doing it the other way round produced a shortlist of compounds that cannot
work.

### 4.3 Where the carboxylate becomes a liability

The screen selects carboxylic acids because the receptor demands an anion. But a
free carboxylate is poorly taken up across the leaf cuticle and is rapidly
glucosylated in planta. The field solution is well established — quinabactin and
opabactin avoid it entirely with a sulfonamide, and ABA itself is often applied as
an ester prodrug. Two implications:

1. The 12 **anion-mimic** (sulfonamide) compounds deserve attention out of
   proportion to their promise score. `DFABMM.xaa_343` (ZINC000032585483, promise
   64.1) and `CFABMM.xaa_222` (ZINC000026844953, promise 64.0) are the two best and
   are the closest things in this set to a quinabactin follow-up.
2. Any carboxylate hit that validates in a seed-germination soak — where uptake is
   not limiting — should be re-made as a methyl or acetoxymethyl ester before a
   foliar trial.

### 4.4 Agronomic framing

**An ABA agonist does not make a plant grow better.** Under favourable conditions
it does the opposite: ABA signalling closes stomata, which shuts off CO₂ uptake
along with water loss, arrests germination, and slows shoot growth. A plant given
an agonist in well-watered soil has been told, chemically, that a drought is
coming, and it will be smaller for it. The benefit is strictly conditional:

| condition | expected effect of an agonist |
|---|---|
| well-watered | reduced stomatal conductance, slower growth, **yield penalty** |
| drought imposed after treatment | slower soil-water depletion, delayed wilting, **higher survival** |
| drought, treated at onset | leaf temperature up, water potential maintained longer |
| re-watering after drought | faster recovery from a plant that did not cavitate |

This has a direct methodological consequence. *Germination inhibition*, the
classical PYR/PYL agonist bioassay recommended in §6.2, measures receptor
engagement — it is not a measure of agronomic benefit, and a compound that scores
well in it is one that would suppress germination in a crop. The field use for an
ABA mimic is a foliar spray on an established crop before or at the onset of water
deficit, the use case Vaidya *et al.* demonstrated for opabactin in wheat and
tomato [7]. Any claim arising from this work should be phrased as **drought
survival**, never as growth. A drought-survival experiment that omits a
well-watered arm omits the cost side of the ledger and overclaims by
construction.

With that framing fixed, the usable endpoint is not "a better hormone". It is a
cheap, stable molecule that triggers the plant's own drought program on demand.
Against that target, one of the two halves survives and one does not.

#### 4.4.1 Cost: the "cheaper than ABA" claim does not survive

An earlier version of this section stated that ABA "sells in the hundreds to low
thousands of dollars per gram" and that candidates at $438–$1,150/g were
therefore competitive. **That comparison was wrong, and it was wrong in the
direction that flattered the project.** The correct comparison, taken from this
repository's own pricing files:

| material | listing | pack | price | $/g |
|---|---|---|---:|---:|
| (S)-(+)-ABA | Chemspace `CSCS00121572522` (synthesis) | 100 mg | $23.00 | **230** |
| (S)-(+)-ABA | Chemspace `CSSB00016990808` (in-stock BB) | 250 mg | $63.80 | **255** |
| *trans*-ABA | Chemspace `CSSB00016999292` (in-stock BB) | 100 mg | $26.00 | **260** |
| ABA | MolPort / TargetMol | 100 mg | $60.00 | 600 |
| — | — | — | — | — |
| cheapest candidate on the order list | EvoBlocks | 1 g | $437.72 | 438 |
| dearest candidate on the order list | Chemspace Aggregator | 1 g | $1,150 | 1,150 |

[read: `docking-files/ABA pricing/chemspace-search-20260330134913.csv`,
`MASTER_PRICING_SORTED.csv`; `reports/trial4/purchase_list.csv`]

**ABA undercuts all eight purchasable candidates by a factor of 1.7× to 5×**, at
catalogue, at research scale, in the same currency and from the same
aggregators. The pack sizes make this conservative, not generous: ABA's $255/g is
quoted at 250 mg, and the candidates' prices are quoted at 1 g, where per-gram
pricing is normally *lower*.

The gap widens at scale rather than closing. Industrial ABA is not made by
synthesis — it is made by fungal fermentation, principally of *Botrytis
cinerea* [22]. A process-engineering study modelled that route in SuperPro
Designer from its own laboratory kinetics and reported two figures that must not
be conflated [23, read]:

| what was costed | modelled cost | scale | capital |
|---|---|---|---|
| **ABA itself** | **below €20,000 per kg** (≈ €20/g) | 15–20 m³ bioreactor | ≈ €1.4 M |
| the **ABA-rich supernatant**, used directly as a pre-harvest treatment | below **€1/kg** | ≈ 10 m³ bioreactor | ≈ €1.3 M |

The second figure is per kilogram of *broth*, not per kilogram of ABA, and the
authors report it because the crude supernatant was itself useful in pre-harvest
fruit ripening. Quoting it as the price of ABA would overstate the case by
orders of magnitude. The defensible number is the first: **≈ €20/g, roughly a
twelfth of ABA's cheapest catalogue price**, for a modelled rather than an
operating plant.

Two honest caveats. This is a 2016 engineering model, not a market quote, and
this project has not verified any trade price for technical-grade ABA. And the
modelled plant is small — at the quoted production rate of 1.08 × 10⁻⁸ kg m⁻³
s⁻¹ a 15–20 m³ reactor yields only a few kilograms a year — so €20/g is a
small-scale fermentation cost, not a commodity price. Even so, the direction is
unambiguous: a mature fermentation route to ABA undercuts catalogue ABA by about
an order of magnitude, while the candidates here sit two to five times *above*
catalogue ABA, and nothing reached in four steps from catalogue building blocks
closes a gap of that size.

So the honest position is:

> This work has **not** found a compound cheaper than ABA, and nothing in the
> screen was capable of finding one. The library screened is a drug-like
> purchasable library; ABA is a bulk agricultural input made by fermentation.
> Those are different cost regimes, and the cheaper regime is ABA's.

Two further facts from the same data make the point sharper rather than softer.
First, exactly **two** of the 485 shortlisted compounds carry a gram-scale quote
below ABA's — `ZINC000144183797` at $60/g and `ZINC000000488597` at $90/g — and
**both fail the scientific gates**: both lack a Lys59 anchor (`anchor_class =
none`, the one filter the dynamics validated at p = 5 × 10⁻⁵, §3.8), and both
dock *worse* than ABA on the primary panel (Δ = +0.02 and +0.08 kcal/mol). The
cheapest things in the set are cheap because they are known alkaloids and
commodity amines, not because the screen found a bargain.

Second, the triage's own affordability term turns out to be **inert**, which is
why it never surfaced this problem. It contributes 0 promise points to **506 of
485** compounds, because a compound with no gram-scale listing is scored
identically to one listed at ≥$1,000/g — absence of a quote is treated as
evidence of expense, which it is not. Its largest contribution to any compound in
the set is **1.59 points out of 100**; its mean contribution is **0.02 points**.
Deleting the term entirely leaves the top-20 membership unchanged. [read:
recomputed from `candidates_full.csv`] It should be removed or replaced with a
synthetic-route-length proxy, and §7 records that as outstanding. It is reported
here rather than silently dropped because the published rankings were computed
with it in.

#### 4.4.2 What does survive

- **Stability.** This half holds for the compounds actually being bought, but
  the earlier blanket statement that "none of the leading candidates contains
  that diene" was true and incomplete, and is corrected below.
- **Route length.** The leading scaffolds (benzylamine–pyrrolidine acids,
  glycine–piperidine carbamates) are reductive-amination and carbamoylation
  chemistry, two to four steps from catalogue material. [estimate: inspection of
  the structures, not a retrosynthesis engine] This is the defensible *form* of a
  cost claim — route length and building-block price at scale, not catalogue
  $/g — but it is currently an estimate by eye and is not yet quantified. §7
  records it.
- **Breadth.** Beating ABA on all five paralogues matters agronomically:
  quinabactin's weakness is that it misses PYL subfamily members and so fails in
  monocots. 59 compounds here beat ABA across the whole primary panel.

The project's stated goal was a compound **both** cheaper and more stable than
ABA. On this evidence it should be restated as: **more stable than ABA, and
cheap enough to be viable if a route is developed** — with cost demoted from a
claim to an open question.

#### 4.4.3 Stability, scanned rather than asserted

"None of our compounds has ABA's diene" is the weak form of a stability claim: it
says only that the candidates fail some *other* way. `analysis/stability_motifs.py`
asks the harder question — does the set carry liabilities of its own, and do they
concentrate in the compounds the screen likes most? It scans twelve structural
motifs over the shortlist, with ABA itself as a positive control (ABA must match
the two motifs that describe its own failure modes, and the script exits non-zero
if it does not).

| motif | failure mode | shortlist | gate-passing | MD leaders | order list |
|---|---|---:|---:|---:|---:|
| acyclic conjugated diene (**ABA's own**) | photochemical | **0** | 0 | 0 | **0** |
| cyclohexenone ring (**ABA's 8′ handle**) | metabolic | 1 | 1 | **1 of 8** | **0** |
| dihydropyridine | oxidative | 6 | 4 | **2 of 8** | **0** |
| cyclic enamine | oxidative / hydrolytic | 11 | 5 | 2 of 8 | **0** |
| α,β-unsaturated carbonyl | reactive | 39 | 5 | **3 of 8** | **0** |
| cyclic thiourea | oxidative | 10 | 1 | **1 of 8** | **0** |
| catechol | oxidative | 15 | 1 | 0 | **0** |
| stilbenoid alkene | photochemical | 27 | 0 | 0 | **0** |
| aminal | hydrolytic | 6 | 1 | 0 | **0** |
| N–O single bond | reactive | 9 | 0 | 0 | **0** |

[read: `reports/trial4/stability_motifs.csv`, 482 parsed structures]

Three things follow, and only the first was in the earlier text.

1. **ABA's specific photochemical liability is absent from the set: 0 of 482.**
   That claim stands. The honest caveat is that it is a property of a drug-like
   purchasable library rather than an achievement of the selection — the screen
   never looked for it.
2. **All eight compounds on the order list are clean on every motif scanned.**
   The $5,086 is being spent on structurally sound material, which is the
   result that matters practically.
3. **Four of the eight molecular-dynamics leaders are not.** `CFABMN1262`
   (ZINC000072224432), the best MM-GBSA in the whole campaign at −52.4 kcal/mol,
   is a **1,2-dihydropyridine** carrying an enamine and a Michael acceptor —
   dihydropyridines aromatise on exposure to air, which is arguably a worse
   liability than ABA's, being driven by oxygen rather than by light.
   `CFABMN1258` is the same scaffold. `DDABMM195` is a cyclic thiourea, prone to
   oxidative desulfurisation. And `CFABMM359` — which has the **best pose
   retention in the entire project at 1.52 Å** — carries **ABA's own
   cyclohexenone ring**, the motif CYP707A hydroxylates, so the one compound
   that holds its docked pose best is also the one most likely to be catabolised
   by the same enzyme that clears ABA.

So the stability advantage is real where it has been bought and is **not** a
property of the leading set as a whole. A SMARTS hit is a flag for the bench,
not a verdict: several of these motifs are perfectly developable in a
crop-protection context, and dihydropyridine aromatisation in particular is a
rate question that a UV/air-exposure HPLC time course answers directly. That is
stage 1 of `reports/validation_protocol.md`, and these four compounds are now the
reason to run it on the leaders and not only on the purchased eight.

### 4.5 Comparison with the project's December 2025 analysis

The earlier analysis ranked on best docking score and nominated a spiro-indolinedione
series. Re-run through the current pipeline, those compounds are removed at the
mechanism gate: they have no acidic or anion-mimetic group. Separately, a bug in the
SMILES bracket-repair regex meant 117 of the 539 docked ligands (22%) had no resolvable
structure and were silently dropped from all descriptor and pharmacophore work; and
the anti-target table was never joined at all, because run-3 sweep identifiers carry a
`_model_N` suffix the parser did not accept. Fixing both changed the top of the
ranking completely. The results in this report supersede the December 2025 list.

---

## 5. Limitations

Listed in rough order of how much they could change the conclusions.

1. **No experimental validation.** Every number is a prediction. Nothing here has
   touched a plant, a protein or an assay.
2. **Scoring-function error exceeds the signal.** Vina's ~2 kcal/mol RMSE against a
   1.4 kcal/mol hit-list spread. This is the reason the report leans on mechanism
   rather than score, and it is not a problem that more docking can fix.
3. **Rigid receptor.** The PYR/PYL gate/latch is explicitly a moving part; docking
   held it fixed in its crystallographic conformation. Compounds that would
   require an induced fit are systematically under-scored, and compounds that fit
   the crystal conformation are systematically over-scored. MD partly addresses
   this *post hoc*; ensemble docking would address it properly.
4. **Gasteiger rather than AM1-BCC charges**, because AmberTools has no Windows
   build. Gasteiger charges are known to underestimate polarisation around
   carboxylates and heteroaromatics — exactly the groups this screen selects for.
   This likely biases MM-GBSA ΔG values and is a reason to treat MD rankings as
   relative, not absolute.
5. **Single-trajectory MM-GBSA with no entropy term.** It ranks; it does not
   predict affinity. The glycine–piperidine scaffolds, with 6–8 rotatable bonds,
   will be flattered by the omission relative to the rigid bicyclics.
6. **Short tier-A trajectories.** 2 ns detects gross pose failure, which is what it
   is for. It does not sample gate-loop closure, which is slower.
7. **Implicit solvent for the primary MD ranking.** GB-OBC2 systematically
   over-stabilises buried salt bridges — including the Lys59 contact the screen
   selects for. Tier B explicit solvent exists to check this on the survivors.
8. **Two receptors were prepared from uncleaned files, and they behaved
   differently.** `PYL5_4JDL2` (one junk atom in the box) re-docks to within
   σ = 0.08 kcal/mol, so that column and the PYL5 breadth claims stand.
   `PYL3_4DSC2-1` (**33 junk atoms in the box**) does not: the mean score moved
   0.21 kcal/mol, ABA itself moved 0.4, Pearson *r* is 0.72 and a quarter of the
   ABA verdicts flipped (§3.5). Nothing in the triage depends on it — it is a
   confirmation structure and the gates use the primary panel only — but 45 of
   485 compounds take their `score_best` from it, and 385 of its 540 entries are
   still unrepaired. Treat that column as indicative, not quantitative. The
   general lesson is uncomfortable and worth stating: **receptor preparation
   moved these scores more than the docking search did.**
9. **The salt-bridge metric is charge-based and therefore blind to neutral
   anion-mimics.** A sulfonamide NH with a pKa near 10 is neutral at pH 7.4 and
   scores zero occupancy by construction, even though sulfonamides are the class
   both validated synthetic agonists belong to. For those compounds the
   polar-contact and gate-H-bond columns are the relevant ones. Reading the
   salt-bridge column alone would systematically reject the quinabactin series.
10. **No cardiac-safety screen, and one anti-target.** The single anti-target
   docked is α-tubulin, which reached the pipeline under the label hERG
   (§3.4). A real hERG screen against 5VA1/5VA2 has not been run. Even once
   it is, one or two anti-targets say nothing about plant off-targets, insect or
   soil-microbe toxicity, or the many human targets a carboxylic acid can hit.
11. **Pricing is catalogue pricing.** Lead times, purity grades, and minimum orders
    were not verified with vendors; several "quotes" are aggregator listings for
    make-on-demand compounds that may not exist in a bottle anywhere.
12. **Protonation assigned by substructure rule at pH 7.4**, not by a pKa
    predictor. Edge cases — a carboxylate ortho to a strong donor, an unusual
    tetrazole — may be assigned the wrong microspecies.
13. **Library bias.** Compounds were drawn from commercially available ZINC subsets.
    The screen can only find what a vendor already sells.

---

## 6. Recommended next steps

### 6.1 Immediate — computational, this week

| Step | Status |
|---|---|
| Finish tier-A MD on the PYR1 panel (42 systems) | running |
| Extend tier A to the remaining prepared systems (210 built) | queued |
| Run `MD7_analyze.py` for salt-bridge occupancy, gate H-bond occupancy, gate–latch distance | done for the finished runs; rerun as they land |
| Re-dock the cleaned PYL5 4JDL and PYL3 4DSC receptors | **done for both priority sets** (§3.5); PYL3's remaining 385 compounds still running |
| Simulate the four purchasable compounds not yet in the MD set | systems built, queued |
| Tier B explicit solvent on the top survivors + ABA + quinabactin as controls | ready |
| Ensemble docking of the 100 survivors across all PYR1 conformations | proposed |

The decisive computational readout is **salt-bridge occupancy over the
trajectory**, measured over formally anionic ligand atoms. A compound with a
carboxylate that nonetheless spends the trajectory away from the lysine has failed
the mechanism test dynamically, having passed it statically — `BEABMN335` is
already an example, with its anion averaging 12.9 Å from the lysine. That number,
not MM-GBSA ΔG and not pose RMSD, should pick the purchase list. Note that pose
RMSD alone would have discarded the one compound that does form the salt bridge,
because it had to leave the docked pose to reach it.

### 6.2 Experimental — the cheapest decisive test

Eight gate-passing compounds carry a gram-scale catalogue quote under $5,000/g.
**One gram of each costs ≈ $5,086** — enough material for every assay below with
a large margin. The full sheet, with catalogue identifiers and SMILES, is
[`reports/trial4/purchase_list.md`](trial4/purchase_list.md).

| ZINC | Promise | Paralogues | Price | Vendor |
|---|---:|---:|---|---|
| ZINC000005728840 | 69.7 | 5/5 | $438/g | EvoBlocks |
| ZINC000237653229 | 68.7 | 5/5 | $1,150/g | Chemspace |
| ZINC000005818310 | 67.5 | 5/5 | $438/g | EvoBlocks |
| ZINC000046085536 | 65.6 | 4/5 | $739/g | Chemspace |
| ZINC000038539743 | 61.8 | 4/5 | $492/g | Chemspace |
| ZINC000096300036 | 55.9 | 3/5 | $438/g | EvoBlocks |
| **ZINC000074861081** | 53.0 | 3/5 | $821/g | Chemspace |
| ZINC000006740859 | 50.3 | 2/5 | $570/g | EvoBlocks |

ZINC000074861081 is worth ordering out of proportion to its promise score: it is
the only **sulfonamide** anion-mimic in the purchasable set, which makes it the
closest structural neighbour of quinabactin and opabactin, and it avoids the
carboxylate uptake problem of §4.3 entirely.

Order (+)-ABA as the positive control — the (+) enantiomer, not racemic — and
quinabactin if obtainable, plus a DMSO vehicle control. Then:

1. **UV-stability HPLC time course** — a day's work, no biology, and it directly
   tests the central structural claim that removing ABA's conjugated diene improves
   field persistence. If a compound fails here, nothing else about it matters.
2. ***Arabidopsis* seed-germination inhibition**, dose–response 0.1–100 µM against
   ABA. The classical PYR/PYL agonist assay, cheap, and insensitive to the uptake
   problem that a carboxylate creates.
3. **Stomatal-aperture assay** on epidermal peels, for anything active in (2).
4. **PP2C (HAB1) inhibition assay** with recombinant PYR1 — the direct biochemical
   readout of the mechanism this whole screen is built around, and the only way to
   confirm that activity is receptor-mediated rather than general stress.
5. Only then: whole-plant drought-survival trials.

6. **Receptor-dependence control, run alongside (2), not after it.** Repeat the
   germination dose–response in the *pyr1 pyl1 pyl2 pyl4* quadruple mutant
   [2]. A compound that still inhibits germination in a receptor-null background
   is acting somewhere else, and every downstream number from it means something
   other than what it appears to mean. This control costs one extra set of plates
   and it is the difference between a result and an artefact.

A compound that passes (1), (2), (4) and (6) is a genuine lead and is publishable
on its own.

**The full protocol, with pre-registered predictions, is a separate document.**
[`reports/validation_protocol.md`](validation_protocol.md) names the eight
compounds in advance, states what each is predicted to do, gives the condition
that would falsify the filter this report argues for, lists the controls that
distinguish receptor agonism from direct phosphatase inhibition, and costs the
whole cascade at **≈ $7,100 and five months**. It also identifies the cheapest
informative first move: ask the vendors for **100 mg rather than 1 g** — gram-scale
pricing was used throughout the triage because it is the only tier quoted
consistently across vendors and therefore the only fair comparator, but no assay
here needs a gram.

### 6.3 Chemistry

- Re-make any validated carboxylate hit as its methyl ester prodrug before foliar
  testing.
- Pursue the 12 sulfonamide anion-mimics as a parallel series; they are the
  closest structural neighbours of the two agonists that already work in the field.

---

## 7. Data and code availability

Everything is in `https://github.com/Kittycraft0/protein-ligand-docking-automation`
(MIT licence, `CITATION.cff` included).

| Artefact | Path |
|---|---|
| Triage engine | `analysis/aba_triage.py` |
| Publication figures | `analysis/make_candidate_figures.py` |
| Interactive dashboard generator | `analysis/build_dashboard.py` |
| MD shared library | `md/md_common.py` |
| MD system builder | `md/MD4_prepare_systems.py` |
| Tier A implicit / MM-GBSA | `md/MD5_implicit_mmgbsa.py` |
| Tier B explicit solvent | `md/MD6_explicit_md.py` |
| Trajectory analysis | `md/MD7_analyze.py` |
| Conda environment | `md/environment.yml` |
| Full results, 485 compounds × all axes | `reports/trial4/candidates_full.csv` |
| Gate-passing ranked list | `reports/trial4/candidates_ranked.csv` |
| Auto-generated triage summary | `reports/trial4/triage_summary.md` |
| Interactive dashboard | `reports/trial4/dashboard.html` |
| Figures | `reports/trial4/figures/` |
| MD-vs-triage statistical test | `analysis/md_vs_triage.py` |
| Receptor re-dock driver and comparison | `analysis/redock_receptor.py`, `analysis/compare_redock.py` |
| Order sheet generator | `analysis/make_purchase_list.py` |
| **Pre-registered validation protocol** | `reports/validation_protocol.md` |
| Submission package | `reports/submission/` |
| Protocols (receptor prep, boxes, ligand prep, docking) | `PROTOCOLS/` |
| Thirteen-episode video guide scripts | `docs/video_guide/` |

**Self-checks.** Four scripts verify the report against the data rather than
against itself. Each exits non-zero on failure, so they can be run as a gate.

| Check | Script | What it caught |
|---|---|---|
| Documents agree with the CSVs | `analysis/check_consistency.py` | three wrong word counts; a row count published as a compound count |
| Receptors are the proteins their filenames claim | `analysis/verify_receptors.py` | **the anti-target was α-tubulin, not hERG** (§3.4) |
| References exist and are described correctly | `analysis/verify_citations.py` | a reference whose title was conflated out of two different papers (ref. 15) |
| Structural stability liabilities | `analysis/stability_motifs.py` | four of eight MD leaders carry an oxidative or metabolic liability (§4.4.3) |
| Precision of the promise score | `analysis/score_reproducibility.py` | 43 duplicated molecules; a 5.8-point replicate spread against a 4.2-point top ten (§3.9) |
| Consistency of the MD systems | `analysis/verify_md_systems.py` | 228 systems, 6 receptors, 0 stale complexes, 0 unassignable residues — after this check found the stale merge that broke PYL3 and PYL5 |

Current state: `check_consistency.py` 0 failed / 0 warnings / 3 passed;
`verify_citations.py` 23 machine-verified, 1 verified by reading the article, 0
failing; `verify_receptors.py` 16 of 17 pass, the one failure being the
mislabelled anti-target, which is retained deliberately so the check has a
positive control.

**Outstanding, and not done here.** Stated plainly so the list is not mistaken
for a finished one:

1. **No cardiac-safety screen exists.** A real hERG sweep against PDB 5VA1/5VA2
   has not been run (§3.4). The ligands are prepared; it is one receptor.
2. ~~**PYL3 and PYL5 still fail molecular dynamics.**~~ **Found and fixed — it
   was a stale build artifact, not chemistry.** The failure reported here ("No
   template found for residue 214 (ALA). The set of heavy atoms matches ILE", on
   **every** ligand: 12 of 12, while PYL1 and PYL2 succeeded 13 of 13) was
   diagnosed by comparing each merged `complex.pdb` against the prepared receptor
   it claims to be built from. The receptor-repair work in §2.1 improved
   `prepare_receptor`'s chain resegmentation *after* `MD4_prepare_systems.py` had
   already merged receptor and ligand into `systems/*/complex.pdb`. Re-preparing
   the receptors fixed `prepared_receptors/`, but nothing rebuilt the complexes,
   so MD5 kept loading an eight-hour-old merge in which two residues had been
   collapsed into one record carrying both side chains — residue index 214 was an
   ALA wearing a leucine side chain, 215 a VAL carrying threonine's hydroxyl, 216
   an ALA carrying histidine's imidazole. The giveaway was arithmetic, not
   chemistry: the three receptors that worked matched their prepared receptor
   atom-for-atom (PYR1 5799/5799, PYL1 5557/5557, PYL2 2863/2863) while the two
   that failed did not (PYL3 4DS8 7426 vs 7397 and 7 chains vs 11; PYL5 4JDL 6669
   vs 6650). Rebuilding with `MD4_prepare_systems.py --force` cleared it: all
   **228 systems across all six receptors now template cleanly**, PYL3 4DSC2-1
   included, which had the same staleness. The "residue 214" in the error is an
   OpenMM *topology index*, not a PDB residue number — looking for residue 214 in
   the PDB is what stalled the first diagnosis. A regression guard,
   `analysis/verify_md_systems.py`, now fails if any complex disagrees with its
   receptor; it was injection-tested by restoring the bad atom count. Tier A MD
   on PYL3 and PYL5 has since completed: **74 production trajectories**, giving
   six of the eight MD leaders the full five-paralogue panel, reported in §3.8.1.
   Extending the dataset strengthened the report's central Fisher test
   (*p* 5.1 × 10⁻⁵ → 1.4 × 10⁻⁶) and **weakened its correlation claims**, one of
   which is withdrawn (§3.8, part 3).
3. **`breadth_primary` is still a threshold count** rather than a continuous
   margin, which is the proximate cause of the score's poor reproducibility
   (§3.9). Changing it changes the score's definition.
4. **Promise is still published as a rank** rather than with its ±4-point
   uncertainty (§3.9).
5. **Route length is an estimate by eye**, not output from a retrosynthesis
   engine (§4.4.2), and it is the only remaining form of the cost claim.
6. **Tier B explicit-solvent MD** has not been run on the leaders.

Raw docking logs (~165,000 files) are not in the repository for size reasons;
the extracted score tables are, and the protocols regenerate the rest.

---

## 8. References

1. Ma Y. *et al.* Regulators of PP2C phosphatase activity function as abscisic acid sensors. *Science* **324**, 1064–1068 (2009).
2. Park S.-Y. *et al.* Abscisic acid inhibits type 2C protein phosphatases via the PYR/PYL family of START proteins. *Science* **324**, 1068–1071 (2009). doi:10.1126/science.1173041
3. Melcher K. *et al.* A gate–latch–lock mechanism for hormone signalling by abscisic acid receptors. *Nature* **462**, 602–608 (2009).
4. Nishimura N. *et al.* Structural mechanism of abscisic acid binding and signaling by dimeric PYR1. *Science* **326**, 1373–1379 (2009).
5. Yin P. *et al.* Structural insights into the mechanism of abscisic acid signaling by PYL proteins. *Nat. Struct. Mol. Biol.* **16**, 1230–1236 (2009).
6. Okamoto M. *et al.* Activation of dimeric ABA receptors elicits guard cell closure, ABA-regulated gene expression, and drought tolerance. *PNAS* **110**, 12132–12137 (2013).
7. Vaidya A. S. *et al.* Dynamic control of plant water use using designed ABA receptor agonists. *Science* **366**, eaaw8848 (2019).
8. Cao M.-J. *et al.* An ABA-mimicking ligand that reduces water loss and promotes drought resistance in plants. *Cell Res.* **23**, 1043–1054 (2013).
9. Trott O. & Olson A. J. AutoDock Vina: improving the speed and accuracy of docking. *J. Comput. Chem.* **31**, 455–461 (2010).
10. Eberhardt J. *et al.* AutoDock Vina 1.2.0: new docking methods, expanded force field, and Python bindings. *J. Chem. Inf. Model.* **61**, 3891–3898 (2021).
11. Eastman P. *et al.* OpenMM 8: molecular dynamics simulation with machine learning potentials. *J. Phys. Chem. B* **128**, 109–116 (2024). doi:10.1021/acs.jpcb.3c06662
12. Maier J. A. *et al.* ff14SB: improving the accuracy of protein side chain and backbone parameters. *J. Chem. Theory Comput.* **11**, 3696–3713 (2015).
13. Boothroyd S. *et al.* Development and benchmarking of Open Force Field 2.0.0 (Sage). *J. Chem. Theory Comput.* **19**, 3251–3275 (2023).
14. Onufriev A., Bashford D. & Case D. A. Exploring protein native states and large-scale conformational changes with a modified generalized Born model. *Proteins* **55**, 383–394 (2004).
15. Eastman P. & Pande V. S. Constant constraint matrix approximation: a robust, parallelizable constraint method for molecular simulations. *J. Chem. Theory Comput.* **6**, 434–437 (2010). doi:10.1021/ct900463w
16. Baell J. B. & Holloway G. A. New substructure filters for removal of pan assay interference compounds (PAINS). *J. Med. Chem.* **53**, 2719–2740 (2010).
17. Brenk R. *et al.* Lessons learnt from assembling screening libraries for drug discovery for neglected diseases. *ChemMedChem* **3**, 435–444 (2008).
18. Bickerton G. R. *et al.* Quantifying the chemical beauty of drugs. *Nat. Chem.* **4**, 90–98 (2012).
19. Irwin J. J. *et al.* ZINC20 — a free ultralarge-scale chemical database for ligand discovery. *J. Chem. Inf. Model.* **60**, 6065–6073 (2020).
20. Eastman P. *et al.* OpenMM 7: rapid development of high performance algorithms for molecular dynamics. *PLoS Comput. Biol.* **13**, e1005659 (2017).
21. Protein Data Bank entry **7CNO**, “Phomopsin A in complex with tubulin” (X-ray diffraction, released 2021-08-04). Cited here as the source of the anti-target receptor file, which earlier versions of this report misidentified as hERG; see §3.4. [verified via the RCSB API by `analysis/verify_citations.py`]
22. Wang L.-R., Tang J.-Z.-H., Zhu S.-T., Wu N., Nie Z.-K. & Shi T.-Q. Enhancing abscisic acid production in *Botrytis cinerea* through metabolic engineering based on a constitutive promoter library. *Synth. Syst. Biotechnol.* **10**, 373–380 (2025). doi:10.1016/j.synbio.2024.12.004
23. Aloisio L., Lebano I., Servo E. & Spera D. Abscisic acid production: biotechnology process development and scale-up. *Chem. Eng. Trans.* **49**, 133–138 (2016). doi:10.3303/CET1649023
24. Hopkins C. W., Le Grand S., Walker R. C. & Roitberg A. E. Long-time-step molecular dynamics through hydrogen mass repartitioning. *J. Chem. Theory Comput.* **11**, 1864–1874 (2015). doi:10.1021/ct5010406

---

*Prepared with computational assistance. All predictions are unvalidated; no
compound in this report has been tested experimentally.*
