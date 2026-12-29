# Episode 9 — Consensus triage: `aba_triage.py` end to end

**Target length** 20 minutes · **Deliverable** `candidates_ranked.csv`
**This is one of the five episodes to record first.**

---

## 1. The problem restated in one line (0:00–1:30)

"You have 539 compounds whose scores all sit inside the error bar of the
method that scored them. Sorting them by that score is theatre. This episode
is about what to do instead."

---

## 2. Running it (1:30–4:00)

```powershell
python analysis\aba_triage.py `
  --results   ..\docking-files\results-12-12-2025-run3trial4 `
  --pricing   pricingfinder\MASTER_PRICING_SORTED_UNCULLED.csv `
              "..\docking-files\results-12-12-2025 pricing\MASTER_OMNI_PRICING.csv" `
  --smiles-dir ..\docking-files\results-12-12-2025-run3trial4-smiles `
  --antitarget ..\docking-files\_scores_archive\run3trial1\scores\scores_KCNH2_7CNOB_DOCK.csv `
  --out reports\trial4
```

Read the six progress lines aloud as they appear — they are a data-integrity
report in themselves:

```
13 receptors, 540 unique ligands
reference 'ligand_ABA': 13 receptor scores
pricing records: 1966
structures from .smi dump: 550  (ZINC ids: 669)
anti-target records: 33508 ligands, reference scores {'KCNH2_7CNOB_DOCK': -5.8}
```

"If any of those counts is far below what you expect, stop. A join has
failed. That is the most common failure in this whole pipeline and it never
raises an exception."

---

## 3. Axis 1 and 2 — potency and breadth (4:00–7:00)

Open `candidates_full.csv` in VS Code and walk the columns:

- `score_<receptor>` — raw score per structure
- `delta_<receptor>` — minus ABA in that structure
- `delta_mean_primary` — averaged over one structure per paralogue
- `n_beat_aba_primary` — how many of the five it beats, 0 to 5
- `breadth_primary` — that as a fraction

Open `figures/potency_vs_breadth.png`. "Each point is a compound. Left is
better potency, up is better breadth. The useful region is the top-left
corner, and notice how few points are there."

Say the honest number out loud: the best `delta_mean_primary` in this set is
about **−0.28 kcal/mol**. "That is a *marginal* improvement over ABA and it
is smaller than our 0.4 kcal/mol noise floor. We are not claiming these are
stronger binders than ABA. We are claiming they are *plausibly comparable*
binders that are cheaper, more stable and mechanistically credible. That is a
different and much more defensible claim."

---

## 4. Axis 3 — the mechanism filter (7:00–12:00)

**The core of the episode.**

Back to the gate/latch picture. Then the three validated agonists side by
side (`figures/fig_reference_agonists.png`): ABA with a carboxylate,
quinabactin and opabactin with a sulfonamide in the same place.

"Every molecule known to activate this receptor carries an anion or an anion
mimic that reaches the invariant pocket lysine — Lys59 in PYR1. That is not a
correlation someone noticed; it is the mechanism. So we can ask of every hit:
does it even have the hardware?"

Show the SMARTS table in the source:

```python
ANCHOR_SMARTS = {
    "carboxylic_acid":  "[CX3](=O)[OX2H1,OX1-]",
    "tetrazole":        "c1nnn[nH]1",
    "sulfonamide_NH":   "[SX4](=O)(=O)[NX3;H1,H2]",
    "acyl_sulfonamide": "[CX3](=O)[NX3][SX4](=O)(=O)",
    ...
}
```

Then the answer, `figures/fig_anchor_breakdown.png`:

```
carboxylate / tetrazole      153   (28%)
sulfonamide-type mimic        12   (2%)
weak mimic                    38   (7%)
no Lys59 anchor              333   (62%)
```

"Sixty-two per cent of our high-scoring hits cannot activate this receptor by
any known mechanism. They are not failures of the docking — they really are
good shape fits. They are failures of the *question* the docking was asked."

Then say the uncomfortable part, because it is the most useful thing in the
series: "The molecules this project reported as its top hits in December 2025
— the spiro-indolinediones — are in that 62%. They score well. They have no
acid. We would have bought them. This filter is the single highest-value
thing in the whole analysis, and it costs nothing to run."

Note that failing compounds are **flagged, not deleted** — they stay in
`candidates_full.csv` with `pharm_anchor_class = none`, because a
pocket-filling non-activator is exactly what you would screen for if you ever
wanted an antagonist.

---

## 5. Axis 4 and 5 — selectivity and developability (12:00–15:30)

**Selectivity.** "We already docked everything against an off-target control
whose pocket is large, hydrophobic and promiscuous — so a compound that
binds it hard is usually just greasy."

> **Correction to record on camera.** This anti-target was described as hERG
> throughout the project. Reading the sequence out of the receptor file shows it
> is **α-tubulin** (chain B of PDB 7CNO, the T2R-TTL complex). The margin is
> a real off-target number; it is not a cardiac-safety result. `python
> analysis/verify_receptors.py` is the check that found it. Demonstrate it here:
> it takes two seconds and it is the most transferable thing in this episode.

```
selectivity_margin = score(anti-target) - score(receptor, mean)
```

Show the result: median +1.40 kcal/mol, range +0.74 to +2.59, **zero**
compounds gated out. "That is a genuinely good outcome and worth reporting as
one. Our chemotype is polar and small, which is exactly the opposite of what a
greasy off-target pocket likes."

**Developability.** QED, PAINS, the reactive-group filter, and gram-scale
price. Show the reactive-group table and a compound that was removed by it.
"The PAINS catalogue was built for biochemical screening artefacts. It does
not flag a nitroarene, and a nitroarene is a mutagenicity liability that will
end an agrochemical programme. So we add our own list."

---

## 6. Gates and the composite (15:30–18:30)

Show the gate table from `triage_summary.md`, then the formula:

```
promise = 100 × (0.28·potency + 0.22·breadth + 0.27·pharmacophore
                 + 0.13·developability + 0.10·selectivity)
```

"Be honest about these weights: they are a judgement, not a derivation. That
is why the script prints them in every report and why every axis is also
written to the CSV separately. A reviewer who disagrees can re-weight in one
line of pandas. A composite score you cannot decompose is not a result, it is
an opinion with a decimal point."

Open `candidates_ranked.csv` and look at the top ten together. For each, read
off: anchor type, delta, breadth, selectivity, price.

---

## 7. Sanity checks before you believe any of it (18:30–20:00)

- Does the reference land where it should? ABA's own duplicate models should
  sit at the noise floor.
- Do chemically similar compounds get similar scores? Two close analogues
  ranking 300 places apart means something is wrong.
- Is `structure unresolved` near zero? If it is 20%, your SMILES repair is
  broken — that exact bug hid a fifth of this hit list for a year.
- Spot-check three poses in ChimeraX.

"You can now produce a ranked candidate list you are able to defend line by
line. Next: making the receptor move."
