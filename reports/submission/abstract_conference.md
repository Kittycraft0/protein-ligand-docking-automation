# Conference abstract

Target: ASPB Plant Biology, ACS AGRO, or an equivalent research-society meeting.
Assumed limit 250 words — **verify against the current submission form.**

---

## Title (preferred)

**Docking score cannot rank ABA-receptor agonists: a mechanism-filtered virtual
screen of 539 compounds across five PYR/PYL paralogues**

### Alternative titles

- *A conserved-contact filter outperforms docking score in a virtual screen for
  abscisic-acid receptor agonists*
- *Most virtual-screening hits against PYR1/PYL cannot activate the receptor:
  a mechanism-filtered triage of 179,000 docking calculations*
- *Cheap, photostable ABA mimics for drought tolerance: consensus docking,
  off-target counter-screening and molecular dynamics across five PYR/PYL
  paralogues*

---

## Abstract (248 words)

**Background.** Abscisic acid (ABA) confers drought tolerance but is too
photolabile and too costly for field use. Synthetic agonists of the PYR1/PYL/RCAR
receptors reproduce the signal; the two validated examples, quinabactin and
opabactin, both retain the anionic head group that anchors ABA's carboxylate to an
invariant pocket lysine (Lys59) and triggers gate–latch closure.

**Methods.** We docked commercially available ZINC subsets against thirteen
PYR/PYL crystal structures spanning five paralogues (AutoDock Vina, exhaustiveness
40; ~179,000 calculations), then re-docked a 539-compound shortlist against the
full panel with ABA as an internal reference in every box. Hits were triaged on
five axes — potency, breadth across paralogues, pharmacophore compatibility, hERG
counter-screen and gram-scale cost — and survivors were advanced to GPU molecular
dynamics (OpenMM, ff14SB/OpenFF Sage, 4 fs with hydrogen-mass repartitioning) with
MM-GBSA rescoring.

**Results.** Docking score did not rank this set: the entire shortlist spanned 1.4
kcal/mol, below the scoring function's ~2 kcal/mol error, and score correlated with
molecular weight (r = −0.15). Critically, 333 of 539 compounds (62%) carried no
acidic or anion-mimetic group and therefore no route to receptor activation,
including compounds that ranked highest on score alone. Applying the mechanism
filter with safety, selectivity and cost gates left 114 candidates that converged
on ABA's own property space (mean MW 280, cLogP 2.05, QED 0.87), all hERG-selective
by ≥0.74 kcal/mol. Molecular dynamics then tested the filter itself: of eight
candidates predicted from structure to carry an anchor, five formed a
carboxylate-lysine salt bridge in simulation; of ten predicted not to, none did
(Fisher exact, p = 0.0065), despite three of the latter maintaining polar
contact with the lysine for 62-90% of their trajectories.

**Conclusion.** Where a receptor has a known conserved activating contact, that
contact should filter the hit list before score does, and dynamics should confirm
the contact is made. All predictions are computational and await assay.

---

## Short abstract (50 words, for a programme listing)

A virtual screen of 539 compounds against thirteen PYR/PYL structures found that
docking score ranks noise — the whole hit list spans less than the method's error —
while 62% of hits cannot activate the receptor at all. Filtering on the conserved
Lys59 contact instead yields 114 hERG-selective candidates, and molecular dynamics
confirms the filter predicts which compounds actually form the contact.

---

## Keywords

abscisic acid; PYR1/PYL/RCAR; drought tolerance; virtual screening; AutoDock Vina;
molecular dynamics; MM-GBSA; pharmacophore; agrochemical discovery

---

## Notes for the submitting author

- **Lead with the negative result.** The potency numbers are marginal and a
  reviewer will spot that immediately. The methodological finding is the
  contribution and it is robust.
- **Do not claim improved potency.** No compound here beats ABA by more than the
  noise. The claim the data supports is *equipotent, mechanism-compatible, cheaper
  and structurally free of ABA's UV-labile diene.*
- **Keep the last sentence.** "All predictions are computational and await assay"
  costs eight words and buys credibility.
- If the form has a separate "significance" box, use: *Most published virtual
  screens against PYR/PYL rank on docking score. This work shows that in this
  receptor the score spread is inside the method's error, so score ranking is
  not informative, and supplies the filter that is.*
