# Conference abstract

Target: ASPB Plant Biology, ACS AGRO, or an equivalent research-society meeting.
Word count below is exact (counted programmatically, markdown emphasis stripped).
ASPB's form has used a 250-word limit — **verify against the current form before
submitting**; `abstract_undergraduate.md` holds a plain-language variant.

---

## Title (preferred)

**Docking score cannot rank ABA-receptor agonists: a mechanism-filtered virtual
screen of 485 compounds across five PYR/PYL paralogues**

### Alternative titles

- *A conserved-contact filter outperforms docking score in a virtual screen for
  abscisic-acid receptor agonists*
- *Most virtual-screening hits against PYR1/PYL cannot activate the receptor:
  a mechanism-filtered triage of 179,000 docking calculations*
- *Cheap, photostable ABA mimics for drought tolerance: consensus docking,
  off-target counter-screening and molecular dynamics across five PYR/PYL
  paralogues*

---

## Abstract (250 words)

**Background.** Abscisic acid (ABA) confers drought tolerance but is too
photolabile and costly for the field. Synthetic PYR1/PYL/RCAR agonists reproduce
the signal; both validated examples retain the anionic head group anchoring
ABA's carboxylate to an invariant pocket lysine, triggering gate-latch closure.

**Methods.** We docked commercial ZINC subsets against thirteen PYR/PYL
structures spanning five paralogues (Vina, ~179,000 calculations), re-docked a
485-compound shortlist against the full panel with ABA as an internal reference,
triaged on potency, breadth, pharmacophore, an off-target margin and cost, and simulated
survivors in OpenMM with MM-GBSA rescoring.

**Results.** Docking score did not rank this set: it spanned 1.4 kcal/mol, below
the function's ~2 kcal/mol error. 313 of 485 compounds (65%) carried no acidic
or anion-mimetic group, hence no route to activation - including the top
scorers. The mechanism, safety and cost gates left 100 candidates converging on
ABA's property space. Forty-seven trajectories tested the filter: 21 of 33
compounds predicted to carry an anchor formed the lysine salt bridge; of 13
predicted not to, none did (one-sided Fisher exact, p = 5.1 x 10^-5). The
composite triage score ranked salt-bridge occupancy (rho = +0.46, p = 0.0075)
and MM-GBSA (rho = -0.43, p = 0.013); the docking score it replaced reached
neither (rho = +0.12, p = 0.50). Abscisic acid itself drifted 3.5 A from its
docked pose, failing the project's own pose test.

**Conclusion.** Where a receptor has a conserved activating contact, that
contact should filter the hit list before score does. All predictions are
computational and await assay.

---

## Short abstract (50 words, for a programme listing)

A virtual screen of 485 compounds against thirteen PYR/PYL structures found
docking score ranks noise: the hit list spans less than the method's error, and
62% of hits cannot activate the receptor. Filtering on the conserved lysine
contact yields 100 candidates; 47 simulations confirm the filter predicts which
engage it.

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
