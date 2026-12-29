# Preprint / journal submission materials

---

## Submission metadata

**Title.** Docking score cannot rank abscisic-acid receptor agonists: a
mechanism-filtered virtual screen across five PYR/PYL paralogues

**Running title.** Mechanism-filtered virtual screening of PYR/PYL agonists

**Author.** Riley Mohr, University of Wisconsin–Platteville
*(add co-authors and faculty advisor before submitting)*

**Preprint server.** bioRxiv — *Plant Biology* category, cross-listed to
*Bioinformatics*. ChemRxiv — *Theoretical and Computational Chemistry* — is the
alternative if the methodological framing is made the primary one.

**Licence.** CC BY 4.0, matching the repository's MIT licence for code.

**Data and code availability statement.**
> All code, protocols, score tables, triage outputs, figures and the molecular
> dynamics pipeline are available at
> https://github.com/Kittycraft0/protein-ligand-docking-automation under the MIT
> licence. Raw AutoDock Vina logs (~165,000 files) are omitted for size; the
> protocols in `PROTOCOLS/` regenerate them from the deposited receptor and
> ligand inputs.

**Competing interests.** None declared.

**Funding.** *(state institutional support, or "no external funding").*

**Ethics.** Not applicable — no human, animal or field work.

---

## Cover letter

> Dear Editors,
>
> Please consider the enclosed manuscript, "Docking score cannot rank
> abscisic-acid receptor agonists: a mechanism-filtered virtual screen across
> five PYR/PYL paralogues," for publication.
>
> Synthetic agonists of the PYR1/PYL/RCAR abscisic-acid receptors are an active
> route to engineered drought tolerance, and virtual screening is the standard
> first step. We report a campaign of roughly 179,000 AutoDock Vina calculations
> against thirteen crystal structures spanning five paralogues, followed by
> off-target counter-screening and GPU molecular dynamics with MM-GBSA
> rescoring.
>
> Our principal finding is methodological and, we think, of broader use than the
> compound list it produced. In this receptor the entire 485-compound hit list
> spans 1.4 kcal/mol of docking score — less than the scoring function's own
> reported error — and score correlates with molecular weight. Ranking on score
> is therefore ranking noise. More consequentially, 62% of the hits carry no
> acidic or anion-mimetic group, and so have no route to the conserved Lys59
> salt bridge and gate closure that every experimentally validated PYR/PYL
> agonist uses. These compounds can bind; they cannot plausibly activate. They
> included the compounds that ranked highest on score alone.
>
> We therefore replaced score ranking with a five-axis consensus triage in which
> pharmacophore compatibility is weighted as heavily as potency. The 114
> survivors converge, without being constrained to, on abscisic acid's own
>
> property space, and uniformly prefer the plant receptor to the off-target
> control. Forty-seven
> molecular-dynamics trajectories then test the triage rather than merely
> illustrating it. Computing lysine-contact occupancy over formally anionic
> ligand atoms — not over any oxygen or nitrogen, which inflates it to 99% for
> compounds with no ionisable group at all — 21 of 33 compounds predicted to
> carry an anchor form the salt bridge and 0 of 13 predicted not to (one-sided
> Fisher exact, p = 5.1 × 10⁻⁵). The composite triage score ranks salt-bridge
> occupancy (Spearman ρ = +0.46, p = 0.0075) and MM-GBSA (ρ = −0.43, p = 0.013);
> the docking score it replaced reaches neither (ρ = +0.12, p = 0.50). That is the
> paper's central claim: the selection procedure tracks something physical and
> the conventional one does not.
>
> We state plainly that no compound is predicted to be more potent than abscisic
> acid; the hit-list spread does not support such a claim. What the work offers
> is a prioritised, costed, mechanism-justified shortlist — eight members of
> which are purchasable at gram scale for about $5,000 in total — together with a filtering
> principle that should apply to any receptor with a known conserved activating
> contact.
>
> The manuscript is entirely computational and says so throughout. All code,
> data and protocols are public under the MIT licence, and the molecular-dynamics
> pipeline runs on a single consumer GPU, which we hope makes the work
> straightforward to reproduce and extend.
>
> This manuscript is not under consideration elsewhere. We have no competing
> interests to declare.
>
> Thank you for your consideration.
>
> Sincerely,
> Riley Mohr

---

## Suggested reviewers

Choose from authors of the foundational PYR/PYL agonist literature. Do not
suggest anyone you have corresponded with.

- An author of the quinabactin work (Okamoto *et al.*, PNAS 2013)
- An author of the opabactin work (Vaidya *et al.*, Science 2019)
- A structural biologist from the gate–latch–lock papers (Melcher *et al.*,
  Nature 2009; Yin *et al.*, NSMB 2009)
- A computational chemist working on scoring-function validation or
  pose-prediction benchmarks

---

## Reviewer objections to pre-empt in the manuscript

The report already addresses all of these; make sure each stays visible in any
shortened version.

| Likely objection | Where it is answered |
|---|---|
| "The potency gains are within the noise." | §3.1 — we say so first, and do not rank on potency alone. |
| "Gasteiger charges are inadequate for MM-GBSA." | Limitation 4 — stated, with the AmberTools/Windows reason and the direction of the bias. |
| "Single-trajectory MM-GBSA without entropy is not an affinity." | Limitation 5 — stated, and we use it only as a ranking heuristic. |
| "Rigid-receptor docking against a protein whose gate moves." | Limitation 3 — stated; ensemble docking proposed as the fix. |
| "Implicit solvent over-stabilises the very salt bridge you select for." | Limitation 7 — stated; tier B explicit solvent exists for this. |
| "Two of your receptors had unmodelled residues." | §2.1 and Limitation 8 — flagged provisional, neither in the primary panel, both re-docked from cleaned coordinates. |
| "Your pharmacophore filter is just a carboxylate filter." | §4.3 — we address the carboxylate's own liabilities and call out the 12 sulfonamide anion-mimics separately. |
| "Why should anyone believe a screen with no experimental validation?" | §5 and §6 — nothing is claimed as validated, and the cheapest decisive experiment is specified with a cost. |
