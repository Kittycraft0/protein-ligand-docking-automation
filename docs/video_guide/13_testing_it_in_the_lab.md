# Episode 13 — Taking it to the bench: pre-registration and the assay cascade

**Length:** 18 minutes
**Deliverable the viewer produces:** a pre-registration document for their own
candidate set, and an ordering decision they can defend.
**Prerequisites:** episodes 9, 11 and 12.

This is the episode nobody records, which is why most computational projects end
at "awaits experimental validation" and stay there. Everything up to here has
produced predictions. This episode is about the moment those predictions become
falsifiable, and about the specific ways people avoid letting that happen.

Open `reports/validation_protocol.md` on screen and work through it.

---

## 1. The uncomfortable opening (0:00–3:00)

Start by saying the thing that is true and that nobody in the project had written
down for six months:

> "An ABA receptor agonist does not make plants grow better. Under good
> conditions it does the opposite. It closes stomata, which shuts off CO₂ along
> with water loss, and the plant gets smaller. What it does is help a plant
> survive a drought it would otherwise not survive, and it charges a yield
> penalty for the insurance."

Put the conditional-benefit table from §0 of the protocol on screen.

Then say why this is an episode about method and not about plants:

> "If you cannot say in one sentence what would make your compound *useless*,
> you are not doing an experiment, you are doing a demonstration. The whole of
> this episode is about writing that sentence down before you know the answer."

**The specific trap in this project.** Germination inhibition is the standard
PYR/PYL agonist bioassay and the obvious first plant experiment. It is also the
assay that most invites the wrong headline, because a compound that scores well
in it is a compound that *stops seeds germinating*. Show how the protocol labels
it: an **engagement assay**, evidence the compound reaches and activates the
receptor, not evidence of agronomic benefit.

---

## 2. Pre-registration, concretely (3:00–7:00)

Scroll to §1.1 of the protocol. Five numbered predictions, written before any
compound was ordered. Read P1 and P2 aloud, then point at the line that does the
real work:

> **What falsifies the project's central methodological claim:** if compound 4
> (occupancy 0.14) is as potent as compound 1 (occupancy 0.99), the salt-bridge
> filter is not doing the work claimed for it.

Say plainly what that sentence costs:

> "I have just committed, in public, in a git repository with timestamps, to a
> result that would make the last six months' central claim wrong. That is the
> price of the claim being worth anything."

**The part viewers will want to skip.** Naming the compounds in advance. Show
the table in §1 — all eight, with prices and predictions — and explain that the
point is not transparency as a virtue, it is that a named list cannot be quietly
shortened later. A compound that behaves badly and vanishes from the write-up is
the most common form of scientific dishonesty, and it almost never feels like
dishonesty at the time; it feels like tidying.

**Exercise for the viewer:** pause the video, open their own
`candidates_ranked.csv`, and write three predictions with a falsification
condition. Fifteen minutes, no tools.

---

## 3. Ordering the cascade (7:00–11:00)

Walk down §2 of the protocol and make the ordering principle explicit: **cheapest
and most diagnostic first**, so that each stage can kill a compound before money
is spent on the next.

| stage | what it tests | why it is where it is |
|---|---|---|
| 0 — NMR, LC-MS, HPLC purity | is it the molecule the catalogue says? | free, and everything downstream is meaningless without it |
| 1 — UV photostability | the structural claim the project rests on | one day, no biology, no living thing |
| 2 — PP2C inhibition | the mechanism that was simulated | the only assay that maps one-to-one onto the computation |
| 3 — germination | receptor engagement in a plant | cheap, classical, and the one reviewers expect |
| 4 — stomata, thermography | the physiological effect | needs a working compound first |
| 5 — drought survival | the claim that matters | expensive, slow, and only worth it after 2–4 |

Linger on **Stage 0**. "Catalogue compounds are not always what the catalogue
says" is not cynicism, it is the single cheapest way to avoid losing three
months. A wrong structure explains a null result and an impurity explains a
positive one, and you will not be able to tell which afterwards.

Linger on **Stage 2's negative control**: HAB1 without PYR1. If the compound
inhibits the phosphatase directly, it will look like a beautiful agonist in every
downstream assay and be nothing of the kind. Say that this is a known, common
artefact and that leaving the control out is how people publish it anyway.

---

## 4. The controls that decide whether you have a result (11:00–14:00)

Three controls, and why each one exists:

1. **(+)-ABA, the enantiomer, not racemic.** The positive control. Without it you
   have numbers on a scale with no zero.
2. **DMSO at matched concentration in every well, including the control.** Vehicle
   effects on germination are real at 1%, and a dose-response in which the
   highest dose also has the most DMSO is a dose-response in DMSO.
3. **The *pyr1 pyl1 pyl2 pyl4* quadruple mutant.** The one most people skip. A
   compound that still inhibits germination in a receptor-null background is
   acting somewhere else entirely, and every downstream number from it means
   something other than what it appears to mean.

> "Control 3 costs one extra set of plates. It is the difference between a result
> and an artefact, and you will never be able to add it retroactively."

**On blinding.** Stomatal aperture is measured by a human looking down a
microscope at a thing they have an opinion about. Code the images before
measuring them. This is not a slur on anyone's integrity; it is an
acknowledgement that measurement is a motor task with a prior.

---

## 5. Money, and the 100 mg lesson (14:00–16:00)

Put §3 on screen: ≈ $7,100 and five months for the whole cascade on eight
compounds.

Then show the cheaper path, and explain the mistake it corrects:

> "The whole triage priced compounds at gram scale. That was the right call for
> *comparing* vendors, because it is the only tier quoted consistently. It is the
> wrong call for *buying*, because no assay in this protocol needs anything close
> to a gram. Ask for 100 mg. The comparison variable and the purchase variable
> are not the same variable, and we conflated them for months."

Highest-information thousand dollars: one compound (the best dynamical evidence),
Stage 0, Stage 1, Stage 3 with the receptor-null control. That tests three of the
five pre-registered predictions.

---

## 6. What you are allowed to publish when it fails (16:00–18:00)

Go to §4 of the protocol.

> "Eight compounds that are all inactive would still tell us the filter is
> insufficient on its own. That is a real finding and it is publishable. The
> methodological claim stands or falls on the **rank order** of these compounds,
> not on whether any of them is potent."

End the series on the three outcomes that are not acceptable to report, read
straight off the protocol: dropping a badly behaved compound without saying so;
calling germination inhibition a drought-tolerance benefit; and reporting a
drought-survival result without the well-watered growth cost measured in the same
experiment.

**Closing line for the series:**

> "The pipeline you have learned over thirteen episodes produces predictions at a
> rate of about thirty thousand a week. Predictions are cheap. The only expensive
> thing in this field is finding out you were wrong, and the only way to buy it
> is to say in advance what wrong would look like."

---

## Recap checklist

- [ ] predictions written down before any compound is ordered
- [ ] a stated falsification condition for the project's central claim
- [ ] the candidate list named in advance so it cannot be shortened later
- [ ] identity and purity confirmed before any biology
- [ ] a mechanism assay that maps onto what was actually simulated
- [ ] a vehicle control, a positive control and a receptor-null control
- [ ] 100 mg ordered, not 1 g
- [ ] a plan for what gets written if everything is inactive
