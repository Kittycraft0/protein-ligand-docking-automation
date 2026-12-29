# Experimental validation protocol

**Pre-registered predictions and a costed assay cascade for the eight purchasable
candidates**

Companion to `ABA_analogue_screening_report.md`. Everything in that report is a
prediction; this document is how the predictions get tested, written before any
of them is tested, so that the record of what was predicted cannot be revised
after the fact.

---

## 0. What an ABA agonist actually does — read this first

An abscisic-acid receptor agonist **does not make a plant grow better.** It does
the opposite under favourable conditions. ABA signalling closes stomata, which
shuts off CO₂ uptake along with water loss, arrests germination, and slows shoot
growth. A plant on an ABA agonist in well-watered soil is a plant that has been
told, chemically, that a drought is coming: it will be smaller.

The benefit is conditional and it is the only benefit claimed here:

| condition | expected effect of an agonist |
|---|---|
| well-watered | reduced stomatal conductance, slower growth, **yield penalty** |
| drought imposed after treatment | slower soil-water depletion, delayed wilting, **higher survival** |
| drought, treated at onset | leaf temperature up, water potential maintained longer |
| re-watering after drought | faster recovery from a plant that did not cavitate |

This matters for the experiments below, because it determines what counts as
success. **Germination inhibition is the assay, not the goal.** A compound that
inhibits germination strongly is a good agonist; a crop treated with it would
germinate poorly. The field use for an ABA mimic is a foliar spray applied before
or at the onset of water deficit on an established crop — the use case Vaidya
et al. (2019) demonstrated for opabactin in wheat and tomato — not a seed
treatment and not a growth promoter.

Any claim arising from this project should be phrased as *drought survival*,
never as *growth*. If a report, poster or abstract from this work says a compound
makes plants grow better, that sentence is wrong and should be cut.

---

## 1. The eight compounds, and what is predicted of each

All eight clear every gate of the computational triage and have a gram-scale
quote. Four have been simulated; four have not yet (queued).

| # | ZINC ID | $/g | vendor | promise | anchor | salt-bridge occupancy | MM-GBSA (kcal/mol) |
|---|---|---:|---|---:|---|---:|---:|
| 1 | ZINC000237653229 | 1,150 | Chemspace | 68.7 | carboxylate | **0.99** | **−45.5 ± 0.5** |
| 2 | ZINC000005728840 | 438 | EvoBlocks | 69.7 | carboxylate | 0.70 | −40.5 |
| 3 | ZINC000005818310 | 438 | EvoBlocks | 67.5 | carboxylate | 0.64 | −37.5 |
| 4 | ZINC000046085536 | 739 | Chemspace | 65.6 | tetrazole | 0.14 | −38.3 |
| 5 | ZINC000038539743 | 492 | Chemspace | 61.8 | carboxylate | not yet simulated | — |
| 6 | ZINC000096300036 | 438 | EvoBlocks | 55.9 | carboxylate | not yet simulated | — |
| 7 | ZINC000074861081 | 821 | Chemspace | 53.0 | sulfonamide | not yet simulated | — |
| 8 | ZINC000006740859 | 570 | EvoBlocks | 50.3 | carboxylate | not yet simulated | — |

Total for 1 g of each: **≈ $5,086**, before shipping, before a purity check.

### 1.1 The predictions, pre-registered

**P1 — Mechanism.** Compounds 1–3 and 5–8 inhibit the PYR1-dependent
dephosphorylation activity of HAB1 *in vitro* with IC₅₀ below 100 µM.
Compound 4 (tetrazole, occupancy 0.14) does not, or does so an order of
magnitude more weakly. This is the single most direct test of the report's
central claim and it does not involve a plant.

**P2 — Rank order.** Within the four simulated compounds, potency rank in the
germination assay follows **salt-bridge occupancy** (1 > 2 ≈ 3 > 4), not docking
score. Docking placed compounds 1–4 within 0.04 kcal/mol of one another
(Δ vs ABA = −0.18, −0.22, −0.18, −0.20); any potency separation at all therefore
falsifies docking score as a ranking variable in this set, whichever direction
it goes.

**P3 — Photostability.** All eight have UV half-lives longer than (+)-ABA's under
identical irradiation, because none contains ABA's conjugated 2-*cis*,4-*trans*
dienoic acid. This is the structural claim the whole project rests on and it is
the cheapest to test.

**P4 — Receptor dependence.** Any compound active in P5 loses that activity in the
*pyr1 pyl1 pyl2 pyl4* quadruple mutant. A compound that still inhibits
germination in the quadruple mutant is acting somewhere else and should be
dropped regardless of how good its numbers look.

**P5 — Potency ceiling.** No compound is more potent than (+)-ABA. The report
claims equipotency at best and the docking spread does not support more. If one
*is* more potent, that is a genuine surprise and should be reported as such, not
quietly folded into the narrative as if expected.

**What falsifies the project's central methodological claim:** if compound 4
(occupancy 0.14) is as potent as compound 1 (occupancy 0.99) in both P1 and P5,
the salt-bridge filter is not doing the work claimed for it.

---

## 2. The assay cascade

Ordered so that the cheapest and most diagnostic tests come first, and so that
each stage can kill a compound before money is spent on the next.

### Stage 0 — Identity and purity (do not skip)

Catalogue compounds are not always what the catalogue says. Before any biology:

- ¹H NMR (and ¹³C if available) against the predicted structure
- LC-MS for the molecular ion
- HPLC purity ≥ 95% at 254 nm

**Cost:** instrument time only, on an existing departmental NMR and LC-MS.
**Time:** one afternoon for eight compounds.
**Kill criterion:** structure does not match, or purity < 90%. Re-order or drop.

### Stage 1 — UV photostability by HPLC (tests P3)

The claim that these compounds beat ABA on stability is structural and has never
been measured. This is one day of work and it tests it directly.

- Dissolve each compound and (+)-ABA at 50 µM in 50 mM phosphate buffer pH 7.0
  with 10% acetonitrile, in quartz cuvettes or a quartz-bottom plate.
- Irradiate under a solar simulator, or a UV-B lamp with a cellulose-acetate
  filter, at a measured irradiance; record the irradiance, because half-lives are
  meaningless without it.
- Sample at 0, 15, 30, 60, 120, 240 min. Keep a foil-wrapped dark control for
  every compound — thermal degradation must be separated from photolysis.
- Quantify parent compound by reverse-phase HPLC-UV against a standard curve.
- Fit first-order decay; report t½ with 95% CI.

**Readout:** t½ (compound) / t½ (ABA).
**Expected:** ABA degrades with a half-life of hours under UV-B and isomerises to
the inactive 2-*trans* form; the analogues, lacking the diene, should be
substantially more persistent. A ratio below 1 for any compound falsifies P3 for
that compound.
**Cost:** ≈ $200 in solvents and vials, plus HPLC time.
**Time:** 1–2 days.

### Stage 2 — Receptor-dependent PP2C inhibition (tests P1) — **the key experiment**

This is the assay that corresponds one-to-one with what was simulated: does the
compound occupy the pocket and cause the gate to close over it, such that PYR1
can bind and inhibit HAB1?

- Express and purify His₆-PYR1 and His₆-HAB1 (catalytic domain) from *E. coli*;
  plasmids for both are available from Addgene and the preps are standard.
- Phosphatase assay: HAB1 + substrate (4-methylumbelliferyl phosphate,
  fluorescence at 360/460 nm, or *p*-nitrophenyl phosphate at 405 nm) in
  the presence and absence of PYR1 and of each test compound.
- Conditions: fixed HAB1 and PYR1, compound titrated 0.01–300 µM, 8-point,
  half-log spacing, triplicate wells, three independent protein preps.
- Controls in every plate: **(+)-ABA** (positive), **quinabactin** if obtainable
  (positive, non-carboxylate), **DMSO at matched concentration** (vehicle),
  **HAB1 without PYR1** (confirms the compound is not inhibiting the phosphatase
  directly — a very common artefact and the reason compound 4 might look active
  for the wrong reason), and **PYR1 without compound** (basal).
- Fit four-parameter logistic; report IC₅₀ with 95% CI.

**Kill criterion:** inhibits HAB1 in the absence of PYR1. That compound is a
phosphatase inhibitor, not a receptor agonist, and nothing downstream will mean
what it appears to mean.
**Cost:** ≈ $600–1,200 for plasmids, media, Ni-NTA resin and substrate, assuming
an existing plate reader and FPLC.
**Time:** 3–4 weeks including protein prep.

### Stage 3 — *Arabidopsis* germination inhibition (tests P2, P4, P5)

The canonical ABA-agonist bioassay, and the one every reviewer will ask for.

- Seeds: *A. thaliana* Col-0 and the *pyr1 pyl1 pyl2 pyl4* quadruple mutant
  (Park et al. 2009), both from ABRC. Order early; stock requests take weeks.
- Surface-sterilise, stratify 3 d at 4 °C in the dark, then plate on half-strength
  MS, 0.8% agar, 1% sucrose, with compound at 0, 0.1, 0.3, 1, 3, 10, 30, 100 µM
  from a DMSO stock held at ≤ 0.1% v/v final in every well including the control.
- ≥ 60 seeds per concentration per genotype, three biological replicates from
  independent seed batches.
- Score radicle emergence at 3 d and cotyledon greening at 7 d. Greening is the
  more sensitive endpoint for weak agonists.
- Fit dose–response; compare log EC₅₀ between compounds by extra sum-of-squares
  *F* test, not by comparing overlapping confidence intervals.

**Readout:** EC₅₀ for germination inhibition in Col-0, and the Col-0 / quadruple
ratio.
**Kill criterion (P4):** EC₅₀ in the quadruple mutant within 3-fold of Col-0.
**Cost:** ≈ $300 in plates, media and seed.
**Time:** 3 weeks per round. Run all eight compounds in one round.

### Stage 4 — Stomatal closure and leaf temperature

Germination inhibition shows receptor engagement. Stomatal closure shows the
physiological effect that matters agronomically.

- **Epidermal peels:** abaxial peels from 4-week-old Col-0, floated in opening
  buffer under light for 2 h to open stomata, then compound for 2 h. Measure
  aperture on ≥ 40 stomata per treatment, blind to treatment, with images coded
  before measurement. Aperture measurement is subjective; blinding is not
  optional.
- **Infrared thermography:** spray intact plants, image 1 h later. An agonist
  raises leaf temperature by closing stomata; this is the fastest whole-plant
  readout and the one used for opabactin.
- **Porometry** if a porometer is available, as a quantitative conductance
  measure.

**Cost:** ≈ $200 plus access to a thermal camera.
**Time:** 1–2 weeks.

### Stage 5 — Whole-plant drought survival (the claim that matters)

- Col-0 in soil, 3 weeks, well-watered, then a single foliar spray of compound at
  the Stage 4 effective concentration with 0.02% Silwet L-77, vs ABA, vs vehicle.
- Withhold water. Record soil moisture daily by gravimetry, leaf wilting score
  blind, and survival on re-watering at day 10–14.
- ≥ 12 plants per treatment, randomised positions on the bench, re-randomised
  every two days so that position is not confounded with treatment.
- **Include a well-watered arm for every treatment.** The growth penalty is part
  of the result, and omitting it is how an honest drought experiment turns into an
  overclaim.

**Readout:** survival fraction on re-watering; days to a wilting score of 3;
rosette dry mass in the well-watered arm, which is the cost side of the ledger.
**Cost:** ≈ $400.
**Time:** 6–8 weeks.

### Stage 6 — Crop species, only if Stage 5 is positive

Wheat or tomato, the species opabactin was shown in. Greenhouse-scale, needs a
real budget and a real plant scientist. Out of scope for a first pass; noted so
that the cascade has an endpoint.

---

## 3. Budget and schedule for a first pass

| stage | cost | elapsed time | cumulative |
|---|---:|---|---:|
| compounds (1 g × 8) | $5,086 | 2–6 weeks shipping | $5,086 |
| 0 — identity and purity | ~$0 | 1 day | $5,086 |
| 1 — UV photostability | ~$200 | 2 days | $5,286 |
| 2 — PP2C inhibition | ~$900 | 4 weeks | $6,186 |
| 3 — germination | ~$300 | 3 weeks | $6,486 |
| 4 — stomata, thermography | ~$200 | 2 weeks | $6,686 |
| 5 — drought survival | ~$400 | 8 weeks | $7,086 |

**≈ $7,100 and about five months** to take the whole purchasable set from a
prediction to a drought-survival result. Costs assume departmental access to NMR,
LC-MS, HPLC, a plate reader, a growth chamber and a thermal camera, and no
personnel cost. They are estimates and have not been quoted.

> **Correction — none of these eight is cheaper than ABA, and the budget is not
> $7,100.** This document previously costed a cascade without stating the one
> price that decides whether the project's premise holds. (+)-ABA itself is
> catalogued at **$230–$260/g** (Chemspace CSCS00121572522, 100 mg/$23;
> CSSB00016990808, 250 mg/$63.80; CSSB00016999292, 100 mg/$26). The eight
> candidates above run **$438–$1,150/g** — ABA undercuts every one of them by
> 1.7× to 5×. Of all 485 shortlisted molecules only two undercut ABA, and both
> fail the pharmacophore gate and dock *worse* than ABA. So the "cheaper than
> ABA" half of the project's goal is **not met by this set**, and no experiment
> below tests it. What these compounds can still be tested for is the other half:
> **stability**. Read the cascade as a stability-and-mechanism test, not as a
> route to a cheaper agonist.

### A first pass that fits ~$800

The working budget is about **$800**, not $7,100 and not the $1,000 below. That
buys one real experiment, and the right one is photostability — the only axis on
which a candidate could actually beat ABA, since ABA's own weakness is that its
acyclic conjugated diene photoisomerises.

| item | estimate |
|---|---:|
| 100 mg ZINC000237653229 (best dynamical evidence: occupancy 0.99, MM-GBSA −45.5) | ~$300 |
| 100 mg (+)-ABA as the comparator (catalogue 100 mg/$23–26) | ~$25 |
| Stage 0 — identity and purity, departmental NMR/LC-MS | ~$0 |
| Stage 1 — UV photostability vs ABA, side by side | ~$200 |
| Stage 3 — germination, Col-0 + quadruple mutant | ~$300 |
| **total** | **≈ $825** |

Two caveats, stated rather than buried. **Sub-gram pricing is not linear**: 100 mg
of a $1,150/g compound is typically quoted well below $1,150 but well above $115,
and the $300 above is an unquoted estimate — get a real quote before committing.
And **this tests one compound**, so it cannot establish the rank-order prediction
P2; it can only confirm or kill the single best candidate. If it survives Stage 1
against ABA, that is the result worth having, and it is the cheapest honest
version of this project.

### A cheaper first move

If somewhat more than $800 can be found — about $1,000 — the highest-information
version adds a second assay to the pass above:

1. Buy **ZINC000237653229** ($1,150/g — or ask for 100 mg, which is far cheaper
   and is more than enough for every assay here).
2. Run Stage 0, then Stage 1 against (+)-ABA.
3. Run Stage 3 germination on Col-0 and the quadruple mutant.

That tests P3, P4 and most of P5 on the compound with the best dynamical
evidence, for the price of two compounds. **Ask every vendor for 100 mg, not
1 g.** Gram-scale pricing was used throughout the computational triage because it
is the only tier quoted consistently across vendors, which makes it a fair
comparator — but nothing here needs a gram.

---

## 4. What gets reported, whatever happens

A null result in Stage 2 or 3 is publishable and should be published. The
report's methodological claim — that a conserved-contact filter outranks docking
score — stands or falls on the *rank order* of these compounds, not on whether
any of them is potent. Eight compounds that are all inactive would still tell us
the filter is insufficient on its own, which is worth knowing and worth writing.

The following are **not** acceptable outcomes to report:

- Dropping a compound from the write-up because it behaved badly, without saying
  so. The eight are named here, in advance, for exactly this reason.
- Reporting germination inhibition as evidence the compounds "improve drought
  tolerance". It is evidence of receptor engagement. §0.
- Reporting a drought-survival benefit without the well-watered growth cost
  measured in the same experiment.

---

## 5. References for the assays

1. Park S.-Y. *et al.* Abscisic acid inhibits type 2C protein phosphatases via
   the PYR/PYL family of START proteins. *Science* **324**, 1068–1071 (2009).
   — PP2C inhibition assay; *pyr1 pyl1 pyl2 pyl4* quadruple mutant.
2. Ma Y. *et al.* Regulators of PP2C phosphatase activity function as abscisic
   acid sensors. *Science* **324**, 1064–1068 (2009).
3. Okamoto M. *et al.* Activation of dimeric ABA receptors elicits guard cell
   closure, ABA-regulated gene expression, and drought tolerance. *PNAS* **110**,
   12132–12137 (2013). — quinabactin; germination and guard-cell assays.
4. Vaidya A. S. *et al.* Dynamic control of plant water use using designed ABA
   receptor agonists. *Science* **366**, eaaw8848 (2019). — opabactin; thermal
   imaging, wheat and tomato drought protection.
5. Cao M.-J. *et al.* An ABA-mimicking ligand that reduces water loss and
   promotes drought resistance in plants. *Cell Research* **23**, 1043–1054
   (2013).

---

*Written before any compound was purchased. If this document is edited after
results exist, the edit should be visible in the repository's git history, which
is the point of keeping it here.*
