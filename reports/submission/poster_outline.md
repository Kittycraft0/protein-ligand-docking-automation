# Poster outline — 48 × 36 inches, landscape, four columns

Figures referenced here are the ones already generated in
[`../trial4/figures/`](../trial4/figures/). Everything on the poster exists; no
new artwork is needed.

**Design rules for this poster.** One idea per panel. No paragraph longer than
four lines. Every number that matters appears at 72 pt or larger somewhere. The
reader who stops for fifteen seconds should leave with the headline; the reader
who stops for three minutes should leave with the method.

---

## Title bar (full width, ~5 in)

> ### Docking score cannot rank ABA-receptor agonists
> #### A mechanism-filtered virtual screen of 485 compounds across five PYR/PYL paralogues
>
> Riley Mohr · University of Wisconsin–Platteville
> `github.com/Kittycraft0/protein-ligand-docking-automation` + QR code

Put the QR code at the right-hand end of the title bar, 3 in square. It should
point at the repository, not at a personal page.

---

## Column 1

### Panel 1.1 — Why this matters (≈60 words + one image)

Drought is the largest abiotic cause of crop loss. Plants already have the
answer: abscisic acid closes their stomata. But ABA photoisomerises under UV
within hours and costs too much to spray. **We need a cheap, stable molecule the
receptor will accept instead.**

*Image:* a simple schematic — stressed plant → ABA → closed stomata. Draw it or
use a free stock silhouette; do not spend an afternoon on it.

### Panel 1.2 — The receptor is a switch, not a pocket (≈70 words)

Figure: `fig_reference_agonists.png`

ABA binds PYR1/PYL, its **carboxylate salt-bridges to the invariant Lys59**, and
the **gate** (SGLPA) and **latch** (HRL) loops fold shut. Only the closed surface
recruits the PP2C phosphatase that produces the drought response.

Both validated synthetic agonists — quinabactin and opabactin — keep an anionic
head group. **Binding is not activation.**

### Panel 1.3 — What we did (≈40 words, as a list)

- 13 PYR/PYL crystal structures, 5 paralogues
- ~179,000 AutoDock Vina calculations
- 485-compound shortlist re-docked against the full panel
- off-target counter-screen on all 485 (α-tubulin; the receptor labelled hERG was not hERG)
- 210 complexes built for GPU molecular dynamics

---

## Column 2 — **the finding**

### Panel 2.1 — Score ranks noise (hero panel)

Figure: `potency_vs_breadth.png`, enlarged

> # 1.4
> ### kcal/mol — the *entire* spread of the hit list
> # ~2.0
> ### kcal/mol — AutoDock Vina's own reported error

Three sentences underneath:

1. ABA docked into the three sites of one protein scores −7.9, −8.3, −7.9 — a
   0.4 kcal/mol internal disagreement, larger than the gap between the best and
   the fiftieth compound.
2. Score correlates with molecular weight (r = −0.15): part of the ranking is
   just size.
3. The best mean advantage over ABA anywhere in the set is −0.28 kcal/mol.

### Panel 2.2 — Most hits cannot work (hero panel)

Figure: `fig_anchor_breakdown.png`

> # 62%
> ### of hits carry no acidic or anion-mimetic group — and therefore no known
> ### route to activating the receptor, whatever their score

One line, in colour: *This includes the compounds that ranked highest on score
alone.*

---

## Column 3

### Panel 3.1 — The five-axis triage (table, no prose)

| Axis | Measures | Weight |
|---|---|---|
| Potency | advantage over ABA in the *same* box | 0.28 |
| Breadth | paralogues beaten, one structure each | 0.22 |
| **Pharmacophore** | **can it reach Lys59 at all** | **0.27** |
| Developability | QED, alerts, gram-scale $/g | 0.13 |
| Selectivity | receptor minus off-target (α-tubulin) | 0.10 |

Caption: *Pharmacophore is weighted as heavily as potency, because where the
score spread is inside the method's error, mechanism is at least as informative
as score.*

### Panel 3.2 — The funnel

Figure: `fig_funnel.png`

> # 485 → 100
> ### compounds clear every gate

The survivors converged on ABA's own property space without being told to:
**mean MW 280, cLogP 2.05, QED 0.87** (ABA: MW 264, cLogP 1.9).

### Panel 3.3 — Property space

Figure: `fig_property_space.png`, small

---

## Column 4

### Panel 4.1 — The candidates

Figure: `fig_candidate_grid.png`

Three scaffold families: benzylamine–pyrrolidine carboxylic acids,
glycine–piperidine carbamates, histidine-like bicyclics. All carboxylates or
sulfonamides; all prefer the receptor to the α-tubulin anti-target by ≥0.74 kcal/mol.

### Panel 4.2 — Eight you can buy today

| ZINC | Promise | Price |
|---|---:|---|
| **ZINC000005728840** | 69.7 | **$438/g** |
| ZINC000005818310 | 67.5 | $438/g |
| ZINC000046085536 | 65.6 | $739/g |
| ZINC000237653229 | 68.7 | $1,150/g |

> ### ≈$5,086 buys 1 g of all eight — enough for every assay below.

The table above lists the top four by promise score. The other four, including
the only purchasable **sulfonamide** anion-mimic (ZINC000074861081, $821/g —
the closest structural neighbour of quinabactin in the set), are in
`../trial4/purchase_list.md`.

### Panel 4.3 — Molecular dynamics separates what docking could not

**74 trajectories, 2 ns each: 46 against PYR1 3K3K and 28 across PYL1/2/3/5, (+)-ABA among them. Reproduce `fig_md_lys_occupancy.png`
here — it is the single most important figure on the poster.**

*Does the filter predict the physics?*

| predicted from SMILES | salt bridge held | not held |
|---|---:|---:|
| carries an anchor | **21** | 12 |
| carries none | **0** | 13 |

*One-sided Fisher exact, p = 5.1 × 10⁻⁵.*

| pre-simulation predictor | vs salt-bridge occupancy | ρ | p |
|---|---|---:|---:|
| **composite triage score** | | **+0.46** | **0.0075** |
| docking Δ vs ABA | | +0.12 | 0.50 |

**The score we built predicts what the molecules do. The score we replaced does
not.** Docking had placed these compounds within 1.4 kcal/mol of one another;
in simulation they span 1.5–5.4 Å of pose drift and 30 kcal/mol of MM-GBSA.

Best purchasable survivor: **ZINC000237653229**, $1,150/g, salt bridge held for
99% of frames, pose kept at 2.40 Å, −45.5 ± 0.5 kcal/mol.

### Panel 4.4 — Honest limitations (keep this panel; judges reward it)

- Nothing has been tested in a plant.
- Rigid receptor; the gate is explicitly a moving part.
- Gasteiger rather than AM1-BCC charges (no AmberTools on Windows).
- Single-trajectory MM-GBSA, no entropy term — it ranks, it does not predict.
- 2 ns is long enough to see the salt bridge form, not to see the gate close.
- Neutral sulfonamides score zero occupancy by construction, so the p-value
  above is an upper bound — the filter is at least this good, possibly better.
- Only one anti-target, and it is **α-tubulin, not hERG** — the receptor file was
  mislabelled, so no cardiac-safety screen has been run.
- Catalogue pricing, not verified with vendors.

### Panel 4.5 — Next

1. UV-stability HPLC — one day, no biology, tests the central structural claim
2. *Arabidopsis* germination-inhibition dose–response vs. ABA
3. Stomatal aperture on epidermal peels
4. HAB1/PP2C inhibition with recombinant PYR1 — the direct mechanism readout

---

## Printing notes

- Body text 28 pt minimum, panel headings 48 pt, hero numbers 120 pt+.
- Dark text on white. The figures were generated on white; do not invert them.
- Export the figures at their native resolution — they are 300 dpi already.
- Take ten printed copies of the one-page handout (the 50-word abstract plus the
  purchasable-compound table plus the QR code) — more people take a handout than
  remember a URL.
