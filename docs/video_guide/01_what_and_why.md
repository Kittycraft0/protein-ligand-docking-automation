# Episode 1 — What we are trying to do, and why docking alone will not do it

**Target length** 12 minutes · **Deliverable** none, concepts only
**Prerequisite** none

---

## Cold open (0:00–0:40)

> *On screen: a wilting Arabidopsis seedling next to a turgid one.*

"These two plants have the same genes and the same water. The one on the right
was soaked, before planting, in a solution of a single small molecule. That
molecule told it that a drought was coming, so it closed its stomata and
stopped losing water before the drought arrived.

The molecule is abscisic acid. It works, and it is useless in a field, because
it costs too much and falls apart in sunlight in a few hours. This series is
about finding something that does the same job and does not have those two
problems."

---

## 1. The biology, in one diagram (0:40–3:30)

> *On screen: a schematic — ABA → PYR1 → PP2C → SnRK2 → stomatal closure.*

Say it in this order, and do not skip the fourth point; everything downstream
depends on it.

1. Plants sense drought by making **abscisic acid (ABA)**, a 15-carbon
   sesquiterpenoid hormone.
2. ABA binds a **PYR1/PYL/RCAR receptor**. There are 14 of these paralogues in
   *Arabidopsis*; we work with PYR1, PYL1, PYL2, PYL3 and PYL5 because those
   have good crystal structures.
3. Binding closes two loops over the pocket — the **gate** (`SGLPA`) and the
   **latch** (`HRL`). The closed surface is what a **PP2C phosphatase** (HAB1,
   ABI1) binds to.
4. **This is the key point.** The receptor does not signal because something is
   stuck in the pocket. It signals because the *right* something is in the
   pocket in the *right* orientation, holding those two loops shut. A molecule
   that fills the pocket but does not close the gate is an antagonist or an
   inert binder — and docking software cannot tell the difference.
5. With the PP2C sequestered, SnRK2 kinases stay phosphorylated, ion channels
   open, guard cells lose turgor, stomata close, the plant stops transpiring.

> *Pause on the gate/latch frame. This image comes back in episodes 9 and 11.*

---

## 2. What is wrong with ABA itself (3:30–5:00)

Three numbers, on screen as a table:

| problem | number | consequence |
| --- | --- | --- |
| photolabile | half-life of hours in sunlight | one application does nothing by the next day |
| expensive | roughly $100–300 per gram at research scale | field use is not affordable |
| rapidly catabolised | CYP707A 8'-hydroxylation | the plant switches the signal off on its own |

"So the goal is not 'find something that binds ABA receptors'. The goal is
'find something that binds ABA receptors, activates them, survives a field,
and costs less than a dollar a gram'. Those last two constraints throw away
almost everything."

Name the two molecules that already solved part of this —
**quinabactin** (Okamoto 2013) and **opabactin** (Vaidya 2019) — and show
them. Point out that neither has a carboxylate; both have a **sulfonamide**
where ABA has its acid. That single observation is the backbone of our
pharmacophore filter.

---

## 3. What docking actually computes (5:00–8:00)

> *On screen: a cartoon of a rigid receptor and a flexible ligand.*

Be blunt here. Most of the mistakes people make in this project come from
believing the score.

- AutoDock Vina samples ligand conformations in a fixed box against a **rigid**
  receptor and scores each pose with an **empirical** function: steric terms,
  hydrophobic contact, hydrogen bonding, a torsion penalty.
- The number it returns is in kcal/mol and looks like a binding free energy.
  **It is not one.** The reported RMSE against measured affinities is about
  **2 kcal/mol**.
- Our filtered hit list spans about **1.4 kcal/mol** from best to worst.

> *On screen: a number line showing the 1.4 kcal/mol spread sitting entirely
> inside a 2 kcal/mol error bar.*

"Everything in our hit list is inside the error bar of the method that ranked
it. If you sort by score and take the top ten, you have taken a random sample
of plausible binders. That is the single most important slide in this series."

Add the second problem: score correlates with **molecular weight**, because
more atoms means more contacts. Sorting by score partly sorts by size.

---

## 4. So what do we do instead (8:00–11:00)

> *On screen: the five axes, built up one at a time.*

"If one noisy measurement cannot rank the list, use several measurements that
are noisy in *different* ways."

1. **Potency, measured as a difference.** Dock ABA in the same box with the
   same settings and report score *minus* ABA's score. Systematic errors in
   the box and the scoring function partly cancel.
2. **Breadth.** Require the compound to beat ABA in several paralogues. One
   structure can have a soft pocket; five rarely do all at once.
3. **Mechanism.** Require the chemistry that activation needs — an acid or an
   acid mimic for the Lys59 salt bridge. This is independent of the score
   entirely. In our last sweep only about one in five hits passes it.
4. **Selectivity.** We also docked everything against an off-target control
   with a greasy promiscuous pocket. A compound that hits the anti-target as
   hard as it hits the receptor is probably just lipophilic. **Note for this
   episode:** that receptor was believed to be hERG for most of the project's
   life and is in fact α-tubulin — the file was mislabelled. Say
   "off-target control", not "hERG", and see episode 12 for the lesson.
5. **Cost and safety.** Cheapest gram-scale vendor quote, PAINS, and a
   reactive-group filter. A nitroarene is not going on a crop regardless of
   how well it docks.

Then, and only then:

6. **Molecular dynamics.** Let the receptor move, put the ligand at 300 K, and
   see whether the pose survives and whether the salt bridge holds. This is
   the first point in the whole pipeline where the receptor is allowed to
   respond to the ligand.

---

## 5. What you will have built by episode 12 (11:00–12:00)

> *On screen: the funnel figure, `reports/trial4/figures/fig_funnel.png`.*

Walk the funnel: 33,508 compounds screened → 4,349 → 645 → 539 → the handful
that clear every gate → the ones that then survive dynamics.

Close on the honest statement, and say it in these words:

"At the end of this you will have a ranked, costed, mechanism-filtered
shortlist with simulation evidence behind it. You will not have a drug and you
will not have a product. You will have the thing a wet lab needs in order to
decide what to buy and what to plant. That is the deliverable, and it is a
real one."

---

## Assets needed

- `reports/trial4/figures/fig_funnel.png`
- `reports/trial4/figures/fig_reference_agonists.png` (ABA / quinabactin / opabactin)
- `reports/trial4/figures/fig_anchor_breakdown.png`
- A gate–latch schematic (draw from PDB 3K3K in ChimeraX; see episode 2 for
  the commands)
- The 1.4-vs-2.0 kcal/mol number-line graphic (make in PowerPoint)
