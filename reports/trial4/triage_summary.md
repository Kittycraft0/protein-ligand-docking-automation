# ABA-analogue virtual screen: consensus triage

Generated automatically by `analysis/aba_triage.py`.

## 1. What was screened

- **485** unique ligands carried a docking score in this results set.
- **13** receptor structures covering 5 PYR/PYL paralogues.
- Reference ligand **abscisic acid** scored -8.3 to -7.6 kcal/mol (mean -8.04) in the identical boxes.

## 2. Why raw score is not enough

- Best-score spread over the whole hit list is -9.4 to -8.0 kcal/mol (1.4 kcal/mol total), which is comparable to AutoDock Vina's own reported RMSE (~2 kcal/mol). Ranking on score alone therefore ranks largely noise.
- Score correlates with molecular weight at r = -0.16 across this set: a large part of the apparent ranking is just buried surface area, not specificity.
- Only **127 of 485** ligands carry the acidic/anion-mimic group needed for the conserved Lys59 salt bridge that every validated PYR/PYL agonist uses. The rest can be binders but have no plausible activation mechanism.

## 3. Go / no-go gates applied

| gate | rule | rationale |
| --- | --- | --- |
| structure | SMILES must resolve | cannot reason about an unresolved hit |
| size | MW <= 500 | uptake after seed/foliar application |
| lipophilicity | cLogP <= 5.5 | solubility in an aqueous soak |
| assay interference | no PAINS alert | avoids false positives in downstream germination assays |
| chemical safety | no nitroarene, hydrazine, epoxide, acyl halide, azide, isothiocyanate, anhydride, peroxide or quinone | these stop an agrochemical lead at the first Ames test or stability study, and the generic PAINS catalogue does not catch them |
| mechanism | acidic or anion-mimic anchor + hydrophobic core + H-bond acceptor | Lys59 salt bridge and gate closure |
| reproducibility | beats ABA on >= 2 paralogues | a single-structure win is usually a soft-pocket artefact |
| selectivity | anti-target score not >0.5 kcal/mol stronger than the receptor mean | an off-target margin separates genuine complementarity from plain greasiness. NOTE: the anti-target docked was alpha-tubulin (PDB 7CNO chain B), not hERG as previously labelled; this is not a cardiac-safety screen |

**100 of 485** ligands clear all gates.

## 4. Composite promise score

```
promise = 100 x (0.28*potency + 0.22*breadth + 0.27*pharmacophore
                 + 0.13*developability + 0.10*selectivity)
```
- *potency*: mean score advantage over ABA on the one-structure-per-paralogue primary panel, normalised so -1.5 kcal/mol = 1.0
- *breadth*: fraction of the primary panel where the compound beats ABA
- *pharmacophore*: anchor + core + gate-acceptor features present (0-4, normalised)
- *developability*: 0.4 QED + 0.3 alert-free + 0.3 log-scaled $/g affordability, using the cheapest **gram-scale** quote (a $/g figure derived from a 1 mg research sample is a catalogue artefact, not a cost of goods)
- *selectivity*: receptor-minus-anti-target score margin, saturating at 2 kcal/mol; compounds never counter-screened get the neutral middle rather than a free pass. The anti-target is alpha-tubulin (PDB 7CNO chain B), not hERG

### Anti-target counter-screen

- 485 of 485 ligands carry an anti-target score (['KCNH2_7CNOB_DOCK']).
- Selectivity margin (receptor minus anti-target): median +1.39 kcal/mol, range +0.74 to +2.59.
- 0 ligands bind the anti-target more than 0.5 kcal/mol harder than the receptor panel and are gated out on that basis alone.

## 5. Ranked candidates

| ligand | zinc_id | promise_score | delta_mean_primary | n_beat_aba_primary | pharm_anchor_class | selectivity_margin_kcal | mw | clogp | tpsa | qed | price_per_gram_gramscale_usd | vendor_gramscale |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CFABMN.xaa_0888 | ZINC000257271678 | 73.03 | -0.28 | 5 | anionic | 2.22 | 299.37 | 2.76 | 58.36 | 0.94 | - | - |
| CFABMN.xaa_1262 | ZINC000072224432 | 70.77 | -0.18 | 5 | anionic | 2.21 | 258.32 | 1.96 | 52.57 | 0.87 | - | - |
| CDABMN.xaa_1326 | ZINC000107755682 | 70.22 | -0.14 | 5 | anionic | 2.18 | 274.36 | 1.42 | 43.78 | 0.91 | - | - |
| DEABMN.xaa_0902 | ZINC000079391555 | 70.06 | -0.24 | 5 | anionic | 1.63 | 320.39 | 2.19 | 70.08 | 0.87 | 18500 | A2B Chem LLC (1 week) |
| DEABMM.xaa_082 | ZINC000005728840 | 69.65 | -0.22 | 5 | anionic | 1.61 | 312.16 | 2.40 | 78.01 | 0.80 | 437.72 | EvoBlocks, Ltd. |
| CFABMN.xaa_0397 | ZINC000257314936 | 69.63 | -0.24 | 5 | anionic | 1.51 | 285.35 | 2.75 | 69.22 | 0.91 | - | - |
| CCABMN.xaa_0399 | ZINC000096244813 | 69.56 | -0.12 | 5 | anionic | 2.01 | 260.29 | 0.69 | 60.85 | 0.85 | - | - |
| BEABMN.xaa_244 | ZINC000062876650 | 69.44 | -0.20 | 5 | anionic | 1.64 | 247.34 | 2.42 | 40.54 | 0.89 | - |  |
| DEABMN.xaa_0938 | ZINC000079413683 | 69.31 | -0.20 | 5 | anionic | 1.63 | 320.39 | 2.19 | 70.08 | 0.87 | - | - |
| CFABMN.xaa_0513 | ZINC000257219192 | 68.88 | -0.16 | 5 | anionic | 1.62 | 283.33 | 2.61 | 66.32 | 0.94 | - | - |
| CDABMM.xaa_801 | ZINC000237653229 | 68.70 | -0.18 | 5 | anionic | 1.58 | 273.29 | 1.50 | 86.29 | 0.87 | 1150 | Chemspace Aggregator |
| CDABMM.xaa_302 | ZINC000005818310 | 67.52 | -0.18 | 5 | anionic | 1.37 | 257.29 | 1.41 | 78.01 | 0.76 | 437.72 | EvoBlocks, Ltd. |
| DDABMM.xaa_195 | ZINC000000211088 | 65.80 | -0.22 | 5 | anionic | 1.27 | 306.34 | 1.94 | 84.32 | 0.85 | - | - |
| CDABMM.xaa_468 | ZINC000046085536 | 65.60 | -0.20 | 4 | anionic | 1.89 | 254.25 | 1.31 | 96.45 | 0.72 | 739.00 | Chemspace Aggregator |
| CDABMN.xaa_2017 | ZINC000008730143 | 65.59 | -0.14 | 4 | anionic | 2.04 | 295.31 | 1.83 | 66.84 | 0.86 | - | - |
| CFABMN.xaa_0625 | ZINC000038539563 | 65.55 | -0.14 | 4 | anionic | 1.93 | 271.72 | 2.78 | 40.54 | 0.92 | - | - |
| CFABMN.xaa_1258 | ZINC000072222351 | 64.87 | -0.10 | 4 | anionic | 2.24 | 258.32 | 1.96 | 52.57 | 0.87 | - | - |
| DDABMN.xaa_0631 | ZINC000079390905 | 64.57 | -0.18 | 4 | anionic | 1.61 | 306.36 | 1.80 | 70.08 | 0.90 | 11120 | A2B Chem LLC (1 week) |
| DFABMM.xaa_343 | ZINC000032585483 | 64.14 | -0.20 | 4 | anion_mimic | 1.42 | 307.37 | 2.81 | 64.63 | 0.92 | - | - |
| CFABMM.xaa_222 | ZINC000026844953 | 63.97 | -0.24 | 4 | anion_mimic | 1.25 | 293.34 | 2.51 | 75.63 | 0.91 | - | - |
| DDABMN.xaa_2009 | ZINC000257254446 | 63.55 | -0.12 | 4 | anionic | 1.68 | 301.35 | 1.86 | 78.45 | 0.85 | - | - |
| CFABMM.xaa_359 | ZINC000001704484 | 63.38 | -0.04 | 5 | anionic | 1.53 | 278.30 | 2.50 | 83.83 | 0.77 | - | - |
| BEABMN.xaa_138 | ZINC000026898133 | 63.16 | -0.16 | 4 | anionic | 1.42 | 245.32 | 2.23 | 40.54 | 0.88 | - | - |
| BDABMN.xaa_0597 | ZINC000019587113 | 63.04 | -0.10 | 4 | anionic | 1.70 | 245.28 | 1.06 | 57.61 | 0.80 | - |  |
| BFABMN.xaa_154 | ZINC000072223363 | 62.90 | -0.10 | 4 | anionic | 1.72 | 244.29 | 1.62 | 61.36 | 0.75 | - | - |

## 6. Figures

![score_distributions](figures/score_distributions.png)

![potency_vs_breadth](figures/potency_vs_breadth.png)

![promise_vs_price](figures/promise_vs_price.png)
