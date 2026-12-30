# ABA Analogue Discovery Pipeline

An end-to-end, reproducible computational pipeline for finding cheap, synthesisable
small molecules that act like **abscisic acid (ABA)** at the plant
**PYR1/PYL/RCAR** receptor family — with the goal of improving crop drought
tolerance and stress resilience at a cost per gram that an agricultural
programme could actually afford.

The pipeline runs the whole arc: ZINC-scale library preparation → receptor
preparation → tiered AutoDock Vina docking sweeps → vendor-price and
anti-target filtering → **consensus triage with a receptor-mechanism
pharmacophore** → **molecular dynamics and MM-GBSA rescoring in OpenMM** →
publication-ready figures and reports.

> **Scope note.** Everything in this repository is computational. Nothing here
> has been tested in a plant. The output is a prioritised, costed,
> mechanism-filtered shortlist plus the evidence for it — which is exactly what
> a wet-lab germination or drought assay needs as input, and nothing more.

---

## Read the results

| | |
|---|---|
| **Main technical report** | [`reports/ABA_analogue_screening_report.md`](reports/ABA_analogue_screening_report.md) · [PDF](reports/ABA_analogue_screening_report.pdf) · [HTML](reports/ABA_analogue_screening_report.html) |
| **Interactive candidate dashboard** | [`reports/trial4/dashboard.html`](reports/trial4/dashboard.html) — every compound with its structure, per-receptor docking profile, anchor class, off-target margin, price and MD result |
| **Order sheet** | [`reports/trial4/purchase_list.md`](reports/trial4/purchase_list.md) — the gate-passing compounds a vendor will actually sell, with catalogue IDs, quotes and the controls to order alongside |
| **Experimental validation protocol** | [`reports/validation_protocol.md`](reports/validation_protocol.md) — pre-registered predictions for the eight purchasable compounds, the assay cascade that tests them, the controls that separate receptor agonism from artefact, costed at ≈ $7,100 and five months |
| **Submission package** | [`reports/submission/`](reports/submission/) — conference and undergraduate abstracts, poster layout, preprint cover letter, venue notes |
| Auto-generated triage summary | [`reports/trial4/triage_summary.md`](reports/trial4/triage_summary.md) |
| Full results, 485 compounds × all axes | [`reports/trial4/candidates_full.csv`](reports/trial4/candidates_full.csv) |
| Gate-passing ranked list (100 compounds) | [`reports/trial4/candidates_ranked.csv`](reports/trial4/candidates_ranked.csv) |
| Thirteen-episode video guide scripts | [`docs/video_guide/`](docs/video_guide/) |

**The one-paragraph result.** 485 compounds were docked against thirteen PYR/PYL
structures covering five paralogues (~179,000 docking runs across the whole
campaign). Docking score cannot rank them: the entire hit-list spans 1.4 kcal/mol,
below AutoDock Vina's own ~2 kcal/mol error. 65% of the shortlist carries no acidic
or anion-mimetic group and therefore has no known route to closing the receptor's
gate, whatever its score. After mechanism, safety, selectivity and cost gates, 100
compounds survive; they are small (mean MW 280), polar (cLogP 2.05) and drug-like
(QED 0.87), and ten carry a gram-scale quote — eight of them under $5,000/g, about
$5,086 for one gram of each. No compound is predicted to be
*more* potent than ABA — but ABA's problem is stability and cost, not potency, and
none of the leading candidates carries ABA's UV-labile conjugated diene.

> **Four corrections a reader should know about before reading anything else.**
> Each is documented in the report rather than quietly fixed.
>
> 1. **This work contains no cardiac-safety screen.** The anti-target receptor,
>    named `KCNH2_7CNOB_DOCK.pdbqt` and described throughout as hERG, is
>    **α-tubulin** — PDB 7CNO is a tubulin complex. Every claim of hERG
>    selectivity is withdrawn. The sixteen PYR/PYL receptors were checked the
>    same way and are all genuine. See report §3.4 and
>    `analysis/verify_receptors.py`.
> 2. **Nothing here is cheaper than ABA.** ABA costs ~$255/g at catalogue and
>    the eight purchasable candidates cost $438–$1,150/g, so ABA undercuts all
>    of them; a modelled fermentation route puts ABA near €20/g. The
>    "cheaper than ABA" half of the project's goal does not survive. The
>    stability half does. See §4.4.1–4.4.3.
> 3. **The promise score cannot resolve its own top ten.** 43 molecules were
>    scored more than once under different ligand file names; the spread within
>    a molecule averages 5.8 points, against a top ten spanning 4.2. Headline
>    counts were 539/114 and are now 485/100. See §3.9.
> 4. **One of the "forty-seven trajectories" was a 50 ps benchmark.** It was collected
>    into the MD analysis and counted in the report as a 2 ns production run,
>    because nothing downstream read its `production_ns` field. Read the figure
>    as **46 production trajectories**, all against PYR1 3K3K. The benchmark has
>    been deleted, `--benchmark` no longer writes to the aggregate table, and the
>    occupancy quoted for `AEABMN036` should be ignored. See §3.6.

---

## Why this is not just "dock and sort by score"

AutoDock Vina's scoring function has a reported RMSE of roughly 2 kcal/mol.
Across a filtered 485-compound hit list the total score spread is around
1.4 kcal/mol — **smaller than the error bar**. Ranking a hit list by its best
Vina score therefore ranks mostly noise and buried surface area.

This pipeline replaces that with five orthogonal axes:

| axis | what it measures | why it is independent of score noise |
| --- | --- | --- |
| **potency** | score advantage over ABA docked in the *same* box with the *same* settings | an internally-controlled difference cancels systematic box and parameter bias |
| **breadth** | how many PYR/PYL paralogues the compound beats ABA in | a single-structure win is usually one soft pocket, not real affinity |
| **pharmacophore** | does the molecule carry the chemistry needed to *activate* the receptor | a high score with no activation mechanism is a binder, not an agonist |
| **selectivity** | receptor score minus off-target score (α-tubulin — the file was labelled hERG/KCNH2 but is not; see report §3.4) | separates genuine complementarity from plain lipophilicity |
| **developability** | leadlikeness, PAINS/Brenk alerts, cheapest **gram-scale** vendor quote | the end use is a gram-scale seed soak, not a 1 mg assay |

### The mechanism filter

Every experimentally validated PYR/PYL agonist — ABA itself, quinabactin, and
opabactin — carries an anionic group or an anion mimic (carboxylate,
sulfonamide, acyl sulfonamide, tetrazole) that forms a buried salt bridge to
the invariant pocket lysine (**Lys59** in PYR1 numbering). That salt bridge,
together with gate (`SGLPA`) and latch (`HRL`) loop closure, is what recruits
the PP2C phosphatase and produces the ABA response.

A molecule without such a group can dock beautifully and still have no route
to receptor activation. In the most recent sweep **only 133 of 485 hits carry
one** (153 true anions, 12 sulfonamide anion-mimics); 333 carry nothing usable
and 38 carry a group too weak to count. Compounds that fail this test are kept
in the output table and flagged, never silently deleted — the flag is the
finding.

---

## Repository layout

```
.
├── dock.py                      # the docking driver: resumable Vina matrix runs
├── md/                          # molecular-dynamics stage (OpenMM, Windows-friendly)
│   ├── md_common.py             #   receptor prep, pose reconstruction, GB-OBC2, protonation
│   ├── MD1_fill_ligands_and_folders.py      (at repo root, legacy numbering)
│   ├── MD1b_queue_from_triage.py#   queue the *promising* set, not just the cheap set
│   ├── MD4_prepare_systems.py   #   docked pose  ->  simulation-ready complex
│   ├── MD5_implicit_mmgbsa.py   #   tier A: implicit-solvent MD + MM-GBSA triage
│   ├── MD6_explicit_md.py       #   tier B: solvated, periodic production MD
│   ├── MD7_analyze.py           #   stability, mechanism and energetics analysis
│   └── environment.yml          #   the conda environment for all of the above
├── analysis/
│   ├── aba_triage.py            # consensus triage -> ranked candidate table + report
│   ├── make_candidate_figures.py#   publication figures (structure grids, funnel, property space)
│   ├── build_dashboard.py       #   the interactive candidate dashboard
│   ├── md_to_pdf.py             #   Markdown report -> typeset PDF (Chrome, no LaTeX needed)
│   │                            # -- self-checks, each exits non-zero on failure --
│   ├── check_consistency.py     #   do the documents still agree with the data?
│   ├── verify_receptors.py      #   is each receptor the protein its filename claims?
│   ├── verify_citations.py      #   does every reference exist, as described? (Crossref + RCSB)
│   ├── stability_motifs.py      #   structural stability liabilities across the set
│   ├── score_reproducibility.py #   how precise is the promise score, really?
│   ├── verify_md_systems.py     #   is every MD complex built from the receptor it claims?
│   └── md_paralogue_panel.py    #   in how many paralogues does a hit hold its docked pose?
├── PROTOCOLS/                   # terse working notes, chronological
├── Standard Operating Procedure (SOP) protocols3/   # the current written SOP
├── reports/                     # generated reports, tables and figures
└── docs/                        # methods, validation and the video-guide scripts
```

Legacy single-purpose scripts (`intersect_hits.py`, `get_closest_substitutes.py`,
`extract_poses.py`, the `pricingfinder/` tools, …) remain at the repository root;
they are the filtering steps between docking sweeps and are documented in the SOP.

---

## Quick start

### 1. Docking stage

Needs Python 3.7+, `tqdm`, `numpy`, and AutoDock Vina (`vina`, `vina_split`) on `PATH`.

```bash
python dock.py                 # start or resume the docking matrix
python dock.py --clear-cache   # safe reset after changing the ligand set
python dock.py --debug         # print the Vina command lines and log contents
```

Inputs go in `dock/proteins/`, `dock/ligands/`, `dock/comparison_ligands/`
as prepared `.pdbqt`. On the first run the script writes
`dock/config/config.txt` and a `config_<protein>.txt` per receptor and stops so
you can paste in the docking-box centre and size (use `get_bbox.py` inside
ChimeraX to read them off the native ligand).

### 2. Triage stage

```bash
python analysis/aba_triage.py \
    --results   ../docking-files/results-12-12-2025-run3trial4 \
    --pricing   pricingfinder/MASTER_PRICING_SORTED_UNCULLED.csv \
    --smiles-dir ../docking-files/results-12-12-2025-run3trial4-smiles \
    --antitarget ../docking-files/_scores_archive/run3trial1/scores/scores_KCNH2_7CNOB_DOCK.csv \
    --out reports/trial4
```

Produces `candidates_full.csv` (everything, with every computed field),
`candidates_ranked.csv` (gate-passing, ranked), `triage_summary.md`, and
diagnostic figures.

### 3. Molecular-dynamics stage

```bash
conda env create -f md/environment.yml
conda activate mdaba
pip install --no-deps "https://github.com/openmm/openmmforcefields/archive/refs/tags/0.14.2.tar.gz"

python md/MD1b_queue_from_triage.py --ranked reports/trial4/candidates_ranked.csv \
                                    --results ../docking-files/results-12-12-2025-run3trial4 --top 14
python md/MD4_prepare_systems.py --smiles-csv reports/trial4/candidates_full.csv
python md/MD5_implicit_mmgbsa.py --ns 2                 # tier A, all complexes
python md/MD6_explicit_md.py --from-tierA 8 --ns 20     # tier B, the survivors
python md/MD7_analyze.py --tier both
```

Every stage is resumable: re-running picks up where it stopped, and MD6 writes
a checkpoint every 250 ps so an interrupted run (or a reboot) loses at most
that much.

---

## Method summary

**Receptors.** 13 crystal structures across 5 paralogues, all from the RCSB PDB:
PYR1 (3K3K, 3QN1), PYL1 (3JRS, three sites), PYL2 (3KDI, 4LG5, 4LGA, 4LGB),
PYL3 (4DS8, 4DSC ×2), PYL5 (4JDL). Prepared in ChimeraX (`dockprep`), converted
with Open Babel at pH 7.4. For MD they are re-prepared from the `.pdbqt`:
non-standard residues removed, missing heavy atoms rebuilt and hydrogens added
with PDBFixer.

**Ligands.** ZINC tranches, filtered by molecular statistics, then by vendor
price, then through four docking sweeps of increasing receptor coverage.

**Docking.** AutoDock Vina, `exhaustiveness = 40`, `num_modes = 9`,
`energy_range = 3`, per-receptor boxes centred on the native ligand.

**MD, tier A.** ff14SB protein / OpenFF Sage ligand / GB-OBC2 implicit solvent
with mbondi radii. Restrained minimisation → restrained heat-up → free
minimisation → production at 300 K, Langevin, 4 fs with HBonds constraints and
hydrogen-mass repartitioning to 3 amu. Single-trajectory MM-GBSA on the saved
frames.

**MD, tier B.** The same solute parameters in TIP3P with 0.15 M NaCl in a
dodecahedral box, PME, 0.9 nm cutoff, Monte-Carlo barostat at 1 bar,
restraints released in three steps.

**Analysis.** Backbone RMSD/RMSF, ligand heavy-atom RMSD to the docked pose
measured after receptor superposition, Lys59 salt-bridge occupancy, gate-hydroxyl
H-bond occupancy, gate–latch closure distance, and per-residue contact
frequency. Pocket features are located by proximity and by sequence-motif
search rather than by hard-coded residue numbers, so the same analysis code
runs unmodified on all 13 structures.

### Known limitations

* **Ligand partial charges are Gasteiger, not AM1-BCC.** AmberTools has no
  Windows build. Absolute electrostatics are therefore soft; relative
  comparison within a congeneric set is much less affected. Re-running the
  charge assignment with AM1-BCC on Linux is the single highest-value
  improvement available.
* **MM-GBSA reports interaction energies, not free energies.** No
  configurational-entropy term is computed, so numbers are comparable within
  this set and not against literature affinities.
* **Implicit solvent has no bridging waters.** ABA recognition involves
  water-mediated contacts to the gate; that is precisely why tier B exists and
  why tier A is used only as a filter.
* **One pose per ligand–receptor pair.** Only Vina's top-ranked mode is carried
  into MD. Alternative modes within the energy range are not yet explored.
* **Two receptors needed repair.** `PYL3_4DSC2-1` and `PYL5_4JDL2` still
  contained `UNK`/`UNL` residues from the crystal structure when they were
  docked against; results from those two structures should be treated as
  provisional until they are re-docked from the cleaned receptors.

---

## Citing the tools this builds on

* Trott & Olson, *AutoDock Vina*, J. Comput. Chem. 2010, 31:455 — doi:10.1002/jcc.21334
* Eberhardt, Santos-Martins, Tillack & Forli, *AutoDock Vina 1.2.0*, J. Chem. Inf. Model. 2021, 61:3891 — doi:10.1021/acs.jcim.1c00203
* Santos-Martins et al., *Accelerating AutoDock4 with GPUs*, J. Chem. Theory Comput. 2021 — doi:10.1021/acs.jctc.0c01006
* Eastman et al., *OpenMM 8*, J. Phys. Chem. B 2024 — doi:10.1021/acs.jpcb.3c06662
* Maier et al., *ff14SB*, J. Chem. Theory Comput. 2015, 11:3696 — doi:10.1021/acs.jctc.5b00255
* Wagner et al., *OpenFF Sage force field* — openforcefield.org
* Onufriev, Bashford & Case, *GB-OBC*, Proteins 2004, 55:383 — doi:10.1002/prot.20033
* McGibbon et al., *MDTraj*, Biophys. J. 2015, 109:1528 — doi:10.1016/j.bpj.2015.08.015
* Landrum et al., *RDKit* — rdkit.org
* O'Boyle et al., *Open Babel*, J. Cheminform. 2011, 3:33 — doi:10.1186/1758-2946-3-33
* Goddard et al., *UCSF ChimeraX*, Protein Sci. 2018, 27:14 — doi:10.1002/pro.3235
* Irwin et al., *ZINC20*, J. Chem. Inf. Model. 2020, 60:6065 — doi:10.1021/acs.jcim.0c00675
* Park, Peterson & Cutler, *Abscisic acid inhibits PP2Cs via the PYR/PYL family*, Science 2009, 324:1068
* Melcher et al., *A gate–latch–lock mechanism for hormone signalling by abscisic acid receptors*, Nature 2009, 462:602
* Okamoto et al., *Activation of dimeric ABA receptors elicits guard cell closure*, PNAS 2013, 110:12132 (quinabactin)
* Vaidya et al., *Dynamic control of plant water use using designed ABA receptor agonists*, Science 2019, 366:eaaw8848 (opabactin)

Pricing data come from Chemspace, MolPort, eMolecules and ZINC vendor catalogues.

---

## Contact

Riley Mohr — [iwbmo05@gmail.com](mailto:iwbmo05@gmail.com) — Discord `iwbmo`
