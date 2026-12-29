# Episode 12 — Writing it up: figures, reports, and what you are allowed to claim

**Target length** 16 minutes · **Deliverable** a draft report
**This is one of the five episodes to record first.**

---

## 1. Generating the figures (0:00–4:00)

```powershell
python analysis\make_candidate_figures.py `
  --ranked reports\trial4\candidates_ranked.csv `
  --full   reports\trial4\candidates_full.csv `
  --out    reports\trial4\figures --top 12 `
  --funnel "ZINC tranches screened=33508" "survived sweep 1=4349" `
           "survived sweeps 2-3=645" "final sweep, 13 structures=539" `
           "clear all gates=114" "taken to molecular dynamics=30"
```

Five figures, and what each one is *for*:

| figure | the claim it supports |
| --- | --- |
| `fig_funnel` | the cascade is real and the numbers are stated |
| `fig_anchor_breakdown` | most high-scoring hits cannot activate the receptor |
| `fig_candidate_grid` | here are the actual molecules, with the anchor highlighted |
| `fig_reference_agonists` | the pharmacophore is not invented, it is shared by all three validated agonists |
| `fig_property_space` | the candidates sit where the validated agonists sit |

"A figure that does not support a specific sentence in your text should not
be in the paper."

---

## 2. Structure of the report (4:00–8:00)

Show `reports/ABA_analogue_screening_report.md` and walk the skeleton:

1. **Abstract** — one paragraph, with the actual numbers in it.
2. **Introduction** — ABA, the receptors, the gate-latch mechanism, why
   analogues are wanted, what quinabactin and opabactin already showed.
3. **Methods** — enough that someone else could repeat it: PDB IDs, box
   centres and sizes, exhaustiveness, every filter cut-off, force fields,
   timestep, how long.
4. **Results** — the cascade, the score distributions, the anchor breakdown,
   the anti-target result, the candidate table, the MD stability and MM-GBSA.
5. **Discussion** — what the numbers do and do not support.
6. **Limitations** — its own section, not a buried sentence.
7. **Next steps** — the wet-lab experiment this enables.
8. **Data availability** — repository link and commit hash.

"Put Limitations in the table of contents. Reviewers notice, and it is the
section that makes the rest credible."

---

## 3. What you may and may not claim (8:00–13:00)

**The core of this episode.** Two columns on screen.

| you may say | you may not say |
| --- | --- |
| "ranks comparably to ABA across five paralogues in docking" | "binds more strongly than ABA" |
| "carries the acidic anchor shared by all validated agonists" | "is an ABA receptor agonist" |
| "the docked pose is retained over 2 ns with the Lys59 contact maintained in X% of frames" | "forms a stable salt bridge with Lys59" (without the number) |
| "MM-GBSA interaction energy, no entropy term, comparable within this set" | "predicted binding free energy of −28 kcal/mol" |
| "estimated $0.20/g from a predicted retrosynthetic route at 7% yield" | "costs $0.20 per gram" |
| "prefers the receptor to the off-target control by +1.4 kcal/mol in docking" | "selective against hERG", "non-cardiotoxic" |
| "a prioritised shortlist for germination assays" | "a drought-tolerance treatment" |

Then the sentence to say slowly, on camera:

"Not one of these compounds has touched a plant. Everything here is a
prediction. The value of the work is that it turns thirty-three thousand
possibilities into about a dozen worth spending money on, with a written
reason for each — and that is genuinely valuable. Overstating it is the one
thing that would make it worthless."

Also, on reporting negative and corrected results: "Say that two of your
receptors had unidentified residues in them. Say that a regular-expression
bug hid 22% of your hit list for a year. Say that your previously-reported
top hits fail the mechanism filter. A report that only contains things that
worked is not a report, it is an advertisement, and experienced readers can
tell."

### Check what your files actually contain

The hardest-earned lesson in this project belongs here rather than anywhere
else, because it is about a claim that was false for a year and that nothing in
the pipeline could have caught.

A PDBQT file has no identity beyond its filename. It will dock whatever protein
it holds, produce a clean column of numbers, and never complain. This project's
anti-target was named `KCNH2_7CNOB_DOCK.pdbqt` and every document said the
compounds were "hERG-selective". Reading the amino-acid sequence back out of the
file shows it is **α-tubulin** — PDB 7CNO is a tubulin complex, not the hERG
channel. Roughly forty statements across the report, the abstracts, the poster,
the dashboard and these scripts had to be withdrawn.

Three things to say on camera:

1. **Verify identity from content, not from the filename.** `python
   analysis/verify_receptors.py` reads each receptor's sequence and tests it
   against a signature for the protein its name claims. Run it on screen. It
   takes two seconds and it found a year-old error.
2. **The same applies to citations.** `python analysis/verify_citations.py`
   checks every reference against Crossref and the RCSB API. It found a
   reference whose title had been conflated out of two different papers.
3. **A wrong label is worse than a missing one.** Nobody is harmed by "we have
   not screened for cardiac liability". People are misled by "selective against
   hERG" when no hERG was involved. If you cannot show which file produced a
   number and what that file contains, do not make the claim.

"Build the check that would have caught your last mistake, and put it in the
repository so the mistake cannot come back quietly."

---

## 4. Where to send it (13:00–15:00)

| venue | fit |
| --- | --- |
| departmental / undergraduate research symposium | the natural first home; the funnel figure and candidate grid carry a poster on their own |
| ACS or regional ACS meeting, CINF or AGRO division | computational agrochemistry fits AGRO well |
| *Journal of Chemical Information and Modeling* | if the triage methodology is framed as the contribution |
| *Journal of Agricultural and Food Chemistry* | if the agrochemical application leads |
| *Pest Management Science* | strong fit for agrochemical discovery |
| bioRxiv / ChemRxiv preprint | do this regardless, and cite the repository commit |
| the GitHub repository itself | a well-documented, MIT-licensed pipeline is a citable output |

"Be realistic about the current state: with docking and MM-GBSA and no
experimental validation, this is a strong undergraduate research report, a
good conference poster, and a solid preprint. For a full journal paper it
wants either an experimental germination assay or a methodological claim
backed by a retrospective benchmark on known agonists. Both are reachable."

---

## 5. Reproducibility checklist (15:00–16:00)

- [ ] repository public, licensed, with a `CITATION.cff`
- [ ] the exact commit hash cited in the report
- [ ] `environment.yml` committed
- [ ] every cut-off and threshold stated as a number
- [ ] every PDB ID and box listed
- [ ] input tables and derived tables both archived
- [ ] figures regenerable from a single command

"If someone can clone the repository and reproduce your table, you have done
science. If they cannot, you have written a story about science."
