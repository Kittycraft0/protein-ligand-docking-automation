# Episode 6 — Reading the output: scores, RMS, and what they do not mean

**Target length** 15 minutes · **Deliverable** a defensible interpretation of a score table
**This is one of the five episodes to record first.**

---

## 1. The files (0:00–3:00)

Open `dock/results/scores/` and go through them one at a time:

| file | contents |
| --- | --- |
| `scores_<receptor>.txt` / `.csv` | every ligand's best score against that receptor, sorted |
| `scores_<receptor>_stats.txt` | mean, median, standard deviation for that receptor |
| `ligands/scores_<ligand>.txt` | one ligand's score against every receptor |
| `comparison_ligands/scores_ligand_ABA.txt` | the reference, per receptor |
| `scores_ligand_ABA_RMS.txt` | every ligand's RMS deviation from ABA's score *profile* |
| `best_ligands_overall.txt` | best single score across all receptors |

Open ABA's file and read it out:

```
-7.9 PYL1_3JRS2-1_DOCK      -8.0 PYL2_3KDI2_DOCK
-8.3 PYL1_3JRS2-2_DOCK      -7.8 PYL2_4LG52_DOCK
-7.9 PYL1_3JRS2-3_DOCK      -8.2 PYR1_3K3K2_DOCK
```

**Stop on the first three lines.** Those are three copies of *the same
complex* in *the same crystal*. The same molecule, redocked into three
chemically identical sites, scores −7.9, −8.3 and −7.9.

"That 0.4 kcal/mol is not a result. It is the reproducibility of the method,
measured on your own data, for free. Any difference between two compounds
smaller than about 0.4 kcal/mol is noise, and you now have the number to
prove it."

---

## 2. Three things the score is not (3:00–7:00)

**It is not a binding free energy.** It has units of kcal/mol and an RMSE of
roughly 2 kcal/mol against measured affinities. A 1 kcal/mol difference is
about a factor of five in Kd *if the number were right*, and it usually is
not by that much.

**It is not independent of size.** Show the correlation:

```powershell
python -c "import pandas as pd, numpy as np; d=pd.read_csv('reports/trial4/candidates_full.csv').dropna(subset=['mw','score_best']); print(np.corrcoef(d.mw,d.score_best)[0,1])"
```

"More atoms, more contacts, better score. Part of your ranking is a molecular
weight ranking wearing a lab coat."

**It says nothing about activation.** Return to the gate/latch slide from
episode 1. Vina scores occupancy. The receptor responds to the gate closing.
Those are different questions and the scoring function does not know the
second one exists.

---

## 3. Why we report differences, not scores (7:00–9:30)

Show the stats files side by side: the whole 539-compound hit list spans
−9.4 to −8.0 on its best score. 1.4 kcal/mol, inside a 2 kcal/mol error bar.

Then show the per-receptor means — they differ between receptors by more than
the compound-to-compound spread within a receptor. "Pocket volume and box
size differ between structures, so absolute scores are not comparable across
receptors at all. Subtracting ABA's score in the same box removes most of
that."

Define the quantity every later episode uses:

```
delta = score(compound, receptor) - score(ABA, receptor)
```

Negative is better than ABA. Average it over one structure per paralogue —
otherwise PYL2 with four crystal forms outvotes PYR1 with one.

---

## 4. RMS to the reference profile (9:30–12:00)

Open `scores_ligand_ABA_RMS.txt`. Explain what the number is: not a
structural RMSD, but the root-mean-square difference between a compound's
*vector of scores across receptors* and ABA's.

```
0.0277  ligand_ABA_model_2    <- ABA against itself: the noise floor
0.1240  CEABMN.xaa_0655       <- most ABA-like profile in the set
0.1387  CEABMN.xaa_1114
```

"Low RMS means it behaves like ABA across the whole panel — similar
selectivity profile, not necessarily stronger binding. That is a genuinely
different question from 'what binds hardest', and for a hormone mimic it is
arguably the better one: you want the same pattern of paralogue engagement,
because that pattern is what produces the physiological response rather than
some other one."

Point out that ABA's own duplicate models land at 0.03–0.06, which again
gives you the noise floor for free.

---

## 5. Looking at a pose, which you must do (12:00–14:00)

```
close session
open dock/proteins/PYR1_3K3K2_DOCK.pdbqt
open dock/results/docked_ligands/docked_X/X_in_PYR1_3K3K2_DOCK.pdbqt
```

Check, every time, before believing a number:

- Is the ligand **in the pocket**, or in a surface groove?
- Is the acid group **pointing at the pocket lysine**, or at solvent?
- Is it **strained** — eclipsed bonds, a flattened ring?
- Do the **nine modes agree**? If modes 1–9 are scattered all over the box,
  the search has not converged and the top score is a lottery ticket.

"A score with an unlooked-at pose behind it is not a result."

---

## 6. Recap (14:00–15:00)

- Noise floor from repeated sites: ~0.4 kcal/mol. Measure it on your own data.
- Report differences from ABA, averaged one structure per paralogue.
- Score correlates with MW; correct for it or at least say so.
- RMS-to-profile answers "is it ABA-like", score answers "does it fill the
  pocket". Neither answers "does it activate".
- Always look at the pose.

"Next: the filtering cascade that turns 33,000 compounds into 500."
