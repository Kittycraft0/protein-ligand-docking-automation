# Episode 7 — The filtering cascade between sweeps

**Target length** 18 minutes · **Deliverable** a narrowed ligand set

---

## 1. The shape of the cascade (0:00–3:00)

Draw it on screen:

| sweep | receptors | compounds in | compounds out |
| --- | --- | --- | --- |
| 1 | PYR1 (+ off-target control; see ep. 12) | 33,508 | 4,349 |
| 2 | 2–3 receptors | 4,349 | — |
| 3 | all 5 primary paralogues | — | 645 |
| 4 | all 13 structures | 645 | 539 |

"Each sweep is more expensive per compound and is run on fewer compounds.
That is the whole design. The job between sweeps is to throw away as much as
possible without throwing away the right answer."

---

## 2. Picking the cut-off (3:00–7:00)

This is a judgement call and the SOP is explicit about how it is made.

1. Find ABA's score for the receptor in
   `dock/results/scores/scores_<receptor>.txt`. Say it is −8.2.
2. Add a **+1.0 kcal/mol buffer**, so keep everything at −7.2 or better.
3. Do the same per receptor and take the **intersection**.

Justify the buffer on camera, do not just state it: "The noise floor we
measured in episode 6 is about 0.4 kcal/mol, and Vina's own RMSE is about 2.
A 1.0 kcal/mol buffer is a compromise — wide enough that a compound as good as
ABA is very unlikely to be cut by noise, narrow enough to actually reduce the
set. It is a defensible choice, not a derived one. Say that in your write-up."

---

## 3. `intersect_hits.py` (7:00–12:00)

```powershell
python intersect_hits.py --output-mode directory -o dock\ligandsh1 `
  --input dock\results\scores\scores_PYR1_3K3K2_DOCK.txt   s -20.0 -7.2 `
  --input dock\results\scores\scores_PYL1_3JRS2-2_DOCK.txt s -20.0 -7.3 `
  --input dock\results\scores\scores_PYL2_3KDI2_DOCK.txt   s -20.0 -6.9 `
  --input dock\results\scores\scores_PYL3_4DS82_DOCK.txt   s -20.0 -7.2 `
  --input dock\results\scores\scores_PYL5_4JDL2_DOCK.txt   s -20.0 -6.5
```

Explain the grammar: each `--input` takes a score file and a selector, either
`s <min> <max>` for a score window or `n <N>` for the top N. Multiple
`--input` flags are combined as an **intersection**. For a union, run the
script several times into the same output folder.

Note the per-receptor upper bounds differ because ABA's score differs per
receptor. Point at that and say: "If you use one global cut-off you are
unknowingly demanding much more of some receptors than others."

Throughput: roughly 15 files per second.

---

## 4. The other selector: closeness to ABA (12:00–15:00)

```powershell
python get_closest_substitutes.py 0.5 .\dock\ligandsh1
```

"This keeps compounds whose *score profile* across receptors is within 0.5 of
ABA's — the RMS quantity from episode 6. Use it when you want a hormone mimic
with ABA-like selectivity. Use `intersect_hits.py` when you want raw affinity.
They are different questions and they give different sets. Our run 3 did
both: trial 2 took the highest scorers, trial 3 took the most ABA-like."

---

## 5. Re-prepare and re-run (15:00–17:00)

The full between-sweeps sequence, with the reason for each step:

```powershell
python extract_poses.py dock\ligandsh1 dock\ligandsh2        # split multi-model files
python rename_subsequent_poses.py dock\ligandsh2 dock\ligandsh3  # rename + dedupe
# rename dock\ligands -> dock\ligands0 ; rename dock\ligandsh3 -> dock\ligands
# put only the receptors for this sweep in dock\proteins
# archive dock\results to a dated zip
python fillcache.py --clear-everything
python dock.py
```

> **Two traps to record.**
> 1. Running `fillcache.py` **without** `--clear-everything` on a populated
>    cache merges old and new entries and the run does inexplicable things.
> 2. Forgetting to move the previous `dock/ligands` out of the way, so the
>    "narrowed" set is actually the old set plus the new one.

---

## 6. Recap (17:00–18:00)

- [ ] ABA's per-receptor score looked up, buffer chosen and written down
- [ ] intersection taken across the receptors for this sweep
- [ ] poses extracted, renamed, deduplicated
- [ ] folders rotated, results archived
- [ ] cache cleared with `--clear-everything`
- [ ] the number of compounds in and out recorded — this is the funnel figure
      in your report
