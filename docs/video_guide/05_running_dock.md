# Episode 5 — Running `dock.py`: the resumable docking matrix

**Target length** 16 minutes · **Deliverable** a finished small sweep

---

## 1. What the script actually does (0:00–3:00)

`dock.py` runs a matrix: every ligand against every receptor, plus the
comparison ligand against every receptor. For each cell it calls `vina`, then
`vina_split` to separate the binding modes, parses the log, and writes the
score. It saves progress **after every single docking**, so a `Ctrl+C`, a
power cut or a blue screen costs you at most one cell.

Draw the folder tree on screen and name each part:

```
dock/
├── proteins/            receptors you prepared in episode 2
├── ligands/             the filtered library
├── comparison_ligands/  ABA - the internal reference, this is not optional
├── config/              config.txt + one config_<receptor>.txt per receptor
├── cache/               progress, ligand/protein name lists, split models
├── log/                 docking_log.txt
└── results/
    ├── docked_ligands/  per-ligand poses and logs
    └── scores/          the tables everything downstream reads
```

Stress the comparison ligand: "Every number this project reports is a
*difference* from ABA docked in the same box with the same settings. If you
forget to put ABA in `comparison_ligands/`, every downstream script still
runs and every result is uninterpretable."

---

## 2. First run and the config stubs (3:00–6:00)

```powershell
python dock.py
```

It finds no config, writes templates, and stops. Open `dock/config/config.txt`:

```
cpu = 16
exhaustiveness = 40
energy_range = 3
num_modes = 9
```

Explain each:

- `cpu` — Vina threads. Set it to your logical core count; more than that just
  thrashes.
- `exhaustiveness` — search effort. 8 is the Vina default and is too low for a
  20 Å box. We use **40**. Published work shows diminishing returns past
  about 40, and the cost is linear.
- `energy_range` — keep modes within 3 kcal/mol of the best.
- `num_modes` — keep 9 poses. You will mostly use mode 1, but the spread
  across modes is a useful sanity check.

Then fill in each `config_<receptor>.txt` from episode 3 and run again.

---

## 3. Watching it run (6:00–10:00)

Show the multi-bar progress display: overall progress, per-file progress, ETC.

Do the arithmetic on screen so the viewer can plan:

```
time ≈ (ligands × receptors × seconds-per-docking) / parallelism
```

"At exhaustiveness 40 in a 20 Å box, one ligand against one receptor is
roughly 20–60 seconds on a six-core machine. 500 ligands × 13 receptors is
6,500 dockings — call it two to four days. This is why the filtering in
episode 4 is not optional."

Demonstrate the resume: `Ctrl+C` mid-run, show `cache/progress_cache.txt`,
restart, and show it skipping straight to where it stopped.

---

## 4. The three command-line flags (10:00–13:00)

```powershell
python dock.py --clear-cache       # archive the cache; results are kept
python dock.py --clear-everything  # DELETE cache and results
python dock.py --debug             # print Vina command lines and log contents
```

> **Record the mistake.** Show what `--clear-everything` does, on a throwaway
> copy. Say: "This deletes results. There is no undo. Archive
> `dock/results/` to a dated zip before you ever type it."

Show the project's own archive convention:
`results-12-12-2025-run3trial4.zip`, date plus run plus trial.

---

## 5. Failures you will actually hit (13:00–15:30)

| symptom | cause | fix |
| --- | --- | --- |
| `FileNotFoundError: [WinError 2]` on `vina` | Vina not on `PATH` | add the Vina folder to `Path`, restart the terminal |
| `Parse error on line N in file …` | malformed `.pdbqt` | delete and regenerate that one file |
| every score is around −3 to −4 | box is in the wrong place | re-check the box in ChimeraX |
| a ligand gets no score at all | multi-model file not split | re-run `extract_poses.py` |
| scores look great but the pose is on the surface | box too large | shrink to ligand + ~8 Å |

Show `dock/results/failed_docking_attempts.txt` and say that checking it is
part of finishing a run, not optional.

---

## 6. Recap (15:30–16:00)

- [ ] ABA present in `comparison_ligands/`
- [ ] `config.txt` set, every receptor has a filled-in box config
- [ ] run started, resume tested
- [ ] `failed_docking_attempts.txt` reviewed at the end
- [ ] results archived to a dated zip before any `--clear-everything`
