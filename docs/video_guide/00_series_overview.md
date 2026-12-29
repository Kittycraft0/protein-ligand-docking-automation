# ABA Analogue Discovery Pipeline — training video series

**Audience.** An undergraduate or new graduate student joining the project who
has taken organic chemistry, can open a terminal, and has never run a docking
job. By the end of the series they can run the whole pipeline unaided and,
more importantly, can tell when it is lying to them.

**Format.** Thirteen episodes. Each is screen-recorded at 1920×1080, 30 fps, with
the terminal at a 16 pt font and the editor at 14 pt. Target length is in the
table; nothing should run past 25 minutes. Every episode ends with a
one-slide recap and a stated "you can now do X" checkpoint.

**Recording setup** (do this once, before episode 1)
- OBS Studio, single Display Capture source, 1920×1080 base and output canvas.
- Windows Terminal, PowerShell profile, "Campbell Powershell" colour scheme,
  Cascadia Mono 16 pt, window at 120×32.
- VS Code, default dark+, font size 14, minimap off, breadcrumbs off.
- ChimeraX at default size; increase the command-line font under
  **Favorites → Settings → Command Line**.
- Hide the desktop, close mail and chat, set Do Not Disturb.
- Keep a scratch folder `C:\demo\` that is wiped between takes so paths on
  screen stay short and nothing personal is visible.

**A rule for the whole series.** Never record a step that "just works"
without also recording what it looks like when it fails. The failure modes are
the actual content; the happy path is 3 minutes of typing.

---

## Episode list

| # | Title | Length | Deliverable the viewer produces |
| --- | --- | --- | --- |
| 1 | What we are trying to do, and why docking alone will not do it | 12 min | — (concepts only) |
| 2 | Receptors: from a PDB ID to a clean `.pdbqt` | 18 min | 1 prepared receptor |
| 3 | Finding the binding site and setting the docking box | 14 min | `config_<receptor>.txt` |
| 4 | Ligands: ZINC tranches, filtering, and the file-format minefield | 20 min | a ligand folder ready to dock |
| 5 | Running `dock.py`: the resumable docking matrix | 16 min | a finished small sweep |
| 6 | Reading the output: scores, RMS, and what they do not mean | 15 min | interpretation of a score table |
| 7 | The filtering cascade between sweeps | 18 min | a narrowed ligand set |
| 8 | Price and vendor data: the step that decides whether any of this is usable | 14 min | a merged pricing table |
| 9 | Consensus triage: `aba_triage.py` end to end | 20 min | `candidates_ranked.csv` |
| 10 | Molecular dynamics I: building a complex that an engine will accept | 22 min | prepared MD systems |
| 11 | Molecular dynamics II: running, MM-GBSA, and reading the trajectory | 24 min | tier-A results table |
| 12 | Writing it up: figures, reports, and what you are allowed to claim | 16 min | a draft report |
| 13 | Taking it to the bench: pre-registration and the assay cascade | 18 min | a pre-registration document and an ordering decision |

Episodes 1, 6, 9, 11, 12 and 13 are the ones that matter most. If time is short,
record those six first; 2–5 are mechanical and can be a written SOP.

Episodes 1, 6, 11 and 13 share one argument, and it is the reason the series
exists: **the pipeline is good at producing confident numbers and bad at
producing true ones, and the difference is entirely in what you check.** Episode
6 is where the score turns out not to rank. Episode 11 is where a metric is
caught agreeing with its author. Episode 13 is where the predictions are made
falsifiable. A viewer who watches only those four has the point of the whole
series.
