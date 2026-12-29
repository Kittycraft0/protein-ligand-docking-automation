# Episode 11 — Molecular dynamics II: running, MM-GBSA, and reading the trajectory

**Target length** 24 minutes · **Deliverable** a tier-A results table
**This is one of the five episodes to record first.**

---

## 1. Two tiers, and why (0:00–3:00)

| | tier A (`MD5`) | tier B (`MD6`) |
| --- | --- | --- |
| solvent | GB-OBC2 implicit | TIP3P explicit, 0.15 M NaCl |
| system size | ~6,000 atoms | ~30,000 atoms |
| speed | ~330 ns/day | ~100 ns/day |
| cost per complex | ~10 minutes for 2 ns | hours |
| purpose | triage: does the pose survive? | measurement: what is it doing? |

"Tier A is a filter you can afford to run on everything. Tier B is the
measurement you run on the survivors. Trying to run tier B on 200 complexes
on one GPU is how a project stops."

---

## 2. Running tier A (3:00–7:00)

Benchmark first, every time you change hardware:

```powershell
python md\MD5_implicit_mmgbsa.py --benchmark
```

Then the real run:

```powershell
python md\MD5_implicit_mmgbsa.py --receptors PYR1_3K3K2_DOCK --ns 2
```

Narrate the protocol as it prints:

1. restrained minimisation — backbone held at 5 kcal/mol/Å² so the fold is
   not destroyed before the ligand settles
2. restrained heat-up to 300 K
3. restraints released, free minimisation, re-equilibration
4. 2 ns production, Langevin, **4 fs** timestep

"The 4 fs needs two things together: `HBonds` constraints and
hydrogen-mass repartitioning to 3 amu. With both, 4 fs is standard and safe.
With only one of them it is not."

> **Record the failure.** Our first run produced
> `dG = +4,074,493,081,722 kcal/mol`. Two causes, both worth showing:
> hydrogen mass left at 1.5 amu with a 4 fs step, and — the real culprit — a
> positional restraint written with `periodicdistance()`. An implicit-solvent
> System still carries OpenMM's **default 2 nm periodic box** even though
> nothing uses it, so every restraint was being wrapped against a 2 nm cell.
> The protein left the building on step one.
>
> Lesson: "a nonsensically large energy is almost always a geometry or
> periodicity bug, not a force-field problem."

---

## 3. What MM-GBSA is, honestly (7:00–12:00)

Write it on screen:

```
ΔG_bind  ≈  <E_complex>  −  <E_receptor>  −  <E_ligand>
```

all three evaluated **on the same frames** of the complex trajectory, with
the same force field and the same GB solvation model.

Say every caveat out loud. This is the part reviewers push on:

- **Single trajectory.** Receptor and ligand energies come from the complex's
  own frames, so reorganisation energy cancels by construction. That is a
  deliberate choice — the three-trajectory version is more "correct" and so
  much noisier that it is useless at this sample size.
- **No entropy.** There is no `−TΔS` term. "These are interaction energies,
  not free energies. They are comparable *within* this set and meaningless
  against a literature Kd."
- **Gasteiger charges**, because AM1-BCC needs AmberTools. Absolute
  electrostatics are soft; relative comparison across a congeneric series is
  much less affected. "Say this in your methods section. Do not hope nobody
  asks."
- **GB is not water.** No bridging waters. That is what tier B is for.
- **Magnitudes are large.** Around −25 to −35 kcal/mol here, where a real
  binding free energy would be −6 to −12. "MM-GBSA without entropy
  systematically overestimates by a large factor. Use it to *rank*, never to
  quote."

---

## 4. Reading the table (12:00–17:00)

Open `Molecular_Dynamics/tierA_implicit/tierA_results.csv`:

| column | read it as |
| --- | --- |
| `dG_MMGBSA_mean_kcal` | ranking metric, not an affinity |
| `dG_MMGBSA_sem_kcal` | if two compounds differ by less than ~2× this, they are tied |
| `ligand_rmsd_mean_A` | pose drift from the docked pose, receptor superposed |
| `ligand_rmsd_max_A` | did it ever leave? |
| `pose_retained` | mean RMSD under the 2.5 Å threshold |
| `ns_per_day` | your throughput, for planning |

"Compare everything to ABA's own row. ABA is in the queue first for exactly
this reason. A candidate whose MM-GBSA is worse than ABA's is not a candidate
no matter what it docked at."

Open a per-system `frames.csv` and plot the RMSD by hand once, so the viewer
sees what a settling trajectory looks like versus one that is walking away.

---

## 5. Mechanism, not just energy (17:00–21:00)

```powershell
python md\MD7_analyze.py --tier A
```

The columns that matter most, and what each one tests:

- **`lys_saltbridge_occupancy`** — fraction of frames with a **formally anionic**
  ligand atom within 4 Å of the pocket lysine NZ. "This is the mechanism,
  measured. A compound with a carboxylate that nevertheless shows 0.2 occupancy
  has the hardware and is not using it, which is more interesting than either
  extreme."
- **`lys_polar_contact_occupancy`** — the same distance test over *any* ligand
  oxygen or nitrogen. **Stop the video here and explain why there are two
  columns**, because this is the most instructive mistake in the whole project.

  The first version of this script had only the second column and called it a
  salt bridge. It reported 0.90 and 0.99 occupancy for compounds with no
  ionisable group at all — numbers that looked exactly like confirmation of the
  central hypothesis while measuring something else entirely. An amide NH 3.8 Å
  from a lysine is a contact. It is not a salt bridge, and it does not do the
  work that ABA's carboxylate does.

  "A metric that cannot fail is not a measurement. If your hypothesis is that a
  *charge* matters, your metric has to know about charge — and if it does not,
  it will agree with you no matter what the molecules do."

  The fix reads formal charges from the posed `ligand.sdf` and matches each
  anionic atom onto the **docked reference coordinates**, not a production
  frame. Worth saying why: the first attempt at the fix matched against frame 0
  of the trajectory and returned zeros for everything, because by the first
  saved frame the ligand has already moved further than the matching tolerance.
  Two bugs, one after the other, in a dozen lines.
- **`n_ligand_anionic_atoms`** — how many anionic atoms there were to find. Zero
  here means the salt-bridge column is zero by construction, not by failure.
  Neutral sulfonamides — the class both validated agonists belong to — land here,
  so reading the salt-bridge column alone would reject quinabactin.
- **`gate_hbond_occupancy`** — H-bond to the gate hydroxyl.
- **`gate_latch_dist_mean_A`** — distance between the gate (`SGLPA`) and latch
  (`HRL`) loop centroids. Closed is the signalling state.
- **`backbone_rmsd_mean_A`** — if this is above ~3 Å the protein itself is
  unfolding and nothing else in the row means anything.
- **`contact_residues`** — per-residue contact frequency; compare with ABA's
  contact set.

Point out how the pocket features are found: lysines are located by
**proximity to the ligand in frame 0**, and the gate and latch by
**sequence-motif search**, not by hard-coded residue numbers. "That is why
the same analysis script runs unmodified on all thirteen structures, which
have five different numbering schemes between them."

---

## 6. Tier B (21:00–23:00)

```powershell
python md\MD6_explicit_md.py --from-tierA 6 --ns 10
```

What changes: a dodecahedral TIP3P box with 1 nm padding, 0.15 M NaCl and
neutralising counter-ions, PME with a 0.9 nm cutoff, a Monte-Carlo barostat,
and restraints released in three steps. Checkpoints every 250 ps, so an
interrupted run resumes rather than restarts.

Show the resume working — stop it, restart it, watch it pick up.

---

## 7. Recap (23:00–24:00)

- [ ] benchmarked before committing to a campaign
- [ ] ABA simulated as the internal reference
- [ ] energies sane (tens, not billions)
- [ ] `pose_retained` and `lys_saltbridge_occupancy` read together with ΔG
- [ ] the salt-bridge column checked against `n_ligand_anionic_atoms` before it
      is believed
- [ ] the metric tested against something it could have failed — in this project
      that was the triage's own prediction, and the answer was 16 of 24 anchored
      compounds forming the bridge against 0 of 13 unanchored ones
- [ ] every caveat written into the methods section, not just known
