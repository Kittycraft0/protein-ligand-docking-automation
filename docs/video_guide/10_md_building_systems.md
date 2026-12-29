# Episode 10 — Molecular dynamics I: building a complex an engine will accept

**Target length** 22 minutes · **Deliverable** prepared MD systems

---

## 1. Why we are doing this at all (0:00–3:00)

Three things docking cannot do, each with the MD answer next to it:

| docking | molecular dynamics |
| --- | --- |
| receptor is rigid | side chains and loops respond to the ligand |
| one static pose, scored once | the pose is subjected to 300 K and either survives or does not |
| no solvent model | explicit water, including the bridging waters ABA recognition depends on |

"The question MD answers is not 'what is the affinity'. It is: *does this pose
survive, and does the salt bridge hold?* A pose that falls apart in two
nanoseconds was an artefact of a rigid receptor, and no amount of score will
save it."

---

## 2. The Windows problem, and what we did about it (3:00–6:00)

Be explicit, because the viewer will hit this.

"The standard route is AmberTools to parametrise and GROMACS to run. Neither
has a usable Windows build. AmberTools has no win-64 conda package at all,
and that single fact blocks the entire normal toolchain — including
`openmmforcefields`, which declares a hard dependency on it even though the
part we need does not use it.

So this pipeline uses OpenMM instead. Protein parameters come from ff14SB,
which ships inside OpenMM. Ligand parameters come from OpenFF Sage through
SMIRNOFF, which needs no AmberTools. It runs on CUDA, and on a consumer GPU
it does about 330 nanoseconds a day for these systems."

Show the install, including the two workarounds:

```powershell
conda env create -f md\environment.yml
conda activate mdaba
pip install --no-deps "https://github.com/openmm/openmmforcefields/archive/refs/tags/0.14.2.tar.gz"
```

> **Record this failure.** On this machine, conda-forge resolved an
> MKL-linked numpy whose `linalg.svd` aborts the process with `0xc06d007f`.
> PDBFixer calls svd for every rebuilt side-chain atom, so receptor
> preparation died with **no Python traceback at all** — the interpreter just
> vanished. Show it happening, then show the fix:
> ```powershell
> conda install -n mdaba -c conda-forge "libblas=*=*openblas"
> ```
> "A silent process death is a dependency problem until proven otherwise."

---

## 3. Rebuilding the receptor (6:00–10:00)

```powershell
python md\MD4_prepare_systems.py --receptors PYR1_3K3K2_DOCK
```

Walk through what `prepare_receptor` does:

1. `.pdbqt` → `.pdb`: truncate at column 66 and recover the element from the
   AutoDock atom type.
2. **Drop non-standard residues.** Show the report:
   ```json
   "dropped_residues": {"UNK": 83}
   ```
   "That is PYL3 4DSC. Eighty-three unidentified residues that were in the
   receptor the whole time we were docking against it."
3. PDBFixer: rebuild missing heavy atoms, add hydrogens at pH 7.4.
4. Write `<receptor>_prep.json` recording every repair.

"The point of that JSON file is that in six months someone will ask why a
number looks odd, and you will be able to answer."

---

## 4. Rebuilding the ligand — the interesting part (10:00–17:00)

"A `.pdbqt` pose has correct heavy-atom coordinates and nothing else. No bond
orders, no formal charges, no hydrogens, no CONECT records. If you load it
directly you get a chemically wrong molecule with the right shape."

The three-step reconstruction:

**Step 1 — chemistry from SMILES, geometry from the pose.** Parse the vendor
or ZINC SMILES to get the real molecule. Embed it in 3-D. Read the pose's
heavy atoms. Match the two with a maximum-common-substructure search, then
**copy the pose coordinates onto the matched atoms**.

> **Record the bug we had here.** The original code used
> `AllChem.AlignMol`, a rigid-body superposition. A rigid body cannot
> reproduce the pose's torsions, so every ligand went into MD with 1–3 Å of
> error — a conformer the docking never generated. Show the old output:
> ```
> pose-alignment RMSD 2.436 A over 22 atoms
> ```
> and the new:
> ```
> pose fidelity RMSD 0.000 A over 22 matched heavy atoms
> ```
> "Same molecule, same pose, same script. The difference is `SetAtomPosition`
> instead of `AlignMol`, plus a constrained minimisation to place the
> hydrogens."

**Step 2 — protonation at pH 7.4.** Vendor SMILES are written neutral.

```
- deprotonated 1 x carboxylic acid (pH 7.4)
- protonated 1 x aliphatic amine (pH 7.4)
```

"ABA's carboxylate has a pKa around 4.8, so at pH 7.4 it is more than 99.5%
ionised. The entire activation mechanism is that anion reaching Lys59. If you
simulate the neutral acid you have deleted the interaction you are trying to
measure — and nothing will warn you, because the simulation runs perfectly."

**Step 3 — merge.** Receptor plus ligand into one topology, ligand as residue
`LIG` in its own chain so `resname LIG` selects it unambiguously later.

Show a finished `spec.json` and point out that the `notes` list is the audit
trail for that one system.

---

## 5. Looking at what you built (17:00–20:00)

Do not skip this.

```
open Molecular_Dynamics/systems/CFABMN0888__PYR1_3K3K2_DOCK/complex.pdb
sel :LIG
show sel atoms
sel zone :LIG 5 extend true
show sel atoms
```

Check: ligand in the pocket; hydrogens present on both protein and ligand;
carboxylate drawn as `C(=O)O-`; no atoms overlapping; the acid oxygens
pointing toward a lysine NZ.

---

## 6. Recap (20:00–22:00)

- [ ] `mdaba` environment created, `openmmforcefields` side-loaded, svd tested
- [ ] receptors rebuilt, `_prep.json` reviewed for dropped residues
- [ ] ligands reconstructed, **pose fidelity 0.000 Å** in the notes
- [ ] protonation notes present and sensible for each compound
- [ ] at least one complex opened and eyeballed in ChimeraX

"Next: actually running it, and getting a binding energy out."
