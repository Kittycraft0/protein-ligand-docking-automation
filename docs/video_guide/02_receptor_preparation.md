# Episode 2 — Receptors: from a PDB ID to a clean `.pdbqt`

**Target length** 18 minutes · **Deliverable** one prepared receptor
**Prerequisite** ChimeraX and Open Babel installed

---

## Why this episode is longer than it looks (0:00–1:30)

"Receptor preparation is where most silent failures in this project came from.
Two of our thirteen structures were docked against for months while they still
contained unidentified residues, and one of them still had an unknown ligand
sitting in the binding site. Nothing crashed. The numbers just quietly meant
something other than what we thought."

Show the evidence on screen:

```powershell
# count residue types in a prepared receptor
Select-String -Path dock\proteins\PYL5_4JDL2_DOCK.pdbqt -Pattern "^ATOM" |
  ForEach-Object { $_.Line.Substring(17,3) } | Group-Object | Sort-Object Count -Descending
```

Point at the `UNK` and `UNL` rows. "`UNK` means the crystallographer saw
density and could not tell you what amino acid it was. `UNL` means they saw a
ligand and could not identify it. Neither belongs in a docking receptor."

---

## 1. Choosing the structure (1:30–4:00)

On rcsb.org, search the receptor name. For each candidate structure check:

| check | where | what you want |
| --- | --- | --- |
| resolution | header | better than ~2.5 Å |
| the native ligand is present | Ligands panel | ABA, or a known agonist |
| the biological assembly | Structure Summary | match the functional state (PYR1 is a homodimer) |
| missing residues | Sequence view, grey blocks | none inside or next to the pocket |
| modified residues | Ligands panel | note any MSE (selenomethionine) |

Our panel and why:

```
PYR1   3K3K, 3QN1          canonical receptor, ABA-bound and alternate conformer
PYL1   3JRS (3 sites)      ternary complex with HAB1 - shows the activated state
PYL2   3KDI, 4LG5/A/B      ABA- and agonist-bound
PYL3   4DS8, 4DSC (2)      ABA-bound and ternary
PYL5   4JDL                ABA-bound
```

---

## 2. Cleaning in ChimeraX (4:00–11:00)

Type each command, wait for the render, then explain it. Do not paste a block.

```
open 3K3K
```
Rotate. Point out the two protein chains, the ABA molecules, the waters, and
the crystallisation additives.

```
rainbow chains
```
"Now you can see what is actually a separate molecule and what is one chain."

Delete what should not be there, in this order:

```
del solvent
```
"Waters go first. Vina has no water model, so any water you leave behind is
treated as part of the rigid receptor and will block the pocket."

```
sel ligand
```
**Stop here and look at the selection before deleting anything.** Show the
selection highlighted and confirm it is the native ligand and only the native
ligand. Show the failure mode too: a structure where `ligand` also catches a
buffer molecule.

```
del sel
```

Then remove any protein chains you do not want, by chain id:

```
del /C,D
```

> **Trap to record.** Show someone running `select zone ligand 20 extend true`
> followed by `del ~sel` to "trim the protein to the pocket". The receptor
> comes out with cut backbone and dangling valences and Open Babel will
> happily convert it anyway. Say explicitly: do not do this.

Now add hydrogens and charges:

```
dockprep
```
Walk through the dialog: add hydrogens, add charges, incomplete side chains →
replace using Dunbrack rotamer library. Explain that `dockprep` is doing
roughly what PDBFixer does later in the MD stage, which is why the two agree.

Save:

```
save C:/demo/PYR1_3K3K2_DOCK.pdb
```

---

## 3. Converting to `.pdbqt` (11:00–14:30)

In a terminal, in the folder with the PDB:

```powershell
obabel PYR1_3K3K2_DOCK.pdb -O PYR1_3K3K2_DOCK.pdbqt -xr -p 7.4 --partialcharge eem
```

Explain each flag on screen:

- `-xr` — rigid receptor; omit it and Open Babel writes a flexible-residue
  file that Vina will reject.
- `-p 7.4` — protonate for pH 7.4. Matters: Asp/Glu deprotonated, Lys/Arg
  protonated. The pocket lysine must be `+1` or the salt bridge we care about
  cannot form.
- `--partialcharge eem` — assign partial charges.

Then verify, always:

```powershell
(Select-String -Path PYR1_3K3K2_DOCK.pdbqt -Pattern "^ATOM").Count
Select-String -Path PYR1_3K3K2_DOCK.pdbqt -Pattern "^ATOM" |
  ForEach-Object { $_.Line.Substring(17,3) } | Sort-Object -Unique
```

"If anything other than the twenty standard residue names comes back, go
clean it again. This one check would have saved this project several months."

---

## 4. Metals and selenium (14:30–16:30)

If the structure has Zn, Mg, Fe or MSE, Open Babel's atom typing gets it
wrong and Vina will either refuse the file or treat the metal as carbon.
Point viewers at the protocol we use:
<https://eagonlab.github.io/Protein_PDBQT_Protocol.pdf>, and show the
`checkAtomTypesInCache.py` and `restoreatomsfrombackup.py` helpers in the
repository that patch the atom-type column back.

None of our five PYR/PYL receptors has a metal, so this is a reference section,
not a demonstration.

---

## 5. Recap (16:30–18:00)

Checklist on one slide:

- [ ] resolution and biological assembly checked
- [ ] solvent deleted
- [ ] native ligand selected visually, then deleted
- [ ] unwanted chains deleted
- [ ] **no `UNK`, `UNL` or non-standard residues remain**
- [ ] `dockprep` run
- [ ] converted with `-xr -p 7.4`
- [ ] residue-name check passed
- [ ] file placed in `dock/proteins/`

"You can now turn any PDB entry into a receptor this pipeline will accept.
Next episode: telling Vina where the pocket is."
