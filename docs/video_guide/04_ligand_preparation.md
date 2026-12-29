# Episode 4 — Ligands: ZINC tranches, filtering, and the file-format minefield

**Target length** 20 minutes · **Deliverable** a ligand folder ready to dock

---

## 1. Where the molecules come from (0:00–3:00)

ZINC (zinc.docking.org) is a free catalogue of commercially available
compounds, pre-built in 3-D and already protonated. It is organised into
**tranches** — a grid indexed by molecular weight and logP. The six-letter
codes all over this project (`BDABMN`, `CFABMN`, …) are tranche names, and the
first two letters encode the MW and logP bin.

Pick tranches, do not download everything:

- **MW**: 250–350 Da. ABA is 264 Da; quinabactin is 374 Da. Below 250 there is
  not enough molecule to fill the pocket; above ~400 uptake suffers.
- **logP**: roughly 1–4. It has to cross a seed coat and stay in water.
- **Reactivity / availability**: "standard" reactivity, "in-stock" or
  "wait OK" availability.

Show the ZINC tranche browser and the download-script option. Mention the file
sizes out loud — this is where disks fill up.

---

## 2. Filter before you dock, not after (3:00–7:00)

"This is the ordering mistake that cost this project the most CPU time.
Docking is the expensive step. Every filter you can apply on a SMILES string
is effectively free. Do all of them first."

Order of operations:

1. **Molecular statistics** — MW, logP, rotatable bonds, HBD/HBA, charge.
   (SOP: *2 Filter by molecular statistics*.)
2. **Price** — upload SMILES to Chemspace/MolPort, keep what is quotable at a
   sane price. (SOP: *3 Filter by cost efficiency*.) Episode 8 covers this.
3. **Only then** dock.

Show the actual numbers from this project's cascade so the saving is concrete:
33,508 compounds entered sweep 1; 539 reached the final 13-receptor sweep.
If the 13-receptor sweep had been run on the full set it would have been
roughly sixty times the compute for the same answer.

---

## 3. The file-format minefield (7:00–15:00)

Demonstrate each problem live, with the fix.

### 3a. One file, many models

ZINC `.pdbqt` downloads bundle many conformers per file, and multi-model
files confuse the cache. Split them:

```powershell
python extract_poses.py dock\ligandsh1 dock\ligandsh2
python rename_subsequent_poses.py dock\ligandsh2 dock\ligandsh3
```

"The second script also removes duplicates. Takes about ten seconds."

### 3b. Bracketed-atom SMILES

Convert a `.pdbqt` back to SMILES and show what comes out:

```powershell
obabel ligand.pdbqt -osmi
```

```
[C]C1=[C]C2=C([C]=[C]1)NC(=O)C1=[C]N=N[C]21
```

"Every atom is in square brackets. In SMILES, brackets mean *exactly the
hydrogens written here* — and none are written. So this parses as a
poly-radical. Paste it into Chemspace and you get zero hits. Paste a thousand
of them and you conclude, wrongly, that none of your compounds are for sale."

Fix:

```powershell
python clean_smiles.py --input dock\bigsmileslist.txt
```

> **Record this one carefully.** In our own data this bug silently removed
> **22% of the hit list** from the final analysis, because the affected
> compounds had no resolvable structure and were dropped from every
> descriptor and pharmacophore calculation. It was only caught in December
> 2026. The repaired list has 114 gate-passing candidates where the broken one
> had 39. The bug was a regular expression that handled `[C]` but not `[NH]`.

### 3c. Upload chunking

Vendor portals cap batch size. Chunk:

```powershell
python chunk_smiles.py            # 10,000 per chunk, for MolPort
python chunk_smiles.py -c 100000  # 100,000, works for Chemspace
```

### 3d. Too many files in one folder

"Do not open a folder with 100,000 files in VS Code. It will hang and then
crash. Keep working sets outside the workspace, or in an ignored folder."

---

## 4. Naming, and why it keeps biting (15:00–18:00)

Show the four naming conventions that exist in this project's own data for
one compound:

```
BDABMN.xaa_1686            score tables, final sweep
BDABMN.xaa_1686_model0     vendor pricing tables
BDABMN.xaa_model_1686      score tables, run 3 sweep 1 (pose-extracted)
BDABMN1686                 molecular-dynamics folders
```

"These are the same molecule. Any join between two of these tables that does
not normalise first will silently return nothing. That is exactly what
happened to the hERG anti-target data: 33,508 off-target scores sat unused for
a year because the join key had `model_` in it."

Show the single function that fixes it, in `analysis/aba_triage.py`:

```python
LIGAND_KEY = re.compile(r"^([A-Z]{6})\.xaa_(?:model_)?(\d+)")
```

Lesson to state out loud: when you rename files in a pipeline, write the
normaliser the same day.

---

## 5. Recap (18:00–20:00)

- [ ] tranches chosen on MW and logP, not downloaded wholesale
- [ ] statistics and price filters applied *before* docking
- [ ] multi-model files split and deduplicated
- [ ] SMILES bracket-repaired and verified to parse
- [ ] chunked for vendor upload
- [ ] one naming convention, or one normaliser
- [ ] files in `dock/ligands/`, comparison ligand in `dock/comparison_ligands/`
