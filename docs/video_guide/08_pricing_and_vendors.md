# Episode 8 — Price and vendor data: the step that decides whether any of this is usable

**Target length** 14 minutes · **Deliverable** a merged pricing table

---

## 1. Why price is a scientific filter here, not an afterthought (0:00–2:30)

"ABA costs roughly $100–300 a gram. A seed-treatment experiment on a field
plot needs grams. If the molecule we find costs more than ABA, we have
discovered nothing useful — we have found an expensive way to be expensive.

So price is not a procurement detail at the end. It is a screening criterion,
and in this pipeline it is applied *before* the heavy docking sweeps."

---

## 2. Getting quotes (2:30–6:30)

Three sources, each with its own quirks:

| source | strength | quirk |
| --- | --- | --- |
| **Chemspace** | huge aggregated catalogue, accepts ~100k SMILES per upload | prices are indicative |
| **MolPort** | real supplier quotes | ~10k SMILES per upload |
| **eMolecules** | good for building blocks | different ID scheme |

Workflow on screen:

```powershell
python .\zinc_id_ligands_to_smiles.py --input dock\ligands --output dock\bigsmileslist.txt
python clean_smiles.py                    # bracket repair - episode 4
python chunk_smiles.py -c 100000          # Chemspace
python chunk_smiles.py -c 10000           # MolPort
```

Then upload each chunk, wait, and download the CSV/XLS result.

**Put ABA in the SMILES list.** "Then the price filter has a built-in
reference: anything more expensive than the molecule you are trying to
replace can be discarded immediately, and you can see on the same table
whether your cut-off is sane."

---

## 3. Merging (6:30–9:30)

```powershell
python pricingfinder\merge_pricing_unculled.py
```

Show the output schema and what each column is for:

```
Source, Vendor_Name, Ligand_SMILES, Original_ID, Vendor_ID,
Pack_Size, Price_USD, Price_Per_Gram
```

"`_UNCULLED` keeps every quote. The culled version keeps one per compound.
Keep the unculled one — the number of independent vendors quoting a compound
is itself information about whether it really exists."

---

## 4. The $/g trap (9:30–12:30)

**This is the content of the episode.** Show a real row:

```
TimTec, LLC (back-ordered)   1 mg   $60.00   ->   $60,000 per gram
```

"Sixty thousand dollars a gram. That is not a price, it is a unit conversion.
Someone sells one milligram for sixty dollars as a research sample, and
dividing gives a per-gram number that no one would ever charge for a gram and
no one could ever supply.

If you sort your candidate list by `Price_Per_Gram`, rows like this sink to
the bottom and compounds that are genuinely cheap at scale do not necessarily
float to the top, because a compound quoted only at 10 mg looks worse than
one quoted at 500 g even when the real synthesis cost is identical."

The fix, which is in `analysis/aba_triage.py`:

```python
def pack_size_grams(text): ...   # '500 g' -> 500.0, '250 mg' -> 0.25
```

Two numbers are then carried per compound:

- `price_per_gram_usd` — cheapest quote at any pack size; fine for buying
  10 mg to run a first germination assay.
- `price_per_gram_gramscale_usd` — cheapest quote at ≥ 0.1 g; the only one
  that means anything for a field experiment.

Only the second feeds the affordability term in the promise score. Show a
candidate whose ranking changes between the two.

Also flag "back-ordered" and "make-on-demand" in the vendor name: those are
not stock.

---

## 5. When nothing is quoted: retrosynthesis (12:30–14:00)

Show the existing project outputs — the retrosynthesis PNGs in
`report-12-12-2025/`, generated from SciFinder.

"About two thirds of our top candidates have no vendor quote at all. That is
not a dead end; ZINC compounds are mostly 'make-on-demand'. Draw the molecule
in SciFinder, run a retrosynthesis, and record the per-gram cost and the
yield. Our best numbers from that route were around $0.09–0.29 per gram at
yields of 7–71%, which is two to three orders of magnitude cheaper than ABA —
but note the yields, because 7% at $0.20 a gram is not the same proposition as
71% at $0.09."

State the caveat on camera: these are *estimated* costs from a predicted
route, not quotes. Label them that way in every report.
