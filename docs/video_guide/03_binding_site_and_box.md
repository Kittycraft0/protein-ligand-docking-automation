# Episode 3 — Finding the binding site and setting the docking box

**Target length** 14 minutes · **Deliverable** `dock/config/config_<receptor>.txt`
**Prerequisite** episode 2

---

## 1. Why the box matters more than the settings (0:00–2:00)

"Vina searches inside a box you draw. Everything outside it does not exist.
Draw it too small and you clip the pocket, and the best pose cannot be found.
Draw it too large and the search space explodes: exhaustiveness is a fixed
budget, so a bigger box means a thinner search and noisier scores. Worse, a
large box lets ligands find surface grooves that have nothing to do with the
signalling pocket, and those often score *better* than the real site because
they are shallow and easy to fill."

Rule of thumb for this project: the box should enclose the native ligand plus
about 7–8 Å of clearance on every side, which is roughly a 20 Å cube for the
PYR/PYL START-domain pocket.

---

## 2. The easy case: a structure with the native ligand (2:00–7:00)

This is why we chose ABA-bound structures.

```
close session
open 3K3K
sel ligand
```

Confirm visually that only ABA is selected.

```
measure center sel
```

Read out the centre in the log. Then run the repository's helper:

```
runscript "D:/Users/iwbmo/Desktop/work/dockingprogram/protein-ligand-docking-automation/get_bbox.py"
```

Explain what it did: it took the selected atoms, computed the axis-aligned
bounding box, and drew **two** wireframes — a gold **tight** box that just
encloses the ligand and a cyan **buffered** box with 15 Å added to each
dimension. It also printed both sets of `center_*` / `size_*` values.

> *On screen: rotate to show the gold box hugging ABA inside the cyan box,
> with the cyan box's faces sitting just outside the pocket mouth.*

Use the buffered numbers. Paste into `dock/config/config_PYR1_3K3K2_DOCK.txt`:

```
# 6/26/2025
center_x = 10.054
center_y = 13.700
center_z = 30.486
size_x = 19.734
size_y = 19.879
size_z = 23.690
```

Point out that `dock.py` writes this file as a template on first run, so you
are filling in a stub, not creating a file from nothing.

---

## 3. The hard case: no native ligand (7:00–11:00)

Two options, in order of preference.

**Option A — borrow the site from a homologue.** Align the apo structure onto
a liganded paralogue, then use the aligned ligand's box:

```
open 3QN1
open 3K3K
matchmaker #2 to #1
sel #2 & ligand
runscript ".../get_bbox.py"
```

"The receptors in this family superpose to well under 1 Å over the START
domain, so the pocket location transfers cleanly. This is strictly better
than guessing."

**Option B — dock the native ligand back in a large box, then shrink.** Run a
single docking of ABA in a 30 Å box, take the top pose, select it, and run
`get_bbox.py` on that. Mention that this is what the SOP calls "docking the
original molecule and then running my script to get the docking site as the
bonding site of the original molecule".

Warn about the failure mode: if the large-box run puts ABA on the surface
instead of in the pocket, you have just defined the wrong site. Always look at
the pose before you trust it.

---

## 4. Multi-site structures (11:00–13:00)

Explain the `-1`, `-2`, `-3` suffixes in our receptor names: `3JRS` has three
copies of the complex in the asymmetric unit, and we treat each as a separate
receptor with its own box. They are not duplicates — side-chain rotamers and
loop positions differ, and in practice the three sites of 3JRS do not give
identical scores. That spread is a free estimate of how much of our signal is
crystallographic noise, which is why episode 6 uses it that way.

---

## 5. Recap (13:00–14:00)

- [ ] native ligand selected and visually confirmed
- [ ] `get_bbox.py` run, buffered box used
- [ ] box visually checked: it encloses the pocket, not the whole protein
- [ ] values pasted into `dock/config/config_<receptor>.txt`
- [ ] one config file per receptor structure, including each site of a
      multi-copy structure

"Next: getting the ligands, which is where the file formats start fighting
you."
