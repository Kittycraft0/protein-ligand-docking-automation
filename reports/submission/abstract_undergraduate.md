# Undergraduate symposium abstract

Target: Universities of Wisconsin Symposium for Undergraduate Research, Scholarly
and Creative Activity, or a campus research day. Written for a mixed audience —
the judges will not all be chemists. Assumed limit 200 words; **verify.**

---

## Title

**Finding cheap, stable substitutes for a plant drought hormone — and finding out
why the usual computational method was ranking the wrong molecules**

### Alternatives

- *Computer-designed molecules that could help crops survive drought*
- *Why 62% of our best computational "hits" could never have worked*

---

## Abstract (198 words)

Plants survive drought by making abscisic acid, a hormone that closes the pores
in their leaves. Spraying it on crops would help, but it breaks down in sunlight
within hours and costs far too much for field use. This project searched for
cheap, stable substitutes the receptor would accept.

I screened commercial chemical libraries against thirteen experimental
structures of the receptor - roughly 179,000 calculations - then simulated the
most promising complexes in motion.

The most important result was not the one I expected. The standard ranking is by
predicted binding strength, and here it was meaningless: every top compound fell
inside the method's own margin of error. Worse, 62% lacked the chemical group
the receptor needs to switch on, so they could never have worked whatever their
score. Filtering on that requirement instead left 114 candidates, eight
purchasable today at about $5,000 for a gram of each.

Thirty-seven simulations tested the filter itself. Of 24 compounds it predicted
would grip the receptor's anchor point, 16 did; of 13 it predicted would not,
none did. The filter's score tracked how tightly each gripped; the ranking it
replaced did not.

No compound has yet been tested in a plant.

---

## Plain-language summary (for a programme or press blurb, 75 words)

Crops wilt in drought because they run out of a hormone that tells their leaves to
conserve water. That hormone is too expensive and too fragile to spray on a field.
This project searched chemical catalogues by computer for cheap, durable
substitutes — and discovered along the way that the standard ranking method was
promoting molecules that could not possibly work. A corrected method produced 114
candidates, eight of them purchasable today.

---

## Likely judge questions, and honest answers

**"Have you tested any of these?"**
No. Everything is a prediction. The next step is a UV-stability HPLC run, then an
*Arabidopsis* seed-germination assay — about $5,100 of compound and a few weeks.

**"How confident are you in the predictions?"**
Not very, in the potency numbers — I show in the work that they are inside the
method's error, which is why I don't rank on them. More confident in the mechanism
filter, because it encodes a structural fact that holds in every solved
receptor–agonist structure, not a computed estimate.

**"Why did you find the bug in the previous analysis?"**
Because the anchor-group count looked implausibly low. Chasing it turned up a
pattern-matching error that had silently dropped 22% of the compounds from the
analysis entirely. The corrected run changed the top of the ranking completely.

**"What would you do with more compute?"**
Ensemble docking — dock against many receptor conformations rather than one
crystal snapshot. The receptor's gate is explicitly a moving part, and holding it
fixed is the largest approximation in the whole pipeline.
