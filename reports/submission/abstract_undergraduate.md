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

Plants survive drought by making abscisic acid, a hormone that closes the pores in
their leaves and conserves water. Spraying the hormone on crops would be useful,
but it breaks down in sunlight within hours and costs far too much to use on a
field. The goal of this project was to find cheap, stable synthetic molecules that
the plant's hormone receptor would accept in its place.

Using the University's computing resources and a consumer graphics card, I
screened commercially available chemical libraries against thirteen experimentally
determined structures of the receptor — roughly 179,000 individual calculations —
and then simulated the most promising complexes in motion.

The most important result was not the one I expected. The standard way to rank
such results is by predicted binding strength, and I found that this ranking was
meaningless here: all of the top compounds fell within the method's own margin of
error. Worse, 62% of them lacked the specific chemical group the receptor requires
to switch on, so they could never have worked regardless of their score. Filtering
on that requirement instead left 114 candidates, eight of which can be purchased
today — about $5,000 buys a gram of each.

The simulations then tested the filter itself. Of eight compounds it predicted
would grip the receptor's key anchor point, five did so in simulation; of ten it
predicted would not, none did. One candidate, available for $1,150 per gram, held
that grip for 99% of the simulation and scored far better than anything else
tried.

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
