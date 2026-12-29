# Submission package

Ready-to-send versions of this work for four venue types, plus the venue notes
behind each one. Everything here is derived from
[`../ABA_analogue_screening_report.md`](../ABA_analogue_screening_report.md); if
that report changes, regenerate these.

| File | What it is | Use it for |
|---|---|---|
| [`abstract_conference.md`](abstract_conference.md) | 250-word structured abstract + 50-word short version + title variants | ASPB Plant Biology, ACS AGRO, departmental seminars |
| [`abstract_undergraduate.md`](abstract_undergraduate.md) | 198-word plain-language abstract + 72-word blurb + judge Q&A | UW System Symposium, campus research day, scholarship applications |
| [`poster_outline.md`](poster_outline.md) | Panel-by-panel 48×36″ poster layout with the figure and text for each panel | Any poster session |
| [`preprint_cover_letter.md`](preprint_cover_letter.md) | Cover letter and submission metadata | bioRxiv / ChemRxiv preprint, or a journal |
| [`venues.md`](venues.md) | Candidate venues with what is known about dates and scope | Deciding where to send it |

## The one thing to get right

Every version here leads with the methodological finding — that docking score
could not rank this set and a mechanism filter could — rather than with
"we found promising compounds." That is deliberate. The potency result is
marginal (−0.28 kcal/mol at best, inside the error bar) and a reviewer will find
that in thirty seconds. The mechanism result is solid, transferable, and is the
reason the work is worth presenting. Lead with the part that survives scrutiny.

## Before you submit anything

Run this first:

```
python analysis/check_consistency.py
```

It recomputes the headline numbers from the CSVs and flags any document that
disagrees, checks every declared word count against the actual text, and checks
that no link is broken. It exists because the purchasable-compound count was
wrong in six documents at once, and the word counts on both abstracts were wrong
by more than twenty per cent, and nothing noticed.


- [ ] Confirm the venue's current word limit and abstract structure — the limits
      assumed here (250 words for ASPB-style, 200 for the UW Symposium) are the
      common ones, not verified against this year's form. **The word counts in
      these files are exact**, counted programmatically with markdown emphasis
      stripped; if you edit the text, re-count rather than trusting the heading.
- [ ] Confirm the deadline on the venue's own page. Deadlines move.
- [ ] Add co-authors and the faculty advisor, and get their sign-off.
- [ ] Decide whether to disclose the repository URL in the abstract. It is public
      and MIT-licensed, so there is no barrier, but some venues strip URLs.
- [ ] Do not describe any compound as making plants *grow* better. An ABA agonist
      suppresses growth under good conditions; the claim is drought *survival*.
      See §0 of [`../validation_protocol.md`](../validation_protocol.md) and §4.4
      of the report.
- [ ] Keep the "nothing has been tested in a plant" sentence. Removing it would
      misrepresent the work, and a reviewer who discovers the omission will
      distrust everything else.
