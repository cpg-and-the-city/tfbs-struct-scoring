# Member 3 presentation: short design


**Date:** 2026-12-01 · **Owner:** Kirti (Member 3) · **Status:** awaiting approval

## Intent and why

An 8-minute talk on Member 3's contribution to the Farrel et al. 2016 reproduction: the
energy terms (ProFlex hydrogen bonds and methyl burial) and, above all, **what we
tested through the pipeline**. The talk is not a tour of the code; it is the case that the
implementation choices were checked, and that two of those checks changed what the project can
claim.

## Goals

- Explain why the Part 2 pilot structures were chosen, up front.
- Carry the implementation at the level of "what it does and why", not function names.
- Land four tested results: Amber ≈ Chimera but ~60× faster; that speed/consistency is what
  makes Part 2 possible; the strand comparison depends on the model and starting geometry; and
  re-minimization shows the fixed pose was hiding real base-specific signal (1 build → 5).
- Say what a score means, in both units, before any number is shown.

## Non-goals

- Members 1, 2, 4, 5 work beyond one line of context each.
- The π term, the KL/pseudocount decisions, the strand-mapping question.
- Live caveating of 1IC8 position 7 (backup slide only).

## Anti-goals

- Claiming the project reproduces Farrel's scoring function. It implements 2 of 3 terms, one a
  stand-in.
- Describe methyl burial as an area in Å². Decoys serve as geometry controls.

## Constraints

- 8 minutes. ~10 content slides, backups after.
- Use the committed CSVs corresponding to the coordinate preparation shown.
- Output is a `.pptx` file so it can be merged into the team deck.
- Figures are reused from `docs/figures/` as-is.

## Approaches considered

1. **Chronological** — what I built, in order. Rejected: spends the first half on setup, and
   the two findings that matter land in the last 90 seconds.
2. **Two-threads** (chosen) — the pipeline and its validation as the spine, with Part 1
   (clashes/re-minimization) and Part 2 (methylation) as two threads off it. Chosen because
   both of the talk's real findings are *tests that changed a conclusion*, and this puts them
   in parallel positions rather than making one a footnote on the other.
3. **Findings-first** — lead with the 1→5 result, then explain. Rejected: the audience needs
   "what is a score" and "why these structures" before 1→5 means anything.

## Slide plan

| # | Slide | Figure |
|---|---|---|
| 1 | The question; my piece = the energy terms | — |
| 2 | Why these structures: 1B8I/1IC8 (Farrel's); 5EF6 primary, 5EGO secondary | — |
| 3 | The pipeline, end to end | — |
| 4 | Tested: Amber vs the paper's Chimera 1.8, 8 conditions | `preparations.png` |
| 5 | Why that choice makes Part 2 possible (one 5mC parameter set) | — |
| 6 | Benchmark and methyl burial units | — |
| 7 | Strand ranking by starting crystal | `part2_models.png` |
| 8 | The clash problem: 24 of 50 builds overlap, up to +103 | `clash_audit.png` |
| 9 | Tested: re-minimize → 1 build becomes 5 | `score_comparisons.png` |
| 10 | What this means, and what we do not claim | — |
| B1–B3 | 1IC8 pos 7; the relaxed decoy D34 result; noise floor table | — |

## Calls I made (not yours yet — flag anything you disagree with)

- **Audience: mixed room.** Slides 1–2 assume the audience knows what a TF and a motif are but
  not Farrel's specifics. Two slides of setup, no more.
- Use the matched-start contrasts for the HOXB13 slide.
- **Position 7 is cut from slide 9** and kept as backup B1.
- Speaker notes on every slide, with the numbers written out so they are not read off the figure.

## Left to the builder

Visual styling, exact wording, and how the pipeline diagram on slide 3 is drawn.
