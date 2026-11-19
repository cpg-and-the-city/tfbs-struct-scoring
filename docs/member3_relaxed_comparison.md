# Comparison: minimizing every substituted structure

**Summary:** if each substituted structure is briefly minimized (a deviation from the paper), every
atom overlap disappears and the two huge outliers shrink from about +100 to about +10 kcal/mol. The
ranking of the other substitutions changes only modestly. The main result stays the paper's protocol;
this set is a robustness check Member 4 can use.

← [Overview](member3_overview.md) · Data: `results/member3/relaxed/` · Run: `make relax score-relaxed`
(needs AmberTools)

![Score comparisons](figures/score_comparisons.png)

*Panel A: each dot is one substitution. Points on the dotted line score the same either way. The four
labelled outliers are clash builds; minimization pulls them down toward the rest.*

## What was done
- Every build, native included, goes through the same Amber setup and 100 + 100 minimization steps as
  Member 2's templates.
- Only the 8 bp window, protein residues within 6 Å of it, and all hydrogens may move. Everything else
  is held in place, so differences come from the substitution and not from overall drift.

## Results

| | 1B8I (Ubx) | 1IC8 (HNF1α) |
|---|---|---|
| Rank agreement with the main scores (24 substitutions) | 0.87 | 0.75 |
| Largest substitution penalty, main → minimized | +103 → +14 | +86 → +5 |
| Native total, main → minimized | −25.4 → −25.2 | −21.9 → −18.8 |
| Structures flagged `clash`, main → minimized | 13 → 0 | 11 → 0 |

Key contacts after minimization: Arg258 → G20 stays strong (−11.0 → −10.5). Lys273 → G304 is
unchanged (−1.1). Asn270 → A416 weakens (−10.2 → −5.4).

## Takeaways
1. The overlaps mainly inflate a few penalties; the overall pattern of which positions matter holds.
2. Member 4 can build motifs from both sets. If the 1IC8 motif changes a lot, report it as a limitation.
3. Keep the paper's protocol as the main result. Longer minimization makes structures drift (see
   [minimization length](member3_chimera_comparison.md)), so heavier relaxation is not automatically better.
