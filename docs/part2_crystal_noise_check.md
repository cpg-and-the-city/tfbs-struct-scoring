# The four-copies test: is the whole-complex flip crystal noise?

**Flag (Member 3).** Our Part 2 unmethylated state is the methylated crystal with the methyl
groups deleted, so the geometry is still the one the methyl shaped. Scoring the *actual*
unmethylated crystal (5EDN) instead of the stripped 5EF6 flipped the whole-complex score from
favouring methylated DNA to favouring unmethylated DNA.

**Question.** Is that flip a methylation effect, or is it the ordinary disagreement between two
different crystals?

## Design

Both 5EF6 (methylated) and 5EDN (unmethylated) contain **four** independent copies of the
HOXB13-DNA complex in the asymmetric unit (protein/DNA chain pairs A, B, G, J). Within one
crystal the methylation state is identical by definition, so any spread across its four copies is
pure measurement-and-modelling noise: packing, refinement, resolution, local disorder. That gives
a noise floor the between-crystal difference can be judged against.

Eight complexes were run through the unmodified pipeline (`fetch → contacts → prepare`) in a clean
clone, then scored with the main ProFlex scorer by `scripts/fourcopy_noise.py`. Every score is in
the tables below; the run's outputs are not committed (see *Reproduce* at the end).

## Result

| | copies (kcal/mol) | mean | sd | range |
|---|---|---|---|---|
| **hb_total** 5EF6 (methylated) | -31.82, -29.09, -27.66, -31.01 | -29.90 | 1.88 | 4.17 |
| **hb_total** 5EDN (unmethylated) | -24.77, -14.09, -22.10, -22.70 | -20.91 | 4.69 | **10.68** |
| **hb_base** 5EF6 | -9.11, -7.81, -10.63, -9.65 | -9.30 | 1.17 | 2.82 |
| **hb_base** 5EDN | -4.44, -4.43, 0.00, -10.72 | -4.90 | 4.41 | **10.72** |

Between-crystal difference of means: **-8.98** on `hb_total`, **-4.40** on `hb_base`.

Judged against the within-crystal spread:

| | `hb_total` | `hb_base` |
|---|---|---|
| mean pairwise difference, same crystal | 3.92 | 3.43 |
| mean pairwise difference, across crystals | 8.98 | 5.11 |
| largest difference between two copies of the *same* structure | 10.68 | 10.72 |
| Welch t-test on the two groups (n = 4 each) | t = -3.55, df 3.9, **p = 0.024** | t = -1.93, df 3.4, **p = 0.138** |

**What this does and does not establish.**

- On the base-contacting subset — the part that actually reads sequence, and the part Part 2 is
  about — the between-crystal difference is **not resolvable** against copy-to-copy variation
  (p = 0.14). Two copies of the same 5EDN crystal differ by up to 10.72 while the crystals differ
  by 4.40. One 5EDN copy registers no base-contacting hydrogen bond at all (chain G, 0.00) while
  another registers -10.72.
- On `hb_total` the two groups **do** separate (p = 0.024, and every copy's nearest neighbour is a
  sibling). The crystals genuinely score differently. **But that difference is not attributable to
  methylation**, because the comparison is uncontrolled: the two crystals differ in oligonucleotide
  length, in how many base pairs the protein contacts, and in resolution. A confounded difference
  being statistically detectable makes it worse, not better - it means the confounds are large
  enough to produce a confident wrong answer.
- The 5EDN group is 2.5x as variable as the 5EF6 group (sd 4.69 vs 1.88), consistent with its lower
  resolution. The noisier structure is the one on the "unmethylated looks better" side.

So the accurate statement is **not** "the noise is bigger than the signal" everywhere. It is: the
cross-crystal comparison is confounded by construction, and on the base contacts it additionally
fails to clear the replicate floor.

## Conclusion

The flip is **not** evidence about methylation. A whole-complex ProFlex score is not comparable
across crystals, for three reasons that stack:

1. **Copy-to-copy noise.** Measured above. On the base-contacting subset it alone sinks the
   comparison; on `hb_total` it does not, but it is large enough that four copies are needed just to
   see a difference, and a single copy per crystal - which is what the flagged comparison used -
   could land anywhere in a 10 kcal/mol window.
2. **Different oligonucleotide constructs.** 5EDN's DNA chains are 19 nt; 5EF6's are 17 nt, so the
   complexes do not present the same number of contacted base pairs (5EF6: 7, 7, 6, 7;
   5EDN: 6, 5, 5, 6).
3. **Different resolution.** 5EF6 at 3.0 A, 5EDN at 3.2 A, with different atom counts (5159 vs
   5197). ProFlex's hydrogen-bond detection is geometric, so it is sensitive to exactly the
   coordinates that resolution sets; Member 3 measured a 0.05 A perturbation changing the score.

## The flip does not reproduce on crystal coordinates

Every term was scored on all eight native copies (negative = favourable):

| term | 5EF6 (methylated) mean | 5EDN (unmethylated) mean | favours |
|---|---|---|---|
| hydrogen bonds, `hb_total` | -29.90 | -20.91 | methylated |
| stand-in baseline, `base_total` | -14.67 (sd 4.28) | -14.54 (sd 4.17) | neither |
| methyl term | -4.83 (5EF6_A) | 0 (no methyl to score) | methylated |

The same holds for the exact pair Member 3 compared, 5EF6_A vs 5EDN_A: `hb_total` -31.82 vs -24.77,
baseline -20.84 vs -18.78. **On raw crystal coordinates nothing favours the unmethylated crystal.**
So the reported flip comes from a step not reproduced here - most likely the Amber preparation and
minimization applied in `config/config.controls.yaml`, or how the terms were combined into a
"whole-complex" score. The exact numbers behind the flag are not in the repository and need to come
from Member 3 before the cause can be pinned down.

## What this does and does not mean for the result we report

- **The reported Part 2 numbers are unaffected.** Every Part 2 contrast is a within-template
  difference: a state against another state built on the same coordinates. No cross-crystal
  comparison enters any reported figure.
  *(Updated 2026-12-08: when this was written, Part 2 reported ΔS from the methyl-contact term.
  That term has since been removed (P2); Part 2 now reports the Farrel-derived benchmark and
  nonpolar burial. The within-template argument above is unchanged by that.)*
- **The pre-organisation criticism is still correct and still ours.** The stripped state does carry
  methyl-shaped geometry. Minimization does not remove it (a 0.4-0.8 A gap persists after 100 SD +
  100 CG). This is a real limitation of a fixed-pose method and belongs in the limits we state.
- **The right fix is not the other crystal *as deposited*.** Swapping the stripped state for 5EDN
  wholesale substitutes a larger, unquantified error for a smaller, known one.
  *(Updated 2026-12-08: the two-template arm does now use 5EDN, but only after trimming both
  crystals to common chain A residues 217-276 and an 18-bp duplex, so each contrast stays within
  one template. That removes the construct mismatch this section measures. It does not remove the
  pre-organisation bias, which still needs a conformational ensemble.)*

Reproduce with:

```
make fetch contacts prepare CONFIG=config/config.fourcopy.yaml
.venv/bin/python scripts/fourcopy_noise.py --config config/config.fourcopy.yaml
```

The script scores all eight copies and prints every number in this document; it writes
`fourcopy_scores.csv` (the eight scores) and `fourcopy_noise_floor.csv` (the spread statistics and
the t-tests) to the config's results directory. Neither output is committed.

Run date: 2026-12-02. Clean clone, ProFlex 5.1 (commit 5808636) built with `CPP="g++ -std=gnu++98"`.
