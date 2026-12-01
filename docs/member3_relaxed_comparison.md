# Comparison: minimizing every substituted structure

*Abbreviations used here: **SD** steepest descent; **CG** conjugate gradient; **sd** standard deviation (lowercase, to stay distinct from **SD**, steepest descent). Full list: [glossary](GLOSSARY.md).*

**Summary:** if each substituted structure is briefly minimized (a deviation from the paper), every
atom overlap disappears and the two huge outliers shrink from about +100 to about +10 kcal/mol. The
ranking of the other substitutions changes only modestly. The main result stays the paper's protocol;
this set is a robustness check Member 4 can use.

← [Overview](member3_overview.md) · Data: `results/member3/relaxed/` · Run: `make relax score-relaxed`
(needs AmberTools)

![Score comparisons](figures/score_comparisons.png)

*Panel A: each dot is one substitution. Points on the dotted line score the same either way. The four
labelled outliers are clash builds; minimization pulls them down toward the rest.*

**What the set is actually for.** Because relaxation relieves every overlap, a signal that survives it
is chemistry rather than a clash — and that comparison runs the other way too. Restricted to the 24
builds that never clashed, the as-built protocol finds base-specific signal in **1** build and the
minimized set finds it in **5**, each against its own noise floor (`make discrimination`). The fixed
pose was hiding real discrimination, and some of what it did report was the clash talking. The table
and the instructions for using it are in
[the handoff](member3_handoff_to_members_4_5.md#the-minimized-set-not-in-the-original-plan-and-the-reason-it-exists).

## What was done
- Every build, native included, goes through the same Amber setup and 100 + 100 minimization steps as
  Member 2's templates.
- Only the 8 bp window, protein residues within 6 Å of it, and all hydrogens may move. Everything else
  is held in place, so differences come from the substitution and not from overall drift.

## Results

| | 1B8I (Ubx) | 1IC8 (HNF1α) |
|---|---|---|
| Rank agreement with the main scores (24 substitutions) | 0.83 | 0.75 |
| Largest substitution penalty, main → minimized | +103 → +14 | +86 → +5 |
| Native total, main → minimized | −25.4 → −25.2 | −21.9 → −18.8 |
| Structures flagged `clash`, main → minimized | 13 → 0 | 11 → 0 |

Key contacts after minimization: Arg258 → G20 stays strong (−11.0 → −10.5). Lys273 → G304 is
unchanged (−1.1). Asn270 → A416 weakens (−10.2 → −5.4).

## How reproducible is a relaxed score?

Minimization is chaotic: 100 SD + 100 CG steps in vacuum leaves `rms_gradient_final` at 0.33–0.60, so
these are not converged minima, and a tiny change of starting point lands somewhere slightly different.
`make replicate-null` measures that directly — eight re-minimizations per build from coordinates
jittered by 0.05 Å, inside the coordinate error of a 3.0 Å crystal, each rescored
(`results/member3/replicate_null_matched.tsv`).

The floor is **not the same for Part 1 and Part 2**, so measure it on the set you are reading:

| | Part 1 coordinates | Part 2 coordinates |
|---|---|---|
| `hb_total`, one build, zero chemical difference | sd 0.14–0.67, median **0.449** | sd 0.37–1.75, median **1.04** |
| a difference between two independently minimized builds | **0.64** (1σ), 1.27 (2σ) | ~1.5 (1σ), ~3.0 (2σ) |
| ΔHB within a ±methyl pair, bond count stable | — | sd **0.097**, max \|ΔHB\| 0.40 |
| ΔHB where the bond count flips | — | a threshold bond appears or vanishes, **~3.1–3.3**, in 2 of 32 draws (~6%) |

Part 1 settles about twice as reproducibly as Part 2 (1IC8 especially, at 0.14–0.27), so borrowing the
Part 2 figure understates what Part 1 can resolve. Run `make replicate-null --pairs part1` for the
first, `--pairs null` for the second.

Two things follow, and both matter for how this set is used.

**A single relaxed score carries about ±0.45 kcal/mol on Part 1 and ±1 on Part 2.** Differences are
far better behaved than absolute numbers, because the jitter is shared: within a ±methyl pair, ΔHB is
reproducible to ~0.1 as long as the bond count holds. So compare *within* the relaxed set; do not read
a relaxed absolute total as precise. When two bases are compared at one position the shared native
cancels, which is why Part 1 discrimination is readable down to 1.27 kcal/mol
([discrimination](member3_handoff_to_members_4_5.md#the-minimized-set-not-in-the-original-plan-and-the-reason-it-exists)).

**Check the bond counts before believing a multi-kcal change.** ProFlex emits bonds at the edge of its
detection criteria with energies printed as `−0.000`, and no energy cutoff is applied to the sums
(["What we add up"](member3_hbond_model.md)). When such a bond crosses the threshold, `hb_total` moves
by whole kcal/mol in one step. Every large relaxed ΔHB among the Part 2 decoys turned out to be exactly
this, including two cases where the member bond counts matched and a compensating `−0.000` bond hid the
event. Report `n_hbonds` for both members alongside any relaxed ΔHB.

## Takeaways
1. The overlaps mainly inflate a few penalties; the overall pattern of which positions matter holds.
2. Member 4 can build motifs from both sets. If the 1IC8 motif changes a lot, report it as a limitation.
   Note the rank agreements above (0.83 and 0.75) are single-shot: part of the disagreement with the
   main scores is the relaxation's own noise, not the substitution, so do not read 0.75 as a physical
   result about 1IC8 without replicating it.
3. Keep the paper's protocol as the main result. Longer minimization makes structures drift (see
   [minimization length](member3_chimera_comparison.md)), so heavier relaxation is not automatically better.
4. This set is a robustness check, not a second result — but it is readable where the effect is large
   enough. It cannot resolve a *small continuous* effect at this protocol: of the Part 2 numbers, only
   5EF6's −0.232 ± 0.086 survives, quoted with its error bar in
   [the methyl term](member3_methyl_term.md). Larger effects do reproduce cleanly — the three proximal
   decoys give 8/8 same-sign replicates at 11–48× the null sd — so this set is the only place a
   methyl's effect on the *surroundings* can be seen at all.
