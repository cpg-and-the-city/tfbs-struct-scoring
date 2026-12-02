# Handoff: Member 3 → Members 4 and 5

*As of 2026-11-30. Replaces the Member 3 side of the retired
[Members 1 & 2 → 3 & 4 checklist](member3_handoff_checklist.md).*

*Abbreviations used here: **KL** Kullback–Leibler divergence; **AKL** average symmetric Kullback–Leibler divergence; **PFM** position frequency matrix; **5mC** 5-methylcytosine; **5CM** the residue name for 5-methylcytosine in Protein Data Bank and AMBER files; **sd** standard deviation (lowercase, to stay distinct from **SD**, steepest descent). Full list: [glossary](GLOSSARY.md).*

Part 1 and Part 2 scoring are finished and committed. This page is what Members 4 and 5 need from them:
which numbers to use, which not to, and the limitations Member 3 is handing over with their values
already filled in.

← [Overview](member3_overview.md) · Scores: `results/member3/` · Decisions: [DECISIONS.md](DECISIONS.md)

## Member 4 — motifs and figures

### What to read

`make motif` already finds it: `hdmotif.build.hbond_scores_path` reads `results/member3/scores.csv`
(and `relaxed/scores.csv` with `--relaxed`). One row per `build_id`.

| Column | Use |
|---|---|
| `hb_total`, `hb_base`, `hb_backbone` | kcal/mol, **negative is favourable** |
| `hb_total_minus_native` | the substitution minus its native; this is the per-build quantity for a matrix |
| `status` | use `ok` rows only |
| `build_status` | `clash` on 24 of 50 Part 1 builds — see below |
| `methyl_contact`, `methyl_clash`, `methyl_score` | Part 2 only; 0 when the build has no 5mC |

**Clash builds: use them as built.** D8 settled this — no cap and no exclusion for the primary result,
because Farrel applies no clash handling after the single minimization (p. i308). Capping or excluding
them is a *declared sensitivity arm*, not the main number. This closes the second of the four questions
the old checklist left open.

**Which structure set.** `results/member3/` (Member 2's Amber set) is the primary. `chimera_full/` and
`relaxed/` are comparisons only; don't mix rows from different sets into one matrix.

**Part 2 decoy rows.** `make decoys` adds 14 builds whose `meth_state` matches
`decoy_<chain><resnum>(_meth)?`. They are controls, not data — **exclude them from motif construction**.
They are Part 2 rows, so a `part == part1` filter already drops them.

### The minimized set: not in the original plan, and the reason it exists

**This was not part of Member 3's assigned task.** The plan was Farrel's order — one minimization, then
substitute, then score, no re-minimization — and that is still what the primary result uses. The
minimized set (`make relax score-relaxed`) was added afterwards to answer a question the original plan
could not: **24 of the 50 Part 1 builds carry an atom overlap**, so when a substitution scores badly,
nothing in the as-built numbers says whether that is hydrogen-bond chemistry or just a clash. Both sets
together separate the two, because relaxation relieves every clash. A signal that survives it is
chemistry.

`make discrimination` runs that comparison and writes `results/member3/discrimination_by_position.tsv`
and `discrimination_by_build.tsv`. The result Members 4 and 5 need:

| | as built | relaxed |
|---|---|---|
| Positions with a between-base spread above noise | 5 of 16 | **6 of 16** (2σ) |
| Which ones | 1B8I 2, 3, 4 · 1IC8 **4**, 6 | 1B8I 2, 3, 4 · 1IC8 **5**, 6, **7** |
| … of which point at the base JASPAR prefers | — | **4 of 6** |
| Of the 24 builds that never clashed, how many carry signal | **1** | **5** |

**Discriminating is not the same as discriminating correctly, and the split is mechanistic.** Checked
against JASPAR (which at all six positions prefers the native base, so the bar is low):

| relaxed 2σ position | bond count changes on relaxation | JASPAR's base | term's pick | |
|---|---|---|---|---|
| 1B8I 2, 3, 4 · 1IC8 6 | yes (clash relief) | T, G, A, T | same | ✓ |
| **1IC8 5** | **no** | G (0.920) | **C** | ✗ native ranked **last** |
| **1IC8 7** | **no** | T (0.920) | **A** | ✗ |

Every position whose relaxed signal comes from **clash relief** gets the right answer; both positions
whose signal comes from **pure geometric refinement** get it wrong, and 1IC8 5 ranks a base that is 92%
conserved *in vivo* as the worst of four. Both are reproducible (8/8 replicates for 1IC8 7), so they are
artifacts rather than noise — reproducibility rules out noise, not error. **Report 4 of 6, and use the
rule: trust a relaxed signal that came with a bond-count change, not one that did not.** 1IC8 5 joins
1IC8 7 under "interpret, do not report" below.

The spread is over **all four bases at a position, the native included**. Only the three non-native
bases are built as mutants, so the native contributes its own 0; see `four_base_spread` in
`scripts/discrimination.py`. This is the same convention `src/hdmotif/matrix.py` already used for the
PFM, where the native cell is filled with 0.0, so the motifs and `make compare` were never affected —
`discrimination.py` was the one module that diverged from it.

Columns in `discrimination_by_position.tsv`:

| column | meaning |
|---|---|
| `spread_as_built`, `spread_relaxed` | the spread over all four bases. **Use these.** |
| `spread_*_subs_only` | the older three-base spread, kept so the change is auditable. Do not report. |
| `as_built_signal` | as-built spread > 0.5 |
| `relaxed_signal` | relaxed spread > 0.64 (1σ) |
| `relaxed_signal_2sigma` | relaxed spread > 1.27 (2σ). **This is the one to annotate figures with.** |
| `verdict_differs_from_subs_only` | true only at 1IC8 pos 5 |
| `n_substitutions` | 3 everywhere, a reminder that the fourth base is the native |
| `any_clash_as_built` | whether any build at this position carried an atom overlap | The table's `*_subs_only` columns hold the older three-base spread, and the
only position whose verdict depends on the difference is 1IC8 pos 5 (0.410 over the substitutions,
**1.525** over all four), where all three alternatives sit about 1.2-1.5 kcal/mol below the native while
barely differing from each other. Thanks to Member 4 for catching this.

The last row is the point. Restricted to builds with no overlap at all, the as-built protocol finds
signal in **1** build; after relaxation it finds **5**. So the fixed pose was hiding real discrimination,
and some of what it did report (1IC8 position 4, which drops from 0.598 to 0.308 over the substitutions)
was the clash talking.

**Highlighting positions on a logo:** use the column that matches the scores the logo was built from.
The as-built set is `1B8I 2, 3, 4 · 1IC8 4, 6` and is unchanged by the native fix; "survives
re-minimization" describes the relaxed set only, so do not put that label on an as-built figure. Rank agreement between the two sets is 0.80 overall —
0.83 for 1B8I, 0.75 for 1IC8 — so they mostly agree on ordering, and where they disagree it is 1IC8.

**What to actually do with it:**

1. **Keep the as-built set as the primary PFM input.** This is D8 and Farrel's protocol; the minimized
   set is not a second candidate matrix, and the "don't mix sets" rule below still holds.
2. **Use it to annotate.** When a figure shows per-position information content, mark which positions
   clear the 2σ floor. **Six of sixteen** is the honest denominator for "positions where the H-bond term
   carries base-specific information" in the relaxed set, and a reader will ask. If the figure is built
   from the as-built scores, its own denominator is five of sixteen — quote the one that matches the
   numbers in the figure, and say which set it came from.
3. **Use it to bound claims.** A per-position claim at 1B8I 1, 5–8 or 1IC8 1–4, 8 is below the noise
   floor in both sets; those positions are not evidence either way. (1IC8 5 was in this list until the
   native was counted as the fourth base; it now clears 2σ in the relaxed set at 1.525, though it is
   still flat as built.)
4. **If you want a sensitivity arm**, the relaxed matrix is the natural one, declared as such — not
   swapped in for the headline.

**One result needs interpreting, not reporting as-is.** 1IC8 position 7 scores 0.000 as built and 1.972
relaxed, and it is a position the protein does not contact. Replication (8×) confirms the spread is
reproducible, mean −1.070 ± 0.229, so it is not noise — but a base change at an uncontacted position
moving the H-bond total means relaxation is propagating a shape change down the duplex, not reading a
direct protein–base hydrogen bond. Say that, or leave the position out. Do not present it as the H-bond
term detecting specificity at position 7.

### Three things not to do

1. **Don't read a relaxed absolute total as precise.** It carries about ±0.45 kcal/mol on Part 1 and
   ±1 on Part 2 (`replicate_null_part1_matched.tsv`, `replicate_null_matched.tsv`). Differences are
   far better behaved, so compare within a set, never across. Comparing two bases at one position
   cancels the shared native, so Part 1 discrimination is readable down to **1.27** kcal/mol (2σ) —
   `make discrimination` reports it.
2. **Don't treat the relaxed rank agreements (0.83 for 1B8I, 0.75 for 1IC8) as a physical result.**
   They are single-shot, so part of the 1IC8 disagreement is the relaxation's own noise rather than the
   substitution. Replicate before drawing a conclusion about 1IC8.
3. **Don't let the methyl be scored twice.** `hdmotif/baseline.py` already excludes `C5A`
   (`EXCLUDED_DNA_ATOMS`) on purpose, so methyl packing is counted once, in Member 3's term. Keep it
   that way in any combined Part 2 model. This closes the fourth old question.

### How to state the comparison result (added 2026-12-01, after the first `make compare`)

The run is easy to read backwards, so here is the framing the numbers support. Full reasoning in
`docs/DECISIONS.md` C3; every figure below comes from `results/compare/`.

**1. Lead with "right where it applies", not with coverage.** Of the 11 aligned columns, only **5 have
a base-contacting hydrogen bond** in the native -- the only columns where a hydrogen-bond term can be
base-specific at all. Three have backbone-only bonds (a bond to phosphate or sugar cannot change when
the base changes) and three have no bond at all. **The term moved 4 of those 5.** Silence at the other
six is correct behaviour, not a gap. Of the 5 columns it moves, **4 reach essentially the theoretical
maximum**:

| protein | JASPAR col | pcc_ic | ceiling | % of max |
|---|---|---|---|---|
| 1B8I_B | 4 | 0.8420 | 0.8420 | **100.0%** |
| 1B8I_B | 5 | 0.8420 | 0.8420 | **100.0%** |
| 1B8I_B | 6 | 0.8420 | 0.8420 | **100.0%** |
| 1IC8_A | 3 | 0.7532 | 0.7540 | **99.9%** |
| 1B8I_B | 7 | −0.4241 | 0.4661 | −91.0% |

Cols 4 and 6 came from **−0.2807** — actively anti-correlated — to perfect. At 1B8I_B window 3 the
predicted column is G 0.992 against JASPAR's G 0.958. So the claim is: **wherever a base-specific
hydrogen bond exists and the term engages, it is essentially exactly right.**
`pcc_ic_fraction_of_max` in `per_position.csv` is the column to quote; a raw `pcc_ic` understates a
low-IC column. The one real miss is 1IC8_A col 1 (window 4): 2 base bonds in the native, no change
predicted.

**2. Do not quote the AKL-vs-flat comparison on its own.** The `flat` reference beats some of our
predictions on AKL (1B8I_B 1.295, 1IC8_A 1.179) but scores **0 columns correct in all six protein ×
scope combinations** — `pcc_ic` is exactly 0 for all 27 of its columns, by construction, because a flat
column has zero variance. Flat identifies nothing anywhere; symmetric KL simply rewards a distribution
that makes no claim. 1IC8_A stays above the flat AKL yet gets 2/5 columns right in `aligned` and
**2/3 in `contacted`** against flat's 0/3. Report that as the predictions being **overconfident
relative to their accuracy**, which is what a sharp two-term model should do — not as their being
uninformative.

**3. The consistency is worth stating.** All **6 of 6** protein × scope combinations improved on both
AKL and mean `pcc_ic`, and **none got worse**. Of the 5 live columns, 4 improved and 1 worsened.

**4. One wrong column, and it is not the H-bond term's.** 1B8I_B col 7 is r = −0.910: JASPAR prefers
**C 0.681** while the model predicts **C 0.003**. But window 5 has **no hydrogen bond of any kind**, and
the term is identically flat there (all three substitutions exactly −38.098, 14 bonds, same as native).
The column changed only because improving positions 2–4 reshuffles which sequences enter the top
fraction that builds the matrix, moving the marginal composition at a position the term never touched.
The wrong preference belongs to the **baseline**, which ranks C worst (+0.9547 vs native). Attribute it
to matrix assembly plus the stand-in baseline — not to the hydrogen-bond term.

**5. What this does not buy.** The 1IC8_A secondary metric still rests on a single live column, the π
term is still missing, the baseline is still a stand-in, and two chains are still two chains against
Farrel's eleven. This raises the quality of the claim, not its scope.

### The ceiling you are working against

Farrel's function has three terms; this project implements two, and the multibody one as a documented
stand-in. His π term (weight 0.5) is not implemented — see
[the H-bond model](member3_hbond_model.md). So if `baseline + hbond` beats `baseline`, that reproduces
*part* of his 86% → 93% margin, not all of it, and our ceiling sits below his 93%. Worth stating
plainly wherever the comparison to the paper appears.

## Member 5 — integration and the decision log

### Entries that can move now

| Entry | State | What Member 3 can supply |
|---|---|---|
| **D12** Part 2 decoy CpGs | `PENDING (team) — needs builds from Member 2` | Builds exist and are scored. All 7 decoys give `methyl_contact` **0.0000** against **4.883** (5EF6) and **4.874** (5EGO) at the real CpGs; 5EF6 F5 gives **+0.2895** from the clash channel. Read it as an implementation control — see the caveat below |
| **P2** How Part 2 is reported | `PENDING (team)` | The existing proposal stands, plus two additions: name the decoys as the specificity control, and if any relaxed ΔHB is reported, use 5EF6's **−0.232 ± 0.086** only, with its noise floor beside it |
| **D2** Term weights / π term | `DECIDED (M5)` but with no rationale for the π clause | The geometry survey in [the H-bond model](member3_hbond_model.md) and `results/member3/pi_survey.tsv`. Worth its own entry rather than a clause inside a normalization rationale |
| **new entry needed** — the minimized comparison arm | not in the original plan, so it has no entry | `make relax score-relaxed discrimination`. It is a *control* on D8's no-clash-handling decision, not a competing result. Needs an entry saying the as-built set stays primary and the relaxed set is reported as the clash control, with the 2σ floor of 1.27 named. See the Member 4 section above |

### The minimized arm belongs in the report

It was added mid-project and is not in the plan, so the write-up has no natural slot for it — but leaving
it out would mean reporting that 6 of 16 positions discriminate without saying that 24 of 50 builds
contained an atom overlap. The one-sentence version for the results text:

> Because the fixed-pose protocol leaves atom overlaps in 24 of 50 substituted builds, every build was
> also re-minimized as a control. Restricted to builds with no overlap, the as-built protocol finds
> base-specific signal at 1 build against 5 after relaxation, so the fixed pose suppresses rather than
> manufactures discrimination; the two sets rank substitutions consistently (ρ = 0.80).

That direction matters for the argument: a reviewer's first objection to Farrel's order is that clashes
fake the signal, and this says the opposite happened here.

### Limitations Member 3 is handing over, with numbers

1. **Farrel's π term is not implemented.** No aromatic ring comes within 5.5 Å of a window base in any
   template, but three cation–π contacts are present in the deposited crystals, two at the residues the
   paper singles out: 1IC8 Lys273 NZ over E303 T at **3.46 Å / 30°**, 1B8I Arg258 over D19 T at 4.47 Å,
   1B8I Arg205 over D20 G at 4.70 Å. Lys273 is the sharpest case — ProFlex scores its two H-bonds to
   G304 weakly (−0.6, −0.5; 6th and 8th of 8) because of the ring-nitrogen angle rule, while the same
   NZ sits over T303's face.
2. **ProFlex emits detection-threshold bonds with energies printed as `−0.000`, and no energy cutoff is
   applied to the sums.** When such a bond crosses the threshold, `hb_total` moves by whole kcal/mol in
   one step. This is a property of the H-bond pipeline, independent of methylation, and it affects
   Part 1 too, since every substitution adds and removes atoms.
3. **The relaxed set has a measured noise floor, and it differs by part**: a single absolute total
   carries ±0.45 (Part 1) or ±1 (Part 2); a between-base difference at one position is readable to
   1.27 (2σ, Part 1); a within-pair ΔHB holds to 0.097 while the bond count is stable; and a
   threshold bond flipping moves `hb_total` by ~3.1–3.3 in ~6% of draws. Measure the floor on the set
   you are reading — borrowing Part 2's figure wrongly put two 1IC8 positions below noise.
4. **D12 is an implementation control, not a validation of the methyl term.** `src/hdprep/decoys.py`
   screens candidates with the same `eligible_nonpolar` predicate and the same 5 Å radius the term sums
   over, so a zero at a decoy is guaranteed analytically. It shows the code honours its definition; it
   cannot show the definition is right.
5. **Part 2 is a case study on a pre-organized pocket.** Every state is built by deleting methyls from a
   crystal *of the methylated complex*, so the pocket is already shaped around the methyl and a
   favourable ΔS is partly built in. The comparison is a consistency check against Yin's direction, not
   a prediction.
6. **The relaxed structures in `data/relaxed/` predate their own config (found 2026-12-01).** They are
   dated 2026-11-18 and carry no provenance stamp, and `relax_one` used to cache on "the output exists",
   so no later run regenerated them. `1B8I_B_native` has a cached `energy_final` of −1487.2 against
   −1450.3 for fresh minimizations of the same build — 37 kcal/mol deeper, so a different protocol. The
   noise floor was measured with fresh minimizations (`make replicate-null`) and applied to these older
   ones, so **every relaxed threshold rests on a floor measured on different coordinates.** `make relax`
   now refuses a stale build by name instead of reusing it; re-running with `--force` would change every
   relaxed number, so it is a deliberate decision, not a cleanup. Treat relaxed magnitudes as
   provisional until that is resolved. The as-built primary result is unaffected.
7. **There is no committed convergence QC for the Part 1 relaxed builds.** `relax_qc.tsv` held only the
   14 decoy rows, because `make relax --builds …` overwrote the table rather than merging. Fixed going
   forward, but the record for the 50 Part 1 builds and 8 Part 2 states is gone and would need a re-run
   to restore.
8. **The methyl term is blind to methylation outside the pocket, by construction.** Its hard 5 Å cutoff
   means it cannot see affinity changes transmitted through DNA shape or flexibility — a real effect it
   would miss. A zero at a decoy is a statement about the model's locality, not about affinity there.

### What must not be claimed

- That the project reproduces Farrel's scoring function. It implements two of three terms, one of them
  a stand-in.
- That the decoy controls validate the methyl term (limitation 4).
- That methylation outside the pocket has no effect (limitation 6).
- That 5EGO's relaxed ΔHB of −0.035 is an effect — it is inside the noise (p = 0.53).
- That the methyl term is an energy. D11 fixed it to sign-only comparison; it is a contact count with
  a steric penalty, in its own units.
- That the predictions are uninformative because a flat matrix beats them on AKL. The flat matrix gets
  **0 of 27** columns correct; see C3 and point 2 above. The converse overclaim is just as wrong: do not
  say the H-bond term improves the motif *generally* when it leaves 6 of 11 aligned columns untouched.

### Settled 2026-11-29: the proximal effects are real

The three proximal decoy pairs have now been replicated (`make replicate-null --pairs proximal`,
`results/member3/replicate_null_proximal_matched.tsv`). All three reproduce, so they are **not** the
~6% stochastic bond flip:

| site | mean ΔHB over 8 replicates | sd | vs null sd | same sign |
|---|---|---|---|---|
| 5EF6 F5 (2.88 Å) | +4.705 | 0.175 | 48× | 8/8 |
| 5EGO D34 (3.33 Å) | −2.854 | 0.222 | 29× | 8/8 |
| 5EF6 C8 (3.84 Å) | −1.092 | 0.070 | 11× | 8/8 |

D34 matters most: a methyl at a position the protein does not pack against reproducibly creates a new
Arg258–D33 O5′ hydrogen bond worth about −2.9 kcal/mol, in 7 of 8 replicates. That is a real
structural consequence of methylation *outside* the pocket — exactly what the fixed-pose protocol
cannot see, and it refines limitation 6: the **methyl term** is blind to such effects by construction,
but the relaxed **H-bond** term does register them.

So the relaxed arm is readable after all, with two conditions: use the matched design, and report
`n_hbonds` for both members so a discrete bond event is not read as a continuous response.

## Reproducing Member 3's outputs

From a clean clone, after `make setup x3dna amber proflex`. Add `CONFIG=config/config.local.yaml` to
every line if you keep a machine-local config (see README Step 2).

```
make fetch contacts prepare mutate methylate decoys   # structures and the manifest
make score                                            # results/member3/: the main scores
make qc                                               # includes the 5CM completeness check
make pi-survey                                        # results/member3/pi_survey.tsv
make relax score-relaxed                              # the clash control; needs AmberTools
make replicate-null                                   # the noise floor behind every relaxed number
make replicate-null PAIRS=part1                       # the Part 1 floor the 1.27 2-sigma threshold uses
make discrimination                                   # results/member3/discrimination_by_*.tsv
make part2                                            # results/part2/part2_table.csv
```

`make test` covers the invariants: the `add_methyl` / `remove_methyl` mirror, the 5CM atom set, the
manifest schema, and that a machine-local config has not gone stale.

### Provenance of the committed numbers

Every `run_metadata.json` and every `config_hash` column under `results/member3/` records
**`5483cd9bf6df`**. That is the sha256 of `config/config.local.yaml`, which is gitignored — not of the
tracked `config/config.yaml`, which hashes to `cd911a752e2b`. The hash covers the whole file, and the
two files differ in exactly one line: `amber.home`, the path to this machine's AmberTools install. No
scoring parameter differs, so **the committed numbers are reproducible from the repository config**;
the hash simply cannot be matched against a tracked file. Check it with
`diff config/config.yaml config/config.local.yaml`.

One exception. `results/member3/part2_relaxed/relaxed/` records `a673319982e6`, an earlier revision of
that local file which no longer exists, so its hash cannot be resolved at all. Its eight rows are
identical to the Part 2 rows in `results/member3/relaxed/scores.csv` in every column except
`config_hash`, so quote those rows wherever the provenance has to check out.
