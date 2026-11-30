# Handoff: Member 3 → Members 4 and 5

*As of 2026-11-29. Replaces the Member 3 side of the retired
[Members 1 & 2 → 3 & 4 checklist](member3_handoff_checklist.md).*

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

### Three things not to do

1. **Don't read a relaxed absolute total as precise.** It carries about ±0.45 kcal/mol on Part 1 and
   ±1 on Part 2 (`replicate_null_part1_matched.tsv`, `replicate_null_matched.tsv`). Differences are
   far better behaved, so compare within a set, never across. Comparing two bases at one position
   cancels the shared native, so Part 1 discrimination is readable down to **1.27** kcal/mol (2σ) —
   `make discrimination` reports it.
2. **Don't treat the relaxed rank agreements (0.87 for 1B8I, 0.75 for 1IC8) as a physical result.**
   They are single-shot, so part of the 1IC8 disagreement is the relaxation's own noise rather than the
   substitution. Replicate before drawing a conclusion about 1IC8.
3. **Don't let the methyl be scored twice.** `hdmotif/baseline.py` already excludes `C5A`
   (`EXCLUDED_DNA_ATOMS`) on purpose, so methyl packing is counted once, in Member 3's term. Keep it
   that way in any combined Part 2 model. This closes the fourth old question.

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
6. **The methyl term is blind to methylation outside the pocket, by construction.** Its hard 5 Å cutoff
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
make relax score-relaxed                              # comparison set only; needs AmberTools
make replicate-null                                   # the noise floor behind every relaxed number
make part2                                            # results/part2/part2_table.csv
```

`make test` covers the invariants: the `add_methyl` / `remove_methyl` mirror, the 5CM atom set, the
manifest schema, and that a machine-local config has not gone stale.
