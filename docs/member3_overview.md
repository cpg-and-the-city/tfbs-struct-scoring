# Member 3: energy terms (hydrogen bonds and 5mC), overview

*Abbreviations used here: **ITC** isothermal titration calorimetry; **FIRST** Floppy Inclusion and Rigid Substructure Topography (the algorithm ProFlex implements); **5mC** 5-methylcytosine; **5CM** the residue name for 5-methylcytosine in Protein Data Bank and AMBER files; **3DNA** three-dimensional nucleic acid structure analysis. Full list: [glossary](GLOSSARY.md).*

**Start here.** This page summarizes what Member 3 produces, how, and what we found. Each section
links to a detail page.

## In one minute
- **Main output:** `results/member3/scores.csv`, one hydrogen-bond (HB) score per structure for all 50
  builds (2 natives + 48 single base-pair substitutions). It is produced by **ProFlex 5.1**, the
  current release of FIRST, the tool the paper used.
- **Paper check:** the paper's highlighted contacts are both found. Arg258 → guanine is the strongest
  bond in 1B8I. Lys273 → guanine in 1IC8 is found but weak.
- **Structure preparation validated:** we reran the paper's exact Chimera 1.8 setup and seven other
  conditions. Member 2's Amber setup gives the same results about 60× faster, so we keep it.
- **Part 2 (methylation):** the methyl-contact term is frozen and scored on all eight state
  structures. ΔS(full − unmeth) is −4.88 on both templates, matching the direction Yin et al. 2017
  measure by ITC (ΔΔG −0.81 kcal/mol; D13). It is an empirical score, not kcal/mol, so only the sign
  is compared (D11).
- **Main caveat:** half of the substituted structures have unrelaxed atom overlaps. This follows the
  paper's protocol (minimize once, then mutate). Two of them produce huge penalties (+103 and
  +86 kcal/mol) that Member 4 should treat with care. The overlaps cut both ways: restricted to the
  24 builds that never clash, the fixed pose finds base-specific signal in **1** build and the
  minimized set finds it in **5**, so the fixed pose is also *suppressing* real discrimination
  ([handoff](member3_handoff_to_members_4_5.md)).

## Why Amber, not the paper's Chimera 1.8

> **We tested the paper's exact setup.** Chimera 1.8 on the full crystal complex with 100 + 100
> minimization steps was compared against Member 2's Amber setup and six other conditions.
> **Amber is sufficient:** it finds the same paper contacts (Lys273 → guanine −1.2 vs −1.3 kcal/mol),
> keeps structures closer to the crystal (0.3 Å vs 0.6 Å), gives the same answer with or without
> partner proteins, and runs about **60× faster** (2.5 min vs 2 h 27 min).
> Details: [member3_chimera_comparison.md](member3_chimera_comparison.md).

![Preparations](figures/preparations.png)

## Two structure sets, scored side by side

For a fair comparison with the paper we keep **both** preparations. Each has all 50 builds, with the same
`build_id`s and Member 2's substitution step, and each is scored with ProFlex:

| Set | Preparation | Structures | Scores |
|---|---|---|---|
| **Amber** (default) | Member 2: Amber, target chain + DNA, 200 steps | `mutants.zip` → `data/mutants/` | `results/member3/scores.csv` (`make score`) |
| **Chimera full** | the paper's exact setup: Chimera 1.8, full crystal complex, 100 + 100 steps | `mutants_chimera_full.zip` → `data/mutants_chimera_full/` | `results/member3/chimera_full/scores.csv` (`scripts/score_proflex.py --set chimera_full`) |

The two sets rank the substitutions almost identically (0.96 for 1B8I, 1.00 for 1IC8; the
[comparison](member3_chimera_comparison.md#substituted-structures-from-both-preparations) has the figure).
The structure zips are shared outside git, like Member 2's `mutants.zip`.

## How a score is made

```mermaid
flowchart LR
    A[Crystal structure<br/>1B8I / 1IC8] --> B[Add hydrogens +<br/>minimize 200 steps<br/><i>Member 2, Amber</i>]
    B --> C[Swap one base pair<br/>at a time, 3DNA<br/><i>Member 2</i>]
    C --> D[Score H-bonds<br/>protein ↔ 8 bp window<br/><i>Member 3, ProFlex</i>]
    D --> E[scores.csv<br/>→ Member 4 motifs]
```

The paper does the same steps with Chimera 1.8 for hydrogens and minimization, and FIRST for scoring.
We use Amber for the first step (see above) and ProFlex, the current release of FIRST, for scoring.

## The result Member 4 uses

![Substitution heatmap](figures/substitution_heatmap.png)

*Each cell is one substituted structure: its HB energy minus the native's. Red means the substitution
loses hydrogen bonds. Most cells are 0 because the protein makes no base-specific hydrogen bond at
that position; only positions 2–4 (1B8I) and 4 and 6 (1IC8) matter.*

## Status

| Task (plan ID) | Status | Detail |
|---|---|---|
| 3.1 Choose the HB tool | ✅ ProFlex 5.1 (FIRST) | [member3_hbond_model.md](member3_hbond_model.md) |
| 3.2 Scoring step | ✅ `make score` | [member3_hbond_model.md](member3_hbond_model.md) |
| 3.3 Check against the paper | ✅ both contacts found | [member3_native_check.md](member3_native_check.md) |
| 3.4 Score all substitutions | ✅ 50/50 scored; clash builds reported as built (D8) | below |
| 3.5 Methyl-contact term | ✅ built, frozen, and scored on all eight state structures | [member3_methyl_term.md](member3_methyl_term.md) |
| Structure issues for Member 2 | 📋 written up | [member3_prep_audit.md](member3_prep_audit.md) |
| Handoff to Members 4 and 5 | 📋 what to use, what not to claim | [member3_handoff_to_members_4_5.md](member3_handoff_to_members_4_5.md) |
| Paper's exact setup vs Amber (8 conditions) | ✅ Amber is sufficient | [member3_chimera_comparison.md](member3_chimera_comparison.md) |
| Minimizing every substituted structure | ✅ comparison set, its noise floor, and the discrimination comparison | [member3_relaxed_comparison.md](member3_relaxed_comparison.md) |
| Part 2 decoy controls (D12) | ✅ 7 decoys, 14 builds, 0.0000 at every one — an **implementation control, not a validation**: the screen reuses the term's own predicate | [member3_methyl_term.md](member3_methyl_term.md#the-decoy-controls-d12) |
| Why Farrel's π term is dropped (D2) | ✅ geometry survey recorded | [member3_hbond_model.md](member3_hbond_model.md) |

## Files

| File | What it holds |
|---|---|
| `results/member3/scores.csv` | **Main.** One row per `build_id`: `hb_base`, `hb_backbone`, `hb_total`, `hb_total_minus_native`, `methyl_contact`, `methyl_clash`, `methyl_score`, `status` |
| `results/member3/methyl_contacts.csv` | One row per 5mC methyl: contact, clash, score and the protein atoms involved |
| `results/member3/contacts.csv` | Every hydrogen bond behind each score (atoms, energy) |
| `results/member3/run_metadata.json` | Tool version, filters, input file hashes |
| `results/member3/geometry/` | Same scores from our own re-implementation, with bond angles (audit only) |
| `results/member3/chimera_full/` | The same tables for the Chimera 1.8 full-crystal set (paper's exact setup), plus its `manifest.csv` |
| `results/member3/relaxed/` | All 72 builds re-minimized after substitution and rescored — the clash control for Part 1 and the relaxed arm for Part 2 and the decoys. A comparison set, never the primary |
| `results/member3/part2_relaxed/relaxed/` | The eight Part 2 states on their own, written through the `part2_relaxed` coordinate set so a partial re-score cannot touch the set above. Every scored value is identical to the Part 2 rows there; only `config_hash` differs |
| `results/member3/replicate_null_matched.tsv` | Noise floor of a relaxed ΔHB: 8 jittered re-minimizations per build (`make replicate-null`). `_independent` is the same with per-build rather than per-atom jitter |
| `results/member3/pi_survey.tsv` | π-type contacts at the window in crystal/minimized/native, the evidence behind dropping Farrel's π term (`make pi-survey`) |
| `results/member2/qc/methyl_completeness.tsv` | Every 5CM in every Part 2 build: atoms present, closest intra-residue pair, problems (`make qc`) |
| `results/member3/comparisons/` | Data behind the comparison figures |

To reproduce: `make proflex` (once), then `make score`. Figures: `python scripts/make_figures.py`.
