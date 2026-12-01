# Why we prepare structures with Amber: comparison with the paper's exact setup

*Abbreviations used here: **RMSD** root-mean-square deviation; **RMS** root mean square; **HB** hydrogen bond; **SD** steepest descent; **CG** conjugate gradient. Full list: [glossary](GLOSSARY.md).*

## Bottom line

> **We reran the paper's exact setup (Chimera 1.8, 100 + 100 minimization steps, as stated in the
> Methods) and seven other conditions. Amber gives the same paper-check results as the paper's
> setup, keeps structures closer to the crystal, and runs about 60× faster. Amber is sufficient.**

- **Same conclusions.** Both setups find the paper's highlighted contacts: Arg258 → guanine is the
  strongest 1B8I base contact, and Lys273 → guanine in 1IC8 scores −1.2 (Amber) vs −1.3 (Chimera).
- **Closer to the crystal.** Amber moves the scored protein and DNA about 0.3 Å from the crystal;
  Chimera moves them 0.54–0.62 Å.
- **Much faster.** 2.5 minutes for both full complexes in Amber, against about 2.5 hours in Chimera 1.8
  (2 h 12 min for 1IC8 alone).
- **More robust.** Amber gives the same answer whether partner proteins are kept or not. Chimera loses
  the 1IC8 contacts unless the second HNF1α copy is present.
- **Not identical numbers.** Asn270 → A416 is stronger in Amber (−10 to −12.5) than in Chimera (−7.0),
  and Chimera finds many more bonds to DNA phosphates. Those change magnitudes, not which contacts
  exist.

Scope: the conditions below compare the two **native** structures. We then also built all 48
substituted structures from the paper's Chimera setup (last section): they rank the substitutions the
same way as the Amber set (0.96 and 1.00). **Both sets are kept** for a fair comparison with the paper.

← [Overview](member3_overview.md) · Data: `results/member3/comparisons/preparations.csv`,
`preparation_rmsd.csv`, `minimization_length.csv` · Scripts: `scripts/amber_full_complex.py`,
`scripts/chimera_minimize.py`, `scripts/compare_preparations.py`

## The conditions we tested

| # | Tool | System | Minimization | Why |
|---|---|---|---|---|
| 1 | Amber (Member 2) | target chain + DNA, trimmed | 200 steps | the pipeline in use |
| 2 | Amber | full crystal complex | 200 steps | does trimming matter? |
| 3 | **Chimera 1.8** | **full crystal complex** | **100 SD + 100 CG** | **the paper's exact setup** |
| 4 | Chimera 1.8 | target chain + DNA, trimmed | 100 SD + 100 CG | same input as #1 |
| 5 | Chimera 1.8 | 1IC8 chain A untrimmed + DNA | 100 SD + 100 CG | is it trimming or the second protein copy? |
| 6 | Chimera 1.8 | crystal + hydrogens | none | is minimization needed at all? |
| 7 | Amber | trimmed | 500 to 20,000 steps | is 200 steps enough? |
| 8 | Amber | each substituted structure | 200 steps, restrained | do unrelaxed clashes matter? ([page](member3_relaxed_comparison.md)) |

All are scored with ProFlex, the paper's hydrogen-bond tool. Our own scorer shows the same pattern in
every comparison.

## Results

![Preparations](figures/preparations.png)

*Blue = Amber, orange = Chimera 1.8, gray = no minimization; "–" = not run for that protein. Amber
keeps all three contacts in every setup. Chimera keeps the 1IC8 contacts only in the full complex.*

| Preparation (ProFlex, kcal/mol) | 1B8I base / total | Arg258 → G20 | 1IC8 base / total | Lys273 → G304 | Asn270 → A416 |
|---|---|---|---|---|---|
| 1 Amber, trimmed (Member 2) | −21.2 / −26.5 | −11.2 | −11.4 / −22.0 | −1.2 | −10.2 |
| 2 Amber, full crystal complex | −20.1 / −26.8 | −11.5 | −13.7 / −24.2 | −1.2 | −12.5 |
| **3 Chimera 1.8, full crystal complex (paper)** | −23.5 / −42.0 | −9.1 | −8.3 / −19.6 | −1.3 | −7.0 |
| 4 Chimera 1.8, trimmed | −21.7 / −39.4 | −8.3 | −2.2 / −12.7 | −0.6 | −1.6 |
| 5 Chimera 1.8, chain A untrimmed + DNA | – | – | −2.4 / −12.6 | −0.7 | −1.7 |
| 6 Crystal + hydrogens, no minimization | +51.6 / +38.4 | −3.7 | −7.6 / −14.4 | 0.0 | −7.6 |

*Rows 1 and 4 are the minimized structures before Member 2 re-idealizes the window bases, so they
differ slightly from `results/member3/scores.csv`.*

### How close are the structures? (heavy-atom RMSD, Å; protein chain / window bases)

| | vs the paper's setup (#3) | vs the crystal |
|---|---|---|
| 1B8I, Amber trimmed (#1) | 0.76 / 0.19 | 0.31 / 0.18 |
| 1B8I, Amber full (#2) | 0.76 / 0.19 | 0.29 / 0.17 |
| 1B8I, Chimera full (#3) | — | 0.54 / 0.29 |
| 1IC8, Amber trimmed (#1) | 0.40 / 0.27 | 0.34 / 0.23 |
| 1IC8, Amber full (#2) | 0.42 / 0.28 | 0.30 / 0.20 |
| 1IC8, Chimera full (#3) | — | 0.62 / 0.42 |
| 1IC8, Chimera chain A only (#5) | 0.19 / 0.21 | 0.68 / 0.48 |

- **Amber trimmed and Amber full are equally close to the paper's setup**, so keeping the full
  complex in Amber does not bring us closer to the paper. Trimming is fine.
- **Chimera chain A only (#5) and the paper's setup are nearly identical in shape (0.19 Å), yet their
  1IC8 contacts differ hugely.** The difference is where Lys273's hydrogens point and how Asn270's
  side chain turns, which ProFlex is very sensitive to.
- **Some minimization is required:** the raw crystal with hydrogens added scores positive in 1B8I
  (+38), because a few contacts are tighter than the energy formula tolerates (e.g. Arg258–G20 O6 at
  2.49 Å).

## How long to minimize (condition 7)

![Minimization length](figures/minimization_length.png)

*Amber, vacuum, no restraints, run for up to 20,000 steps. Panel A: the structure keeps drifting from
the crystal. Panel B: the key base contacts fade.*

- The paper's 200 steps relieve clashes but are not converged (RMS gradient 1–3 kcal/mol/Å).
- Even 20,000 steps don't converge (gradient 0.11–0.15): in vacuum with full charges, charged groups
  keep collapsing onto each other.
- **So 200 steps is the right choice.** Longer minimization destroys the contacts we want to score.

## Running time (measured on one laptop core)

| | Amber (sander) | Chimera 1.8 |
|---|---|---|
| 1B8I + 1IC8 full complexes, together | **2.5 min** | **2 h 27 min** |
| 1B8I full complex alone | — | 15 min |
| 1IC8 full complex alone | — | 2 h 12 min |
| 1IC8 chain A + DNA | — | ~30 min |

## Substituted structures from both preparations

To compare with the paper end to end, we kept **both** structure sets. The Chimera 1.8 full-crystal
natives (#3) went through Member 2's unchanged substitution step
(`scripts/build_chimera_full_mutants.py`), giving 50 structures with the same `build_id`s as the Amber
set. They are shared as `mutants_chimera_full.zip` and scored in `results/member3/chimera_full/`.

![Structure sets](figures/structure_sets.png)

| | 1B8I | 1IC8 |
|---|---|---|
| Rank agreement of substitution penalties, Amber vs Chimera set | **0.96** | **1.00** |
| Top-5 penalised substitutions | the same five builds | the same five, in the same order |
| Native HB base / total, Amber set | −20.0 / −25.3 | −11.3 / −21.9 |
| Native HB base / total, Chimera set | −22.2 / −40.7 | −8.8 / −20.1 |
| Builds flagged `clash`, Amber / Chimera | 13 / 15 | 11 / 8 |

The three points off the diagonal are all `clash` builds, unrelaxed overlaps whose size depends on
exactly where the template's side chains sit: `1B8I_B_pos04_C` (Chimera: the new N4 is 2.17 Å from
Asn254 OD1), `1B8I_B_pos03_T` and `1IC8_A_pos06_G`.

To rebuild: run Chimera on the two crystals (`scripts/chimera_minimize.py`, about 2.5 h), then
`AMBERHOME=... python scripts/build_chimera_full_mutants.py` (seconds), then
`python scripts/score_proflex.py --set chimera_full`.
