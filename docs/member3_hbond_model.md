# How hydrogen bonds are scored (tasks 3.1–3.2)


*Abbreviations used here: **FIRST** Floppy Inclusion and Rigid Substructure Topography (the algorithm ProFlex implements). Full list: [glossary](GLOSSARY.md).*

**Summary:** we score with **ProFlex 5.1**, the open-source current release of FIRST, the tool the
paper used. Each bond gets an energy from its distance and angles; we add up the bonds between the
protein and the 8 bp DNA window.

← [Overview](member3_overview.md)

## The energy of one hydrogen bond

**E = 8 × [5 (2.8/d)¹² − 6 (2.8/d)¹⁰] × F(angles)** kcal/mol

- **d** is the donor–acceptor distance. The bracket is most negative (−8) at d = 2.8 Å and turns
  positive (a penalty) when atoms are pushed closer than about 2.6 Å.
- **F** is between 0 and 1. It is 1 for ideal geometry and shrinks as the bond bends. Its exact form
  depends on whether donor and acceptor are planar (sp2) or tetrahedral (sp3).

A bond only counts if donor–acceptor ≤ 3.5 Å, hydrogen–acceptor ≤ 2.5 Å, and the
donor–H···acceptor angle ≥ 110° (ProFlex defaults; the paper states no other values).

## What we add up
- **Protein:** the target chain (1B8I chain B; 1IC8 chain A residues 199–279, the homeodomain).
- **DNA:** the 8 base pairs of the window, both strands.
- **Columns:** `hb_base` (bonds to bases), `hb_backbone` (bonds to sugar–phosphate) and `hb_total`.
  `hb_total_minus_native` is the substitution minus the native structure.
- No energy cutoff is applied to the sums.

## What is not scored: Farrel's π term

Farrel's function has three terms — multibody (weight 1), hydrogen bond (weight 1), π (weight 0.5).
This project implements the first two, the multibody one as a documented stand-in
(`hdmotif/baseline.py`), and drops the π term. `DECISIONS.md` D2 records the drop; the reasons are:

- **The functional form is not recoverable.** The paper and the first author's dissertation do not give
  enough detail to rebuild it — the same obstacle that made the multibody potential unrecoverable.
  Writing a plausible substitute and calling it Farrel's π term would make the reproduction claim
  wrong rather than merely incomplete.
- **It cannot bias what we report.** The research question compares `baseline` against
  `baseline + hbond`. The π term is absent from both arms, so it is held at zero on each side.
- **No aromatic stacking exists in these structures.** No Phe/Tyr/Trp/His ring comes within 5.5 Å of a
  window base in any of the four templates, in the crystal, the minimized template or the native build
  (`scripts/pi_survey.py` → `results/member3/pi_survey.tsv`).
- **Part 2 is unaffected.** Neither HOXB13 template has a π-type face-on contact to its window in the
  crystal, and a methyl is sp³ with no π system of its own, so this omission does not affect methyl surface classification.

**The cost, for Limitations.** Three cation–π contacts do exist, all in the Part 1 templates and all
present in the deposited crystals, so they are not artifacts of `make prepare`:

| contact | crystal | minimized | native |
|---|---|---|---|
| 1IC8 Lys273 NZ – E303 T | 3.46 Å / 30° | 3.77 Å / 37° | 3.80 Å / 37° |
| 1B8I Arg258 gdm – D19 T | 4.47 Å / 38° | 4.42 Å / 33° | 4.42 Å / 33° |
| 1B8I Arg205 gdm – D20 G | 4.70 Å / 38° | 4.44 Å / 37° | 4.44 Å / 36° |

Distance is centroid-to-centroid, angle is between the cation direction and the base-ring normal; a
small angle means the cation sits over the ring *face*, which the two-term model does not represent,
while a large angle means it approaches the ring *edge*, which is a hydrogen bond ProFlex already
scores. The 5.5 Å / 40° limits are reporting conventions, not published cutoffs.

Two of the three involve the residues the paper singles out, and Lys273 is the sharpest case: ProFlex
scores its two hydrogen bonds to G304 weakly (−0.6 and −0.5 kcal/mol, 6th and 8th of 8) because of the
ring-nitrogen angle rule, while the same NZ sits 3.46 Å over T303's face in the crystal — an
interaction the two-term model does not capture at all. So Part 1's ceiling sits structurally below
Farrel's 93%-of-columns figure, and the improvement we measure for the hydrogen-bond term reproduces
part of his 86% → 93% margin, not all of it. (A fourth candidate, 5EGO Arg220 – D31 T, appears only
after `make prepare` and at exactly the 5.5 Å limit, so it is excluded as a preparation artifact.)

## Running it
```
make proflex   # once: clones github.com/psa-lab/ProFlex into tools/, pins commit 5808636, builds it (needs gfortran)
make score     # writes results/member3/scores.csv, contacts.csv, run_metadata.json
```

## Our own re-implementation (withdrawn 2026-12-01)

**ProFlex 5.1 is now the only hydrogen-bond scorer.** Before ProFlex was running we coded the same
equation ourselves and kept it as an audit, because it reports every bond's angles, which ProFlex does
not. It has been withdrawn: `make score-geometry`, `scripts/score.py` and `results/member3/geometry/`
are gone, and `make score-relaxed` now runs ProFlex alone. Nothing in the reported results came from
it. Recover it from git history (before commit `member3-lock-d1-d6`) if the angle detail is ever
needed.

Some functions still live in `src/hdscore/hbond.py` and `src/hdscore/score.py` because ProFlex and the
burial calculation import shared plumbing from those same files (`Bonding`, `dna_map_from_window`,
`builds_from_manifest`, `read_pdb`, `sha256`, and all of `chem.py`). Splitting the two concerns apart
is deferred; the scorer is unreachable either way, since its command-line entry point is deleted.

Reading ProFlex's source showed where the two differed:

| | ProFlex (used) | Our re-implementation |
|---|---|---|
| Ring-nitrogen acceptors (N7, N3) | uses the worse angle to the two ring neighbours | uses their midpoint (more generous) |
| Planar–planar bonds | keeps the more favourable of two angle terms | kept the less favourable |
| Cutoffs | 3.5 Å / 2.5 Å / 110° | 3.6 Å / 2.7 Å / 90° |

![Score comparisons](figures/score_comparisons.png)

*Panel B: the two rank the substitutions almost identically (rank correlation 0.94 for 1B8I,
1.00 for 1IC8), but the sizes differ. Panel A is explained in the
[relaxed comparison](member3_relaxed_comparison.md).*
