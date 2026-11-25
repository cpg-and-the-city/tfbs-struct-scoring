# How hydrogen bonds are scored (tasks 3.1–3.2)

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

## Running it
```
make proflex   # once: clones github.com/psa-lab/ProFlex into tools/, pins commit 5808636, builds it (needs gfortran)
make score     # writes results/member3/scores.csv, contacts.csv, run_metadata.json
```

## Our own re-implementation (audit only)
Before ProFlex was running we coded the same equation ourselves (`make score-geometry` →
`results/member3/geometry/`). It is kept because it reports every bond's angles, which ProFlex does
not. Reading ProFlex's source showed where the two differ:

| | ProFlex (used) | Our re-implementation |
|---|---|---|
| Ring-nitrogen acceptors (N7, N3) | uses the worse angle to the two ring neighbours | uses their midpoint (more generous) |
| Planar–planar bonds | keeps the more favourable of two angle terms | kept the less favourable |
| Cutoffs | 3.5 Å / 2.5 Å / 110° | 3.6 Å / 2.7 Å / 90° |

![Score comparisons](figures/score_comparisons.png)

*Panel B: the two rank the substitutions almost identically (rank correlation 0.94 for 1B8I,
1.00 for 1IC8), but the sizes differ. Panel A is explained in the
[relaxed comparison](member3_relaxed_comparison.md).*
