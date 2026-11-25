# Methyl-contact term for 5-methylcytosine (task 3.5)

**Summary:** the term is built, tested and ready. On the real HOXB13 structures it finds the two
contacts Yin et al. 2017 describe: one methyl packs against **Ile262** (score −3.9) and the other
against **Val269** (−1.0). The controls behave as required. It is waiting for the properly built
methylation-state structures (task 2.5).

← [Overview](member3_overview.md) · Code: `src/hdscore/methyl.py` · Check: `scripts/methyl_check.py` →
`results/member3/comparisons/methyl_check.csv`

![Methyl check](figures/methyl_check.png)

*Blue bars remove methyls from the crystal structure in place, as a stand-in for the four
methylation states. Gray and orange are controls: a methyl moved far from the protein must score 0,
and one pushed into the protein must score worse than the crystal.*

## What it measures
For each 5mC methyl carbon (residue `5CM`, atom `C5A`) on either strand of the 8 bp window, against
the target protein chain:

| Feature | Definition | Meaning |
|---|---|---|
| **contact** | number of nonpolar protein atoms within 4.0 Å, tapering smoothly to 0 at 5.0 Å | how well the methyl is packed |
| **clash** | Σ (overlap)², counting any protein heavy atom closer than (2.0 Å methyl radius + its Bondi radius − 0.5 Å) | crowding |
| **score** | −1 × contact + 10 × clash | negative = favourable; an empirical score, **not kcal/mol** |

"Nonpolar" means side-chain carbons with no bonded N or O, plus Met/Cys sulfur. Polar atoms never
count as contacts but do count for clashes. All values are in `config.yaml` → `scoring.methyl`.

## Results on the HOXB13 natives (both cytosines methylated)

| | Methyl facing Ile262 | Methyl facing Val269 | Both |
|---|---|---|---|
| 5EF6 | −3.9 (Ile262 CG1, CG2, CD1 at 3.6–3.7 Å; CB at 4.2 Å) | −1.0 (Val269 CG2 at 3.6 Å) | −4.9 |
| 5EGO | −3.8 | −1.1 (Val269 CG2 at 3.3 Å) | −4.9 |

The two structures agree closely, and the two methyls differ, so the score depends on each methyl's
surroundings rather than simply rewarding every added methyl (a concern raised in the spec).

## Controls

| Control | Required | Result |
|---|---|---|
| Methyl moved 10 Å from the protein | ≈ 0 | 0 ✅ |
| Methyl pushed 0.8 Å into the protein | worse than the crystal | −4.9 → −2.2 (5EF6), −4.9 → +1.0 (5EGO) ✅ |
| Severe overlap (synthetic test, 0.8 Å inside the clash distance) | unfavourable (> 0) | ✅ |
| Polar atom nearby | not a contact | ✅ |
| Same state scored twice; rigid rotation | identical | ✅ |
| No methyl in the window (all of Part 1) | exactly 0 | ✅ (all 50 builds) |

*A moderate 0.8 Å push gains new contacts while it adds overlap, so in 5EF6 the total stays slightly
negative. Larger overlaps become positive. If the team wants clashes to dominate sooner, raise
`w_clash` before comparing with any measurements.*

## Before the real comparison
1. **Use properly built state structures.** Removing a methyl in place leaves everything else
   unchanged; Member 2's state structures (task 2.5) should replace this stand-in.
2. **Map strands to the assay.** Our "ref/comp" strands follow each structure's window file, so
   5EF6 and 5EGO label them oppositely. Name sites by the contacting residue (Ile262 vs Val269) and
   agree with Members 1 and 2 which one is "top" in the Methyl-Spec-seq data.
3. **Freeze `scoring.methyl`** (distances, radii, weights) before looking at the measured effects.
4. **ΔS = S(methylated) − S(unmethylated).** The unmethylated state scores 0, so ΔS is simply the
   methylated score, per strand or combined. Hydrogen-bond changes are reported separately in the
   `hb_*` columns.
5. **Check for overlap with the baseline.** Member 4's stand-in contact score may already reward
   packing; agree on this to avoid counting it twice.

## Hydrogen bonds with 5mC (ProFlex check)
ProFlex has no definition for `5CM`, so it types the atoms by counting hydrogens. It gets them right:
N4 is a donor, N3 and O2 are acceptors, and the methyl is nonpolar, exactly like cytosine. Both HOXB13
natives score without errors (5EF6 −31.8, 5EGO −36.7 kcal/mol).
