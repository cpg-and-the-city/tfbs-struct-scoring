# Member 3: hydrogen-bond scoring (task 3.1 decision note)

**Decision (revised Nov 18): score with MSU ProFlex 5.1, the current release of FIRST and the tool
Farrel et al. 2016 used.** Model identifier: `proflex_5.1`. The main scores are in
`results/member3/scores.csv` (`make score`).

ProFlex is open source (GPLv2 for academic use; github.com/psa-lab/ProFlex). `make proflex` clones it
into `tools/ProFlex`, pins commit `5808636` (release 5.1), and builds it. It needs a C/C++ compiler and
gfortran. On current compilers only the optional PostScript utility fails to build, and the build step
tolerates that.

## What ProFlex computes
- **Energy:** E = 8 [5 (2.8/d)¹² − 6 (2.8/d)¹⁰] · F(θ, φ, γ) kcal/mol, where d = donor–acceptor distance.
- **Filters** (ProFlex defaults; the paper states none of its own): D···A ≤ 3.5 Å, H···A ≤ 2.5 Å,
  D–H···A ≥ 110°, H···A–preacceptor ≥ 90°.
- **Hybridization** is assigned from bond counts. DNA atoms have no residue table and are typed by
  attached hydrogens: N with H is a donor, N/O without H is an acceptor. Phosphate oxygens are plain
  acceptors, not salt-bridge partners.
- **Sum:** we keep bonds between the target chain (1IC8: residues 199–279) and the 8 bp window on
  both strands. `hb_base` (DNA base atoms) and `hb_backbone` (sugar-phosphate) are summed with no
  energy cutoff. ProFlex's −1.0 kcal/mol default only applies to its rigidity analysis.

## Secondary scorer: our re-implementation (`make score-geometry` → `results/member3/geometry/`)
`src/hdscore/hbond.py` codes the same equation and exports every bond's θ, φ, γ and angular factor,
which ProFlex does not report. It is kept as an audit and debugging tool. Reading ProFlex's source
(`find_hbonds.cpp`) shows where it differs:

| | ProFlex (FIRST) | Our re-implementation |
|---|---|---|
| Ring-N acceptor (N7, N3) φ | worst of the angles to each ring neighbour (caps F near 0.35) | midpoint of the neighbours (F up to 1) |
| sp2–sp2 term | max(cos²φ, cos²γ), i.e. the more favourable one | min(cos²φ, cos²γ) |
| Cutoffs | 3.5 / 2.5 Å, θ ≥ 110° | 3.6 / 2.7 Å, θ ≥ 90° |
| Tyr OH donor | sp2 | sp3 |

On Member 2's 48 substitutions the two rank the native differences almost identically (Spearman
0.94 for 1B8I, 1.00 for 1IC8), but the magnitudes differ. The ring-N rule makes ProFlex score
Lys273 → G304 N7 at −0.5 kcal/mol, against −4.1 in ours.
