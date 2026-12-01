# Structure issues to discuss with Member 2

*Abbreviations used here: **RMSD** root-mean-square deviation; **RMS** root mean square; **RCSB** Research Collaboratory for Structural Bioinformatics, which hosts the Protein Data Bank; **HB** hydrogen bond; **3DNA** three-dimensional nucleic acid structure analysis. Full list: [glossary](GLOSSARY.md).*

**Summary:** the template structures are well prepared. The problem is the 48 substituted structures:
the new base is dropped in without letting anything around it adjust, so half of them have atoms
overlapping. That follows the paper's own order of steps, but two of these overlaps create huge,
artificial score penalties.

← [Overview](member3_overview.md) · Checks run on the 50 PDBs in `mutants.zip` against the RCSB crystal
files and `src/hdprep/prepare.py` / `variants.py`.

![Clash audit](figures/clash_audit.png)

*Orange: the structures as built. Blue: the same structures after a short minimization of each one
(our comparison run). Every overlap disappears once the surroundings may adjust.*

## Issues

### 1. Substituted structures are never relaxed (main issue)
- Each **template** is minimized once (`prepare.py`). The substitutions are then made (`variants.py`)
  with no further minimization. Every atom outside the swapped base pair is identical to the native
  (max displacement 0.000 Å), so protein side chains cannot adapt to the new base.
- **This is the paper's order too.** Farrel et al. add hydrogens, minimize (100 + 100 steps), mutate with
  3DNA, then score. The paper never says the mutants were minimized.
- Our plan (task 2.4) asks to minimize every structure. Doing so would be a documented deviation.

### 2. So contacted positions have severe overlaps

| Build | Worst overlap | Distance | Effect on score (ProFlex ΔHB) |
|---|---|---|---|
| 1B8I_B_pos03_T | new T methyl ↔ Arg258 NH1 (C7–NH1 1.66 Å) | 0.94 Å | **+103 kcal/mol** |
| 1IC8_A_pos06_G | new C H5 ↔ Asn270 HD21 (and N4 2.19 Å from OD1) | 1.02 Å | **+86 kcal/mol** |
| 1IC8_A_pos06_A | new T methyl H ↔ Asn270 HD21 | 0.36 Å | +10 |
| 1IC8_A_pos04_C | new C H42 ↔ Lys273 HZ2 | 0.38 Å | +1.1 |
| 1B8I_B_pos02_C | G N2 ↔ Arg205 NH2 (two donors) | 2.08 Å | +0.1 (invisible to the HB term) |

Almost all involve flexible groups (Lys, Arg, Asn side chains, or the new thymine methyl), which a
short minimization moves out of the way.

### 3. New thymine methyls bump into the neighbouring sugar
In six builds (1B8I pos01_A, pos01_T, pos03_A, pos07_A; 1IC8 pos03_A, pos08_T) the new methyl's
hydrogens sit 1.0–1.5 Å from the next nucleotide's sugar hydrogens. The standard-shaped base is
fitted onto a crystal backbone that is held fixed.

### 4. The window is re-idealized, which the paper doesn't do
All 8 window base pairs, native included, are replaced by standard 3DNA bases before and after
minimization. The paper only uses 3DNA to mutate, so its native keeps the crystal bases.

### 5. The `clash` flag is correct but nothing acts on it
24 of 48 builds are flagged `clash`, matching these measurements, yet they are scored and passed on
like the rest.

## Checked and fine
- **Hydrogens on the new bases:** normal bond lengths (1.00–1.11 Å), in the base plane (≤ 0.035 Å).
- **Templates:** no chain breaks, capped termini; the only histidine is 10 Å from the window.
- **Template minimization:** atoms moved ≤ 1 Å from the crystal (RMSD 0.28 / 0.31 Å), and both paper
  contacts survive.
- **Atoms rebuilt by Amber** (1B8I only: Glu236, Arg239, Lys240, Asn262) are ≥ 7.6 Å from the window.
- **Reproducibility:** rerunning Member 2's `prepare.py` on another machine gives identical energies and
  coordinates (≤ 0.001 Å).

## For the Methods section
- **Minimization:** 200 steps in vacuum, no restraints, as in the paper. It is not converged (RMS
  gradient 1–3 kcal/mol/Å), but running longer makes things worse: the structure drifts from the
  crystal and the key contacts fade (see [minimization length](member3_chimera_comparison.md)).
- **Interface waters removed:** 5 in 1B8I, 1 in 1IC8.
- **1IC8 trimmed to residues 201–276**, out of 87–276 in the crystal. Partner proteins are removed (Exd in
  1B8I; the second HNF1α copy and the POU domain in 1IC8). The paper doesn't say whether it kept them.

## Questions for Member 2
1. Keep the paper's order (minimize once, then mutate), or also minimize each substituted structure?
   Either way, Member 4 needs a rule for the `clash` builds.
2. Should the native window keep its crystal bases (as in the paper) instead of re-idealized ones?
3. ~~Should minimization use the full crystal complex, partner proteins included?~~ **Answered: no need.**
   With Amber, trimmed and full complexes give the same scores, and both match the paper's exact
   Chimera 1.8 setup ([comparison](member3_chimera_comparison.md)). Keep the current Amber setup.
