# Structure preparation audit (Member 3 → Member 2), Nov 18

These checks ran on the 50 PDBs in `mutants.zip`, compared against the RCSB crystal files (`make fetch`)
and `src/hdprep/prepare.py` / `variants.py`.

## Confirmed issues

### 1. Substituted structures are never relaxed. This is the main issue.
- `prepare.py` minimizes each **template** once. `variants.py` then swaps in 3DNA/Amber template bases
  and writes the files with no further minimization.
- Measured: in all 48 substitution builds, every atom outside the substituted base pair is identical to
  the native build (max displacement **0.000 Å**). Protein side chains cannot adapt to the new base.
- **This matches the paper's order of steps.** Farrel et al. (Methods, "Prediction algorithm") add
  hydrogens with Chimera 1.8, then minimize "using Chimera" with 100 steepest-descent steps (step size
  0.02) and 100 conjugate-gradient steps (step size 0.02, update interval 10). They then mutate with
  3DNA and compute the energies for each complex. The paper never says the mutants were minimized. The
  wording implies one minimization before mutation, which is what `prepare.py` does. The paper also
  does not state the force field, solvent, or restraints.
- Our plan (task 2.4: "add hydrogens to every structure and apply the short minimization") does ask for
  per-structure minimization. Doing it would be a documented **deviation** from the paper, chosen to
  remove the clash artifacts below.

### 2. As a result, contacted positions have severe overlaps
The worst contact for each build is below. Thresholds: heavy–heavy < 2.9 Å, H–H < 1.8 Å, H–heavy < 1.5 Å.

| Build | Worst contact | Distance |
|---|---|---|
| 1IC8_A_pos06_A | DT F416 H72 ↔ ASN270 HD21 | **0.36 Å** H–H; methyl C7 0.92 Å from HD21 |
| 1IC8_A_pos04_C | DC E304 H42 ↔ LYS273 HZ2 | **0.38 Å** H–H; H42 1.00 Å from NZ |
| 1IC8_A_pos04_T | DT E304 H72 ↔ LYS273 HZ1 | 0.89 Å H–H; 1.19 Å to NZ |
| 1B8I_B_pos03_T | DT D20 H72 ↔ ARG258 NH1 | **0.94 Å** H–heavy; scores +34 kcal/mol in the HB term |
| 1B8I_B_pos04_T | DT D21 H72 ↔ ASN254 OD1 | 0.87 Å H–heavy |
| 1B8I_B_pos03_C | DC D20 H42 ↔ ARG258 HH22 | 1.11 Å H–H |
| 1B8I_B_pos02_C | DG C14 N2 ↔ ARG205 NH2 | **2.08 Å donor–donor** (invisible to the HB term) |

Most are hydrogen or methyl overlaps with flexible groups (Lys NH3+, Arg guanidinium, Asn amide, the
new thymine methyl). A short restrained minimization should clear them easily. Unminimized, they
either dominate the score (+34 kcal/mol from a single contact) or go undetected (donor–donor).

### 3. A new thymine methyl clashes with the 5′ neighbour's sugar (DNA–DNA)
New T methyl hydrogens sit 1.00–1.46 Å from the neighbouring H2′/H2″ in 1B8I pos01_A, pos01_T,
pos03_A, pos07_A and 1IC8 pos03_A, pos08_T. In 1B8I pos01_A the heavy atoms overlap too (C7–C2′ 2.63 Å).
The standard base is fitted onto a locally distorted crystal backbone that is held fixed.

### 4. The manifest `clash` flag is right, but downstream code doesn't act on it
24 of 48 builds are flagged `clash`, and the flag agrees with these measurements. The files are still
delivered and scored as usual, so Member 4 would build motifs from them unless we agree on handling.

## Checked and fine
- **Hydrogen placement on the new bases:** X–H bond lengths are 1.00–1.11 Å and base hydrogens lie in
  the base plane (≤ 0.035 Å) in all 48 builds. The placement itself is correct; the problem is the
  unrelaxed surroundings.
- **Template preparation:** no chain breaks (all peptide C–N ≤ 1.5 Å). Termini are capped (NH3+ / OXT).
  The only His (1B8I HIS223, HIE) is 10 Å from the window.
- **Interface after template minimization:** interface residues moved ≤ 1.0 Å, and heavy-atom RMSD vs
  crystal is 0.28 / 0.31 Å. The paper contacts survive: Arg258 NH1–G N7 is 2.98 → 2.89 Å, and Lys273
  NZ–G N7 is 2.37 → 2.75 Å.
- **Atoms built by tleap:** these are only in 1B8I: Glu236, Arg239, Lys240 side chains (≥ 14 Å from the
  window) and Asn262 (7.6 Å). None are at the interface.

## Minor points to note in Methods
- **Minimization settings:** vacuum, no restraints, no counterions, 200 steps (`prepare.py: min_input`).
  1IC8's final energy is still +1886 (1B8I: −1353). I can't judge convergence without the RMS gradient
  in `min.out`, which isn't in the repo.
- **Interface waters were removed:** 5 in 1B8I and 1 in 1IC8. Water-mediated H-bonds are not scored,
  which matches the paper's setup as far as we know.
- **1IC8 was cut to residues 201–276**, out of 87–276 ordered in the crystal. This makes an artificial
  NH3+ terminus at Arg201, 6.4 Å from a phosphate. 1B8I's termini are the real chain ends.
- **Partner proteins are removed** before minimization: Exd (1B8I chain A), the second 1IC8 chain and
  the POU-specific domain.

## Requests for Member 2
1. Decide as a team whether to keep the paper's order (minimize once, then mutate) or to also minimize
   every build after substitution (a deviation, but it removes the clashes). If we minimize, treat
   native and mutants alike with the same protocol. Restrain the backbone
   and atoms far from the window (e.g. heavy atoms restrained except the substituted pair and protein
   residues within 6 Å of it), so differences come from the substitution and not from global drift.
2. Keep the `clash` QC, but recompute it **after** minimization, and report RMS gradient / final energy
   per build in the manifest or QC table.
3. Commit `min.out` (or the RMS gradient) for each template so convergence can be checked.

Until then, Member 3 scores are produced for all builds. `clash` builds should be treated as
provisional, and the team should agree on how Member 4 handles them.
