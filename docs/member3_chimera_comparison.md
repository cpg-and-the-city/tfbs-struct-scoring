# Comparison: Chimera 1.8 vs Amber minimization of the two natives (Member 3), Nov 18

> **In progress.** The numbers below come from our geometry re-implementation, before ProFlex became
> the main scorer. ProFlex agrees on the main finding: the trimmed Chimera 1IC8 structure loses the
> Lys273 and Asn270 base contacts (ProFlex −0.6 and −1.6 kcal/mol). Results on the full crystal
> complexes and the minimization-length test will be added once the 1IC8 full-complex run finishes.

**Question:** does running the minimization in Chimera, as the paper did, instead of Amber change the
HB scores?

## Setup
- **Same input to both:** Member 2's pipeline output just before minimization
  (`data/prepared/amber/{name}/{name}_in.pdb`): protein chain, both DNA strands, window idealized,
  no hydrogens. Regenerated locally with `prepare.py`; it matches Member 2's files to ≤ 0.001 Å, and
  the Amber energies are identical.
- **Amber (Member 2):** tleap hydrogens, ff14SB/OL21, sander 100 SD + 100 CG, vacuum, no restraints.
- **Chimera 1.8 (build 38824, the paper's version):** `addh hbond true`, then `minimize` with 100 SD
  (0.02) + 100 CG (0.02), update interval 10 (`scripts/chimera_minimize.py`). Dock Prep defaults:
  AMBER ff12SB charges and parm10. In 1B8I it rebuilt incomplete side chains (Glu236, Arg239, Lys240,
  Asn262) with Dunbrack rotamers; tleap had built those atoms from templates.
- Both outputs were scored with the same model (`hb_farrel_first_v0`). These are the minimized
  structures before the window bases are re-idealized, so totals differ slightly from `results/member3/`.

## Results

| | Amber | Chimera 1.8 |
|---|---|---|
| 1B8I:B base / backbone / total (kcal/mol) | −14.48 / −2.62 / −17.10 | −15.99 / −12.60 / −28.58 |
| 1B8I:B Arg258 NH1 → G20 N7 | −5.87 | −3.20 |
| 1IC8:A base / backbone / total | −11.45 / −4.66 / −16.11 | **−1.06** / −3.94 / −5.00 |
| 1IC8:A Lys273 NZ → G304 N7 | −4.15 (θ 148°) | **0.00 (θ 105°)** |
| 1IC8:A Asn270 ND2 → A416 N7 | −4.87 (γ 30°) | −0.41 (γ 76°) |
| Heavy-atom RMSD between the two (max) | | 1B8I 0.58 Å (8.3 Å, rebuilt surface side chains); 1IC8 0.44 Å (2.0 Å) |

- **1B8I:** the base term agrees within 1.5 kcal/mol and the Arg258–guanine bond is found by both.
  The backbone term differs a lot (Arg205 N-terminus → O3′, Tyr228 → phosphate).
- **1IC8:** heavy atoms barely differ, but the base term collapses in Chimera. The Lys273 NH3+
  hydrogens end up staggered away from N7 (same N···N7 distance, 2.84 Å), and the Asn270 amide
  rotates out of the base plane. So the paper's highlighted Lys273 contact is **not** recovered from
  the Chimera 1.8 structure with our scorer.

## Interpretation
1. The HB term is very sensitive to **hydrogen and rotor placement**, not to the heavy atoms. A Lys
   NH3+ rotation or an Asn amide twist changes a ~4 kcal/mol bond to ~0. Two minimizers that agree to
   0.4 Å on heavy atoms can give base-term totals ten times apart.
2. Neither minimization converged: 1IC8 ends at positive energy in both (Amber +1886; Chimera +2842,
   gradient norm 79). With only 200 vacuum steps, the final rotor states depend on the starting
   hydrogens and the minimizer.
3. The Amber structures reproduce both paper contacts; the Chimera 1.8 structure does not reproduce
   Lys273. Since the paper reports Lys273, keep Amber as the main preparation and report this
   comparison as a sensitivity limitation in Methods.
4. Running Chimera 1.20 would mainly test ff12SB vs ff14SB. It is unlikely to change the conclusion
   that rotor placement dominates. Low priority.

## Possible follow-ups (not done)
- Optimize hydrogen rotors before scoring: sample the Lys NH3+ rotation, Ser/Thr/Tyr OH rotation and
  Asn/Gln amide flips for the best HB network, as tools like Reduce do. This would make scores less
  dependent on the minimizer, but it is another deviation from the paper.
