# Member 3: native check against the paper (task 3.3)

Run: `make score` on the 50 builds from Member 2's `mutants.zip` (Nov 18). Model `hb_farrel_first_v0`;
config and input hashes are in `results/member3/run_metadata.json`. All 50 builds scored with `status = ok`.

## Paper-highlighted contacts: both recovered

| Template | Paper | Found (native build) | d (Å) | θ (°) | E (kcal/mol) | Rank in native |
|---|---|---|---|---|---|---|
| 1B8I:B | Arg258 → guanine | ARG258 NH1 → DG D:20 N7 (window pos 3, ref strand) | 2.89 | 163 | −5.91 | 1st of 14 |
| | | ARG258 NH2 → DG D:20 O6 | 2.72 | 150 | −0.95 | |
| 1IC8:A | Lys273 → guanine | LYS273 NZ → DG E:304 N7 (window pos 4, ref strand) | 2.75 | 147 | −4.06 | 2nd of 8 |
| | | LYS273 NZ → DG E:304 O6 | 2.84 | 134 | −0.60 | |

The residue numbers match the author numbering in the prepared files. Both arginine and lysine
contact the guanine Hoogsteen edge (N7 and O6) in the major groove.

Native totals: 1B8I:B −16.36 kcal/mol (14 bonds; base −13.74). 1IC8:A −15.77 kcal/mol (8 bonds).

Substitutions that remove these guanines raise the energy, as expected:
- 1IC8 position 4 G→C or G→T: −11.10 kcal/mol (+4.66 vs native).
- 1B8I position 3 G→A: −15.48. G→C: −9.43.

## Issues found

1. **Unrelaxed clashes dominate some scores.** `1B8I_B_pos03_T` totals +33.95 kcal/mol because the new
   thymine O4 sits 2.20 Å from ARG258 NH2 (+43.4 for that one contact). The repulsive wall of the
   12-10 radial term is steep. Mutants are not re-minimized after substitution, so these values describe
   an unrelaxed structure, not the binding preference. Options to decide with Members 2 and 4:
   re-minimize the mutants (task 2.4), cap each contact's positive energy, or exclude `clash` builds.
2. **Donor–donor clashes are invisible to the HB term.** For example, `1B8I_B_pos02_C` has guanine N2
   2.08 Å from ARG205 NH2. Both are donors, so no H-bond is evaluated and the build scores almost
   the same as native (−16.33). The baseline or a clash term has to catch these.
3. **Phosphate oxygens score near zero.** Typed as sp2 acceptors, they get the cos²φ factor, which is
   ideal at φ = 180°. Phosphate geometry gives φ ≈ 105–130°, so short, plausible salt-bridge
   contacts (e.g. ARG256 NH1 → OP2 at 2.71 Å, −0.008) contribute almost nothing. This affects
   `hb_backbone` only, not `hb_base`. It should be resolved together with the angular-form check in
   `member3_hbond_model.md`.
4. Many substitutions score exactly the native value. Those positions have no base-specific H-bond in
   this model (e.g. 1B8I positions 1, 5, 7, 8). This is expected for an HB-only term.
