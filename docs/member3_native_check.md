# Member 3: native check against the paper (task 3.3)

`make score` (ProFlex 5.1) was run on Member 2's 50 builds (`mutants.zip`, Nov 18). All 50 scored.

## What the paper reports
- **Discussion and Fig. 9C:** the IE function "captures the hydrogen bonds formed between arginine 258 and
  lysine 273, respectively, and the guanine of the conserved G:C base pair" (1B8I:B and 1IC8:A).
- **Fig. 9A:** adding the HB term improves prediction accuracy for 1B8I:B and 1IC8:A. The values
  appear only in the figure image.
- The text gives **no** HB energies, distances or counts for these contacts, and no per-chain
  accuracies or JASPAR IDs. Those are only in Figs. 7 and 9.
- **Paper-wide numbers in the text:** 93% of 44 core columns are correct with IE, against 86% with MB
  and 63% with DDNA3. A column is correct when its IC-weighted PCC is ≥ 0.25. Wilcoxon P values for IE
  vs MB are 0.003 (χ²), 0.003 (AKL) and 0.048 (Euclidean).

## Our natives (ProFlex)

| Template | Total (base / backbone), kcal/mol | Paper contact | ProFlex energy | Rank |
|---|---|---|---|---|
| 1B8I:B | −25.35 (−19.96 / −5.39), 13 bonds | ARG258 NH1 → DG D:20 N7 (pos 3) | −6.49 | 1st |
| | | ARG258 NH2 → DG D:20 O6 | −4.54 | 3rd |
| 1IC8:A | −21.94 (−11.31 / −10.63), 8 bonds | LYS273 NZ → DG E:304 O6 (pos 4) | −0.60 | 6th |
| | | LYS273 NZ → DG E:304 N7 | −0.52 | 8th |

- **1B8I:** the Arg258–guanine bidentate bond (N7 + O6) is the dominant base contact. ✔
- **1IC8:** the Lys273–guanine bond is detected, but it is weak (−1.1 kcal/mol total). Asn270 → A416
  (−10.2) dominates the base term. The crystal N···N7 distance is 2.37 Å, and ProFlex's ring-N angle
  rule penalizes the geometry. The paper shows this contact as a rendering (Fig. 9C) with no energy, so
  "detected" is the strongest claim we can check. ✔ detected, but not dominant.

## Effect of substitutions (ProFlex, `hb_total_minus_native`)
- Largest penalties are at the contacted positions: 1B8I pos 2–4 (+2 to +11) and 1IC8 pos 4 and 6
  (+0.5 to +10).
- Two clash builds have very large penalties: `1B8I_B_pos03_T` +102.8 and `1IC8_A_pos06_G` +86.2. These
  are unrelaxed overlaps (see `member3_prep_audit.md`), not binding preferences.
- Positions with no base-specific contact score exactly native.
