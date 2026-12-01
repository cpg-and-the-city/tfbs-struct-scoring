# Check against the paper (task 3.3)

*Abbreviations used here: **IC** information content; **AKL** average symmetric Kullback–Leibler divergence. Full list: [glossary](GLOSSARY.md).*

**Summary:** both contacts the paper highlights are found by ProFlex in our native structures.
Arg258 → guanine is the strongest bond in 1B8I. Lys273 → guanine in 1IC8 is present but weak; there,
Asn270 → adenine is the dominant base contact.

← [Overview](member3_overview.md)

## What the paper says
- Fig. 9C and the Discussion: the method "captures the hydrogen bonds formed between arginine 258 and
  lysine 273, respectively, and the guanine of the conserved G:C base pair".
- The paper gives **no energies, distances or bond counts** for these contacts, and no per-protein
  accuracies. Those appear only as images in Figs. 7 and 9. So the checkable claim is
  *"the bond is detected"*.

## What we find

![Native contacts](figures/native_contacts.png)

| Protein | Paper's contact | Found? | Energy (ProFlex) | Rank among the protein's bonds |
|---|---|---|---|---|
| 1B8I (Ubx) | Arg258 → guanine G20 | ✅ two bonds, N7 and O6 | −6.5 and −4.5 kcal/mol | 1st and 3rd of 13 |
| 1IC8 (HNF1α) | Lys273 → guanine G304 | ✅ two bonds, O6 and N7 | −0.6 and −0.5 kcal/mol | 6th and 8th of 8 |

**Why Lys273 scores weakly:** the lysine nitrogen sits only 2.4 Å from the guanine N7 in the crystal,
and ProFlex's angle rule for ring nitrogens penalizes that geometry. The bond is detected; it just
isn't large.

## Paper-wide numbers (for context; not specific to our two proteins)
- 93% of 44 core motif columns are predicted correctly with the full scoring function, against 86% with
  the multibody potential alone and 63% with DDNA3. A column is correct when its IC-weighted Pearson
  correlation with the reference is ≥ 0.25.
- Wilcoxon P values, full function vs multibody: 0.003 (χ²), 0.003 (AKL), 0.048 (Euclidean).
