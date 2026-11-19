# Comparison: paper protocol vs per-build minimization (Member 3), Nov 18

**Main result:** `results/member3/` follows the paper's order. The native is minimized once, then
mutated, then scored.
**Comparison only:** `results/member3/relaxed/` re-minimizes every build after substitution
(`make relax`, then `make score-relaxed`). This is a deviation from the paper, used to see how much the
unrelaxed clashes drive the scores.

## Protocol (`src/hdscore/relax.py`)
- Same tleap setup (ff14SB, OL21, 5CM parameters) and the same sander minimization as `prepare.py`:
  100 SD + 100 CG steps, step size 0.02, vacuum.
- Free to move: the whole 8 bp window (both strands), protein residues within 6 Å of a window base,
  and all hydrogens. The same free region is used for every build of a template, native included
  (`results/member3/relaxed/free_regions.json`).
- All other heavy atoms are restrained at 10 kcal/mol/Å².
- AmberTools from conda-forge in `/opt/miniconda3/envs/amber`. Run with `AMBERHOME` set if the path
  differs from `config.yaml`.

## QC (`results/member3/relaxed/relax_qc.tsv`)
- All 50 builds minimized. All 50 pass the manifest clash thresholds afterwards; before, 24 were `clash`.
- Final RMS gradient ≤ 0.70 kcal/mol/Å. Restrained atoms moved ≤ 0.41 Å, free atoms ≤ 1.75 Å.
- Worst case, `1B8I_B_pos03_T`: energy went from 189,770 to −1,260 kcal/mol, and its ProFlex HB difference from native
  from +102.8 to +13.9.

## Effect on scores (ProFlex, HB total minus native, kcal/mol)

| | 1B8I:B | 1IC8:A |
|---|---|---|
| Spearman, paper vs relaxed (24 substitutions), HB total | 0.87 | 0.75 |
| Spearman, base-only term | 0.87 | 0.74 |
| Native HB total, paper → relaxed | −25.35 → −25.21 | −21.94 → −18.82 |
| Largest substitution penalty, paper → relaxed | +102.8 → +13.9 | +86.2 → +5.1 |

- The ranking mostly survives; relaxation mainly removes the two clash outliers.
- Key native contacts after relaxation: Arg258 → G20 −11.2 → −10.5; Lys273 → G304 −1.1 → −1.1;
  Asn270 → A416 −10.2 → −5.4.
- With our geometry re-implementation the agreement was 0.83 (1B8I) and 0.57 (1IC8)
  (`results/member3/geometry/`), so ProFlex is less sensitive to the relaxation than our scorer.

## Takeaways for the team
1. Unrelaxed clashes mostly change the *magnitude* of penalties at contacted positions, above all the
   two outliers. The ranking is similar (Spearman 0.87 for 1B8I, 0.75 for 1IC8).
2. Member 4 can build motifs from both score sets as a robustness check. If the 1IC8 motif changes
   materially, report it as a limitation.
3. Keep the paper protocol as the main result. Longer or repeated vacuum minimization drifts away from
   the crystal (see `member3_chimera_comparison.md`, minimization-length test), so per-build
   minimization stays a robustness check.
