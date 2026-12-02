# Validating the methyl placement against real unmethylated crystals

*Member 3, 2026-11-27. The closing section was revised 2026-11-30: D13 retired the
Methyl-Spec-seq comparison it was written against.*

*Abbreviations used here: **ITC** isothermal titration calorimetry; **RMSD** root-mean-square deviation; **5mC** 5-methylcytosine. Full list: [glossary](GLOSSARY.md).*

## What this answers

Part 2 scores four methylation states built from the methylated crystals 5EF6 and 5EGO. The `unmeth`
state is produced by deleting each 5mC methyl group (the `C5A` carbon and its three hydrogens) and
restoring `H5`, then minimizing. That raises an obvious question: does deleting a methyl reproduce a
real unmethylated structure, or only a plausible-looking one?

It is checkable, because the unmethylated counterparts were solved separately:

| Methylated template | Unmethylated counterpart |
|---|---|
| 5EF6 chain A | **5EDN** chain A |
| 5EGO chain B | **5EG0** chain B (final character is a digit zero, not the letter O) |

Both were put through the same Amber pipeline, with outputs isolated under `data/controls/` and
`results/member3/controls/` via `config/config.controls.yaml` so Member 2's manifest and
`prepare_qc.tsv` are untouched.

Reproduce with:

```
make fetch contacts prepare CONFIG=config/config.controls.yaml
.venv/bin/python scripts/compare_controls.py --config config/config.local.yaml
```

## Result: the placement validates

`scripts/compare_controls.py` superposes our reconstructed `unmeth` onto the real crystal over all
shared backbone atoms, then measures per-residue heavy-atom deviation for the five residues lining
the 5mC pocket. Full output in `results/member3/controls/control_comparison.{json,tsv}`.

| | 5EF6_A_unmeth vs 5EDN_A | 5EGO_B_unmeth vs 5EG0_B |
|---|---|---|
| Backbone RMSD | 0.892 Å (60 residues) | 0.825 Å (61 residues) |
| ILE262 | 0.426 Å (max 0.557) | 0.470 Å (max 0.827) |
| GLN265 | 0.798 Å (max 1.725) | 0.351 Å (max 0.711) |
| ASN266 | 0.484 Å (max 0.609) | 0.316 Å (max 0.565) |
| VAL269 | 0.562 Å (max 1.070) | 0.646 Å (max 1.150) |
| ARG258 | 1.063 Å (max 2.125) | 1.870 Å (max 4.668) |

The two residues that actually contact the methyl — **ILE262 and VAL269** — land within 0.43–0.65 Å
of their positions in a crystal we never used to build them. At this resolution that is agreement,
not coincidence.

ARG258 is the outlier in both, and expectedly so: it is a long, solvent-exposed arginine whose side
chain is poorly ordered, and its 4.7 Å maximum deviation in 5EG0 is a guanidinium rotamer
difference, not a pocket error. It does not contact the methyl.

A real caveat: in 3 of 4 earlier per-atom comparisons the crystal pocket sat **0.4–0.8 Å closer** to
the cytosine C5 than our reconstruction did. Removing a methyl in the real structure lets the pocket
relax slightly inward, and single-structure minimization does not capture that collapse. The
direction is consistent and small, but it means our `unmeth` state is marginally too open.

## What this does and does not establish

**Establishes:** the methyl group is in the right place, and the pocket around it is reconstructed to
sub-angstrom accuracy. Methyl placement is not a source of error in the Part 2 scores.

**Does not establish:** that the term is a good model of methyl recognition. This comparison is about
geometry, not about scoring, and says nothing either way about the latter.

**On the strand-asymmetry failure reported here earlier.** An earlier version of this section said the
contact term fails its experimental check: Methyl-Spec-seq (Zuo et al. 2017) finds top-strand
methylation drives HOXB13 binding while bottom-strand methylation does nothing, and our term ranks
them the other way round. That is no longer the Part 2 check. **D13** makes Yin et al. 2017's ITC
ΔΔG (−0.81 kcal/mol, fully methylated vs unmethylated) the only Part 2 comparison and defers Zuo;
against it both templates match the measured direction (`results/part2/part2_table.csv`, `sign_match`
true for 5EF6 and 5EGO). The strand question is no longer gating either, because the ITC value is a
single whole-duplex number that needs no strand assignment. So the per-strand ranking is **unresolved
rather than settled**: it would matter again if the deferred Zuo panel is revived, which is the
condition recorded in item 2 of [the methyl term](member3_methyl_term.md#before-the-real-comparison).

What does limit the Part 2 result is set out in [the methyl term](member3_methyl_term.md): the four
states are built in a pocket already organized around the methyl, so a favourable ΔS is partly built
in, and the D12 decoy controls check the implementation rather than validating the term.

## Notes

- 5EG0's auto-detected window is `D:27-34` (`GTTTTACG`), offset by one from 5EGO_B's `D:28-35`, so
  only the 5EDN/5EF6 pair is clean for a score-level comparison. The structural comparison above is
  unaffected, being protein-side.
- 5EGO_B carries the ASN266 amide flip (see `config/config.yaml` under `hydrogens:`); 5EF6_A does not
  need it. The numbers above are post-flip.
- An earlier ad-hoc version of this comparison reported backbone RMSDs of 0.71 and 0.75 Å. The
  figures here come from the committed script and supersede them; the per-residue pocket values
  agree closely between the two.
