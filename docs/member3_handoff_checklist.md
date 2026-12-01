# Handoff checklist: Members 1 & 2 → Members 3 & 4

*Written 2026-11-25. **Historical — all three pieces were delivered; superseded 2026-11-29.***

*Abbreviations used here: **ITC** isothermal titration calorimetry; **5mC** 5-methylcytosine; **5CM** the residue name for 5-methylcytosine in Protein Data Bank and AMBER files. Full list: [glossary](GLOSSARY.md).*

> **This page is kept as a record of what was asked for, not as an open list.** All three pieces
> arrived: `make methylate` (PR #3), the eight methylation-state structures and their manifest rows
> (PR #3, #5), and Part 2 is scored — see [the methyl term](member3_methyl_term.md) and
> `results/part2/part2_table.csv`. `make decoys` (PR #12) later added the D12 decoy controls.
> For what is actually outstanding, read [docs/DECISIONS.md](DECISIONS.md); where this page and
> DECISIONS disagree, DECISIONS wins. Two items here were overtaken by decisions rather than
> delivered: the clash question (D8: as built, no cap or exclusion, for the primary result) and the
> Zuo 2017 Methyl-Spec-seq comparison (D13: Yin 2017 ITC is the only Part 2 check; Zuo deferred).
>
> **All four questions below are now settled:** site naming by contacting residue (Ile262 /
> Val269), and D13 removes the strand gate entirely; clash handling by D8; Part 2 stays Amber-only
> because Chimera 1.8 has no 5mC residue (`member2_structures.md`); and the baseline does not
> reward methyl packing — it excludes `C5A` on purpose. What Members 4 and 5 need now is in
> [the Member 3 handoff](member3_handoff_to_members_4_5.md).

Part 1 scoring is finished: 50 builds scored with ProFlex 5.1. Part 2 (methylation) needs three more
pieces before it can be scored — the `make methylate` build step, eight methylation-state structures,
and their manifest rows. This page sets out what each piece is, so we can agree on who does what.

← [Overview](member3_overview.md)

## Member 1 — measurements and strand convention

The window files for both HOXB13 structures are already in the repo and ready to use:
`results/member2/windows/5EF6_A.json` and `5EGO_B.json`, each with the CpG located and the contacting
residues listed. The 5EF6 window is `CTCGTAAA`, so the CpG sits at window positions 3–4.

Two more inputs are needed before our scores can be compared with experiment:

- **The Methyl-Spec-seq measurements for HOXB13**, as a table of methylation state, measured effect
  and uncertainty. This is what the computed ΔS values get compared against.
- **Which strand the assay treats as "top."** 5EF6 and 5EGO label their ref and comp strands in
  opposite directions, so "top strand" points at different strands in the two structures until we fix
  a convention.
- **Confirmation that the CpG the assay measures** is the one at window positions 3–4 in
  `5EF6_A.json`, and its equivalent in `5EGO_B.json`.
- **Which methylation states the measurements cover.** If they cover only unmethylated and fully
  methylated, the two hemimethylated structures will be predictions with no measured counterpart.
  That is fine, but it changes what the comparison figure can show.

## Member 2 — the methylation build step and eight structures

`make methylate` is currently a placeholder, so no Part 2 structures exist yet. Three pieces turn it
into a working step:

- **Complete the `make methylate` target.** Most of the chemistry is already written:
  `src/hdprep/methylate.py` provides `add_methyl` and `remove_methyl`, which place the C5A methyl
  carbon in the ring plane at the template bond length and leave the crystal ring untouched. What
  remains is the driver around them — loop over the four states and both templates, write the PDBs to
  `data/mutants/`, compute `rmsd_protein` and `rmsd_dna`, then call `manifest.upsert`.
  `scripts/mutate.py` does the same job for Part 1 and is a close model.
- **Eight structures:** four states (`unmeth`, `hemiTop`, `hemiBot`, `full`) × two templates
  (5EF6_A, 5EGO_B). The prepared templates `data/prepared/5EF6_A.pdb` and `5EGO_B.pdb` are already in
  place.
- **Eight manifest rows** appended to `results/member2/manifest.csv`, which currently holds the 64
  Part 1 rows. The Part 2 schema in `src/hdprep/manifest.py` expects `position` and `base` empty,
  `meth_state` as one of the four names, and `build_id` in the form `5EF6_A_hemiTop`.

Two things worth knowing about how the pieces fit together:

- **Scoring reads the manifest, not the directory** (`src/hdscore/proflex.py:119`). A PDB with no
  matching manifest row is skipped quietly rather than reported, so the rows matter as much as the
  files.
- **Three cases produce valid-looking scores rather than errors**, so they are worth a check before
  handover: `5CM` placed on the intended strand for `hemiTop` versus `hemiBot`; `unmeth` containing no
  `5CM` at all; and the manifest validating with
  `python -c "from hdprep import manifest; manifest.read('results/member2/manifest.csv')"`.

Also useful to know: whether Chimera-prepared Part 2 templates are planned. Part 1 is scored on both
the Amber and Chimera 1.8 sets. If Part 2 uses Amber only, we simply note that in the write-up.

## Four questions to settle

These are choices rather than tasks, and each one shapes work further down the line.

| Question | Why it matters | Who it involves |
|---|---|---|
| Do we name methylation sites by contacting residue (Ile262 / Val269) or by strand? | 5EF6 and 5EGO label their strands in opposite directions, so top/bottom swaps meaning between the two structures | Members 1, 2, 3 |
| For Part 1, do we keep the paper's order of steps or minimize every substituted structure? | 24 of the 64 rows are marked `clash`. Two of them pick up large penalties that come from the overlap rather than from biology (`1B8I_B_pos03_T`, +103 kcal/mol). Task 3.4 stays provisional until we choose | Members 2, 3, 4 |
| Does Part 2 also get Chimera-prepared templates? | Decides whether the Part 1 and Part 2 comparisons are set up the same way | Members 1, 2, 3 |
| Does Member 4's baseline contact score already reward methyl packing? | If it does, the methyl term would count the same effect twice in the combined model | Members 3, 4 |

One suggestion on the second question: report the paper's order as the main result, note the two builds
whose penalties come from the overlap, and cite the already-computed minimized set in
`results/member3/relaxed/` as a sensitivity check. That keeps us consistent with the paper while
showing what changes when the structures are allowed to relax. Details and evidence:
[member3_prep_audit.md](member3_prep_audit.md).

## When Part 2 is ready to score

Scoring can begin once these five are in place:

- [ ] `make methylate` runs start to finish
- [ ] Eight PDBs in `data/mutants/`, named to match their `build_id`s
- [ ] `results/member2/manifest.csv` holds 72 rows and passes schema validation
- [ ] `5CM` strand placement checked for `hemiTop` and `hemiBot`; `unmeth` confirmed to have none
- [ ] Methyl-Spec-seq numbers and the assay's strand convention recorded somewhere we can cite

Member 3's sequence from there: freeze `scoring.methyl` in `config/config.yaml`, then `make
methylate`, `make score`, `make score-geometry`, then figures and write-up. The weights get frozen
first so they are fixed before anyone sees the measured effects — standard practice for keeping a
comparison clean.
