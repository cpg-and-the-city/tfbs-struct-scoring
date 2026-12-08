# Final report outline

**Due 11:59pm Wednesday 10 December 2026.** One write-up for the group, technical-paper form, per
`resources/FinalProjectGuidelines.pdf`. No page limit or formatting spec is given.

Write into this file's structure, or copy a section's bullets into whatever editor the group settles
on. Every number below has its source file named; take numbers from the file, not from this outline,
in case an arm is re-run before submission.

## Scope decision (settled 8 Dec)

**Part 2 is nonpolar burial only.** The methyl-contact term (`src/hdscore/methyl.py`) is deleted on
`hoxb13-two-scores` and does not appear in the paper — not in Methods, not as a superseded approach.
The 3 December talk already presented burial, so the paper and the talk agree.

Both PRs are merged as of 8 December: #20 (four-copies test) and #21 (burial scoring). `main` now
has `src/hdscore/methyl_burial.py` and no methyl-contact term, so Methods describes code that is on
`main`. Tests: 115 passed, 1 skipped.

## The spine

> An added interaction term earns its keep exactly where the interaction it encodes is present and
> strong enough to discriminate — and where it is silent, that silence is a result, not a gap.

- **Part 1 tests it positively.** The H-bond term transforms one chain and barely moves the other,
  in proportion to the strength of the contact it encodes, and is correctly silent where no such
  contact exists.
- **Part 2 tests it at the boundary.** A methyl group makes no hydrogen bonds, so the term cannot
  respond to methylation at all. A different observable does respond — but only once the comparison
  is built so that it could have failed.

Part 2 is a confirmation of the thesis, not a failed sequel. Write it that way.

---

## 1. Title

Working: *Where an explicit hydrogen-bond term helps: reproducing Farrel et al. (2016) and testing
its scope on CpG methylation.*

"Scope" is doing real work in that title — it is what earns Part 2 its section.

## 2. Authors

Five members; decide author order separately. Note the per-section contributions at the end or in a
contributions footnote, since the division is clean.

## 3. Abstract

Four beats, one or two sentences each.

1. **Problem.** Structure-based motif prediction leans on knowledge-based potentials fitted to
   averaged contacts, which dilutes the specific base contacts that actually carry specificity.
2. **Approach.** Reproduced Farrel's integrative function on two homeodomain chains under a
   pre-registered design lock, then tested whether the same terms extend to CpG methylation.
3. **Results.** Core-column symmetric KL 2.87 → 0.28 on 1B8I:B and 2.94 → 2.72 on 1IC8:A; all six
   protein × scope combinations improved. On methylation the Part 1 terms returned exactly zero,
   while a nonpolar-burial measure recovered the measured strand order in 8 of 8 starts from each of
   two crystals.
4. **Conclusion.** A parameter is identifiable only where its mechanism is strong; silence is
   informative.

Write this last.

## 4. Introduction

Follow the guidelines' five beats.

- **(a) Area and question.** Predicting which DNA sequence a transcription factor binds, from a
  single crystal structure of one complex. Specific question: does adding an explicit hydrogen-bond
  term to an integrative energy function improve the predicted motif, and does that benefit extend
  to a chemical modification of the DNA?
- **(b) Why it matters.** Motif prediction from structure generalizes to factors with no SELEX or
  ChIP data. CpG methylation changes binding affinity for many factors and is not represented in any
  standard motif model.
- **(c) Prior work and why a new approach is needed.** Farrel et al. 2016 combine a Liu et al. 2005
  multibody statistical potential, an explicit H-bond term and a π term. **The multibody potential
  was never released, and it was trained on 141 complexes that include both chains we test.** That
  single fact motivates the untrained stand-in baseline and pre-empts the obvious objection to our
  Part 1 result. Introduce the pre-registration here too: every weight, cutoff and rule was frozen
  and git-tagged `design-lock-v1` before any comparison ran, and `make compare` refuses to run
  unless the tag is an ancestor of HEAD. This is an epistemic claim, not a procedure, so it belongs
  in the Introduction and gets one line in Methods.
- **(d) Methods and why they fit.** Physics-based scoring on minimized crystal coordinates;
  exhaustive enumeration of an 8-bp window under a position-independence assumption; comparison
  against experimentally determined motifs and calorimetry.
- **(e) Roadmap.** One sentence.

## 5. Methods

Target: another expert can rerun it. Most of the content already exists in `docs/member*.md` and
`docs/DECISIONS.md` — this is consolidation and a voice change, not new writing.

### 5.1 Structures and curation
1B8I chain B (Exd homeodomain, 2.4 Å) and 1IC8 chain A (HNF1α, 2.8 Å, residues 199–279 — the
homeodomain only, since the POU-specific domain also contacts bases) for Part 1. 5EF6 chain A
(HOXB13 + methylated DNA, 3.0 Å), 5EGO chain B (HOXB13–MEIS1) and 5EDN chain A (HOXB13 +
unmethylated DNA) for Part 2; 5LTY as a 5mC geometry reference only. One copy per crystal.
State that copies within a crystal are not identical and cite the replicate figure (below).

### 5.2 Preparation (`make contacts prepare`) — Anoushka
3.9 Å contact definition, 8-bp window, 7 contacted nucleotides in 1B8I and 5 in 1IC8. Hydrogen
placement, histidines neutral, two asparagine flips (1B8I Asn254, 5EGO Asn266). Amber ff14SB and
DNA.OL21. One minimization: 100 steepest-descent + 100 conjugate-gradient, matching Farrel's step
counts in a different program (they used Chimera 1.8). State explicitly that minimization relaxes
local strain and cannot cross barriers — the Discussion depends on this.

### 5.3 Variant construction — Anoushka
Part 1: all 8 window positions × 3 alternative base pairs + native = 25 builds per chain, with the
native window re-idealized from 3DNA standard bases so native and variants are built identically.
Clashes kept as built (Farrel does not repair them); capped and re-minimized arms run as controls.
Part 2: 5EDN and 5EF6 trimmed to common chain A residues 217–276 and an 18-bp duplex; each template
supplies four states (none, top only, bottom only, both) by deleting methyls.

### 5.4 Scoring — Kirti
H-bond term: Farrel Eq. 2 computed in ProFlex 5.1 (FIRST), pinned at commit 5808636, default
geometric cutoffs (D–A ≤ 3.5 Å, H–A ≤ 2.5 Å, D–H–A ≥ 110°).
Baseline: an untrained chemistry-weighted contact score standing in for the multibody potential,
labelled a stand-in throughout (D1).
π term: not implemented; no aromatic ring sits within 5.5 Å of any window base, so it would
contribute zero (D2a). Report 2 of 3 terms.
Combination: Farrel Eq. 5 min-max normalization of each component over the 65,536-sequence reference
panel, equal weights.
Nonpolar burial: solvent-accessible surface of each 5mC methyl carbon, 131,072 Fibonacci-sphere
points, methyl radius 2.0 Å, probe 1.4 Å. Points covered by either DNA strand are excluded first;
remaining points are classified as covered exclusively by nonpolar protein atoms, exclusively by
other protein atoms, or by both. Only the exclusively-nonpolar area is summed. Report the mixed and
clash diagnostics and state that they carry zero weight.

### 5.5 Motif construction — Neha
Score all 4^8 = 65,536 sequences by addition under position independence; keep the top
α = 0.01 / (contacted nucleotides); count bases per column.

### 5.6 Comparison and metrics — Vedika
JASPAR 2014 MA0222.1 and MA0046.1, the release Farrel used. Fixed register from the position map,
not a free alignment (C1); an alignment check is reported as a diagnostic. Symmetric KL with a 0.25
pseudocount (D4); IC-weighted PCC with a 0.25 threshold (Persikov & Singh 2014). Three column
scopes: `aligned` (every window position with a JASPAR column — the primary metric), `contacted`,
and `core` (the four highest-IC mapped columns, D6). A flat motif is included as a scale bar.

### 5.7 Controls and statistics — Kirti / Sriya
Decoy CpGs placed by distance before any scoring. Replicate null: eight 0.05 Å jittered starts per
build, re-minimized — describe these as technical repeats of one pose, not independent samples.
Four-copies test: all four crystallographic copies of 5EF6 and 5EDN scored, Welch's t-test on the
between-crystal difference against the within-crystal spread. Mixed-area sensitivity at 0 %, 50 %
and 100 % inclusion.

## 6. Results

**No interpretation in this section.** Report the numbers and let Discussion explain them. This is
not a stylistic preference — the guidelines say so explicitly, and our two negative results read as
confident rather than defensive when stated flat.

### 6.1 Part 1: predicted motifs against JASPAR
All six protein × scope combinations improved. Core-column symmetric KL 2.8715 → 0.2807 (1B8I:B) and
2.9356 → 2.7175 (1IC8:A); aligned-scope changes −1.669 and −0.174. Source: `results/compare/deltas.csv`.
Per-column: of 11 aligned columns, 5 change; 4 reach their IC-weighted PCC ceiling, two of those from
anti-correlated (pcc_ic ≈ −0.28) to r = 1.00; one column (1B8I w5/J7) worsens, −0.079 → −0.424.
Source: `results/compare/position_deltas.csv`, `per_position.csv`. Figures: F1–F3.

### 6.2 Part 1: contact geometry
Arg258 NH1→G20 N7 (−6.27) and NH2→G20 O6 (−4.58), total −10.85 kcal/mol. Lys273 NZ→G304 N7 (−0.52)
and O6 (−0.60), total −1.12. Source: `results/member3/contacts.csv`. Figure F4.
Discrimination: on 1B8I, 9 of 24 single-base swaps score worse than native, 0 better, 15 identical;
on 1IC8, 6 worse, 0 better, 18 identical. Source: `results/member3/discrimination_by_build.tsv`.

### 6.3 Part 2: the Part 1 terms on methylation states
Fixed poses: `base_total` and `hb_base` differences are exactly 0.0000 for all four states on both
templates. Source: `results/part2/part2_table.csv`.
After one local minimization, across eight matched starts: mean normalized full-minus-unmethylated
−0.00071 (SD 0.00185, 7/8 negative) on 5EF6 and +0.00685 (SD 0.00177, 0/8 negative) on 5EGO.
Cross-crystal decomposition: methylated 5EF6 minus unmethylated 5EDN gives −5.095 kcal/mol in base
H-bonds, of which −5.017 is the template change with DNA held unmethylated and −0.079 is restoring
the methyls.
Four-copies test: on `hb_base` the between-crystal difference is 4.40 against a within-crystal
spread of up to 10.72 (Welch p = 0.138); on `hb_total`, 8.98 with p = 0.024.
Source: `docs/part2_crystal_noise_check.md`.

### 6.4 Part 2: nonpolar burial
Top-strand minus bottom-strand methyl burial: +0.980 Å² (SD 0.154) on 5EDN and +4.971 Å² (SD 0.104)
on 5EF6, 8/8 starts favouring top on each. Four-state means (5EDN / 5EF6): none 0 / 0, bottom only
13.58 / 10.57, top only 14.55 / 15.55, both 28.19 / 26.12 Å². Measured comparison (Zuo, mouse): top
−0.781 kT, bottom +0.077 kT, both −0.983 kT, with ±0.25 kT as the error floor
(`results/member1/member1_methylation_data_note.md`).
Source: `results/part2/two_template/burial_sites.csv`, `model_contrasts.csv`.
Decoys: four distant decoys bury 0 Å²; the largest nearby decoy reaches 1.68 Å² after relaxation,
against 7.24–15.61 Å² at native single-methyl sites.
Mixed-area sensitivity: top-minus-bottom is +0.98 / +4.97 Å² at 0 % inclusion, +3.93 / +4.24 at 50 %,
+6.87 / +3.50 at 100 % (5EDN / 5EF6); 8/8 favouring top at every setting.
Figure: the two-model panel from `scripts/part2_model_figure.py`.

## 7. Discussion

This section carries the argument. Everything cut from Results lands here.

### 7.1 What we accomplished
Two or three sentences summarizing the prior sections.

### 7.2 The Part 1 asymmetry is mechanistic
The term helps in proportion to the strength of the bond it encodes: a factor of twelve in KL
improvement tracks a factor of ten in bond energy. Arginine's guanidinium presents two independent
donor nitrogens to the guanine edge; lysine has one amine stretching for both acceptors. Six of
eleven columns do not move because no base-contacting hydrogen bond exists there, so the honest
denominator is 4 of the 5 columns where the mechanism is present, not 4 of 11.

### 7.3 The zeros are arithmetic
State plainly that the four methylation states differ only by the methyl carbon, that the baseline
excludes it to preserve the Part 1 atom vocabulary, and that a methyl can neither donate nor accept a
hydrogen bond. Identical atoms are scored, so identical numbers come out. This is not evidence that
Farrel's method is unreliable; it is a statement about what a methyl group is. Reporting this as "the
calculation failed to resolve the measured direction" without the explanation would mislead.

### 7.4 Burial fixes the experiment, not the physics
Methylated-versus-unmethylated cannot be lost: unmethylated has no methyl surface and area is
non-negative. Agreement with Yin's ITC is therefore a consistency check, not evidence. The
top-versus-bottom comparison gives each duplex one methyl, so either could have won, and it is the
only Part 2 comparison with that property. The function itself remains a geometric measure with no
energy scale; what changed is the design around it.

### 7.5 Geometry is inherited, not earned
Our four-copies test and the cross-crystal decomposition say the same thing from two directions: the
difference between the methylated and unmethylated crystals is almost entirely the template, not the
methyl. Matching the spans removes the construct confound but not the pre-organization bias — every
state is still a methylated pocket with methyls deleted.

### 7.6 Limitations
- Pre-organization survives minimization; the two templates are a check, not a fix.
- Neither hemimethylated state has an observed crystal geometry; both are models.
- Eight jittered starts are technical repeats; their small spread measures minimization noise, not
  conformational sampling.
- Burial is an area with no conversion to free energy; bottom-only buries 10.6–13.6 Å² while its
  measured effect is within assay noise, so the ordering is recovered and the magnitude is not.
- The strand measurement is mouse HOXB13 against human structures.
- Two protein chains, not Farrel's eleven; the baseline is our reconstruction, not theirs.

### 7.7 Future work
Molecular dynamics with alchemical free-energy perturbation is the field standard for this question
(Saito & Sarai 2003; Yang 2011; Bianchi & Zangi 2013). It is what would let the unmethylated pocket
relax, and it is what compute budget would buy.

## 8. References

Farrel, Murphy & Guo, *Bioinformatics* 32:i306–i313 (2016) · Liu et al. (2005) · Dahiyat et al.
(1997) · Yin et al., *Science* 356:eaaj2239 (2017) · Zuo et al., *Sci Adv* 3:eaao1799 (2017) ·
Ha, Spolar & Record (1989) · Persikov & Singh (2014) · Ribeiro et al. (2019), dr_sasa ·
JASPAR 2014 · ProFlex 5.1 / FIRST · AmberTools, 3DNA.

---

## Do not claim

- That methylation **caused** the favourable geometry. The decomposition rules it out.
- Any **magnitude** for the methylation effect. Direction only.
- That agreement with Yin's ITC supports the burial measure. It cannot lose that comparison.
- That eight starts establish robustness to anything but re-minimization.
- That the H-bond term "failed" on Part 2. It was never able to respond.

## Division of writing

| Section | Owner |
|---|---|
| 5.2, 5.3 preparation and variants | Anoushka |
| 5.4, 5.7 scoring, burial, controls | Kirti |
| 5.5, figures | Neha |
| 5.6 comparison and metrics | Vedika |
| Abstract, Introduction, Discussion, assembly | Sriya |

Results subsections are written by whoever owns the matching Methods subsection, then edited for a
single voice during assembly.
