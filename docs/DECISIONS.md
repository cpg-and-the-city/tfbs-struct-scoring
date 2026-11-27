# Design decision log

Started 2026-11-27 by Sriya Veeramachaneni (Member 5, integration). This file is the single record of
how each open design question (D1-D14 in `docs/ROADMAP.md`, plus conflicts found while merging) was
settled. Every value the pipeline reads for these decisions lives in `config/config.yaml`; the
"Config" line under each entry names the key.

**Lock-before-look.** Nothing below was chosen by looking at a predicted-vs-JASPAR comparison: no
such comparison has been run. The JASPAR comparison (`make compare`) runs once, after the remaining
PENDING items are ratified and the tag `design-lock-v1` points at the commit that contains them.

Status values:

- **DECIDED (M5)**: settled from the cited literature or from internal consistency; the team can
  reopen it, but the pipeline uses it until then.
- **INHERITED**: already fixed by the owning member before this log; recorded here so it is in one place.
- **PENDING (team)**: needs a team call; a proposal is given.

Main sources:

- **Farrel 2016**: Farrel A, Murphy J, Guo J-t. Structure-based prediction of transcription factor
  binding specificity using an integrative energy function. *Bioinformatics* 32(12):i306-i313 (2016).
  Page numbers below refer to this article.
- **Zuo 2017**: Zuo Z, Roy B, Chang YK, Granas D, Stormo GD. Measuring quantitative effects of
  methylation on transcription factor-DNA binding affinity. *Sci Adv* 3:eaao1799 (2017).
  [doi:10.1126/sciadv.aao1799](https://doi.org/10.1126/sciadv.aao1799)
- **Yin 2017**: Yin Y, Morgunova E, Jolma A, et al. Impact of cytosine methylation on DNA binding
  specificities of human transcription factors. *Science* 356:eaaj2239 (2017).
  [doi:10.1126/science.aaj2239](https://doi.org/10.1126/science.aaj2239)
- **Xu & Su 2010**: Xu M, Su Z. A novel alignment-free method for comparing transcription factor
  binding site motifs. *PLoS One* 5:e8797 (2010).
  [doi:10.1371/journal.pone.0008797](https://doi.org/10.1371/journal.pone.0008797)
- **Persikov & Singh 2014**: De novo prediction of DNA-binding specificities for Cys2His2 zinc finger
  proteins. *Nucleic Acids Res* 42:97-108 (2014). (IC-weighted PCC, as cited by Farrel.)

## Summary

| ID | Question | Decision | Status |
|---|---|---|---|
| D2 | Term weights and normalization | Weights 1:1; each term min-max normalized by Farrel Eq. 5 over all 65,536 sequences | DECIDED (M5) |
| D3 | Which sequences build the motif | Top α = 0.01 / (contacted nucleotides) of the normalized total; ties at the cutoff kept | DECIDED (M5) |
| D8 | Clash handling for fixed-pose substitutions | As built (no cap, no exclusion) for the primary result; cap and exclude as sensitivity | DECIDED (M5) |
| D4 | KL convention and pseudocount | Symmetric averaged KL (primary) + KL(JASPAR ‖ predicted) (secondary); 0.25 pseudocount per base on counts, both matrices; natural log | DECIDED (M5) |
| D5 | JASPAR release and matrices | JASPAR2014 MA0222.1 (1B8I:B), MA0046.1 (1IC8:A); JASPAR2016 MA0901.1 (HOXB13) | DECIDED (M5) |
| C1 | Fixed register vs free alignment | Position map's fixed register is primary; `align()` reported as a check only | DECIDED (M5) |
| C2 | Two IC implementations | One IC function (`motif_compare.ic`) on pseudocounted frequencies; no end-trimming for the primary metrics | DECIDED (M5) |
| D7 | Amide flips | Ratify 1B8I_B Asn254 and 5EGO_B Asn266 flips | DECIDED (M5) |
| D13 | Part 2 experimental target | Yin 2017 ITC ΔΔG −0.81 kcal/mol for full vs unmethylated (sign); Zuo 2017 strand-resolved effects (kT) for hemiTop vs hemiBot | DECIDED (M5) |
| D11 | Part 2 scale | Methyl term in its own units; compare sign and strand ranking only; decoys as null | DECIDED (M5) |
| P1 | Part 2 template | 5EF6 (HOXB13 alone) primary; 5EGO (HOXB13-MEIS1) secondary | DECIDED (M5) |
| D9 | H-bond implementation | ProFlex 5.1 (FIRST), Farrel Eq. 2 parameters | INHERITED |
| D10 | Methyl-contact term | Frozen 2026-11-27 before the Methyl-Spec-seq comparison | INHERITED |
| - | Structure preparation | Amber minimize once (100 SD + 100 CG), 3.9 Å contacts, 8-bp window, single-substitution builds | INHERITED |
| D1 | Baseline stand-in | Accept the untrained contact score, labeled as a stand-in | PENDING (team) |
| D6 | Core columns | Proposal: rule fixed before the comparison (see entry) | PENDING (team) |
| P2 | How Part 2 is reported | Proposal: frozen term's result is primary | PENDING (team) |
| D12 | Part 2 decoy CpGs | Required (roadmap R2); needs builds from Member 2 | PENDING (team) |

## Corrections to earlier recommendations

Two recommendations made during the 2026-11-27 review were wrong once Farrel's methods were read
directly; the entries below supersede them.

- **Normalization range.** Earlier advice was min-max over the 25 builds. Farrel Eq. 5 normalizes
  over the full set of 65,536 sequences (p. i308). See D2.
- **Clash rule.** Earlier advice was to cap clash builds. Farrel applies no clash handling after the
  single minimization (p. i308), so the paper-faithful primary is "as built". See D8.

---

## DECIDED (M5)

### D2. Term weights and normalization

- **Issue.** The roadmap recommended 1:1 weights after "Eq. 5 normalization", but no code implemented
  normalization; `motif.normalize` defaulted to `none`, and `matrix.py` marked the paper's form as
  unconfirmed. Audit finding R5.
- **Decision.** Weights `baseline: 1.0`, `hbond: 1.0`. Each term is normalized separately with
  Farrel Eq. 5, `E_N = (E - E_max) / (E_min - E_max)`, where `E_min` and `E_max` are the minimum and
  maximum of that term over all 65,536 sequences. The normalized total is `sum_t w_t * E_N,t`;
  higher is better (the most favorable sequence of a term gets 1, the least favorable 0).
- **Rationale.** Farrel normalizes "the score for each of the three terms ... using Equation (5)",
  with E_max and E_min "the maximum and minimum energies in the set of 65 536 TF-DNA complexes"
  (p. i308), and uses weights 1 and 1 for the MB and H-bond terms (p. i307). Under our additive
  (independence) model the 65,536 extremes are simply the sums of the per-position column extremes,
  so no enumeration is needed to find them. Normalization does not change the ranking of a
  single-term model (it is a monotone rescaling), so it only affects `baseline_hbond`. Farrel's π
  term (weight 0.5) is out of scope for this project.
- **Config.** `motif.normalize: eq5_minmax`, `motif.weights`.

### D3. Which sequences build the predicted motif

- **Issue.** `motif.top_fraction: 0.01` kept a flat 1% of sequences; the roadmap specified
  "α = 0.01 / contacted bases". Which count of contacted bases (nucleotides or base pairs) was open.
- **Decision.** Keep the most favorable fraction α = 0.01 / n of the 65,536 normalized totals, where
  n is the number of contacted nucleotides in the window (`n_contacted_nucleotides` in Member 2's
  window files): n = 7 for 1B8I:B (≈94 sequences) and n = 5 for 1IC8:A (≈131 sequences). Every
  sequence tied with the cutoff score is kept. Base-pair counts (5 and 5) go in the sensitivity table.
- **Rationale.** Farrel: "we used α of 0.01 divided by the number of contacted DNA bases to normalize
  the number of expected sequences" (p. i309), with a contact defined per residue-base pair within
  3.9 Å (p. i308). "Bases" counts individual nucleotides, so the nucleotide count is the literal
  reading. Keeping ties whole (Neha's existing behavior) avoids inventing base preferences from
  enumeration order when a term is flat.
- **Config.** `motif.selection: alpha`, `motif.alpha_base: 0.01`, `motif.alpha_reading: nucleotides`.

### D8. Clash handling for fixed-pose substitutions

- **Issue.** 24 of 48 Part 1 variants are flagged `clash`; some fixed-pose H-bond values are extreme.
  Options on the branch were as_built / cap / exclude. Audit findings R6, D8.
- **Decision.** Primary result uses the builds as built: no cap, no exclusion. Two sensitivity runs:
  `cap` (at the existing 10 kcal/mol setting) and `exclude`.
- **Rationale.** Farrel adds hydrogens, minimizes once (100 SD + 100 CG), then mutates the native
  sequence with 3DNA and scores every complex, with no further clash treatment (p. i308). Their two
  scored terms (residue-level MB potential and the FIRST H-bond energy) carry no steric penalty, so
  clashes were never filtered. "Exclude" also leaves holes in the 4x8 matrix, which breaks the
  65,536-sequence reconstruction. Known consequence, to state in Limitations: a large positive outlier
  in one term sets that term's `E_max`, compressing its normalized range. The extreme values come
  from the repulsive (d0/d)^12 part of Eq. 2 and from our stand-in baseline's clash penalty, which is
  our addition and not part of the MB potential.
- **Config.** `motif.clash_policy: as_built` (sensitivity: `cap`, `exclude`), `motif.cap: 10.0`.

### D4. KL convention and pseudocount

- **Issue.** Symmetric KL was coded with a 1e-9 pseudocount; Neha's motifs use pseudocount 0 (7 of
  32 cells are zero in the 1B8I `baseline_hbond` motif); the position map uses 0.25. With a zero cell
  and a 1e-9 pseudocount the log term is about -20.7, so a single excluded base dominates the average.
- **Decision.** Primary: symmetric KL per column, `0.5 * [KL(p‖q) + KL(q‖p)]`, averaged over the
  compared columns, natural log. Secondary: directional KL(JASPAR ‖ predicted). Before converting to
  frequencies, add 0.25 to every count in both the JASPAR and the predicted matrix. Per-position KL
  at the H-bond-contacted position is reported alongside the average (roadmap R4).
- **Rationale.** Farrel cites Wu et al. 2001 and Xu & Su 2010 for AKL (p. i309); Xu & Su's KL distance
  is the sum of the two directional divergences, i.e. symmetric, with a pseudo-number added to avoid
  zeros. Farrel does not give a pseudocount; 0.25 per base on counts is the usual uniform-prior
  choice and matches the position map. This entry has the weakest literature support of the DECIDED
  set: the pseudocount value is a convention, so it is also varied in the sensitivity table.
- **Config.** `compare.kl: symmetric`, `compare.kl_secondary: jaspar_vs_predicted`,
  `compare.pseudocount: 0.25`, `compare.log_base: e`.

### D5. JASPAR release and matrices

- **Issue.** The fetcher declared several releases and IDs; the release to use for Part 1 was open.
- **Decision.** Part 1: JASPAR2014 MA0222.1 (Exd, for 1B8I:B) and MA0046.1 (HNF1A, for 1IC8:A).
  Part 2: JASPAR2016 MA0901.1 (HOXB13), the earliest release that contains HOXB13.
- **Rationale.** Farrel compared against JASPAR as published in Mathelier et al. 2014 (p. i309), i.e.
  JASPAR 2014. Using the same release keeps the reference fixed. MA0222.1 is the Drosophila Pbx
  homolog (Exd) for a human Pbx1 chain; that cross-species match goes in Limitations.
- **Config.** `compare.matrices`.

### C1. Fixed register vs free alignment (conflict between Member 1 modules)

- **Issue.** `motif_compare.evaluate()` calls `align()`, which picks the best-scoring offset and
  strand; `build_position_map.py` declares a fixed register per protein. Using `evaluate()` as is
  would ignore the position map and choose the alignment after seeing the score.
- **Decision.** The primary comparison uses the position map's fixed register
  (`results/member1/position_map.csv`, columns where `comparable` is true). `align()` runs as a
  reported check: whether the free alignment agrees with the declared register.
- **Rationale.** Farrel scores "corresponding columns" representing "aligned base positions" (p. i309).
  Declaring that correspondence before the comparison removes a free choice made after looking,
  which is the point of lock-before-look. The register itself still needs team ratification (D6).
- **Config.** `compare.register: position_map`, `compare.alignment_check: true`.

### C2. Information content (conflict between Member 1 modules)

- **Issue.** `motif_compare.ic` uses raw frequencies; `build_position_map.info_content` adds a 0.25
  pseudocount. `trim_low_ic` (threshold 0.5) drops low-IC end columns, which could remove an edge
  column such as Lys273's contacted position (MA0046.1 column 1).
- **Decision.** One IC function, `motif_compare.ic`, applied to frequencies after the D4 pseudocount.
  No end-trimming for the primary metrics: compare exactly the columns the position map marks
  comparable. The 0.5-bit trim is kept only as a sensitivity row.
- **Rationale.** IC is the weight in the IC-weighted PCC (Persikov & Singh 2014, cited by Farrel,
  p. i309), so it must be computed one way everywhere. Trimming after fixing the register would let
  the contacted column, the one the project's hypothesis is about, fall out silently.
- **Config.** `compare.ic_trim: null` (sensitivity: 0.5), `compare.pcc_threshold: 0.25`.

### D7. Amide flips

- **Issue.** PR #5's QC listed like-to-like contacts for 1B8I_B Asn254 and 5EGO_B Asn266; the flips
  were applied in PR #7 before a team decision was recorded.
- **Decision.** Ratify both flips.
- **Rationale.** Asn amide O and N are indistinguishable in electron density at these resolutions. As
  modeled, both residues put like atoms against the same adenine N6/N7 pair, which is chemically
  impossible; flipping makes both contacts complementary. 5EF6_A Asn266 (same residue, same adenine)
  is already complementary in its own crystal, which independently supports the flipped orientation
  in 5EGO.
- **Config.** `hydrogens.flip_amides` (unchanged).

### D13. Part 2 experimental target

- **Issue.** Planning documents cite "Yin et al., −0.81 kcal/mol". No repository evidence verified it.
- **Decision.** Two experimental targets, one per comparison:
  1. **Full methylation vs unmethylated (sign): Yin 2017.** ITC on the human HOXB13 DNA-binding
     domain at 20 °C gives ΔG = −10,015 cal/mol unmethylated and −10,824 cal/mol methylated, so
     **ΔΔG = −0.81 kcal/mol**: methylation strengthens binding. This is the planning documents'
     number, now verified.
  2. **Strand ranking (hemiTop vs hemiBot): Zuo 2017.** Methyl-Spec-seq on mouse HOXB13, TCG motif:
     methylating the CpG cytosine on the CTCGTAAA strand ("top") changes binding energy by about
     −0.8 kT (≈ −0.47 kcal/mol at 25 °C); the opposite strand ("bottom") by about +0.1 kT (within
     noise); both strands together only slightly more than top alone.
- **Rationale.** Yin et al. 2017 (*Science* 356:eaaj2239,
  [doi:10.1126/science.aaj2239](https://doi.org/10.1126/science.aaj2239)) report the ITC values in
  the HOXB13 structure section (fig. S17); Yin compares only fully methylated with unmethylated
  DNA, so it cannot rank the strands. Zuo 2017 randomize C[TCG]TAAAA and report each strand's
  contribution (Results, "mCpG contributions to alternative motifs for HOXB13"); their "top" is the
  middle C of TCG, which is the repository's `top` site (5EF6 F7, 5EGO E4, contacting Val269).
  The near-equal magnitudes (−0.81 kcal/mol vs −0.8 kT) are a coincidence of units, not the same
  measurement. Zuo note that their strand result contradicts Yin's structural model, in which both
  methyls contribute.
- **Correction.** An earlier version of this entry attributed "−0.81" to Zuo; reading Yin's full
  text (2026-11-27) showed it is Yin's ITC ΔΔG.
- **Config.** `methylation.reference`.

### D11. Part 2 scale

- **Issue.** The roadmap's "shared scale" for a single structure pair was undefined.
- **Decision.** Report the methyl term in its own (unitless) units. Compare to the experiment only by
  sign (methylated vs unmethylated) and by strand ranking (top vs bottom hemimethylation). The decoy
  CpGs (D12) give the null distribution for how much the term moves for a methyl that should not matter.
- **Rationale.** The methyl term counts weighted contacts; it is not an energy, so any numeric
  comparison to kT would need a calibration we do not have. Sign and ranking are the comparisons the
  data can support.
- **Config.** `methylation.reference.compare: sign_and_rank`.

### P1. Part 2 template (5EF6 primary, 5EGO secondary)

- **Issue.** Asked on 2026-11-27 whether 5EF6, named in the planning documents (project spec, Nov 15;
  scoping document, Nov 18), should give way to 5EGO.
- **Decision.** Keep 5EF6_A as the primary Part 2 template and 5EGO_B as the secondary robustness check.
- **Rationale.** Both experimental targets were measured on HOXB13 alone: Yin 2017's ITC on the HOXB13
  DNA-binding domain and Zuo 2017's Methyl-Spec-seq on HOXB13. 5EF6 is HOXB13 alone on methylated DNA
  (3.0 Å); 5EGO is the HOXB13-MEIS1 heterodimer (2.54 Å), so MEIS1 is present in the crystal but in
  neither experiment. 5EF6 also has a clean unmethylated counterpart (5EDN, same window), whereas
  5EG0's window is offset by one (`docs/member3_controls.md`). Both templates give the same Part 2
  result (sign matches Yin; strand order reversed against Zuo), so the choice does not change the
  conclusion. 5EGO's better resolution is the one point in its favor.
- **Config.** `structures.part2.primary` / `secondary` (unchanged).

## INHERITED

- **D9 H-bond implementation.** ProFlex 5.1 (FIRST) at commit 5808636, Farrel Eq. 2 with V0 = 8 kcal/mol
  and d0 = 2.8 Å (Farrel p. i307). Owner: Member 3. Open admin item: licence confirmation.
- **D10 Methyl-contact term.** `scoring.methyl` frozen 2026-11-27 (commit 7bf78e2) before the
  Methyl-Spec-seq comparison. Owner: Member 3. Any revised term is reported as exploratory.
- **Structure preparation.** Amber (ff14SB / OL21) instead of Chimera 1.8; one minimization of 100 SD +
  100 CG steps, step 0.02 (Farrel p. i308); 3.9 Å side-chain/base contacts; 8-bp window; HIE histidine.
  Single-substitution builds plus the additive (independence) model replace Farrel's 65,536 built
  structures. Owner: Member 2.

## PENDING (team)

### D1. Baseline stand-in

- **Issue.** The Farrel MB potential is not available; Member 4's baseline is an untrained
  side-chain/base contact score with a clash penalty.
- **Proposal.** Accept it, label it everywhere as a stand-in, and state that the project tests "does an
  explicit H-bond term add value to a crude contact baseline", not Farrel's exact comparison (roadmap
  R3). No training set exists, so there is no homolog leakage to control.

### D6. Core columns

- **Issue.** Farrel reports "44 columns" of core positions over 11 homeodomain chains (p. i311), i.e.
  four per chain, but does not list them.
- **Proposal.** Fix a rule before any comparison: the four JASPAR columns inside the mapped window with
  the highest IC, plus any contacted column outside that set reported separately. This uses only the
  JASPAR matrix, not the predictions.
- **What the proposal selects** (computed 2026-11-27 from JASPAR and the position map only; no
  prediction involved): 1B8I:B → JASPAR columns 3-6 (window positions 1-4, all contacted).
  1IC8:A → JASPAR columns 2-5 (window positions 5-8; positions 7 and 8 are not contacted), which
  **leaves out column 1, the Lys273-contacted position** (IC 0.69 bits). That column is still scored
  in the primary "comparable" scope, but the team should decide whether the core set must include
  the contacted G:C position (roadmap R4).
- **Config.** `compare.core_columns`: `null` (pending; no core scope reported), `top_ic` (this
  proposal, size `compare.core_n`), or an explicit `{protein: [JASPAR columns]}` mapping.
  `make compare` then reports a `core` scope beside `comparable`.

### P2. How Part 2 is reported

- **Issue.** The frozen methyl term gets the sign of full methylation right (5EF6 full −4.88 vs
  unmethylated 0, matching Yin's ΔΔG −0.81 kcal/mol), but ranks bottom-strand methylation above top
  (−3.88 vs −1.00), the reverse of Zuo 2017. Strand labels and methyl placement are validated.
- **Proposal.** Report the frozen result as the primary Part 2 finding. Contact counting from a fixed
  crystal pose reproduces the same expectation as Yin's structural model, which Zuo 2017 found
  inconsistent with their measurements. Any revised term is labeled exploratory.

### D12. Part 2 decoy CpGs

- **Issue.** Decoys are required by roadmap R2 but not built.
- **Proposal.** Member 2 builds methylated cytosines whose C5 does not touch the protein; Member 3
  scores them with the frozen term; expected ΔS ≈ 0.
