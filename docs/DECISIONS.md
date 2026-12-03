# Design decision log

*Abbreviations used here: **KL** Kullback–Leibler divergence; **AKL** average symmetric Kullback–Leibler divergence; **ITC** isothermal titration calorimetry; **FIRST** Floppy Inclusion and Rigid Substructure Topography (the algorithm ProFlex implements); **QC** quality control; **5mC** 5-methylcytosine; **HIE** histidine, epsilon tautomer (neutral, hydrogen on NE2); **SD** steepest descent; **CG** conjugate gradient; **3DNA** three-dimensional nucleic acid structure analysis; **OL21** the AMBER DNA force field, bsc0 plus OL corrections; **MB** multibody, Farrel's unpublished residue-level potential. Full list: [glossary](GLOSSARY.md).*

Started 2026-11-27 by Sriya Veeramachaneni (Member 5, integration). This file is the single record of
how each open design question (D1-D14 in `docs/ROADMAP.md`, plus conflicts found while merging) was
settled. Every value the pipeline reads for these decisions lives in `config/config.yaml`; the
"Config" line under each entry names the key.

**Governing plan.** The team's three locked assumptions are the reference every entry below must
agree with (checked 2026-11-27). Where an older planning document disagrees, these win; the Nov 15
spec and the Excel plan's Overview sheet are superseded on the points noted in the entries.

1. *Structures and comparison.* One native duplex plus three alternative Watson-Crick pairs at each
   of eight positions: 25 unique structures per protein. Map chain, base pairs, strand orientation
   and JASPAR alignment once. Score the same coordinates with the baseline and with baseline plus
   H-bond. Fix the term weight and the score-to-motif rule before looking at JASPAR.
2. *Metrics.* Primary: average KL to JASPAR over the same aligned columns for both scores (lower is
   closer), reported as the change per protein. Secondary: IC-weighted PCC ≥ 0.25 on the four core
   positions. Show per-protein results and which positions improved.
3. *Part 2.* One matched comparison: human 5EF6 against Yin et al.'s calorimetry (about
   −0.81 kcal/mol, methylated binds more strongly). Verify the assayed duplex and strand methylation
   against the template, compare methylated and unmethylated models of the same sequence, use the
   measured direction as the check, and show which methyl-group contacts contribute. The mouse
   Methyl-Spec-seq panel can wait.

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
| D2a | Farrel's π term | Not implemented, and the geometry says it would score nothing: no aromatic ring within 5.5 Å of any window base | DECIDED (M5) |
| D15 | The minimized comparison arm | A control on D8, not a second result. As-built stays the only PFM input; the relaxed set is reported as the clash control | DECIDED (M5) |
| D4 | KL convention and pseudocount | Symmetric KL averaged over the aligned columns, change per protein (primary); KL(JASPAR ‖ predicted) reported too; 0.25 pseudocount per base on counts, both matrices; natural log | DECIDED (M5) |
| D5 | JASPAR release and matrices | JASPAR2014 MA0222.1 (1B8I:B), MA0046.1 (1IC8:A); JASPAR2016 MA0901.1 (HOXB13) | DECIDED (M5) |
| C1 | Fixed register vs free alignment; which columns | Position map's fixed register; primary KL over all aligned columns, contacted columns as a supporting scope; `align()` as a check only | DECIDED (M5) |
| C2 | Two IC implementations | One IC function (`motif_compare.ic`) on pseudocounted frequencies; no end-trimming for the primary metrics | DECIDED (M5) |
| C3 | Reading the comparison metrics | `flat` scores 0 columns correct everywhere, so "worse than flat on AKL" is about calibration; the H-bond term is base-specific at 4 of the 5 columns where base-specific bonds exist | DECIDED (M3) |
| D7 | Amide flips | Ratify 1B8I_B Asn254 and 5EGO_B Asn266 flips | DECIDED (M5) |
| D13 | Part 2 experimental target | Yin 2017 ITC ΔΔG −0.81 kcal/mol, full vs unmethylated, as the only Part 2 check; Zuo 2017 Methyl-Spec-seq deferred | DECIDED (M5) |
| D11 | Part 2 scale | Methyl term in its own units; compare the direction (sign) only; decoys as null | DECIDED (M5) |
| P1 | Part 2 template | 5EF6 (HOXB13 alone) primary; 5EGO (HOXB13-MEIS1) secondary | DECIDED (M5) |
| D9 | H-bond implementation | ProFlex 5.1 (FIRST), Farrel Eq. 2 parameters | INHERITED |
| D10 | Methyl-contact term | Frozen 2026-11-27 before the Methyl-Spec-seq comparison | INHERITED |
| - | Structure preparation | Amber minimize once (100 SD + 100 CG), 3.9 Å contacts, 8-bp window, single-substitution builds | INHERITED |
| D1 | Baseline stand-in | Accept the untrained contact score, labeled as a stand-in everywhere | DECIDED (M3) |
| D6 | Core columns | `top_ic`: the 4 highest-IC aligned JASPAR columns per chain (1B8I_B 3-6, 1IC8_A 2-5) | DECIDED (M3) |
| P2 | How Part 2 is reported | Frozen term's direction vs Yin, with the contributing contacts and the decoy floor; any revised term is exploratory | DECIDED (M5) |
| D12 | Part 2 decoy CpGs | Done: 14 decoys, mean 0.021, max abs 0.290 against a −4.88 signal | DONE |
| M1 | Methyl-Spec-seq measurement table | Built and verified (tasks 1.4–1.6); not read by the pipeline, reported as the deferred-reference comparison | DECIDED (M5) |
| A3 | Yin's assayed ITC duplex vs 5EF6 | Substantially satisfied: 5EF6 *is* Yin's own structure and carries 5mC on both strands. Only the titration oligo's exact length is unconfirmed, and it does not gate | MOSTLY DONE |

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
  term (weight 0.5) is not implemented; the reason is now its own entry, D2a.
- **Config.** `motif.normalize: eq5_minmax`, `motif.weights`.

### D2a. Farrel's π-interaction term

- **Issue.** D2 dropped Farrel's third term (Eq. 3-4, weight 0.5) with a one-line "out of scope"
  clause inside the normalization rationale. Member 3 asked for a real entry, since the geometry
  survey now answers it on evidence rather than on effort (`make pi-survey`,
  `results/member3/pi_survey.tsv`).
- **Decision (2026-12-02, M5).** Leave it unimplemented, and report that the geometry says it would
  contribute nothing at these windows rather than that we ran out of time.
- **Evidence.** Across all four templates, crystal, minimized and native stages: **no aromatic side
  chain (Phe, Tyr, Trp) comes within 5.5 Å of any window base.** Farrel's π term is defined between
  the electron cloud of an aromatic residue and the base edge (Eq. 3-4, charges in his Tables 1-2),
  so with no aromatic ring in range the term evaluates to zero at every position we score. Omitting
  it changes no number.
- **What the survey did find, and why it is not the same thing.** Three cation-π contacts in the
  deposited crystals: 1B8I Arg205-G20 face-on at 4.7 Å, 1B8I Arg258-T19 face-on at 4.47 Å, and 1IC8
  Lys273-T303 face-on at 3.46 Å, plus edge-on contacts in 5EF6 and 5EGO. Farrel's Eq. 3 covers
  aromatic-cloud interactions; these are a cation over a base ring, a different interaction his
  function does not model with these parameters. They are worth a sentence in Limitations — the two
  residues the paper's claim rests on, Arg258 and Lys273, each stack over a base as well as
  hydrogen-bonding to it — but they are not an argument that the π term was needed.
- **Consequence for the claim.** We implement two of Farrel's three terms, so our ceiling sits below
  his. That belongs in Limitations alongside D1.
- **Config.** None; `make pi-survey` regenerates the evidence.

### D15. The minimized comparison arm

- **Issue.** Every build was re-minimized mid-project (`make relax score-relaxed discrimination`).
  It was not in the plan, so it has no entry, and without one it reads as a competing version of the
  matrix.
- **Decision (2026-12-02, M5).** It is a **control on D8**, not a second result. The as-built scores
  remain the only input to the PFM, as D8 and Farrel's order require. The relaxed set is reported as
  the clash control, with its 2σ floor of **1.27 kcal/mol** named wherever a relaxed number appears.
- **Why it has to be in the report at all.** The fixed-pose protocol leaves atom overlaps in 24 of 50
  substituted builds. Reporting that positions discriminate without reporting that half the builds
  contain an overlap would be incomplete. Member 3's sentence for the results text:

  > Because the fixed-pose protocol leaves atom overlaps in 24 of 50 substituted builds, every build
  > was also re-minimized as a control. Restricted to builds with no overlap, the as-built protocol
  > finds base-specific signal at 1 build against 5 after relaxation, so the fixed pose suppresses
  > rather than manufactures discrimination; the two sets rank substitutions consistently (ρ = 0.80).

  That direction is the point: the obvious objection to Farrel's order is that clashes fabricate
  signal, and here the opposite happened.
- **Reporting rule for relaxed signals.** Of the 6 relaxed 2σ positions only **4** point at the base
  JASPAR prefers. The split is mechanistic: all four clash-relief positions are right, and both
  pure-geometry positions (1IC8 5 and 7, no bond-count change, smallest RMSDs) are wrong — 1IC8 5
  ranks a 92%-conserved base last. **Report 4 of 6, and trust a relaxed signal only when it came with
  a bond-count change.**
- **Do not report 1IC8 position 7 as specificity.** It scores 0.000 as built and 1.972 relaxed at a
  position the protein does not contact; eight replicate minimizations make it reproducible, but the
  cause is the minimization bending the DNA, not a hydrogen bond. Reproducibility rules out noise,
  not error.
- **Figures.** Per-position marks use `as_built_signal`, never the relaxed column: the logos are built
  from as-built scores, and "survives re-minimization" describes the relaxed set only.
- **A handoff message to disregard on one point.** Member 3's note asking Member 4 to mark the
  discriminating positions listed them as "2, 3, 4 in 1B8I and 6, 7 in 1IC8". That list does not match
  either column of `discrimination_by_position.tsv`:

  | set | positions | n |
  |---|---|---|
  | `as_built_signal` (what the figures mark) | 1B8I 2, 3, 4 · 1IC8 **4, 6** | 5 |
  | `relaxed_signal_2sigma` | 1B8I 2, 3, 4 · 1IC8 **5, 6, 7** | 6 |
  | the message's list | 1B8I 2, 3, 4 · 1IC8 **6, 7** | 5 |

  The message omits 1IC8 4, which is as-built true, and includes 1IC8 7, which is relaxed-only and the
  artifact the same message says to keep off a slide. It predates the `ed809a4` correction that
  introduced the 4-of-6 rule. **`scripts/results_figures.py` already marks the `as_built_signal` set
  and is correct as written; do not change it to match the message.** Verified against the table
  2026-12-02.
- **Config.** None; `results/member3/discrimination_by_position.tsv`, regenerated by
  `make relax score-relaxed discrimination`.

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
- **Decision.** Primary (assumption 2): symmetric KL per column, `0.5 * [KL(p‖q) + KL(q‖p)]`,
  averaged over the aligned columns (C1), natural log, for both scores; the result is the change
  from `baseline` to `baseline_hbond` per protein (`results/compare/deltas.csv`). Directional
  KL(JASPAR ‖ predicted) is reported alongside. Before converting to frequencies, add 0.25 to every
  count in both the JASPAR and the predicted matrix. Per-position KL, and whether each position
  improved, is reported in `position_deltas.csv` ("which positions improved"); this supports the
  average, it is not a second primary metric.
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
  JASPAR 2014. Using the same release keeps the reference fixed. MA0222.1 matches its chain exactly:
  1B8I is the Ubx/Exd/DNA ternary complex, and the scored chain B is *Drosophila* Extradenticle
  (UniProt P40427, auth residues 205-262, carrying Arg258), so Exd matrix to Exd chain, same species.
  MA0046.1 (HNF1A) matches 1IC8 chain A (human HNF-1alpha, UniProt P20823) the same way.
- **Correction (2026-11-27).** An earlier version of this entry called MA0222.1 a cross-species match
  "for a human Pbx1 chain" and sent it to Limitations. That was wrong, checked against the deposited
  1B8I entities; there is no cross-species issue in Part 1. (Part 2's deferred Zuo panel is a real
  cross-species case, D13.) This also answers the roadmap's open question R7 on protein identity.
- **Note for Methods.** Both Part 1 models score one protein chain plus the duplex, so 1B8I's
  Ultrabithorax chain A is dropped from the scored structure although it is in the crystal and
  contacts the DNA; Farrel's pipeline is likewise one TF chain with a duplex (p. i308). 5EGO drops
  MEIS1 the same way (P1).
- **Config.** `compare.matrices`.

### C1. Fixed register vs free alignment (conflict between Member 1 modules)

- **Issue.** `motif_compare.evaluate()` calls `align()`, which picks the best-scoring offset and
  strand; `build_position_map.py` declares a fixed register per protein. Using `evaluate()` as is
  would ignore the position map and choose the alignment after seeing the score.
- **Decision.** The comparison uses the position map's fixed register
  (`results/member1/position_map.csv`) in three scopes: `aligned`, every window position with a
  JASPAR column (6 for 1B8I, 5 for 1IC8), which carries the **primary** KL; `contacted`, the aligned
  positions the protein contacts (5 and 3), as a supporting view; and `core` (D6), which carries the
  secondary PCC check. `align()` runs as a reported check: whether the free alignment agrees with
  the declared register.
- **Rationale.** Farrel scores "corresponding columns" representing "aligned base positions" (p. i309),
  and assumption 2 says "the same aligned columns for both scores". Declaring that correspondence
  before the comparison removes a free choice made after looking, which is the point of
  lock-before-look. The register itself still needs team ratification (D6).
- **Correction (2026-11-27).** The first version scored only the contacted columns; checked against
  assumption 2, the primary average now covers all aligned columns.
- **Config.** `compare.register: position_map`, `compare.alignment_check: true`.

### C2. Information content (conflict between Member 1 modules)

- **Issue.** `motif_compare.ic` uses raw frequencies; `build_position_map.info_content` adds a 0.25
  pseudocount. `trim_low_ic` (threshold 0.5) drops low-IC end columns, which could remove an edge
  column such as Lys273's contacted position (MA0046.1 column 1).
- **Decision.** One IC function, `motif_compare.ic`, applied to frequencies after the D4 pseudocount.
  No end-trimming for the primary metrics: compare exactly the aligned columns the position map
  assigns (C1). The 0.5-bit trim is kept only as a sensitivity row.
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
- **Decision.** One experimental target (assumption 3):
  1. **Full methylation vs unmethylated (sign): Yin 2017.** ITC on the human HOXB13 DNA-binding
     domain at 20 °C gives ΔG = −10,015 cal/mol unmethylated and −10,824 cal/mol methylated, so
     **ΔΔG = −0.81 kcal/mol**: methylation strengthens binding. This is the planning documents'
     number, now verified. It is the only Part 2 check.
  2. **Deferred: strand ranking from Zuo 2017.** Methyl-Spec-seq on mouse HOXB13, TCG motif:
     methylating the CpG cytosine on the CTCGTAAA strand ("top") changes binding energy by about
     −0.8 kT (≈ −0.47 kcal/mol at 25 °C); the opposite strand ("bottom") by about +0.1 kT (within
     noise). Assumption 3 says the mouse panel "can wait", and the scoping document requires any
     later use to be labeled cross-species. The values stay in config under `deferred_strands` and
     are not used by `make part2`. The Excel plan's Overview, which makes Methyl-Spec-seq the Part 2
     comparison, is superseded on this point.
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
- **Config.** `methylation.reference.full_vs_unmeth` (used), `methylation.reference.deferred_strands`
  (not used).

### D11. Part 2 scale

- **Issue.** The roadmap's "shared scale" for a single structure pair was undefined.
- **Decision.** Report the methyl term in its own (unitless) units and compare to the experiment
  only by direction: the sign of ΔS = S(full) − S(unmeth) against the sign of Yin's ΔΔG. Report the
  same ΔS for the stand-in baseline and the H-bond term (both 0 by construction: the baseline
  excludes the methyl carbon and the pose is fixed) and list each 5mC's contacts
  (`results/part2/part2_contacts.csv`), per assumption 3's "show which methyl-group contacts
  contribute". The decoy CpGs (D12) give the null for how much the term moves for a methyl that
  should not matter.
- **Rationale.** The methyl term counts weighted contacts; it is not an energy, so any numeric
  comparison to kcal/mol would need a calibration we do not have. Direction is the comparison the
  data support.
- **Config.** `methylation.reference.compare: sign`.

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

## DECIDED (M3)

Settled by Member 3 on 2026-12-01 under the team's standing agreement that pipeline and
implementation decisions do not need to wait on a vote. The authors of Farrel et al. were
contacted and did not reply, so anything the paper leaves unspecified is ours to fix and defend
rather than to wait on.

### D1. Baseline stand-in

- **Issue.** The Farrel MB potential is not available; Member 4's baseline is an untrained
  side-chain/base contact score with a clash penalty.
- **Decision (2026-12-01, M3).** Accept it as proposed. The baseline is labeled a stand-in everywhere it
  appears, and the claim the project makes is "does an explicit H-bond term add value to a crude contact
  baseline", **not** Farrel's exact comparison (roadmap R3). No training set exists, so there is no
  homolog leakage to control.
- **Why it can be settled rather than waited on.** The Farrel MB potential is not published and the
  authors did not answer our enquiry, so no amount of waiting makes the real potential available. The
  honest route is to name the substitution rather than imply equivalence.
- **What must not be claimed.** That the project reproduces Farrel's scoring function, or that the
  `baseline -> baseline_hbond` improvement is comparable in size to his 86% -> 93%. Two of three terms
  are implemented and one of those is a stand-in, so our ceiling sits below his.

### D6. Core columns

- **Issue.** Assumption 2 makes IC-weighted PCC ≥ 0.25 "on the four core positions" the secondary
  metric, so a core set must be chosen; it cannot be left out. Farrel reports "44 columns" of core
  positions over 11 homeodomain chains (p. i311), i.e. four per chain, but does not list them.
- **Decision (2026-12-01, M3).** `compare.core_columns: top_ic` with `core_n: 4` — the four JASPAR
  columns inside the mapped window with the highest IC, ties broken toward the lower column number.
  Uses only the JASPAR matrix, never the predictions. The documented variant (force in the
  H-bond-contacted G:C) was **considered and rejected**: see the sensitivity note below, which shows it
  would not have improved the metric's sensitivity, only its appearance.
- **Why `top_ic` and not a contacted-only pool.** Farrel reports 44 core columns over 11 chains (p. i311)
  but never lists them, and the authors did not answer our enquiry, so the rule is ours to fix and
  defend. `top_ic` is prediction-blind, reproduces Farrel's four-per-chain count exactly, and selects the
  columns where the IC weighting makes the 0.25 threshold most achievable (see the ceiling table below),
  so a pass there carries the most meaning.
- **What the proposal selects** (computed 2026-11-27 from JASPAR and the position map only; no
  prediction involved): 1B8I:B → JASPAR columns 3-6 (window positions 1-4, all contacted).
  1IC8:A → JASPAR columns 2-5 (window positions 5-8; positions 7 and 8 are not contacted), which
  **leaves out column 1, the Lys273-contacted position** (IC 0.69 bits). That column is still scored
  in the primary `aligned` scope, but the team should decide whether the core set must include the
  contacted G:C position (roadmap R4).
- **Limitation this rule does not fix (recorded 2026-12-01, M3).** On **1IC8 the secondary metric rests
  on a single column that the H-bond term can affect**, and no choice of core rule changes that. The term
  moves predicted window positions 2, 3 and 6; windows 2 and 3 carry **no JASPAR column at all** in the
  register, so they can never enter any scope, and of the core set only window 6 (col 3) is live. The
  contacted-only variant would have given one live column out of three instead of one out of four — no
  real gain. Windows 4 and 5 are protein-contacted yet still inert, so contact is not a reliable proxy
  for "the term can move this column". 1B8I is healthy by comparison: the term moves windows 2, 3, 4, 5
  and three of those sit inside its core set. **Report the 1IC8 secondary metric with this caveat
  attached, or not at all.**
- **A selection rule must not use this.** "Which columns the term moved" is derived from the predictions,
  so choosing the core set by it would defeat `compare.lock_tag` and D6's own prediction-blind
  requirement. Contactedness is prediction-independent and would have been legitimate; column-moved-ness
  is not. The limitation is therefore documented, not optimized against.
- **IC ceilings (JASPAR only).** `pcc_ic` is `r x ic/2`, so each column's score is capped at `ic/2` and
  the 0.25 threshold is a different hurdle per column: 1B8I cols 3-6 (IC 1.68) cap at 0.84 and need
  r >= 0.30; 1IC8 cols 2-5 (IC 1.51) cap at 0.75 and need r >= 0.33; 1IC8 col 1 (IC 0.69) caps at 0.35
  and needs **r >= 0.72**. Every mapped column can clear 0.25 in principle, but not at the same cost.
  Dropping 1IC8 col 1 from the core set drops the column where a pass would have meant least.
- **Config.** `compare.core_columns`: `null` (pending; secondary metric not reported yet), `top_ic`
  (chosen, size `compare.core_n`), or an explicit `{protein: [JASPAR columns]}` mapping.
  `make compare` then reports a `core` scope beside `aligned` and `contacted`.

### C3. Reading the comparison metrics: the flat reference and the IC ceiling

- **Issue.** The first `make compare` run (2026-12-01) is easy to read backwards. Two properties of the
  metrics, both recorded here so nobody re-derives them under deadline.
- **The `flat` reference scores 0 columns correct in all six protein x scope combinations, and its
  `mean_pcc_ic` is exactly 0.** This is structural, not empirical: `pcc_ic` is a Pearson correlation, a
  flat predicted column has zero variance, so the denominator is 0 and `pcc_ic` returns 0.0. The flat
  matrix therefore identifies nothing anywhere. It nonetheless wins on AKL against some of our
  predictions (1B8I_B 1.295, 1IC8_A 1.179), because symmetric KL is lenient toward a distribution that
  makes no claim and harsh toward a confident wrong one.
- **Consequence: "worse than flat on AKL" is a statement about calibration, not information.** 1IC8_A's
  models stay above the flat AKL, yet score 2/5 columns correct in `aligned` and **2/3 in `contacted`**
  against flat's 0/3. Report it as the predictions being overconfident relative to their accuracy --
  expected from a sharp two-term model -- and **not** as the predictions being uninformative. Quoting
  the AKL comparison alone would misstate the result.
- **The IC ceiling.** `pcc_ic = r * ic/2`, so a column's score is capped at `ic/2`. Reporting a raw
  `pcc_ic` without its ceiling understates columns drawn from low-IC JASPAR positions. `make compare`
  writes `pcc_ic_ceiling` and `pcc_ic_fraction_of_max` per column so this is auditable.
- **Saturation (the main substantive finding of the run).** Of the 5 columns the H-bond term moves,
  **4 reach essentially the theoretical maximum**: 1B8I_B cols 4, 5 and 6 at 0.8420 against a 0.842
  ceiling (implied r = 1.000) and 1IC8_A col 3 at 0.7532 against 0.754 (r = 0.999). Two of those
  (cols 4 and 6) came from **-0.2807**, i.e. actively anti-correlated, to perfect. At 1B8I_B window 3
  the predicted column is G 0.992 against JASPAR's G 0.958.
- **The denominator is 5, not 11 (corrected 2026-12-01).** An earlier version of this entry reported
  "5 of 11 aligned columns" as a coverage weakness. That is the wrong denominator and it understates
  the result. Counting the base-contacting hydrogen bonds in each native (`results/member3/contacts.csv`,
  `dna_class == "base"`):

  | columns among the 11 aligned | count | term moved it |
  |---|---|---|
  | with a base-contacting hydrogen bond | **5** | **4** |
  | backbone-only bonds (base-independent by chemistry) | 3 | 0 |
  | no hydrogen bond at all | 3 | 1 |

  A bond to the phosphate or sugar cannot change when the base changes, and a position with no bond has
  nothing for a hydrogen-bond term to say. **Silence at those 6 columns is the term behaving correctly,
  not a coverage failure.** The supportable statement is that the term is base-specific at **4 of the 5
  columns where base-specific hydrogen bonds exist**. All 6 protein x scope combinations improved on
  both AKL and mean `pcc_ic`, and none got worse.
- **The one genuine coverage miss** is 1IC8_A col 1 (window 4), which has 2 base-contacting bonds in the
  native -- the Lys273-G304 pair the paper highlights -- yet produced no change in the predicted column.
- **The single wrong column is not an H-bond failure (corrected 2026-12-01).** 1B8I_B col 7 is
  r = -0.910, and an earlier version of this entry called it a lead to chase in the H-bond term. It is
  not: window 5 has **no hydrogen bond of any kind** in any build, and as built the term returns exactly
  -38.098 with 14 bonds for all three substitutions and the native, i.e. it is identically flat there.
  The column changed only because improving positions 2-4 reshuffles which sequences enter the top
  fraction that builds the matrix (D3), shifting the marginal base composition at a position the term
  never touched. The wrong preference is the **baseline's**: it ranks C worst of the three (+0.9547 vs
  native) while JASPAR prefers C at 0.681. So this is an artifact of matrix assembly plus the D1
  stand-in, and the fix lies there, not in the hydrogen-bond term.
- **What this does not fix.** The 1IC8_A secondary metric still rests on one live column (D6), the pi
  term is still unimplemented (D2), the baseline is still a stand-in (D1), and two chains are still two
  chains against Farrel's eleven. The saturation finding raises the quality of the claim that can be
  made, not its scope.

## PENDING (team)

### P2. How Part 2 is reported

- **Issue.** How to state the Part 2 result. On the committed scores, the frozen methyl term gives
  ΔS(full − unmeth) = −4.88 for 5EF6 (−4.87 for 5EGO): stronger binding, the same direction as Yin's
  ΔΔG of −0.81 kcal/mol. The baseline and H-bond terms give 0. The contribution splits between the
  bottom-strand 5mC packing on Ile262 (3.88) and the top-strand 5mC on Val269 (1.00).
- **Decision (2026-12-02, M5).** Report the frozen term's direction against Yin as the Part 2
  finding, with the contributing contacts and the decoy floor, and state what one pair can and
  cannot show (a case study; the baseline cannot see the methyl, so the sign comes entirely from the
  new term, roadmap R2). Any revised term is labeled exploratory.
- **Verified before deciding (2026-12-02).** Nothing in the repository contradicts this:
  - `scoring.methyl` is byte-identical to the 2026-11-27 freeze (`7bf78e2`). The parameters that
    changed since are the *baseline* block and a reporting-only `methylation.contact_angstrom`.
  - No competing or revised methyl term exists; `src/hdscore/methyl.py` is the only one.
  - The three corrected results claims in `ed809a4` are all Part 1 (bond denominators, 1B8I col 7,
    relaxed discrimination), none touches Part 2.
  - The decoy control now exists and passes (D12), which the proposal assumed but could not cite.
- **One refinement, not a contradiction.** `docs/member3_methyl_term.md` adds a *relaxed* ΔHB arm:
  −0.232 ± 0.086 for 5EF6, about 2.5× the replicate noise floor and in Yin's direction, but −0.035
  for 5EGO, inside the noise (p = 0.53). Report the 5EF6 value with its error bar and treat 5EGO's
  as nil. This concerns the relaxed hydrogen-bond arm, not the primary ΔS, where both templates
  agree with Yin's direction. The 0.000 in `part2_table.csv` is zero *by construction* on a fixed
  pose, not a measured absence.
- **Cross-crystal flip: not a methylation effect (2026-12-02, M5).** Member 3 flagged that scoring
  the real unmethylated crystal (5EDN) instead of the methyl-stripped 5EF6 flips the *whole-complex*
  score toward unmethylated DNA. Both crystals hold four independent copies of the complex, so the
  copies give a replicate floor. On `hb_base` the between-crystal difference (4.40) does not clear
  it (Welch p = 0.14; two copies of the same 5EDN crystal differ by 10.72). On `hb_total` the crystals
  do separate (8.98, p = 0.024), but the comparison is confounded by construction - 19 nt vs 17 nt
  oligo, different contacted base pairs, 3.2 vs 3.0 A - so a detectable difference is not
  attributable to methylation. The reported ΔS is unaffected: it is a within-structure difference on
  one template. The pre-organisation criticism itself stands and is stated as a limit; minimization
  does not remove it. Method and numbers: `docs/part2_crystal_noise_check.md`; reproduce with
  `config/config.fourcopy.yaml`.
- **Deferred note (not part of the result).** The term splits the effect toward the bottom strand,
  whereas the Methyl-Spec-seq panel finds the top strand drives it; see M1 for the measured values
  now in the repository.

### D12. Part 2 decoy CpGs

- **Issue.** Decoys are required by roadmap R2 but not built.
- **Done (PR #12, #13).** `make decoys` builds 7 decoy controls per pair (14 builds, 86 manifest
  rows): methylated cytosines whose C5 contacts no protein atom. Scored with the frozen term:
  **mean 0.021, max |ΔS| 0.290**, against a −4.88 signal on the real pair. The control does what it
  was meant to: the term is not simply reporting "a methyl is present".

### M1. The Methyl-Spec-seq measurement table

- **What exists (PR #17, tasks 1.4-1.6).** `results/member1/hoxb13_four_state_measurements.csv`,
  `hoxb13_all_100_variants.csv` and `member1_methylation_data_note.md`: the GSE102703 panel
  re-referenced per replicate to unmethylated TCGTAAA = 0, with both replicates kept.
  For the primary site **TCGTAAA**, in kT (negative = tighter):

  | State | rep1 | rep2 | mean |
  |---|---|---|---|
  | top-strand hemimethylated | −0.75 | −0.81 | **−0.78** |
  | bottom-strand hemimethylated | +0.03 | +0.13 | **+0.08** |
  | duplex methylated | −0.95 | −1.01 | **−0.98** |

  Replicates correlate at r = 0.998; the note sets an error floor of about ±0.25 kT. Member 1 also
  confirmed the assayed construct (mouse HOXB13 202-286) is identical to the 5EF6 crystallised
  region across the homeodomain, and that 5EF6's `CTCGTAAAA` is an exact match to the assay's
  reference site, with a strand mapping (F7 top, C11 bottom) that agrees with `methylation.sites`.
- **Decision (2026-12-02, M5).** Keep it out of the pass/fail check and report it as the
  **deferred-reference comparison**. D13 makes Yin's ITC the only Part 2 criterion, that was fixed
  before any of these numbers were seen, and the lock discipline is worth more than the upgrade.
  Nothing in the pipeline reads these files, and that stays true.
- **Why it still matters.** It converts the strand disagreement from a remark into a measured,
  replicated, species- and site-matched result: measurement puts essentially the whole effect on
  the top-strand methyl (−0.78) with the bottom strand doing nothing (+0.08), while the frozen term
  puts it the other way round (top −1.00, bottom −3.88). Both also agree that duplex methylation is
  favourable, which is the direction P2 reports. Report it beside Part 2, labelled cross-species
  and outside the locked check.
- **Caveat to carry.** The duplex-methylated measurement (−0.98 kT ≈ −0.58 kcal/mol) is close to
  Yin's ΔΔG (−0.81 kcal/mol) but is a different assay on a different species; do not merge them.

### A3. Yin's assayed ITC duplex vs the 5EF6 template

- **Issue.** Assumption 3 asks to "verify the exact assayed duplex and strand methylation against the
  template" before using Yin's ITC value; the Excel plan lists the same check as task 1.6. The ΔG
  values are verified (D13); the duplex is not.
- **Status 2026-12-02: substantially satisfied; not a gap in the Part 2 chain.** Checked against the
  deposited entry and the team's own docs:
  - **5EF6's primary citation *is* Yin et al. 2017** — `_citation.title` "Impact of cytosine
    methylation on DNA binding specificities of human transcription factors", *Science* 2017,
    PMID 28473536, DOI 10.1126/science.aaj2239, authors Yin, Morgunova, Jolma et al. The crystal and
    the ITC come from the same paper, so "the template" in this entry is Yin's own structure. There
    is no cross-paper mapping to make.
  - **The methylation state is verified twice, independently.** The deposited file carries `5CM` on
    both strands of the CpG (Member 3: "crystals *of the methylated complex*"), and Member 1 records
    `CTCGTAAAA` with 5mC on both strands, mapping to F7 (top) and C11 (bottom) — which matches
    `methylation.sites` in the config. That is the "both strands methylated" half of this entry, done.
  - **The sequence half does not gate the result.** Member 3 already documented why
    (`member3_methyl_term.md`): the ΔΔG is a single whole-duplex number compared by direction only
    (D11), so it needs no strand assignment and no base-for-base duplex match.
- **What is actually left (optional, cosmetic).** Confirm from Yin's supplementary methods whether the
  ITC titration used the identical 18-mer to the crystallised duplex or a related construct, and cite
  the oligo in Methods. Worth a line if someone has the time; it changes no result.
- **Correction.** An earlier version of this entry (and a chat summary on 2026-12-02) called A3 "the
  last gap in the Part 2 chain" on the grounds that Member 1's note does not mention Yin. The note
  indeed covers the Methyl-Spec-seq site, but that reasoning missed that 5EF6 is Yin's own deposition
  and that the methylation state was verified by Members 1 and 3 independently. Member 1's work on
  this was not deficient.
