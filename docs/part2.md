# HOXB13 methylation scoring

The fixed-pose Farrel-derived benchmark yielded a tie across all four methylation states on both HOXB13 templates. Human HOXB13 bound the methylated duplex more tightly in Yin et al.’s ITC assay (experimental ΔΔG ≈ −0.81 kcal/mol). The calculation therefore failed to resolve the measured direction. Identical values for each component also imply a tie under any common Part 1 normalization and weighting.

## Scoring and validation

The two benchmark components are the project’s chemistry-weighted protein-side-chain/base contact score (`base_total`, empirical units) and ProFlex hydrogen bonds to DNA bases (`hb_base`, kcal/mol). The baseline retains the Part 1 atom vocabulary. Both measurements can respond when other atoms move. Backbone hydrogen bonds and total hydrogen-bond energies are available as secondary diagnostics. Methyl groups are physically present in the coordinates and included in Amber minimization. No methyl-specific scoring weight enters the calculation.

Farrel et al. used a multibody potential, explicit H-bonds and π interactions. Our baseline substitutes for the multibody potential, and the project does not implement the π component. In Part 1 each component is normalized against its template’s canonical 8-mer sequence panel before combining. For each HOXB13 template and construct span, we generated its canonical unmethylated reference and 24 single-base-pair substitutions. The eight-position additive model yields the reference range over all 65,536 canonical sequences. Following Part 1 Eq. 5, each paired component difference is divided by its canonical range; the two scaled differences receive equal weight. The sum is a dimensionless score with lower values favorable. We hold these as-built reference ranges fixed for all states and relaxation starts on that template. This applies the original normalization to a new chemical comparison without fitting weights or ranges to the methylation assay. Separate template ranges preclude an absolute normalized cross-crystal contrast.

## Methyl burial

We chose nonpolar burial because it measures a contact observed in HOXB13 and has a physical rationale in protein–DNA binding. Ha, Spolar and Record measured the temperature dependence of lac repressor and EcoRI binding to their DNA sites. Their thermodynamic analysis implicated removal of nonpolar surface from water as one favorable contribution to association. For human HOXB13 specifically, Yin et al. observed contacts between the two DNA methyl groups and the nonpolar side chains of Ile262 and Val269. Together these observations motivate a testable hypothesis: when both duplexes carry one methyl group, the strand that places more of its methyl surface against nonpolar protein atoms may bind more tightly. The literature supplies a rationale for testing that ranking but no conversion from methyl area to binding free energy. [Ha et al., 1989](https://pubmed.ncbi.nlm.nih.gov/2585510/) · [Yin et al., 2017](https://doi.org/10.1126/science.aaj2239)

For every 5-methylcytosine C5A, sample 131,072 Fibonacci-sphere points on a solvent-accessible surface (methyl radius 2.0 Å, probe 1.4 Å). First exclude points covered by either DNA strand. Classify each remaining point covered by protein as exclusively nonpolar, exclusively other, or covered by both. A nonpolar partner is sulfur or carbon with no N or O within the 1.95 Å bond-inference cutoff. Sum only the exclusively nonpolar area across methyls. Greater area favors that state. The per-site table also reports mixed and other burial and the sum of squared steric overlaps beyond the 0.5 Å allowance. These diagnostics have zero weight in the score.

Each result table reports a dimensionless benchmark difference alongside a burial difference in Å².

## Primary test and controls

The primary 5EF6 structure and secondary 5EGO structure both derive from methylated crystals. On each prepared structure, retain both methyl groups, just the top group, just the bottom group or neither. Compare each state to the unmethylated model on the same template. Seven geometrically selected decoy sites were also built as unmethylated/methylated pairs. Both components gave zero change for every fixed-pose decoy pair. Sequence and strand labels for the primary template refer to human 5EF6 F7 (top) and C11 (bottom).

The separate mouse HOXB13 Methyl-Spec-seq assay for TCGTAAA gives top-only −0.781 kT, bottom-only +0.077 kT and fully methylated −0.983 kT relative to unmethylated DNA. The bottom-only shift is within assay resolution. The fixed-pose predictions tie on top and bottom. The exact motif matches the strand assay; full construct identity with the human ITC duplex remains unverified.

Applying one local minimization to each full-span model gave the following full-minus-unmethylated contrasts. These are individual minimized structures. The replicate checks below assess how much their scores vary across starts.

| Full-span starting crystal | Δ baseline | Δ base H-bonds (kcal/mol) | Δ normalized combined score |
|---|---:|---:|---:|
| 5EF6 (HOXB13) | +0.0626 | −0.1105 | −0.00135 |
| 5EGO (HOXB13 chain from the HOXB13–MEIS1 crystal) | +0.1394 | +0.0496 | +0.00860 |

Across eight matched starts per full-span pair, mean normalized full-minus-unmethylated scores were −0.00071 (SD 0.00185; 7/8 negative) for 5EF6 and +0.00685 (SD 0.00177; 0/8 negative) for 5EGO. The latter consistently scored methylation as unfavorable under this protocol. Across the primary and secondary structures the calculation therefore gave no consistent methylation advantage. The 240 technical control runs comprised 96 matched and 96 independently perturbed pocket/distant-control runs plus 48 matched proximal-control runs.

## Starting-structure sensitivity

We trimmed 5EDN (unmethylated) and 5EF6 (methylated) to common chain A residues 217–276 and an 18-bp duplex. Top-strand F7 is shared; bottom-strand C12 in 5EDN corresponds to C11 in 5EF6. Each template supplied four states, one fixed pose and eight matched 0.05 Å jittered, locally minimized starts per state. Restrained local minimization samples sensitivity to the starting pose. The eight starts are technical repeats.

| Comparison after relaxation | Δ baseline, score units | Δ base H-bonds, kcal/mol |
|---|---:|---:|
| Full minus unmethylated, 5EDN start | +1.429 | −0.253 |
| Full minus unmethylated, 5EF6 start | +0.069 | −0.079 |
| Methylated 5EF6 minus unmethylated 5EDN | −1.098 | −5.095 |

Lower favors methylation. Within either starting structure, the two components move in opposite directions. Across corresponding crystals, both favor the methylated complex. Holding DNA unmethylated and changing templates already gives a base H-bond difference of −5.017 kcal/mol. Restoring both methyl groups within 5EF6 accounts for the remaining −0.079 kcal/mol along that comparison. This arithmetic describes how the score changes; it cannot establish whether methylation caused the observed geometry.

For the two hemimethylated states, the mean relaxed baseline ranks top ahead of bottom on both templates, while the base H-bond score ranks bottom ahead of top. Neither hemimethylated state has an observed crystal geometry in this test. Neither individual score measures equilibrium affinity.

### Combined score after local relaxation

In the matched-span control, the mean normalized full-minus-unmethylated score was −0.00016 (SD 0.00235) from 5EF6 and +0.04001 (SD 0.03998) from 5EDN. Both signs occurred across starts on both templates. For the top-only minus bottom-only comparison, the mean was −0.00088 from 5EF6 and +0.03224 from 5EDN. The combined method did not give a consistent duplex or strand preference across starting structures.

## Two-model strand comparison

| Starting crystal | Mean benchmark, top minus bottom | Starts favoring top | Mean methyl burial, top minus bottom (Å²) | Starts favoring top |
|---|---:|---:|---:|---:|
| 5EDN, unmethylated | +0.03224 | 4/8 | +0.980 | 8/8 |
| 5EF6, methylated | −0.00088 | 7/8 | +4.971 | 8/8 |

We first compared fully methylated and unmethylated DNA against Yin’s human HOXB13 ITC result. Unmethylated DNA has zero methyl surface, and buried area is nonnegative. The burial score can therefore only tie or favor the fully methylated state. Its agreement with Yin is a consistency check.

We then compared top-only and bottom-only methylation. Each duplex carries one methyl group, so either strand can rank higher. Burial favored top-only methylation in all eight relaxed starts from each crystal, matching the direction measured in the mouse HOXB13 strand assay. These are technical repeats from two starting structures. The fixed 5EDN pose slightly favored bottom (−0.198 Å²).

![Both models on the same starts](figures/part2_models.png)

### Four-state comparison with the strand assay

| CpG state | Mouse Methyl-Spec-seq mean relative to unmethylated (kT) | Mean relaxed burial from 5EDN (Å²) | Mean relaxed burial from 5EF6 (Å²) |
|---|---:|---:|---:|
| Unmethylated | 0.00 | 0.00 | 0.00 |
| Bottom only | +0.08 | 13.58 | 10.57 |
| Top only | −0.78 | 14.55 | 15.55 |
| Both strands | −0.98 | 28.19 | 26.12 |

Lower experimental values indicate tighter binding. In the mouse HOXB13 assay, top-only methylation improved binding by 0.78 kT relative to unmethylated DNA. The bottom-only shift of +0.08 kT was within the assay’s approximately 0.25 kT resolution. Moving the same methyl group to the opposite strand changes its position relative to the protein while holding its size and chemistry constant. The measured preference agrees with the ordering of the modeled burial areas on both relaxed templates. Bottom-only methylation still buries 10.57–13.58 Å² despite its small measured effect. This single-site comparison supports methyl packing as a plausible contributor to strand preference. The assay measures the net affinity change and cannot isolate the energy attributable to burial. [Zuo et al., 2017](https://doi.org/10.1126/sciadv.aao1799) · [Four-state assay data](../results/member1/hoxb13_four_state_measurements.csv)

The fixed 5EF6 pose already favors the top strand by 4.45 Å², whereas fixed 5EDN slightly favors bottom. Local relaxation brings the two templates into directional agreement while leaving a substantial difference in magnitude.

Sources: [strand measurements](../results/member1/hoxb13_four_state_measurements.csv), [assay resolution](../results/member1/member1_methylation_data_note.md), [per-pose burial](../results/part2/two_template/burial_poses.csv), and [paired contrasts](../results/part2/two_template/model_contrasts.csv).

### Does counting mixed burial change the strand ranking?

A mixed patch is a point on the methyl surface shielded by both a nonpolar and another protein atom. Our primary score excludes it so that every counted point can be attributed exclusively to nonpolar coverage. This is a bookkeeping choice. A nonpolar atom touching a mixed patch may still contribute to binding. An alternative in the literature, dr_sasa, divides each shared patch among the atoms that cover it. [Ribeiro et al., 2019](https://doi.org/10.1093/bioinformatics/btz062)

For each saved relaxed pose, we added a fixed fraction of its mixed area to its exclusively nonpolar area. We then subtracted bottom-only from top-only within each matched start and averaged the eight paired differences per crystal. The 50% case gives each mixed patch half weight regardless of the number of covering atoms. [Per-site areas used in the calculation](../results/part2/two_template/burial_sites.csv)

| Mixed area included | Mean top minus bottom, 5EDN (Å²) | Mean top minus bottom, 5EF6 (Å²) | Starts favoring top, 5EDN / 5EF6 |
|---|---:|---:|---|
| 0% (primary) | +0.98 | +4.97 | 8/8 and 8/8 |
| 50% | +3.93 | +4.24 | 8/8 and 8/8 |
| 100% | +6.87 | +3.50 | 8/8 and 8/8 |

The experimentally preferred strand ranks first at all three weights. The size of its advantage is sensitive to the definition: including all mixed area increases the difference on 5EDN and decreases it on 5EF6, reversing which crystal shows the larger gap. The robust result is the direction across relaxed starts for this site.

## Reproduction and outputs

From a configured checkout, run `make -j1 part2-full CONFIG=config/config.local.yaml`. Install the repository’s Amber, 3DNA and ProFlex prerequisites first. The command prepares the deposited structures, generates states and decoys, scores fixed and relaxed models, runs the noise controls, and repeats the two-template experiment. The matched-span script fetches the additional 5EDN mmCIF if needed. Install the figures extra and use `make figures` to regenerate the presentation plots.

- Each arm writes `model_contrasts.csv` (comparison minus reference), `burial_poses.csv` (area, count, coordinate SHA-256), and `burial_sites.csv` (per-methyl geometry). Outputs for the technical controls are under `controls/{matched,independent,proximal_matched}/`. Replicate −1 denotes a single pose.
- `results/part2/part2_states.csv` contains absolute scores. `part2_table.csv` contains differences relative to unmethylated; `part2_decoys.csv` contains methylated-minus-unmethylated differences. The `relaxed/` directory mirrors these outputs for single local minimizations.
- `results/part2/replicate_contrasts.csv` summarizes eight-start controls. The `hb_total` column in the underlying replicate files is an auxiliary diagnostic. The signed differences of interest for Part 2 are `base_total` and `hb_base`.
- `results/part2/two_template/` contains the 72 matched-span models’ scores and detected bonds, mean relaxed scores and within-template paired differences. These models have matched protein and DNA spans, so their 5EF6 scores may differ from the primary full-span series.
- Each arm includes the 25-build canonical reference panel per template, both Eq. 5 denominators and the normalized state contrasts. The `combined_delta` column is dimensionless and referenced to unmethylated DNA on the same template.

References: Farrel, Murphy & Guo, *Bioinformatics* 32:i306–i313 (2016); Yin et al., *Science* 356:eaaj2239 (2017); Zuo et al., GSE102703. Raw coordinates: RCSB PDB 5EF6, 5EGO and 5EDN.
