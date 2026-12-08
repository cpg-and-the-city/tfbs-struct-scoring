# Glossary


Every abbreviation used anywhere in `docs/` or the `README`, written out in full. Added 2026-12-01
because several of these appear in the handoff and the decision log without ever being expanded.

Residue names (`ASN266`, `ILE262`), atom names (`OD1`, `NE2`, `C5A`), Protein Data Bank entry codes
(`1B8I`, `1IC8`, `5EF6`, `5EGO`, `5EDN`), JASPAR matrix accessions (`MA0222.1`) and DNA sequences
(`CTCGTAAA`) are not listed; they are identifiers rather than abbreviations.

## Metrics and statistics

| Short form | Written out | What it means here |
|---|---|---|
| **IC** | information content | How lopsided a motif column is, in bits. 2 bits = one base always; 0 bits = all four equally likely, so the position carries no preference. |
| **KL** | Kullback–Leibler divergence | How far one probability distribution sits from another. Used per motif column. |
| **AKL** | average symmetric Kullback–Leibler divergence | The KL divergence symmetrized as `0.5 × [KL(p‖q) + KL(q‖p)]` and averaged over the columns in scope. **The primary metric.** Lower is closer to JASPAR. |
| **PCC** | Pearson correlation coefficient | Correlation between two columns' four base frequencies — whether the *shape* of the base preference agrees. |
| **IC-weighted PCC** | information-content-weighted Pearson correlation coefficient | `pcc_ic = r × ic/2`: the correlation scaled down by how informative the JASPAR column is, so matching a position JASPAR has no opinion about earns no credit. **The secondary metric**, with a pass at ≥ 0.25. |
| **sd** | standard deviation | Written lowercase throughout to keep it distinct from SD, steepest descent. |
| **σ** | sigma, i.e. one standard deviation | "2σ" is the two-standard-deviation noise floor, 1.27 kcal/mol for a Part 1 between-base difference. |
| **RMSD** | root-mean-square deviation | Average distance between corresponding atoms of two superposed structures. |
| **RMS** | root mean square | The same averaging without the "deviation" framing. |

## Motifs and sequence data

| Short form | Written out | What it means here |
|---|---|---|
| **TF** | transcription factor | The DNA-binding protein. |
| **TFBS** | transcription factor binding site | The DNA site it binds. The repository is named for this. |
| **PFM** | position frequency matrix | A 4 × N table of base counts per position; what Member 4 builds and what the comparison scores. |
| **JASPAR** | *(not an abbreviation)* | The open database of curated transcription factor binding profiles used as the experimental reference. |
| **HT-SELEX** | high-throughput systematic evolution of ligands by exponential enrichment | The *in vitro* selection assay several JASPAR matrices come from. |
| **CpG** | cytosine–phosphate–guanine | A cytosine immediately followed by a guanine on the same strand. The "p" is the phosphate in the backbone, which is why it is not written "CG". |

## Chemistry and structure

| Short form | Written out | What it means here |
|---|---|---|
| **HB** | hydrogen bond | Also the `hb_` prefix on score columns. |
| **5mC** | 5-methylcytosine | Cytosine with a methyl group replacing the hydrogen at ring position 5. |
| **5CM** | *(residue name for 5-methylcytosine)* | How 5mC is labelled in Protein Data Bank files and in AMBER; its methyl carbon is `C5A`. |
| **WC** | Watson–Crick | The standard base pairing geometry. |
| **vdW** | van der Waals | The weak contact interaction; "vdW radius" is an atom's effective size. |
| **MB** | multibody | Farrel et al.'s residue-level multibody potential, which is unpublished and therefore replaced here by a documented stand-in (see `DECISIONS.md` D1). |
| **π term** | pi term | Farrel's aromatic/cation–π interaction term, not implemented here (see `DECISIONS.md` D2). |
| **HIE** | histidine, epsilon tautomer | A neutral histidine carrying its hydrogen on the epsilon nitrogen NE2. An AMBER residue name, not a different amino acid. |

## Software and force fields

| Short form | Written out | What it means here |
|---|---|---|
| **ProFlex** | *(not an abbreviation)* | The hydrogen-bond and rigidity program used as the main scorer, version 5.1. |
| **FIRST** | Floppy Inclusion and Rigid Substructure Topography | The rigidity-analysis algorithm ProFlex implements; the two names are used interchangeably for the same tool. |
| **MSU** | Michigan State University | Where ProFlex is developed. |
| **AMBER** | Assisted Model Building with Energy Refinement | The molecular-mechanics package used for hydrogen placement and minimization. **AmberTools** is its free component. |
| **ff14SB** | *(force field name)* | The AMBER protein force field, 2014 revision, from Stony Brook. |
| **OL21** | *(force field name)* | The AMBER DNA force field, bsc0 plus the OL (Olomouc) corrections, 2021 revision. |
| **3DNA** | three-dimensional nucleic acid structure analysis | The program used for base-pair and window geometry; invoked as `x3dna`. |
| **SD** | steepest descent | The first minimization stage; the protocol runs 100 steps of it. |
| **CG** | conjugate gradient | The second minimization stage; 100 steps follow the SD steps. |
| **MD** | molecular dynamics | Simulating motion over time. Not used for the headline results, which are minimizations only. |
| **QC** | quality control | The `make qc` checks on built structures. |
| **RCSB** | Research Collaboratory for Structural Bioinformatics | The organization hosting the Protein Data Bank, where structures are downloaded from. |
| **PDB** | Protein Data Bank | The structure archive, and the `.pdb` file format. |

## Experiment and thermodynamics

| Short form | Written out | What it means here |
|---|---|---|
| **ITC** | isothermal titration calorimetry | The binding assay behind Yin et al. 2017's measured affinity change, the Part 2 reference. |
| **ΔΔG** (ddG) | change in binding free energy, in kcal/mol | Yin's measured value is −0.81 kcal/mol, methylated versus unmethylated. Negative means tighter binding. |
| **ΔG** (dG) | binding free energy | |
| **ΔS** (dS) | change in score | A paired difference between two states on one template, deliberately *not* an energy; by `DECISIONS.md` D11 only its direction is compared to experiment. Used for the Farrel-derived benchmark contrasts; burial differences are reported in Å². |
| **ΔHB** | change in hydrogen-bond total | Between two builds, in kcal/mol. |

## Decision log labels

Not abbreviations, but worth stating once: in `DECISIONS.md`, **D*n*** is a design question from the
roadmap, **C*n*** a conflict or clarification found while merging members' work, **P*n*** a Part 2
question, and **A*n*** an assumption to verify. **R*n*** refers to an open question in `ROADMAP.md`.
