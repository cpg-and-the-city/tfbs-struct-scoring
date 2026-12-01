# tfbs-struct-scoring

*Abbreviations used here: **PFM** position frequency matrix; **ITC** isothermal titration calorimetry; **FIRST** Floppy Inclusion and Rigid Substructure Topography (the algorithm ProFlex implements); **5mC** 5-methylcytosine; **5CM** the residue name for 5-methylcytosine in Protein Data Bank and AMBER files; **MSU** Michigan State University; **3DNA** three-dimensional nucleic acid structure analysis. Full list: [glossary](docs/GLOSSARY.md).*

Does an explicit hydrogen-bond term improve structure-based prediction of homeodomain binding motifs, and can the same framework capture the effect of CpG methylation?

Authors: Kirti Hargunani, Anoushka Samuel, Vedika Sridhar, Neha Thakar, Sriya Veeramachaneni

_CMU 02-712 Term Project (Fall 2026)_


## Member 2: structures and windows

All files are in `results/member2/`. 

**Member 1**
- Window sequences: `windows/windows.tsv`, column `window_seq`.

**Member 3**
- Score each `build_id` in `manifest.csv` once.
- Score only the 8 bp window (`windows/{pdb}_{chain}.json`).
- 5mC is residue `5CM`, methyl carbon `C5A`.

**Member 4**
- PFM: `position` × `base` in `manifest.csv`.

**Member 5**
- Design decisions and their sources: [docs/DECISIONS.md](docs/DECISIONS.md)
- Independent rebuild from a clean clone to check the Amber outputs (in progress)

## Member 3: hydrogen-bond scores

Scores come from **MSU ProFlex 5.1 (FIRST)**, the hydrogen-bond tool used by Farrel et al. 2016.
```
make proflex   # once: clones ProFlex into tools/ (pinned) and builds it; needs gfortran
make score     # every build_id in results/member2/manifest.csv -> results/member3/
```
This reads `data/mutants/{build_id}.pdb` and writes `results/member3/scores.csv`, `contacts.csv` and
`run_metadata.json`. **Read [docs/member3_overview.md](docs/member3_overview.md) first**: it has the
figures, the status of each task and links to the detail pages.

**Two structure sets.** For a fair comparison with the paper both preparations are kept, with identical
`build_id`s: Member 2's Amber set (`mutants.zip` → `data/mutants/`, scored by `make score` into
`results/member3/`) and the paper's exact Chimera 1.8 full-crystal setup (`mutants_chimera_full.zip` →
`data/mutants_chimera_full/`, scored by `scripts/score_proflex.py --set chimera_full` into
`results/member3/chimera_full/`). They rank substitutions almost identically (0.96 / 1.00).

**Member 4**
- Use `hb_total` (or `hb_base`) and `hb_total_minus_native` per `build_id`. Units are kcal/mol, and negative means favourable.
- Use only rows with `status == ok`. Also check `build_status`, since rows marked `clash` come from unrelaxed substitutions.
- Methylation (Part 2): `methyl_contact`, `methyl_clash`, `methyl_score` per build (0 when there is no 5mC); see `docs/member3_methyl_term.md`.

**Part 2 (methylation).** `make methylate decoys` builds the eight state structures and the seven D12
decoy controls; `make score` scores them. The frozen methyl term gives ΔS(full − unmeth) = −4.883
(5EF6) and −4.874 (5EGO), matching the direction of Yin 2017's ITC, while all seven decoys score
0.0000 — see `docs/member3_methyl_term.md`, which also says what that control does and does not show.

**Controls and surveys**
- `make qc` also checks every 5CM in every Part 2 build is complete → `results/member2/qc/methyl_completeness.tsv`.
- `make pi-survey`: π-type contacts at the window, the evidence behind dropping Farrel's π term (D2) → `results/member3/pi_survey.tsv`.
- `make replicate-null`: noise floor of a relaxed ΔHB, from jittered re-minimizations → `results/member3/replicate_null_matched.tsv`. Needs AmberTools. `PAIRS=part1` measures the Part 1 floor instead; `PAIRS=proximal` the three decoy cases.
- `make discrimination`: how well the H-bond term tells the four bases apart, as built vs minimized — the control on the 24 Part 1 builds that carry an atom overlap → `results/member3/discrimination_by_position.tsv`. Run `make relax score-relaxed` first.

**Handoff.** What Members 4 and 5 should use from these scores, and what must not be claimed from
them: [docs/member3_handoff_to_members_4_5.md](docs/member3_handoff_to_members_4_5.md).

**Comparisons (not the main result)**
- `results/member3/geometry/`: our re-implementation of the same energy, with per-bond angles (`make score-geometry`).
- `results/member3/relaxed/`: builds re-minimized after substitution (`make relax score-relaxed`, which needs AmberTools; `docs/member3_relaxed_comparison.md`). A relaxed absolute total carries about ±1 kcal/mol; compare within the set, and check `n_hbonds` on both members before believing a multi-kcal ΔHB.
- `docs/member3_chimera_comparison.md`: the paper's exact setup (Chimera 1.8) vs Amber across 8 conditions; Amber gives the same results ~60× faster.

### Structural files

Drive: https://drive.google.com/drive/folders/17UpSRnOG-Bn4rRKZFUwOrreqbPme8PdE?usp=sharing

_Part 1: H-bonding check: mutant zip is uploaded with 50 pdb files ._

### To run


Each `make ...` line below is typed into a terminal. `make` runs the commands listed under that name in `Makefile`.

**Step 1. Go to the repo folder**
```
cd tfbs-struct-scoring
```

**Step 2. Tell the code where conda is**
```
conda info --base
```
If this prints `/opt/anaconda3`, skip to Step 3. Otherwise open `config/config.yaml`, find `amber:` → `home:`,
and change it to what was printed plus `/envs/amber` (e.g. `/Users/you/miniconda3/envs/amber`).

If you would rather not edit the shared file, keep a machine-local copy and pass it to every stage as
`CONFIG=config/config.local.yaml` (the `config/*.local.yaml` pattern is gitignored):
```
sed 's|/opt/anaconda3/envs/amber|'"$(conda info --base)"'/envs/amber|' config/config.yaml > config/config.local.yaml
```
**Regenerate that copy the same way whenever `config/config.yaml` gains a section.** It is a full
standalone snapshot, not an overlay — nothing merges it with `config.yaml` — so it goes stale silently
and every stage then runs on old settings. `load_config` now refuses a local copy that is missing a
top-level section the shared file has, and tells you to regenerate it.

**Step 3. Get Python 3.11 or 3.12 (only the first time)**

BioPython 1.84 has no wheels for Python 3.13+, so `make setup` needs 3.11 or 3.12. Check with `python3 --version`.
If yours is newer, make a small conda env just for the interpreter:
```
conda create -y -n tfbs python=3.12
```
and pass it to `make setup` in Step 4 as `PYTHON=$(conda info --base)/envs/tfbs/bin/python`.
If `python3.12` or `python3.11` is already on your PATH, `make setup` finds it and you can skip this.

**Step 4. Install the tools (only the first time)**
```
make setup x3dna amber proflex
```
or, with the conda interpreter from Step 3:
```
make setup x3dna amber proflex PYTHON=$(conda info --base)/envs/tfbs/bin/python
```
- `setup` makes a Python environment (`.venv/`) with the pinned packages, including pyjaspar for the JASPAR matrices
- `x3dna` downloads 3DNA (standard base shapes)
- `amber` installs AmberTools (minimization) and builds the 5mC parameters
- `proflex` builds ProFlex 5.1 (FIRST), the hydrogen-bond scorer; needs a C/C++ compiler and gfortran

**Step 5. Run the pipeline**
```
make all
```
runs these stages in order (each can also be run on its own):
- `fetch` downloads the PDB files → `data/raw/`
- `contacts` finds the 8 bp windows → `results/member2/windows/`
- `prepare` adds hydrogens and minimizes → `data/prepared/`, `results/member2/prepare_qc.tsv`
- `mutate` builds the mutant structures → `data/mutants/`, `results/member2/manifest.csv`
- `methylate` builds the eight Part 2 methylation states → `data/mutants/`, manifest rows
- `qc` checks clashes, hydrogens and key contacts → `results/member2/qc/`
- `score` hydrogen-bond and methyl-contact scores (ProFlex) → `results/member3/`
- `baseline` stand-in contact score → `results/member4/baseline/`
- `motif` per-position matrices and predicted motifs → `results/member4/motifs/`
- `part2` Part 2 result: methylated vs unmethylated, methyl term vs Yin 2017's measured direction, with the contributing methyl contacts → `results/part2/`

Settings for every stage are in `config/config.yaml`; the reasons for the design choices are in
[docs/DECISIONS.md](docs/DECISIONS.md).

**Step 6. Compare with JASPAR (once, after the design lock)**
```
make compare
```
scores the predicted motifs against JASPAR on the fixed register → `results/compare/`. It refuses to
run until the tag `design-lock-v1` is in the current history, so the settings it uses are committed
before anyone sees the comparison.

**Check it worked**
```
make test
```
The last line should say `82 passed`.

**To redo the minimization** (`prepare` skips structures that are already done):
```
.venv/bin/python scripts/prepare.py --force
```
