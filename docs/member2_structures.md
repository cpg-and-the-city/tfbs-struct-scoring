# Member 2: structure preparation, builds and QC

*Abbreviations used here: **QC** quality control; **HIE** histidine, epsilon tautomer (neutral, hydrogen on NE2); **RCSB** Research Collaboratory for Structural Bioinformatics, which hosts the Protein Data Bank; **3DNA** three-dimensional nucleic acid structure analysis. Full list: [glossary](GLOSSARY.md).*

Answers the Member 2 items in the 2026-11-25 repo audit. Every number below comes from files in the repo
(`results/member2/`) or from `make qc`.

## Counts

| | Part 1 | Part 2 | Total |
|---|---|---|---|
| Unique structures | 50 (2 natives + 48 substitutions) | 8 (4 states × 5EF6_A, 5EGO_B) | 58 |
| Manifest rows | 64 (native listed at all 8 positions) | 8 | 72 |

`manifest.csv` now has a `unique_build` column: true on the first row of each `build_id`, so
`unique_build.sum()` is 58. It is filled in on read, so manifests without it (e.g. `results/member3/chimera_full/`)
still load.

## Protocol

1. `make fetch`: mmCIF from RCSB → `data/raw/`.
2. `make contacts`: side-chain atoms within 3.9 Å of base atoms; 8 bp window → `results/member2/windows/`.
3. `make prepare`: target chain + both DNA strands (trimmed system), window bases re-idealized with 3DNA,
   hydrogens from AmberTools tleap (ff14SB + OL21, 5mC as `5CM`), then 100 steepest descent + 100 conjugate
   gradient steps in vacuum (Farrel 2016) → `data/prepared/`, `results/member2/prepare_qc.tsv`.
4. `make mutate`: 24 single base-pair substitutions per Part 1 template on the minimized structure, no
   re-minimization (the paper's order) → `data/mutants/`, `manifest.csv`.
5. `make methylate`: 4 methylation states per HOXB13 template by removing methyls only → `data/mutants/`,
   `manifest.csv`.
6. `make qc`: the checks below → `results/member2/qc/`.

## Force fields

One Amber force field family for every structure, Part 1 and Part 2 (`config.yaml` → `amber:`). No other
force field touches the coordinates: 3DNA only places standard bases, and Chimera is not used in this set.

| Component | Force field | Source |
|---|---|---|
| Protein | Amber ff14SB | `leaprc.protein.ff14SB`, AmberTools 26.0 |
| DNA | Amber OL21 (bsc0 + OL corrections) | `leaprc.DNA.OL21`, AmberTools 26.0 |
| 5-methylcytosine (`5CM`) | OL21 DC with H5 replaced by thymine's methyl: C5A type CT, charge −0.2269; H5A1–3 type HC, +0.0770 each; C5 charge adjusted so the residue's net charge equals DC's | `amber/build_5cm.py` → `amber/5CM.lib` |
| 5CM missing term | angle CA–C1–CT, 70.0 kcal/mol/rad², 119.70°, copied from thymine C4–C5–C7 (parm10 C–CM–CT) | `amber/5CM.frcmod` |
| Hydrogens | placed by tleap from the same residue templates; His as HIE | `hydrogens:` in `config.yaml` |
| Environment | vacuum: no solvent, no counterions, no periodic box, no cutoff (`ntb=0, igb=0, cut=999`) | `min_input` in `src/hdprep/prepare.py` |
| Minimization | sander, 100 steepest descent + 100 conjugate gradient, step 0.02, nonbonded list update every 10 steps | `minimization:` in `config.yaml` |

The 5mC methyl is parameterized by analogy to thymine's C5 methyl in the same force field, so methylated and
unmethylated cytosines and the protein share one consistent parameter set. Part 2 states are built from the
minimized fully methylated templates by deleting methyls only; they are not re-minimized, so each state keeps the
pose the methylated DNA formed in the crystal.

Member 3's Chimera 1.8 set uses Chimera's own Amber parameters on the full crystal, and Chimera 1.8 has no 5mC
residue. Mixing in Amber parameters for 5mC there would combine two parameter sets, so Part 2 stays Amber-only.

## Reproducibility

A fresh clone regenerates every structure byte for byte: `make setup x3dna amber` then
`make fetch contacts prepare mutate methylate` reproduced all 62 PDBs (4 minimized templates, 50 Part 1,
8 Part 2), `manifest.csv`, the windows and `prepare_qc.tsv` identically (2026-11-26).

| Inputs (in git or downloaded) | Generated (not in git, on the team Drive) |
|---|---|
| `config/config.yaml`, `amber/5CM.lib`, `amber/5CM.frcmod`, PDB IDs (fetched from RCSB), 3DNA (downloaded by `make x3dna`) | `data/raw/`, `data/prepared/`, `data/mutants/` (`mutants.zip`, `member2_part2_meth.zip`) |

Generated but committed: `results/member2/` (windows, manifest, prepare QC, `qc/`).

Versions (`logs/environment.txt` from `make setup`): Python 3.12, Biopython 1.84, NumPy 2.1.3, pandas 2.2.3,
3DNA v2.4.10, AmberTools 26.0 (conda-forge).

## Hydrogen protocol (locked in `config.yaml` under `hydrogens:`)

- **Histidine:** HIE (neutral, H on NE2), set explicitly. Only 1B8I_B has a His (His223), and it makes no polar contact with the bases.
  Re-minimizing with the explicit setting reproduced all 4 templates byte for byte.
- **Asn/Gln amide orientation:** crystal orientation everywhere (`flip_amides: {}`). Crystal density cannot
  tell amide O from N. `make qc` (`qc/hydrogens.tsv`) flags two DNA-contacting Asn whose contacts are
  like-like in the crystal orientation:

  | Template | Residue | Crystal orientation | Flipped (test run) |
  |---|---|---|---|
  | 1B8I_B | Asn254 (Asn51) | OD1–A21 N7 3.03 Å (acceptor–acceptor), ND2–A21 N6 3.06 Å (donor–donor) | OD1–N6 2.84 Å, ND2–N7 2.88 Å, both complementary |
  | 5EGO_B | Asn266 (Asn51) | OD1–A32 N7 3.29 Å, ND2–A32 N6 3.26 Å, both like-like | OD1–N6 3.25 Å, ND2–N7 2.90 Å, both complementary |
  | 1IC8_A | Asn270 | complementary | (no flip) |
  | 5EF6_A | Asn266 | complementary | (no flip) |

  The flipped orientation is the canonical homeodomain Asn51–adenine bidentate bond and gives a lower minimized
  energy (1B8I_B −1360.5 vs −1352.9 kcal/mol). **Open group decision:** flipping changes H-bond scores for every
  1B8I build and the 5EGO Part 2 states. To apply, set `flip_amides: {1B8I_B: [ASN254], 5EGO_B: [ASN266]}` and
  rebuild (`prepare --force`, `mutate`, `methylate`).

## Window re-idealization keeps the key contacts (`qc/contact_survival.tsv`)

Polar side-chain to base contacts ≤ 3.6 Å in the crystal, the minimized template and the re-idealized native:

| Contact | Crystal | Minimized | Native (scored) |
|---|---|---|---|
| 1B8I Arg258 NH1 – G20 N7 | 2.98 | 2.87 | 2.89 |
| 1B8I Arg258 NH2 – G20 O6 | 2.49 | 2.76 | 2.72 |
| 1IC8 Lys273 NZ – G304 N7 | 2.37 | 2.75 | 2.75 |
| 1IC8 Lys273 NZ – G304 O6 | 2.86 | 2.87 | 2.84 |

Both claimed guanine contacts survive with the same partner atoms. Arg258 NH2–G20 N7 (3.49 Å in the crystal)
moves just past 3.6 Å after minimization; that is minimization, not idealization (minimized and native agree).

## Clash geometry for the shared cap rule (`qc/clash_geometry.tsv`)

Per Part 1 build: closest heavy–heavy and H-involving distances from the swapped base pair to anything else,
and the overlap past the clash thresholds (2.5 Å heavy, 1.5 Å with H). The `clash` flag matches `build_status`
for all 50 builds (24 clash). The largest overlaps are not the two extreme H-bond penalties:

| Build | Closest heavy (Å) | Pair | Closest H (Å) |
|---|---|---|---|
| 1IC8_A_pos06_A | 1.65 | T C7 – Asn270 ND2 | 0.36 |
| 1B8I_B_pos03_T | 1.66 | T C7 – Arg258 NH1 | 0.94 |
| 1IC8_A_pos04_T | 1.80 | T O4 – Lys273 NZ | 0.89 |
| 1IC8_A_pos04_C | 1.90 | C N4 – Lys273 NZ | 0.38 |
| 1B8I_B_pos04_T | 1.92 | T C7 – Asn254 OD1 | 0.87 |
| 1IC8_A_pos06_G | 2.19 | C N4 – Asn270 OD1 | 1.02 |

So a cap set from geometry would treat 1IC8_A_pos06_A like 1B8I_B_pos03_T, even though only the second gets
+103 kcal/mol. The table is the input for the cap rule (with Members 3 and 4).

## Part 2

- Both templates are crystals with methylated DNA: 5EF6 is HOXB13 alone, 5EGO is the HOXB13–MEIS1 heterodimer
  (only HOXB13 chain B is kept, so MEIS1 is absent from the trimmed system). Neither is an unmethylated pose;
  `unmeth`, `hemiTop` and `hemiBot` remove methyls from the methylated pose and change no other atom.
- Strand convention (pending Member 1): top = strand reading `CTCGTAAA` 5'→3'.

  | Template | hemiTop (Val269 methyl) | hemiBot (Ile262 methyl) |
  |---|---|---|
  | 5EF6_A | F7 | C11 |
  | 5EGO_B | E4 | D33 |

- Mouse vs human (UniProt P70321 vs Q92826): identical over 5EF6's resolved residues 217–277 (61/61). Mouse
  numbering is human + 2 (Ile262 = mouse Ile264, Val269 = mouse Val271, Arg258 = mouse Arg260).
- Decoy CpGs (task 1.10) are not built yet: they need new `meth_state` values in the manifest schema, agreed
  with Member 3 first.

## Structure sets

Amber on the trimmed system is the primary set: it regenerates from the repo in minutes and ranks
substitutions like Member 3's Chimera 1.8 full-crystal set (0.96 for 1B8I, 1.00 for 1IC8). The Chimera set
(`mutants_chimera_full.zip`, built with the same substitution code) is a robustness check, declared before
any JASPAR comparison.
