# Methyl-contact term for 5-methylcytosine (task 3.5)

*Abbreviations used here: **ITC** isothermal titration calorimetry; **RMSD** root-mean-square deviation; **MD** molecular dynamics; **SD** steepest descent; **CG** conjugate gradient; **sd** standard deviation (lowercase, to stay distinct from **SD**, steepest descent). Full list: [glossary](GLOSSARY.md).*

**Summary:** the term is built, frozen (2026-11-27) and used. On the real HOXB13 structures it finds
the two contacts Yin et al. 2017 describe: one methyl packs against **Ile262** (score −3.9) and the
other against **Val269** (−1.0). The controls behave as required. The eight methylation-state builds
(task 2.5) are scored, and the Part 2 result is in [`results/part2/`](../results/part2); ΔS is robust
to local relaxation ([below](#relaxation-sensitivity-200-step-check)).

← [Overview](member3_overview.md) · Code: `src/hdscore/methyl.py` · Check: `scripts/methyl_check.py` →
`results/member3/comparisons/methyl_check.csv`

![Methyl check](figures/methyl_check.png)

*Blue bars remove methyls from the crystal structure in place, as a stand-in for the four
methylation states. Gray and orange are controls: a methyl moved far from the protein must score 0,
and one pushed into the protein must score worse than the crystal.*

## What it measures
For each 5mC methyl carbon (residue `5CM`, atom `C5A`) on either strand of the 8 bp window, against
the target protein chain:

| Feature | Definition | Meaning |
|---|---|---|
| **contact** | number of nonpolar protein atoms within 4.0 Å, tapering smoothly to 0 at 5.0 Å | how well the methyl is packed |
| **clash** | Σ (overlap)², counting any protein heavy atom closer than (2.0 Å methyl radius + its Bondi radius − 0.5 Å) | crowding |
| **score** | −1 × contact + 10 × clash | negative = favourable; an empirical score, **not kcal/mol** |

"Nonpolar" means side-chain carbons with no bonded N or O, plus Met/Cys sulfur. Polar atoms never
count as contacts but do count for clashes. All values are in `config.yaml` → `scoring.methyl`.

## Results on the HOXB13 natives (both cytosines methylated)

| | Methyl facing Ile262 | Methyl facing Val269 | Both |
|---|---|---|---|
| 5EF6 | −3.9 (Ile262 CG1, CG2, CD1 at 3.6–3.7 Å; CB at 4.2 Å) | −1.0 (Val269 CG2 at 3.6 Å) | −4.9 |
| 5EGO | −3.8 | −1.1 (Val269 CG2 at 3.3 Å) | −4.9 |

The two structures agree closely, and the two methyls differ, so the score depends on each methyl's
surroundings rather than simply rewarding every added methyl (a concern raised in the spec).

## Controls

| Control | Required | Result |
|---|---|---|
| Methyl moved 10 Å from the protein | ≈ 0 | 0 ✅ |
| Methyl pushed 0.8 Å into the protein | worse than the crystal | −4.9 → −2.2 (5EF6), −4.9 → +1.0 (5EGO) ✅ |
| Severe overlap (synthetic test, 0.8 Å inside the clash distance) | unfavourable (> 0) | ✅ |
| Polar atom nearby | not a contact | ✅ |
| Same state scored twice; rigid rotation | identical | ✅ |
| No methyl in the window (all of Part 1) | exactly 0 | ✅ (all 50 builds) |

*A moderate 0.8 Å push gains new contacts while it adds overlap, so in 5EF6 the total stays slightly
negative. Larger overlaps become positive. If the team wants clashes to dominate sooner, raise
`w_clash` before comparing with any measurements.*

## Before the real comparison
1. **State structures are built in place, by design.** `make methylate` starts from the prepared
   template, which is fully methylated — 5EF6 and 5EGO are crystals *of the methylated complex*
   (`5CM` in the deposited files) — and removes methyls to make the other three states. So the
   unmethylated model is the methylated pose minus a methyl, not an independently relaxed
   unmethylated structure. This means the pocket is pre-organized around the methyl, and a
   favourable ΔS is partly built in: the comparison is a consistency check against Yin's direction,
   not a prediction. The decoy controls (D12) were meant to separate "the term sees real packing"
   from "the term rewards any methyl in a pre-organized pocket" — but they only partly do, see
   [the decoy controls](#the-decoy-controls-d12) below.
2. **Map strands to the assay.** Our "ref/comp" strands follow each structure's window file, so
   5EF6 and 5EGO label them oppositely. Name sites by the contacting residue (Ile262 vs Val269). The
   strand question no longer gates the result: D13 makes Yin 2017's ITC ΔΔG the only Part 2 check, and
   it is a single whole-duplex number, so it needs no strand assignment. Agreeing which strand is
   "top" matters only if the deferred Zuo 2017 Methyl-Spec-seq panel is revived.
3. **Freeze `scoring.methyl`** (distances, radii, weights) before looking at the measured effects.
4. **ΔS = S(methylated) − S(unmethylated).** The unmethylated state scores 0, so ΔS is simply the
   methylated score, per strand or combined. Hydrogen-bond changes are reported separately in the
   `hb_*` columns.
5. **Check for overlap with the baseline.** Member 4's stand-in contact score may already reward
   packing; agree on this to avoid counting it twice.

## Relaxation sensitivity (200-step check)

The scores above are computed on a fixed pose: every state is built by deleting methyls from one
minimized template, so nothing but the methyl differs (`check_state` fails any build where an atom
moved). The fixed pose therefore shows the methyl's *own* packing but no response of its
surroundings. To bound that assumption, each of the eight states was re-minimized with the standard
free region (window plus protein residues within `scoring.relax.free_radius` = 6.0 Å) and rescored
with the frozen term.

| ΔS (state − unmeth) | Fixed pose | Relaxed | Change |
|---|---|---|---|
| 5EF6 hemiTop | −1.000 | −1.000 | 0.0% |
| 5EF6 hemiBot | −3.883 | −3.822 | +1.6% |
| 5EF6 **full** | −4.883 | −4.826 | +1.2% |
| 5EGO hemiTop | −1.090 | −1.076 | +1.3% |
| 5EGO hemiBot | −3.784 | −3.819 | −0.9% |
| 5EGO **full** | −4.874 | −4.897 | −0.5% |

Every sign is preserved and no magnitude moves by more than 1.6%, while free-region atoms shift up to
1.26 Å (5EF6) and 0.84 Å (5EGO) — the structure does relax, the score simply does not depend on it.
That follows from the contact switch being flat below `r_on` = 4.0 Å: sub-ångström motion inside the
plateau changes nothing, which is why 5EF6 hemiTop is unchanged to three decimals. `methyl_clash`
is 0.000 in all eight builds before and after, so there is no strain to relieve — unlike the Part 1
substitutions, where a whole base is placed in a fixed pose.

**One result only relaxation can show:** ΔHB(full − unmeth) is 0.000 on the fixed pose *by
construction*, but becomes **−0.248 kcal/mol** (5EF6) and **−0.035** (5EGO) once side chains may
respond. The zero in `results/part2/part2_table.csv` should be read as "zero by construction", not as
a measured absence of effect.

**Only the 5EF6 number survives its noise floor.** A single relaxed ΔHB cannot be read on its own:
`make replicate-null` re-minimizes each build eight times from starting coordinates jittered by
0.05 Å — inside the coordinate error of a 3.0 Å crystal — and rescores. Two regimes appear
(`results/member3/replicate_null_matched.tsv`):

| | |
|---|---|
| bond count stable | sd **0.097** kcal/mol, max \|ΔHB\| 0.40 (24 draws) |
| bond count flips | a threshold hydrogen bond appears or vanishes, worth **~3.1–3.3** kcal/mol, in 2 of 32 draws |

Against that floor, 5EF6's **−0.232 ± 0.086** over eight replicates is real: no bond is gained, lost
or shifted by more than 0.3, so it is a sum of many small continuous changes, about 2.5× the noise and
in Yin's direction. **5EGO's −0.035 is inside the noise (p = 0.53) and should not be reported as an
effect.** Use the 5EF6 value with its error bar, cite the floor beside it, and treat 5EGO as nil.

The flip regime is a property of the hydrogen-bond pipeline, not of methylation: ProFlex emits bonds
at the edge of its detection criteria with energies printed as `−0.000`, and their *appearance* moves
`hb_total` by whole kcal/mol while "What we add up" applies no energy cutoff. Any relaxed ΔHB should
therefore be reported with the per-member bond counts, and a count change read as a discrete event
rather than a continuous response. See [the H-bond model](member3_hbond_model.md).

**Step count.** 200 steps (100 SD + 100 CG) is the same protocol as the template preparation and as
the Part 1 relaxed comparison set, so Part 2 stays directly comparable to both, and to Farrel et
al.'s single minimization. Minimization is downhill-only: more steps converge the same local minimum
rather than finding new conformations, and in vacuo they drift away from the crystal.
`results/member3/comparisons/minimization_length.csv` shows the cost on Part 1 — the 1B8I Arg258
contact falls from −11.20 kcal/mol at 200 steps to −0.80 at 20,000, with heavy-atom RMSD growing to
4.24 Å. A 500-step spot check on a Part 2 build behaved the same way (free-region shift 2.37 Å versus
1.25 Å at 200), so the step count was left at the preparation protocol. Capturing a genuine
conformational response to methylation would need solvated MD, which is out of scope here.

Run as `scripts/relax.py` then `scripts/score_proflex.py --set part2_relaxed --relaxed`; outputs in
`results/member3/part2_relaxed/relaxed/`, kept separate from the Part 1 comparison set.

## The decoy controls (D12)

Member 2 builds seven decoy cytosines per `make decoys` — positions the protein does not pack against,
each built twice (± methyl) on the unmethylated background, so the methyl is the only difference.
Scored with the frozen term (`results/member3/scores.csv`):

| | methyl_contact, as built | ΔS relaxed |
|---|---|---|
| all 7 decoys | **0.0000** | 0.0000 |
| 5EF6 real CpG | 4.883 | −4.826 |
| 5EGO real CpG | 4.874 | −4.897 |

One decoy, 5EF6 F5, scores **+0.2895** as built — from `methyl_clash`, not `methyl_contact`. Its C5A
sits 2.88 Å from a protein heavy atom, so the term correctly reports an unfavourable placement; it
relaxes to 0 once the overlap is relieved.

**Read this as an implementation control, not a validation of the term.** `src/hdprep/decoys.py`
screens candidates with the same `eligible_nonpolar` predicate and the same 5 Å radius that the term
sums over, so `methyl_contact = 0` at a decoy is guaranteed analytically, not discovered. What the
controls do establish is that the implementation honours its definition: no wrong residue indexed, no
polar atoms leaking into the sum, no cache collision across sites, and the clash channel firing when
it should. What they cannot establish is that the definition is a good model of methyl recognition.

Two consequences for the write-up. The three *proximal* decoys carry the information — methyls 2.9–3.8 Å
from protein that still score exactly 0 because their neighbours are polar — while the four *distant*
ones are 0 by arithmetic, since the contact weight is defined as 0 beyond `r_off`. And because the
screen is tied to the term's own predicate, any change to `eligible_nonpolar` silently redefines which
builds qualify as decoys; the manifest notes record the distances each was selected on.

Separately, a 0 at a decoy says nothing about affinity there. The term has a hard 5 Å cutoff, so it is
blind by construction to methylation outside the pocket changing binding through DNA shape or
flexibility — a real effect it would miss, which belongs in Limitations rather than being read as a
prediction of no effect.

**And such effects are real here, in the relaxed arm.** All three proximal decoys reproduce over eight
matched replicates — 5EF6 F5 +4.705 ± 0.175, 5EGO D34 −2.854 ± 0.222, 5EF6 C8 −1.092 ± 0.070, each
8/8 same-sign at 11–48× the null sd. D34 is the clearest: a methyl at a non-contacted position
reproducibly creates a new Arg258–D33 O5′ bond worth about −2.9 kcal/mol in 7 of 8 replicates. The
methyl term scores all of these 0.0000; only the H-bond term on relaxed coordinates sees them.

## Hydrogen bonds with 5mC (ProFlex check)
ProFlex has no definition for `5CM`, so it types the atoms by counting hydrogens. It gets them right:
N4 is a donor, N3 and O2 are acceptors, and the methyl is nonpolar, exactly like cytosine. Both HOXB13
natives score without errors (5EF6 −31.8, 5EGO −36.7 kcal/mol).
