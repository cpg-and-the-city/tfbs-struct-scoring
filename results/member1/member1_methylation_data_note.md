# Member 1 — methylation layer data note (tasks 1.4–1.6)

Source: GEO GSE102703, "Methyl-Spec-seq data for HOXB13"; Zuo et al. 2017, *Sci Adv* 3:eaao1799 (PMID 29159284), doi:10.1126/sciadv.aao1799.

## 1.4 Inspect methylation dataset

- **Protein:** mouse HOXB13 residues 202–286 (UniProt P70321), expressed in vitro (NEB PURExpress) with an N-terminal hisSUMO tag.
- **Library:** 7-mer `N1 N2 N3 T A A A`, read 5'→3' on the top strand. The three positions in front of TAAA are randomised. Each methylation state has its own two-base barcode, and all four states compete in the same binding reaction.
- **Four states, 100 variants per replicate:**
  - **UN:** unmethylated, all 64 NNN.
  - **tH:** top-strand hemimethylated, 5mC on the top-strand with cytosine at position 2. There are 16 NCN variants. In non-CpG contexts this is a synthetic mC.
  - **bH:** bottom-strand hemimethylated, 5mC on the bottom-strand C opposite the G at position 3. There are 16 NNG variants.
  - **dM:** duplex methylated, both of the above. There are 4 NCG variants.
- **Replicates:** 2 replicates (samples 1 and 2), each with bound and unbound reads. GEO has a processed Excel file, so we did not reprocess the raw reads.
- **Binding energy:** E = −ln(bound reads / unbound reads), in kT (see https://www.science.org/doi/10.1126/sciadv.aao1799#E6). Lower E means stronger binding, which matches the team's score convention. GEO's values have an arbitrary offset that differs by replicate, so I re-referenced each replicate to unmethylated TCGTAAA = 0, which is the paper's reference. Differences within a replicate are unaffected.
- **Reproducibility:** across all 100 variants, the replicates correlate at r = 0.998 and the mean |rep1 − rep2| is 0.20 kT. The paper puts the assay's resolution at about 0.25 kT.

## 1.5 Species check

The 5EF6 protein chain A (62 residues, Homo sapiens) maps to human Q92826 217–278, and is identical to the mouse HOXB13 residues 219-280 (P70321). In the deposited model, chain A has atoms for 217–277; V278 is not modelled. Residues 258, 262 and 269 use human/5EF6 author numbering: R258, I262, V269, which are R260, I264, V271 in mouse.

In a Clustal Omega alignment (UniProt Align), 78 of the assayed construct's 85 mouse residues (202–286) are identical to human. All the differences fall outside the homeodomain:

- 4 substitutions in the N-terminal linker: E202/D201, P203/S202, V205/G204 and G212/A210 (mouse/human).
- A one-residue insertion in the N-terminal linker: mouse has PPP (208–210) where human has PP.
- 2 substitutions in the C-terminal tail: T282/N280 and T284/A282.

The crystallised region contains none of these. Lastly, the assay used a SUMO-tagged mouse protein, while the structure is the untagged human homeodomain.

## 1.6 Site choice and measurements

5EF6's DNA contains `CTCGTAAAA`, with 5mC on both strands. This is the duplex-methylated **TCGTAAA**, an exact match to the assay's reference site, so TCG is the primary pair. Only NCG sites exist in all four states, so ACG, CCG and GCG are included as supplementary rows.

**Primary result, TCGTAAA.** ΔE is the methylated state minus unmethylated, in kT; negative means tighter binding.

- **tH:** rep1 −0.75, rep2 −0.81, mean −0.78 ± 0.03 (half-range)
- **bH:** rep1 +0.03, rep2 +0.13, mean +0.08 ± 0.05
- **dM:** rep1 −0.95, rep2 −1.01, mean −0.98 ± 0.03

**Reading:** almost all of the methylation gain comes from the top-strand methyl (position-2 C). The bottom-strand methyl alone has no effect within the assay's resolution, which agrees with the paper's own summary (−0.8 and about +0.1 kT). With n = 2, the half-range underestimates the true uncertainty, so please treat about ±0.25 kT as the error floor when judging direction.

## Verified strand mapping in 5EF6

Each asymmetric unit holds 4 complexes. In each one, a strand reading `GGACCTmGTAAAACACAA` pairs with a strand reading `TTGTGTTTTAmGAGGTCC`.

- **Scored complex:** protein chain A, with DNA chains F (assay top strand) and C (assay bottom strand).
- **Assay positions 1–7 (TCGTAAA)** are chain F residues 6–12.
- **tH methyl** is on chain F residue 7 (5CM); its methyl carbon is C5A.
- **bH methyl** is on chain C residue 11 (5CM), which pairs with G F8.
- **Building the four states:** keep both methyls for dM, remove C11's for tH, remove F7's for bH, and remove both for UN.
- **Other complexes, same pattern:** B with E/D, G with I/H, J with L/K.

The original GEO workbook fixes the assay orientation independently. All 16 top-hemi variants have C at sequence position 2. All 16 bottom-hemi variants have G at position 3 on the reported strand. In deposited author coordinates F8(G) N1 lies 3.02 Å from C11(5mC) N3. The four generated states retain exactly the methyl carbons listed above.


Current component and normalized model comparisons are reported in [Part 2](../../docs/part2.md).

All four deposited complexes show motif-strand methyl–Val269 and complementary methyl–Ile262 proximity. Yin et al.'s prose assigns these contacts in the reverse order. The strand assignment above follows the deposited sequence, base pairing and atom coordinates. Run `scripts/verify_5ef6_strands.py` after generating the four states. [Deposited structure](https://www.rcsb.org/structure/5EF6) · [Assay workbook](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102703) · [Structural paper](https://doi.org/10.1126/science.aaj2239)

## Files

- `hoxb13_four_state_measurements.csv`: 16 rows (4 NCG sites × 4 states) for Member 4.
- `hoxb13_all_100_variants.csv`: every variant and replicate.
- `make_hoxb13_measurement_table.py`: regenerates both from the GEO xlsx.
