# Soluble methane monooxygenase (MmoX) phylogenetic validation

Revision analysis, 2 December 2026. This audit distinguishes the methane monooxygenase hydroxylase alpha subunit MmoX from other soluble diiron monooxygenases (SDIMOs), particularly Group III BmoX. It does not infer methane oxidation from an isolated MmoX hit.

## Inputs and reference provenance

- Candidate source: `functional_candidate_catalogue.tar.gz`, K16157 hits; exact amino-acid deduplication yielded five distinct queries representing 23 assembly loci. The gene crosswalk distinguishes representative MAG contigs, redundant bins and remaining assembly contigs.
- Reference database: GreeningLab database, commit `95b0f505b1a6c97d8fa36a4f1e253ad8f42410ca`; source `Extended database (2024)/Soluble_diiron_monooxygenase_Feb2024.faa`.
- SHA-256 of the archived reference file (`references/SDIMO_Greening2024.faa`): `85e704fba168d9d682d77d533ffb335c840579614d80804802e0dea2c79ec6a0`.
- 1,493 distinct reference sequences plus 5 queries (1,498 total). Reference labels were preserved in a separate provenance table; the archived label-conflict table has no entries.

## Phylogeny

MAFFT (FFT-NS-2, 12 threads) aligned the sequences. The gap-filtered alignment retained 489 columns from 1,338; query occupancy was 91.82–92.02%. The retained maximum-likelihood tree was inferred with IQ-TREE 2.0.6, using the following recorded parameters (paths made relative):

```bash
iqtree2 -s alignments/MmoX_SDIMO_gap50.faa -m LG+F+G4 -bb 1000 -alrt 1000 -nt 12 -seed 20261202 -pre trees/MmoX_SDIMO_LG
```

Both ML and ultrafast-bootstrap consensus trees were rooted for interpretation using a Group I IsoA reference. The query-containing clade contains five queries and 15 labeled MmoX references, with no BmoX reference; support is 99.2/100 (SH-aLRT/UFBoot), and 100 in the bootstrap consensus. All five queries are substantially closer to MmoX than to the closest BmoX reference. See the query-level tables and Group III subtree in this directory.

## Results and interpretation

| Query | Assembly loci | Representative MAG | Classification |
| --- | ---: | --- | --- |
| MmoX_Q01 | 16 | MAG054 | Group III MmoX-like |
| MmoX_Q02 | 3 | MAG182 | Group III MmoX-like |
| MmoX_Q03 | 2 | MAG110 | Group III MmoX-like |
| MmoX_Q04 | 1 | Unbinned | Group III MmoX-like |
| MmoX_Q05 | 1 | MAG546 | Group III MmoX-like |

The 23 loci are not 23 independent MAGs. For example, one Q03 locus is unbinned but shares the exact protein sequence with the representative MAG110 locus. The initial neighborhood summary is based on HMM hits within eight predicted ORFs of the focal gene and must not be interpreted as a final operon call. In particular, the original K16158/K16159 hits failed to recover MmoY/MmoZ for Q01; their subsequent targeted verification is a separate step.

The subsequent MmoY/MmoZ audit was reported to support complete sMMO systems in MAG054, MAG110, MAG182 and MAG546 (21 of 23 assembly loci). MAG546 (Methylococcales QPIN01) contains the six components on PM39_4366 in the reported order MmoC–MmoD–MmoZ–MmoB–MmoY–MmoX. The underlying targeted MmoY/MmoZ audit files were not part of the recovered MmoX phylogeny archive; these statements are a revision checkpoint, not a substitute for the locus-level evidence. Final methanotroph guild membership additionally requires downstream C1-pathway evaluation.

## Archival boundary

The original source archives are `MmoX_inputs.zip`, `MmoX_phylogeny_results.tar.gz` and `MmoX_interpretation.zip`. The compact files here record the key phylogenetic result; the full reference-label crosswalk, full ML and consensus trees, alignments, gene-copy classification, and exact analysis script should accompany the archival/reproducibility deposit. No S3/S4 guild or downstream abundance matrix has been changed by this checkpoint.
