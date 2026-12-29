# Stage 10 competitive RNA recruitment: completed diagnostic (2026-12-17)

## Reproducibility and scope

The workstation completed both mapping arms on 2026-12-15. Reviewed archive: `RNA_competitive_stage10_results.tar.gz`, SHA256 `2fa0618f638f600df895b4f61ca14acb0017b70151db68c4feb18ec66018eaa4`. Archive contains audit tables, counts summaries, logs and executed scripts; large inputs, alignments, indexes and full count matrices remain on workstation. This is a diagnostic sensitivity analysis; neither accepted figures nor their frozen data have been replaced.

- Recovered original paired input provenance (PT9, PT10, PM39 = sequencing library PT13). Bowtie2 2.4.5, --very-sensitive, featureCounts 1.6.2 paired -B -C -s 2, exact frozen MAG SAF. The reported version of samtools is 1.25, not a Bowtie2 version. The patched program-identity check was used.
- Baseline count parity is exact for all CDS in all three samples (zero different CDS and zero absolute count differences). Assigned fragments PT9 1,955,119; PT10 1,586,148; PM39 783,026.
- Both arms have identical input pair counts. The MAG reference comprises 142,924 contigs (2,099,167,365 bp); all have exact forward/reverse-complement assembly counterparts. 146,035 exact assembly copies were omitted; 2,754,388 additional assembly contigs remain (8,561,141,578 bp). Nonidentical assembly sequences and coincident assembly duplicates were deliberately retained. This makes stringent unique mapping more challenging; the union is not a species-dereplicated catalogue.

## Aggregate recruitment QC

Percentages below use identical input read-pair denominators in each library. Q0 means concordant primary pairs irrespective of MAPQ; Q20 requires both mates MAPQ >=20.

| Sample | Input pairs | Baseline all Q0 % | Competitive all Q0 % | Baseline MAG Q20 % | Competitive MAG Q20 % | Competitive all Q20 % | Fraction of competitive Q0 pairs below Q20 % | Competitive MAG assigned fragments | Percent of baseline MAG assigned fragments |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PT9 | 12,316,883 | 31.97 | 67.12 | 25.25 | 2.91 | 22.01 | 67.20 | 143,573 | 7.34 |
| PT10 | 11,279,444 | 46.92 | 81.34 | 31.19 | 0.40 | 12.20 | 85.00 | 15,834 | 1.00 |
| PM39 | 10,878,824 | 19.31 | 43.93 | 12.70 | 1.26 | 12.44 | 71.68 | 54,741 | 6.99 |

Concordant recruitment increases markedly with the expanded reference but most concordant competitive alignments have at least one mate below Q20. The remaining MAG count matrix is severely depleted. Across the 565 MAGs, only three of each library's original top ten MAGs remain in the competitive top ten. Spearman rank correlations among MAGs with nonzero baseline RPK are 0.551 (PT9), 0.452 (PT10), 0.553 (PM39). Thus the MAG-level rankings and marker profiles are not robust to this intentionally stringent reference expansion. For the union of 86,032 targeted CDS, baseline >=5-fragment detections are 1,261, 1,015 and 1,505; competitive detections are 332, 35 and 177, respectively. All competitive detections above this threshold also occur in the baseline. This is not a statement that lost genes are unexpressed.

## Interpretation and next decision

All MAG-only expression figures should be described as conditional on the reference and assigned transcript pool, not a fraction of total community transcript output or definitive strain-specific expression. The substantially greater low-MAPQ fraction is consistent with mapping competition from homologous/related sequences, but this aggregate comparison does not establish the identity, taxonomic origin or exact alignment alternatives of individual reads. The MAPQ0 primary assignments are not evidence of uniqueness, and non-MAG contigs lack a matched CDS annotation and TPM denominator. The residual competitive MAG TPM is also not a corrected community expression abundance. Do not simply lower MAPQ or use the depleted counts to redraw Figs 6–7. Original genome-based functional potentials and independent DNA data are unaffected by this RNA-only test.

Recommended Stage 10b: targeted nucleotide sequence overlap audit of dominant MAGs and expressed primary metabolic marker CDS against retained non-MAG contigs, record identity and bidirectional coverage/within-CDS coverage with alternative contig categories, distinguishing near-identical copies/strain sequences from distant homologs and unclassified competitors. Subsequently, if warranted, quantify RNA at defensible gene-family/population resolution using equivalent alignments or a documented nonredundant catalogue, keeping ambiguous read assignments explicit; do not project unrelated assembly counts onto MAGs. First diagnose sequence redundancy before undertaking another full remapping. No replacement figures or whole-community inference are justified yet. No raw sequences or unpublished per-MAG abundance tables were uploaded to GitHub.
