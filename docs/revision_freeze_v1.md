# Revision analytical freeze v1

This page records the transition from the original manuscript workflow to the frozen revision workflows. The original analysis remains on `main`; revision work is maintained on `revision-singlem` (draft PR #3). Original scripts and earlier results are retained as historical provenance, not overwritten.

## Authoritative revision inputs

- `Palmahim_revision_RNA_freeze_v1.zip`: consolidated metatranscriptomic checkpoints. The authoritative count matrix is the reverse-stranded featureCounts 1.6.2 output (`-s 2`). The strand-orientation QC and earlier unstranded counts are preserved for provenance only. Check the empirical orientation against the library preparation protocol if available.
- `Palmahim_revision_ecology_freeze_v1.zip`: aggregation-aware null models, functional carrier recurrence/turnover, and taxonomically stratified interaction-repertoire analysis.
- Validated genomic checkpoints: canonical methane and C1 metabolism, sulfur oxidation, carbon fixation, corrinoid metabolism, and polymer-enzyme localization. Preserve the original ecological guilds and the separate nonexclusive validated metabolic traits.
- Original S3/S4 source tables and competitive recruitment archive: retain their original versions and verify the archived SHA-256 checksums before reproduction.

These research archives, raw count matrices, MAG sequences, and unpublished results are not included in the public code repository. They must be retained in the research data archive and made available through the appropriate publication deposit. A code snapshot alone is not a self-contained reconstruction of the biological dataset.

## Workflow order

1. Community composition and competitive recruitment: see [SingleM](singlem_reproducibility.md), [competitive mapping](competitive_mapping_reproducibility.md), and [workstation provenance](workstation_revision_reproducibility.md).
2. Genomic validation and final trait matrix: use the final validated checkpoints, not preliminary annotation hits. See [C1 network](c1_network_final.md) and [corrinoid validation](b12_revision_final.md).
3. Ecological statistics: use the frozen trait matrix and the original/remapped abundance matrices. Run aggregation-aware permutation analysis, then functional carrier turnover, then taxonomy-stratified interaction analysis. Preserve the original seeds, thresholds, strata and sample exclusions.
4. RNA: retain the original mappings and annotation; quantify in the empirically supported reverse orientation with paired-fragment counting and the original filtering options. Reuse the verified gene crosswalks. The final C1/sulfur/carbon outputs are from stage 4b, corrinoid outputs from stage 5, and polymer/interaction outputs from stage 6. TPM normalization uses the full assigned CDS reference, not the selected functional targets.
5. Use the two analytical freezes for manuscript figures and tables. Do not renormalize the union of selected RNA target genes. Overlapping functional categories must not be added as if mutually exclusive.

## Interpretation and reproducibility

- Distinguish descriptive recurrence from evidence of above-null conservation or functional convergence. The carrier-turnover calculation describes overlap in predicted functional capacity, not a measured replacement event.
- Taxonomically stratified randomization is not a branch-length phylogenetic model; shared-sample pairwise comparisons and mapping variants are not independent replicates.
- Separate sulfur oxidation from inorganic carbon fixation. Transcriptional support for a genomic marker or pathway does not establish physiological direction, metabolic flux, secretion, cross-feeding, or a functional assembled secretion system.
- The three metatranscriptomes are descriptive support, not a replicated habitat-level experiment.
- Preserve the workstation freeze-verification report and ecological archive audit with the data deposit. Recorded source checksums do not replace verification of original inputs or full raw-data reprocessing.

## Synchronization status

This workflow index is the initial repository synchronization record. Exact archived scripts and checksum manifests are being staged separately; their presence and parity must be verified before this branch is designated the complete revision code release. No revision archive or biological result table is committed by this documentation update. Keep the PR in draft and do not merge or tag the release before manuscript and supplementary-table validation.
