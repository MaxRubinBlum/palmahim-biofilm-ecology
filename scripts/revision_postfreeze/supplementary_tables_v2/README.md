# Palmahim biofilm revision — supplementary tables, working v2

Prepared from the eight supplied original workbooks and frozen genomic, ecological and reverse-stranded RNA checkpoints. This is an integrated working set, not a submission-final package. Original sheets remain present for traceability. Use the new revision sheets for revised conclusions.

| Workbook | Changes |
|---|---|
| S1 | Revised operational definitions, evidence tiers and interpretation rules; original sheet retained. |
| S2 | Revision software/methods supplement; original historical version fields retained for review. |
| S3 | Original ATLAS worksheet retained; added competitive recruitment summaries, MAG-only and competitive exact-MAG abundance matrices for all eight variants, MAG lengths and a source/denominator guide. |
| S4 | Added validated metabolic traits, focused corrinoid traits and per-MAG polymer localization counts; all 565 original guilds preserved. |
| S5 | Added aggregation-aware null tests, mapping sensitivity, carrier recurrence/turnover and taxonomy-stratified interaction tests. |
| S6 | Original heterotroph profiles byte-identical; no new transporter screen integrated. |
| S7–S8 | Added per-MAG localization, family/category RNA and localization RNA summaries; legacy order-level annotations retained. |
| S9 (provisional) | New reverse-stranded RNA summary workbook including C1, sulfur/carbon, B12, extracellular degradation, interaction machinery and population-level transcript pools. |

## Canonical sources and checks
- Metabolic_traits_final_checkpoint.tar(1).gz: compact validated metabolic matrix, SHA-256 ca0a64721c3abe378a51e7f7e588071d98c422d286ae99e1b8b07161c0d58938; matches recorded ecological analysis input.
- Ecology_mapping_sensitivity.tar(1).gz, Ecology_replacement_stage.tar(1).gz, Ecology_interaction_stage.tar(2).gz: archived statistical summaries with original definitions and thresholds.
- RNA_stage4b_strand2_results.zip, RNA_stage5_B12_results.zip, RNA_stage6_final_results.zip: final reverse-stranded RNA. Earlier unstranded values are not used in the added sheets.
- S4: all 565 MAG IDs and original guilds match the validated compact matrix. All 559 bacterial records and shared original S4 fields match the archived interaction-analysis input. S3 quality fields (completeness, contamination, genome size, contigs) match those 559 archived records.
- S4/S7/S8 localization counts: eligible CAZy 11,917 CDS; eligible MEROPS 24,997 CDS; strict extracellular 181 and 40 CDS, respectively. Counts deduplicated by MAG, annotation source and gene.
- Original worksheet values checked after export; numeric values agree to numerical precision. S6 copied without modification. S3 original worksheet values rechecked after adding the recruitment sheets.
- New summary data are archival TSV values, except the per-MAG localization counts derived directly from the polymer registry. No additional biological analyses or permutation tests.

## Source identity and reconciliation
The supplied S3 and S4 workbooks are not byte-identical to the exact source workbooks recorded in the ecological checkpoints. The accompanying S3/S4 source reconciliation report documents numerical agreement with archived deterministic ecological outputs. Exact historical workbook bytes remain unrecovered; the checks establish numerical consistency for the tested analyses, not identity of every original entry or workbook metadata.

| File | Supplied SHA-256 | Expected SHA-256 |
|---|---|---|
| S3 | b81d0666c3d331651faa1d73033b8cec66b15c1dd7490fa1c11bef4d7d328c21 | d97d0c33ac1f9fe3c24755215c763d1fff63399a26b26ac678ca277efb3dd928 |
| S4 | bd74ef39e9a267c29275b03b90b68eb143924c4afa07a9e54c746116092d1d81 | 8f825847286105a12261239f6dd99e9073f44155edc22bf452eec3739ffbe98b |

Expected filenames: Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx and Supplementary_Table_S4_ecological_annotation_final.xlsx. The supplied competitive mapping archive now matches the recorded SHA-256 exactly: 202135211bf09aec4130c26e89adc4d8d443b8a6a504551c60c3e4d32002e44e. All eight matrices have 565 MAGs × 19 samples and columns totaling 100% within floating-point precision. All 76 paired abundance comparisons were independently verified against the matrices (Bray–Curtis, Spearman, MAG124 abundance and top MAG IDs). All 85,880 matrix values and the original S3 worksheet values were verified after export. No new biological analyses or mapping performed.

## Before submission
1. Source reconciliation and competitive mapping integration complete for the working set; retain the reconciliation report and source archive in the archival deposit.
2. Verify remaining precise software/database versions and settings from original logs; confirm library preparation orientation if records exist.
3. Review which historical S5/S7/S8 sheets to remove or clearly label in the publication copy.
4. Decide final table titles, numbering and figure cross-references after manuscript revision. S9 is provisional; detailed gene-level data remain in the RNA freeze.
5. Do not infer demonstrated functional convergence, measured turnover events, physiological reaction direction, vitamin exchange, secretion or complete assembled systems from the evidence tiers. Three RNA libraries support descriptive interpretation only.

No GitHub files changed; do not upload unpublished biological tables to the public repository.
