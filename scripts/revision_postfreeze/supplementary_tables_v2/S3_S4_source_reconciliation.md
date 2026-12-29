# S3/S4 source reconciliation — 2026-12-09

## Source identity

The two newly supplied workbooks are byte-identical to the original workbooks used to prepare Supplementary Tables revision v1. They are not byte-identical to the source files named in the archived ecology analysis manifests.

| Workbook | Supplied SHA-256 | Recorded ecology input SHA-256 |
|---|---|---|
| S3 | b81d0666c3d331651faa1d73033b8cec66b15c1dd7490fa1c11bef4d7d328c21 | d97d0c33ac1f9fe3c24755215c763d1fff63399a26b26ac678ca277efb3dd928 |
| S4 | bd74ef39e9a267c29275b03b90b68eb143924c4afa07a9e54c746116092d1d81 | 8f825847286105a12261239f6dd99e9073f44155edc22bf452eec3739ffbe98b |

The compact validated trait matrix was read from Metabolic_traits_final_checkpoint.tar(1).gz; SHA-256 ca0a64721c3abe378a51e7f7e588071d98c422d286ae99e1b8b07161c0d58938, matching the archived input manifest.

## Numerical reconciliation

Reconstructed the original 19 × 565 relative abundance matrix using the original sample manifest, with the same closure and Hellinger/Bray-Curtis procedures as the archived scripts. Compared the supplied annotations and reconstructed deterministic summaries against Ecology_mapping_sensitivity, Ecology_replacement_stage and Ecology_interaction_stage. All comparisons passed.

| Check | Count | Result |
|---|---:|---|
| MAG IDs, original ecological guilds and order assignments | 565 | Match |
| Original guild and primary-production indicator matrices | 565 MAGs | Match |
| Original interaction traits in carrier inventory | 7 × 565 | Match |
| S4 annotation values in archived bacterial input | 21801 | Match |
| S3 quality values in archived bacterial input | 2236 | Match |
| Original abundance-weighted trait profiles | 1197 | Maximum absolute error 1.14e-13 percentage points |
| Original Hellinger/Bray-Curtis distances | 1071 | Maximum absolute error 3.33e-16 |
| Original functional mean absolute differences | 918 | Maximum absolute error 7.28e-14 percentage points |
| Original sample carrier profiles | 380 rows, 4180 field comparisons | Match |
| Original pairwise carrier turnover | 3420 rows, 47880 numeric comparisons | Maximum absolute error 5e-11 |

Numeric comparisons of carrier outputs used absolute tolerance 1e-8 and relative tolerance 1e-9, accounting for archival text precision. Dominant MAG/order labels and annotation labels matched exactly.

## Disposition

Retain supplementary-table revision v1 as the working set. The supplied S3/S4 are numerically consistent with all original-matrix outputs checked; no evidence of a substantive discrepancy in these analyses. No need to rerun permutations. This audit does not establish identity of every original workbook cell, metadata, or raw abundance entry; the exact historical input files remain unrecovered. The eight competitive mapping matrices were not independently checked because their source archive has not been supplied here. S3 competitive mapping additions, final table presentation, software-version reconciliation and figure references remain open. No workbooks or GitHub files were changed.

## Subsequent competitive mapping verification (v2)
The supplied competitive archive is now verified against the exact recorded SHA-256. See the v2 README and S3 Recruitment_guide for the completed integration and audit. The historical workbook byte-identity limitation still applies.
