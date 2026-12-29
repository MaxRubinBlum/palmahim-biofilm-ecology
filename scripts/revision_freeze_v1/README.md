# Revision v1 source snapshots

These files preserve custom scripts from the actual execution and validation archives. They are source snapshots, not a new combined analysis pipeline. The original script bytes are unchanged. The repository layout groups sources by stage for navigation; the original relative directory layout and associated inputs must be restored from the corresponding research archives before executing the scripts. The source archive and member for each copied script are recorded in `provenance/revision_freeze_v1/source_code_manifest.tsv` at the repository root.

## Canonical workflow

- `ecology/mapping_sensitivity`: aggregation-aware null models and recruitment sensitivity; run `analyze_ecology.py` followed by `audit_and_summarize.py` with the original S3 and S4 spreadsheets, validated compact traits and competitive mapping archive. The original design uses 9,999 permutations.
- `ecology/replacement`: `analyze_replacement.py` uses the same inputs and the mapping-sensitivity results directory; descriptive occupancy and carrier overlap rather than a replacement significance test.
- `ecology/interaction`: `analyze_interactions.py` uses the original S3/S4 and compact trait table; order-, family- and completeness-stratified tests. This is not a formal phylogenetic model.
- `genomic`: recovered final closure scripts for Dsr, sulfite oxidation, combined metabolic traits and B12, together with the earlier carbon and sulfur marker screens. Use the final validated genomic assignments in downstream analyses. Other original genomic screens and archives remain in the research workspace and earlier repository history.
- `rna/04_QC`: orientation and length-sensitivity audit; `rna/04b_strand2`: final re-quantification of C1 and sulfur/carbon panels. `rna/05_B12` and `rna/06_polymer_interaction`: final reverse-stranded functional integration. Earlier RNA stages are historical crosswalk and source evidence, not the final expression estimates.
- `rna/freeze` and `ecology/freeze`: final consolidation and verification scripts. Run beside their corresponding frozen research archives and manifests, not directly in the public code checkout.

## Ecological statistics reference commands

In each original analysis directory (paths are placeholders):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analyze_ecology.py \
  --s3 /path/to/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx \
  --s4 /path/to/Supplementary_Table_S4_ecological_annotation_final.xlsx \
  --traits /path/to/MAG_ecological_traits_compact.tsv \
  --competitive /path/to/competitive_mapping_results.tar.gz \
  --out results --permutations 9999
python audit_and_summarize.py --archive /path/to/competitive_mapping_results.tar.gz --out results
```

```bash
OPENBLAS_NUM_THREADS=1 python analyze_replacement.py \
  --s3 /path/to/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx \
  --s4 /path/to/Supplementary_Table_S4_ecological_annotation_final.xlsx \
  --traits /path/to/MAG_ecological_traits_compact.tsv \
  --competitive /path/to/competitive_mapping_results.tar.gz \
  --previous /path/to/Ecology_mapping_sensitivity/results --out results
```

```bash
OPENBLAS_NUM_THREADS=1 python analyze_interactions.py \
  --s3 /path/to/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx \
  --s4 /path/to/Supplementary_Table_S4_ecological_annotation_final.xlsx \
  --traits /path/to/MAG_ecological_traits_compact.tsv --out results
```

## Provenance and validation

`source_code_manifest.tsv` records source archive, member, byte length and SHA-256. RNA and ecological freeze input manifests are preserved as historical records, including original workstation paths where recorded. The two complete freeze ZIP hashes are recorded separately. No research archive, abundance or expression table, sequence, annotation registry or permutation distribution is included in this source snapshot. Some code contains dataset-specific parameters and validation assertions. Archived scripts are syntax-checked, not independently rerun on the original raw reads. The underlying data and original README files must accompany the eventual archival release for complete reproduction. Do not treat the synthetic reviewer demo for the original manuscript as validation of these new workflows.
