# Palmahim RNA stage 7 — respiratory marker pilot

Purpose: replace the uninformative CAZyme columns in Figs. 6–7 only if respiratory marker transcription provides useful contrasts. Preserve C1, sulfur oxidation, RuBisCO and PRK columns. No new RNA mapping or changes to the frozen datasets.

## Run on the workstation
From `/media/bioinf/C_12TB/26_biofilms/revision`, in the existing `rps3` environment (Python, pandas, numpy):

```
unzip RNA_respiration_stage7.zip
bash RNA_respiration_stage7/run_stage7.sh
```

Upload `RNA_respiration_stage7_results.tar.gz`. If the original representative proteome has moved, pass `--faa /actual/path/all_MAGs.faa` to the shell script. It refuses to overwrite an existing results directory. The original reverse-strand matrix and full proteome remain on the workstation.

## Input and scope
- 565 MAGs, 20 focal MAGs exactly matching the last Figures 6–7 population tables.
- 4,853 distinct candidate CDS, including partners and 213 distinct CDS in the focal MAGs, from the original KOfam `all.hits(6).txt`, with the same source SHA256 as the previous TCA screen. The registry is bundled so no KO-file search is necessary. `build_registry.py` reproduces it from that source if needed.
- O2 respiration: CoxA/AC (prokaryotic cytochrome c oxidase, subtype unresolved), CcoN/NO, CydA, CyoB. Nitrogen oxide transformations: NarG/NxrA (direction ambiguous), NapA, NirK/NirS, NorB-like, NosZ, NrfA. Include partner CDS to inspect genomic context and transcriptional co-detection. KEGG M00155, M00156, M00153, M00417 and M00529 provide the starting role definitions. These are selected historical KO assignments, not comprehensive validated respiratory families.
- No catalytic Nar/Nxr or CyoB candidates in the 20 focal MAGs in the legacy screen. This is not evidence of biological absence. MAG124 has NarI/J-like annotations on contigs 173 and 68, warranting a targeted follow-up to the discrepant RAST annotation. Export its full proteome, plus focal neighborhoods, for a narrow sequence/context review. A new HMM search and phylogenetic validation are not included in this pilot.

## Quantification
Reuse the verified stage-6 quantification implementation. Check exact frozen strand-2 SHA256, featureCounts version and strandedness, 1,954,679 CDS, accepted fragment totals, all 565 MAG TPM values, the 628 C1 CDS reference and 55 overlapping previously frozen respiratory-associated CDS. Verify protein IDs, coordinates and lengths against the original representative CDS counts. All recovered catalytic-marker CDS in a given category contribute to the mean denominator; only CDS with >=5 fragments contribute to its filtered numerator. TPM denominator uses all MAG CDS, not respiratory candidates. Keep raw unfiltered and filtered TPM and mean values. Marker columns use catalytic CDS only (not cumulative partners); multiple memberships are not additive.

## Results files
- `displayed_summary.tsv` and `displayed_respiratory_expression.tsv`: first inspection and plotting candidates; same normalized mean-per-CDS metric as Figs. 6–7.
- `all_MAG_respiratory_expression.tsv`: full catalogue, all three RNA libraries, all tested categories.
- `gene_evidence_expression.tsv`, `distinct_CDS_expression.tsv`: full original KO membership and gene-resolved counts/TPM, length, ORF partial status and protein checksum.
- `local_core_evidence.tsv`: local minimum core-role candidate sets, distinct CDS within a maximum span of eight ORF indices on a single contig, with same-set co-detection at >=5 fragments. These operational minimum core proxies are not complete KEGG modules, biochemical validation or proof of operons. A failed proxy may reflect incomplete assembly or annotation. The separate marker table retains single-gene candidates.
- `respiratory_candidates.faa`, `focal_neighborhoods.faa`, `focal_neighborhoods.tsv`, `MAG124_proteome.faa`: sequences for targeted validation and the NarG discrepancy. `MAG124_respiratory_review.tsv` includes its current KO/RNA assignments.
- `input_SHA256.tsv`: source provenance.

Interpretation: respiratory gene transcription does not establish oxygen concentration, respiration rates, reaction direction or complete denitrification. CoxA KO does not establish aa3 versus caa3, and NarG/NxrA does not resolve nitrate reduction versus nitrite oxidation. Some Nir/Nor candidates can function in stress or other metabolisms. Candidate definitions and relevant protein/domain/context evidence should be reviewed before publication. Retain the full extracellular degradation analysis in the supplementary information and response to Reviewer 2. Full-assembly RNA recruitment remains a separate outstanding methodological issue.

Local tests: registry reconstructed from the exact historical KO source; focal carrier counts reproduced; context logic tested using artificial counts on the actual registry (not biological results). Workstation-only count and protein files were not available for executing the complete extraction here.
