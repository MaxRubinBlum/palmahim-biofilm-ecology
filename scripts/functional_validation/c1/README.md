# C1 evidence consolidation

This downstream script joins the existing CuMMO, sMMO, MDH and C1 pathway checkpoints without new searches or modifications to original guild labels. All MAG evidence uses exact representative contig correspondence. Complete cluster calls describe complete predicted ORFs and proximity, not experimentally established activity or co-transcription. The broader alpha-subunit set is retained separately. The original sMMO neighbourhood export is the basis of the six-component flag; later reported targeted recovery not present in that archive is not counted. The inclusive downstream HMM tier accepts the previously recorded model-coverage or target-coverage rules; the stringent model-coverage tier is retained separately. MDH, FDH and formaldehyde-processing flags are overlapping capacities rather than demonstrated growth or metabolite exchange. No new assimilation-pathway reconstruction is required.

Extract the research archives into a fresh directory, retaining the layouts:

```bash
mkdir -p c1_inputs/{cummo,mmox}
unzip -q CuMMO_A_final_classification.zip -d c1_inputs/cummo
unzip -q MmoX_inputs.zip -d c1_inputs/mmox
unzip -q MmoX_interpretation.zip -d c1_inputs
for f in MDH_classification_checkpoint C1_integrated_checkpoint; do
  tar -xzf "$f.tar.gz" -C c1_inputs
done
tar -xzf functional_candidate_catalogue.tar.gz -C c1_inputs \
    catalogue/all_candidate_hits.tsv.gz catalogue/all_candidate_genes.tsv.gz
python scripts/functional_validation/c1/close_c1.py c1_inputs c1_results
```

Requires pandas. The script was executed twice on the study archives and all seven generated TSVs matched byte-for-byte. Original input checksums, outputs, exploratory gap audit and interpretation are retained in the local C1_final_checkpoint.tar.gz research archive. Generated biological results are not committed here. This is a downstream consolidation checkpoint, not an upstream reproducibility release.
