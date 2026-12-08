# Final C1 workflow and Figure 4 (revision)

This document supersedes the visualization and display-network definitions in [the earlier C1 revision](c1_network_revision.md). Original scripts, guild assignments and the original manuscript branch are preserved. The workflow is conditional on the validated integrated trait matrix, not a reconstruction of every upstream HMM and phylogenetic validation.

## Reproduce the final network and bar-chart data

Use the four hashed inputs listed in the earlier C1 revision. Python 3, numpy, pandas, scipy, openpyxl and networkx are required. First regenerate the unrestricted complete edge and role tables with the existing analyze_network.py. Then run:

```bash
python scripts/c1_network_revision/final_network.py \
  --traits /path/to/MAG_metabolic_traits_final.tsv \
  --s3 /path/to/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx \
  --s4 /path/to/Supplementary_Table_S4_ecological_annotation_final.xlsx \
  --mapping /path/to/competitive_mapping_results.tar.gz \
  --complete /path/to/network_results/projected_edges_complete.tsv \
  --out /path/to/final_network

python scripts/c1_network_revision/export_figure4_data.py \
  --traits /path/to/MAG_metabolic_traits_final.tsv \
  --roles /path/to/network_results/MAG_network_roles.tsv \
  --s3 /path/to/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx \
  --out /path/to/figure4_source_data
```

The panel c/d source-data filenames from the earlier exporter correspond to final panels b/c. No change to their underlying categories or abundances.

## Final network definition

Sources and oxidative recipient capacities use the validated narrower evidence tier. Require distinct MAGs co-occurring at >=0.01% each in at least one of 19 biofilms. Retain the 13,244-edge unrestricted candidate network as supplementary evidence. The main ecological question concerns downstream C1 oxidation beyond canonical methanotrophy: exclude **all recipients with recovered canonical MMO catalytic subunits**, not only MMO-to-MMO pairs. Canonical methane oxidation machinery remains eligible as a potential source. Exclusion is a scope restriction, not a claim that methanotrophs cannot use extracellular methanol or formate.

| Network | MAGs | Methanol | Formate | Total |
|---|---:|---:|---:|---:|
| Unrestricted complete | 165 | 3913 | 9331 | 13244 |
| Focused complete | 162 | 2121 | 6490 | 8611 |
| Focused degree-balanced display | 162 | 138 | 352 | 490 |

The deterministic display selector reproduces the archived 490 connections: retain top 30 per metabolite, then use rank penalized by neighbor degree to achieve at least four distinct undirected neighbors per MAG, then restore all eligible source/target roles per metabolite. The graph is connected, with 4–35 distinct neighbors. Display selection is not a biological filter. Analyze the complete eligible network, not the display graph; no hub, modularity or centrality claims.

The final script verifies all focused edges and shared-sample counts independently from the original abundance matrix. It also regenerates coverage, potential partner multiplicity and complete focused edge counts across the original plus eight remapped matrices at 0.01%, 0.1%, and 1% per endpoint. All 490 displayed and 8611 focused edges matched the archived inputs to numerical tolerance, and 108 coverage summary rows and 2052 sample-level records matched the earlier results (habitat spelling and row ordering standardized).

## Conditional co-occurrence analysis

The previously executed conditional null script is retained byte-for-byte as analyze_partner_null_legacy.py, because it was run on the intermediate network excluding only MMO-to-MMO edges. Crucially, the four target masks it analyzed already exclude canonical MMO in this dataset (including sulfur oxidation + narrower carbon fixation + FDH and its respiratory subset). The final script explicitly verifies this. Thus every eligible pair and every pair-sample statistic for those masks is invariant to the final recipient filter, even for a randomized presence matrix. Descriptive tables were rerun; the null draws were not rerun.

The historical script uses an external directory with the exact paths listed in its paths dictionary, including the intermediate complete and display edge tables. Recover those from the earlier archive, or filter the unrestricted table to remove edges whose source and target both have canonical MMO alpha, then apply balanced() from final_network.py. Run the historical script with --base pointing to that directory: --model habitat --draws 499 --trades 20 --null-cutoffs .01 .1 and --model order --draws 199 --trades 10 --null-cutoffs .01. Four chains per configuration. The habitat-conditioned fixed-margin trades preserve sample richness and MAG-specific substrate occupancy; the order-conditioned diagnostic also preserves per-sample counts by order. Use exploratory inference only: order-conditioned sampling is limited and autocorrelated; taxonomic order is not a formal phylogenetic correction. Small co-occurrence enrichments do not establish partner preference or exchange. Do not reuse the intermediate full-network edge counts.

## Final Figure 4

One combined network panel (a), followed by abundance-weighted mutually exclusive C1 oxidation categories (b) and sulfur oxidation plus narrower carbon fixation candidates partitioned by MDH and FDH (c). Node fill denotes dominant substrate, shape denotes hierarchical metabolic display role, and thick dark outline denotes supported respiratory FDH. Carbon fixation is no longer independently encoded in the network. Node width and height, not area, are mapped piecewise linearly to log10-transformed mean MAG-relative abundance within the substrate category with the highest mean: reference abundance (%) 0.03, 0.1, 1, 10, 50 maps to dimensions 10, 20, 40, 60, 100 Cytoscape units. This represents local prominence, not global abundance or assembly provenance. Single samples represent crab and anemone. Edge widths encode mean geometric relative abundance across all 19 biofilms with zero contribution below cutoff (displayed scores 0.013676–4.978764%); opacity encodes 1–19 shared samples. The user-provided SVG layout is an external archival input. Seventeen numbered labels identify selected populations. Panel b retains the 51 canonical MMO catalytic-subunit assignments (45 complete clusters, used for methanol generation); the other mutually exclusive categories contain 53 MDH and 60 FDH MAGs. Panel c retains 67 sulfur/carbon candidates: MDH plus respiratory FDH 7, MDH plus other supported FDH 2, MDH only 2, respiratory FDH without MDH 13, other supported FDH without MDH 11, neither recovered 32. These capacities are genomic evidence, not activity, exchange or flux.

## External archival checkpoints and provenance

SHA-256 hashes identify the actual archived inputs and final vector artwork. Because this is a public source-code repository, the unpublished biological tables, final figure, caption and reviewer correspondence remain outside Git, consistent with the previous revision policy. Preserve the archives and exact manual layout exports for the eventual data release. The local figure assembly script and required input SVGs are archival components, not claimed to be regenerated by the downstream analysis scripts.

| Artifact | SHA-256 |
|---|---|
| C1_final_checkpoint.tar.gz | 7fdbd75864c57eef983c244d7fb4ab43fd54085d5d3027ba3097df8705a7507f |
| FDH_followup.tar.gz | f8a038e425344ac74a609405165b97dce9be1394704bf5aed9b4023dcb544208 |
| FDH_targeted_tree_results.tar.gz | c3e8cbf0c45eda3774e3b770149ac86e72c61fdfa51b49e9071e65e9f05ae5eb |
| FDH_final_stage.tar.gz | f14751f6fe60e413cf2c497ce6b384b4e54edb12791ead6bfec126f7a2ce5c49 |
| FDH_transport_production_results.tar.gz | d78df9b58df0ad8fcf145e0e4d4960f964d157bfdb3da48ee6cadf1666d87155 |
| C1_network_traits_checkpoint.tar.gz | 9ed2fcfac6d2025e10d5c225d85d58b3c9f1f6d678fd98a4bc1a3adb9d57c082 |
| Metabolic_traits_final_checkpoint.tar.gz | 0323d2a7a1d0681829ad0943f54ce971bca02fdce492d1f88854c346d6a594a2 |
| C1_network_revision.tar.gz | 9074942ee0b0ba6b11f3044a33bd6665958811a079f94e2f58e973393ac406bf |
| C1_non_MMO_recipients.zip | e8346b9d7042be7459b790d37a1f04d2dd79704990f82cd1012d27f38d3f9d04 |
| C1_network_quantitative.tar.gz | f7541a4dc46383f606a82c2381a8f08160d321ac69df393ad774aeee1ec8010a |
| C1_combined_network_styles.xml | ae8a64803221dba2491186c11d8756350f18770e567f93dd3a6edffa1f43444e |
| C1_local_abundance_style_attributes.tsv | 26b2664a8f432ec8b25a5a88ed4a6f9cd94b1b3e3538695556dce82a76f88a4a |
| C1_numbered_MAG_labels_17.tsv | 846b1d15de0a77fabdf2a69b4773322ad1d14582b6338f9840f1386192302ef2 |
| cyto2.svg | a56dbbd8c7babf664dfcd3f733501e95c42f1b138b39dac8dd51731122c29e22 |
| assemble_C1_local_contrast.py | e5c329348e4010aceb4d60daf16322dd631ba1c78024b48bf0cea2f82dbbd197 |
| C1_Figure4_local_abundance.svg (assembly input) | 78c08d990042e6ac2e9ebafbcd133188774d0ed15a43b61096b1501d61a10270 |
| C1_Figure4_local_contrast.svg | e723161e1d9755a1954fb57b995fe90a059a234291491034b94432f5fe4eb75d |
| C1_Figure4_local_contrast.pdf | ece6667bc1ce27f24ea0641bdace29c8a983822cabd8b70499bdbef8a6d4c40c |
| C1_Figure4_local_contrast_legend.txt | fade2f8af96fabf0b7cd564cda32b7bfa034246c52b844356a331e25fe7cfe2c |

The final_network.py outputs have these SHA-256 values for the verified execution (floating-point serialization can vary with software version):

| Output | SHA-256 |
|---|---|
| 01_edges.tsv | b90f48ddecfacdf74b8b430b4bf914930b37ff98b6b8a79970f9c050f24798ee |
| complete_non_MMO_recipients.tsv | 012823370510aa6491f4f28b80a6206059a584f4c2d5c3f0ce11a9dcdcb9c6b4 |
| coverage_summary.tsv | cfadf85f003392ec8e4f9d456e7a44a97df38c3afb2cc8c26352be5059a2efec |
| focused_edge_sensitivity.tsv | 4072e3a3a1326208f1c2fe1734045af72e1d9689e4a9fb71c9ff11514b213c04 |
| sample_target_coverage.tsv | 326ea3d689eee527aae70f8eabbd3d010cda1484067d4a370ae770a8a6444658 |
