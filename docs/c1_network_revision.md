> **Superseded figure/display definition:** see [final C1 workflow and Figure 4](c1_network_final.md). The original unrestricted analysis below remains reproducible and is retained as historical provenance.

# Revised C1 metabolic complementarity and Figure 4

This revision preserves the original analysis scripts and original guild assignments. The new workflow separates potential C1 generation, oxidative utilization, and carbon assimilation. It does not infer metabolite release, transfer, uptake, reaction rates, or activity.

## Reproduce the quantitative analyses

Python 3 with numpy, pandas, scipy, openpyxl and networkx is required. Stage the archival inputs outside the Git checkout. The following commands use the paths of those inputs as placeholders:

```bash
python scripts/c1_network_revision/analyze_network.py \
  --traits /path/to/MAG_metabolic_traits_final.tsv \
  --s3 /path/to/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx \
  --s4 /path/to/Supplementary_Table_S4_ecological_annotation_final.xlsx \
  --mapping /path/to/competitive_mapping_results.tar.gz \
  --out /path/to/network_results

python scripts/c1_network_revision/select_display.py \
  /path/to/network_results/projected_edges_complete.tsv /path/to/display

python scripts/c1_network_revision/export_figure4_data.py \
  --traits /path/to/MAG_metabolic_traits_final.tsv \
  --roles /path/to/network_results/MAG_network_roles.tsv \
  --s3 /path/to/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx \
  --out /path/to/figure4_source_data
```

| Input | SHA-256 |
|---|---|
| MAG_metabolic_traits_final.tsv | db28eca7ed25a81c93e7afd2011d774327aee133d69a1f9e22e8236369895dc4 |
| Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx | d97d0c33ac1f9fe3c24755215c763d1fff63399a26b26ac678ca277efb3dd928 |
| Supplementary_Table_S4_ecological_annotation_final.xlsx | 8f825847286105a12261239f6dd99e9073f44155edc22bf452eec3739ffbe98b |
| competitive_mapping_results.tar.gz | 202135211bf09aec4130c26e89adc4d8d443b8a6a504551c60c3e4d32002e44e |

The integrated trait matrix derives from the C1, DsrAB, complementary sulfur oxidation and carbon fixation validation checkpoints. The upstream checkpoint inputs and original workstation scripts must accompany the archival release; they are not all included in this commit. This is downstream reproducibility conditional on the specified input trait matrix, not a new reconstruction of every upstream functional call.

## Biological rules and network sensitivity

- Methanol generation candidates: complete canonical MMO clusters (narrower); canonical catalytic alpha subunit (inclusive). Methanol oxidation: validated complete residue-supported MDH.
- Formate generation candidates: validated MDH plus downstream H4MPT/FrmAB evidence, or PFL with neighboring activating-enzyme-family candidate. FDH alone is not a generation criterion. Formaldehyde is an intracellular intermediate, not an inferred exchanged pool.
- Formate oxidative utilization: conservative or inclusive validated FDH evidence, retaining respiratory and soluble evidence separately. Transport and direction are not experimentally established. Provisional organic C1 assimilation proxies are separate and not used to infer transfer edges. DIC fixation is independent; no directed CO2-transfer edges.
- A directed non-self pair qualifies if both MAGs individually comprise at least 0.01% of the MAG-relative abundance in at least one shared biofilm. The ranking score is the mean geometric abundance across all included samples, with zero contribution when either endpoint fails the threshold. Preserve every supporting sample and each metabolite separately.
- Sensitivity: original ATLAS and eight remapped matrices, two evidence tiers, inclusion/exclusion of the anemone sample, five abundance cutoffs, one/two shared-sample requirements. Habitat-only co-occurrence and alternative weights are diagnostic comparisons, not the principal network.
- The original 395-edge display output is an earlier visualization, not the final Figure 4 display. Use the separate degree-balanced selector for Figure 4a,b. It retains the highest-ranked 30 edges per metabolite, then gives each MAG at least four distinct undirected neighbors using within-node score rank penalized by neighbor degree, then restores every original source/target role per metabolite. This produces 571 edges from 13,244 eligible edges; all 165 participating MAGs are retained. The display subset is not a biological filter; use the complete network for quantitative analyses.

## Figure 4

Panels a and b use identical Cytoscape layout geometry; node fill is changed from hierarchical metabolic role to dominant substrate association, defined by the largest mean MAG-relative abundance across the samples in each substrate class. This is an abundance association, not assembly provenance or evidence of specialization. Node size is logarithmic mean MAG-relative abundance; diamond shape denotes respiratory FDH; dark outlines denote inorganic carbon fixation potential. Edge color denotes methanol/formate, width represents the abundance ranking score, and opacity encodes shared samples. The original SVG layout exports and attribute tables are archival inputs to the manual vector assembly step; exact graphical editing/layout is not automated by the scripts here.

Panel c partitions MAGs into canonical MMO alpha, MDH without canonical MMO alpha, and FDH without either upstream marker. Panel d partitions sulfur oxidation plus narrower inorganic-carbon-fixation candidates into six exclusive categories, distinguishing respiratory FDH from other supported FDH both with and without MDH. The remaining categories are MDH only and neither detected. "Other FDH" means supported FDH without recovered respiratory machinery, not proof of exclusively soluble formate metabolism. All abundances are conditional on the recovered MAG catalogue. Missing markers do not establish biological absence.

## Verification

The archived network analysis script was copied byte-for-byte. A rerun on the four hashed inputs regenerated all 15 result tables identically (gzip contents compared after decompression), including 13,244 principal connections and 67,892 sample-specific records. The exact archived display selector regenerated the 571-edge balanced table and 1,030-edge alternative; the balanced table matched the previously exported table to numerical tolerance. The new portable panel-data exporter reproduced final panel c exactly and panel d to within 4.1e-9 percentage points (rounding). It also writes per-MAG category membership and verifies mutually exclusive assignments, total abundances and category counts.

## Archival graphical provenance

Retain the complete edge and role tables, the original Cytoscape inputs, the exact SVG layout exports, the final vector figure and its caption outside this source-code repository. The following hashes identify the final artifacts without publishing those unpublished files here.

| Artifact | SHA-256 |
|---|---|
| projected_edges_complete.tsv | da1272d0a8622f46c7e4ac96f4523e73af41d704cbfe507158d4506067b210b6 |
| MAG_network_roles.tsv | f6eb2ee94b74147c264ccb59bdeb493a0d3a3fac2b81092b585c13fab81db7c1 |
| 04_projected_edges_balanced.tsv | 413c5c6b03888f06c273c35b97fedd8311f35d9638c8ad2a9368190cc93bc284 |
| C1_node_style_attributes.tsv | 059bd0014131c65824ddac18febb0862edd709d5f3fb022621d5fd4be9324eb4 |
| C1_habitat_node_attributes.tsv | ae5197ca73ab0ecf5ea74e8c709983f5285e5db9017e2c1d4654da57a9355021 |
| network_Fig.svg | 244754008401c65c5fa60dcf73a009c46777fb676a13bcab3349e9cf2072d288 |
| network_Fig2.svg | 39141595a9eac4023bdf5d041c769449173024d9c268c55d98ebcab1ff757595 |
| C1_panel_d_FDH_clear_source.tsv | 4c97a0c699be6bf18a37b0d5f3c751364463ab0ef74c223b27acb7f111597595 |
| C1_Figure4_FDH_clear.svg | 92fbb6f5d60145edc3188df6d5c362cd91f2565d2ff1a8c2c93b99d2ea7ed54f |
| C1_Figure4_FDH_clear_legend.txt | 9ab03554f43e9b7807723f2a9adff9365299ca72950de4acb68cc19a4212dcba |

The final figure and source tables remain unpublished. No raw biological data, manuscript text or reviewer correspondence are added by this commit.
