# Figure 5 — revised Methylococcales phylogenomics

## Proposed legend (working version)

**Fig. 5 | Phylogenomic diversity, habitat distribution and genomic metabolic potential of Methylococcales across seep biofilms.** The original GTDB-Tk bac120 subtree and its clade and family annotations are retained for 65 Methylococcales MAGs. Genome quality is expressed as CheckM2 completeness minus five times contamination; the abundance heatmap shows the original MAG-relative abundance (%) across the 18 displayed biofilm samples (the anemone sample is not shown, as in the original artwork). Functional tracks are aligned to the original leaf order and use the final integrated genomic trait matrix. For particulate and soluble methane monooxygenases, filled circles indicate complete canonical candidate clusters (pmoABC and the six-subunit sMMO cluster, respectively), whereas open circles indicate phylogenetically supported catalytic alpha subunits without a recovered complete cluster. PxmA-like CuMMO assignments are displayed independently and are not evidence of canonical methane oxidation. Additional filled circles indicate validated complete/residue-supported MDH, a candidate H4MPT core with MtdB, context-supported FDH, candidate respiratory FDH, validated RuBisCO forms I and II, and a CBB core with at least one canonical regeneration marker. These are nonexclusive genomic evidence categories, not direct demonstrations of metabolism or complete autotrophic pathways. Blank cells indicate that the specified evidence was not recovered. The separately marked historical N2 fixation, urease and terminal oxidase calls are retained from the original artwork for review; their definitions and discrepancies with S4 must be resolved before using them as final evidence.

## Revised track definitions

| Track | Exact final-matrix field / source |
|---|---|
| pMMO | PmoA_phylogeny; filled if PmoABC_complete_cluster |
| sMMO | MmoX_phylogeny; filled if sMMO_six_archived |
| PxmA-like CuMMO | PxmA_phylogeny |
| Methanol oxidation | MDH_complete_residue_supported |
| H4MPT core + MtdB candidate | H4MPT_core_with_MtdB (earlier candidate-level marker set, also equivalent here to Formate_production_H4MPT_candidate; not the stricter model70 composite) |
| Formate oxidation | Formate_oxidation_conservative (agrees with FDH_oxidation_context_supported for these MAGs) |
| Respiratory FDH candidate | Formate_oxidation_respiratory_candidate |
| RuBisCO forms I and II | Rubisco_I_strict; Rubisco_II_strict |
| CBB core + regeneration marker | CBB_core_with_regeneration_candidate (the final narrower community proxy, derived from inclusive validated CBB core and additional regeneration support; not CBB_core_strict) |
| Historical N2 fixation, urease, caa3 and cbb3 | Original vector marker calls, retained unchanged and visually separated |

There are 65 unique MAG labels, all matching the final trait table and all assigned to Methylococcales. The original tree, genome quality strip, abundance heatmap, and sample labels were retained as vector content from `5.pdf`. Rendered pixels in the retained top block are identical at the checked resolution. The family bar and labels are retained in their original order and moved down to accommodate the revised tracks. No tree inference, recruitment, HMM searches or new biological tests were performed. All symbols were generated from the exact aligned source table. The original PDF contains 18 abundance rows; this revision does not add the omitted anemone sample or recalculate the historical heatmap.

Of the 65 MAGs, 50 have supported PmoA (44 complete pMMO clusters) and four have supported MmoX (three complete sMMO clusters). Two MAGs carry both complete clusters, yielding 45 distinct MAGs with complete canonical MMO clusters. There are 51 distinct MAGs with canonical MMO alpha subunits. PxmA is a separate overlapping marker class. Eight MAGs satisfy the final CBB core + regeneration proxy, seven satisfy CBB_core_strict; do not conflate these definitions.

## Unresolved historical annotations

The original PDF's vector symbols and the original S4 flags disagree: N2 fixation 1 vs 0 (MAG169); urease 23 vs 22 (MAG244); caa3-type oxidase 59 vs 0 for the broader S4 aa3 field; cbb3-type oxidase 10 vs 1. These are not necessarily identical criteria. They are not treated as newly validated pathways. All original calls and the individual S4 comparisons are provided in `source_data/legacy_S4_comparison.tsv`. Before submission, recover the original marker definitions or omit the historical block, rather than start a new validation workflow unless it is necessary for a reviewer concern. The revised C1 and carbon fixation tracks are independent of this issue. The present figure is a working review version, not submission-final.

## Reproduce

Run with the original figure and the existing frozen trait and S4 files:

```bash
python prepare_figure5.py --original /path/to/5.pdf \
  --traits /path/to/Metabolic_traits_final_checkpoint.tar.gz \
  --s4 /path/to/Supplementary_Table_S4_Ecological_Annotation.xlsx
```

Requires Python, PyMuPDF, pandas and numpy. The archive contains the resulting PDF and SVG (vector paths, including outlined text), PNG, complete plotted values (0 = no marker recovered, 1 = marker present or alpha only, 2 = complete canonical MMO cluster), historical calls, cross-checks, and input hashes. No GitHub or underlying supplementary-table changes were made.
