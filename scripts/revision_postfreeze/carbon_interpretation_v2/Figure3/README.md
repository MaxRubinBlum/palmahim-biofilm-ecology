# Figure 3 — revised taxon–trait association diagram

## Proposed legend

**Fig. 3 | Distribution of predicted metabolic capacities and biofilm-associated machinery among dominant taxonomic orders.** The 15 orders with the highest mean MAG-relative abundance across 19 metagenomes are displayed individually; remaining orders are grouped as Other taxa. Ribbons connect each order independently to metabolic capacities (left) and predicted biofilm-associated machinery (right). Ribbon width is proportional to the square root of the summed mean MAG-relative abundance (%) of MAGs carrying the respective trait within each taxonomic group. Each sample contributes equally to the mean, including the host-associated anemone sample. Links representing at least 0.1 percentage points of mean MAG-relative abundance are displayed; all links, including those below this threshold, are provided in the source data. Traits are nonexclusive, and a MAG may contribute to several ribbons. Node heights accommodate the ribbons and labels and are not an independent abundance scale. Ribbons have constant opacity and do not encode statistical significance or measured metabolic flows. Metabolic capacities use validated genomic evidence tiers (Supplementary Tables S1 and S4); extracellular enzyme candidates require an eligible full-length ORF with a secretion signal and extracellular PSORTb prediction. Interaction machinery represents recovered MacSyFinder system calls in unordered MAGs, not demonstrated assembly or function. Absence of a link does not establish absence of the trait.

## Operational definitions and sources

| Display trait | Source / exact definition |
|---|---|
| Methane oxidation | Final compact trait table: Canonical_MMO_cluster (45 MAGs with complete canonical MMO clusters; alpha-only candidates excluded) |
| Methanol oxidation | MDH_complete_residue_supported |
| Formate oxidation | Formate_oxidation_conservative |
| Sulfur oxidation | Sulfur_oxidation_multicomponent_proxy (validated oxidative Dsr or compact motif-supported Sox core) |
| Inorganic carbon fixation | Union of Inorganic_carbon_fixation_core_proxy and Rubisco_I_II_strict (116 MAGs; includes supported RuBisCO I/II without recovered PRK; not proof of autotrophic pathways) |
| Extracellular CAZymes | At least one eligible strict extracellular CAZy GH/PL CDS in the stage 6 polymer registry |
| Extracellular peptidases | At least one eligible strict extracellular MEROPS CDS in the stage 6 polymer registry; inhibitors excluded |
| Nitrogen fixation | Original S4 N2_fix flag |
| Flagellum, T4aP, Tad, MSH, T2SS, T5aSS, T6SS | At least one retained mandatory/accessory hit in the corresponding predicted system in the stage 6 system registry (T6SSi/iii combined). Redundant calls across tools collapse at MAG level. T4aP, Tad, T2SS, and T6SS exactly reproduce all 565 original S4 flags. |

All 565 MAG identifiers and taxonomic order labels matched between S3 and the final compact trait table. The 19 abundance columns each sum to 100%. The original top-15 order list is reproduced exactly. Polymer strict counts match stage 6: 181 CAZyme CDS in 116 MAGs, 40 peptidase CDS in 39 MAGs. There are 240 taxon–trait combinations, 136 nonzero links and 122 displayed links. The exported complete link table retains MAG-level 2x2 counts and descriptive phi coefficients, but neither phi nor a significance test selects the display. No new statistical inference was performed.

## Decisions relative to the original figure

- Preserve the three-column alluvial-style structure and approximate taxon-specific colors, but use a single abundance scale and constant ribbon opacity. Positive-phi filtering would hide substantial carrier abundance, e.g. the Methylococcales contribution to strict extracellular CAZymes (10.73 percentage points). This figure is descriptive; taxonomic confounding is evaluated separately in the frozen ecological statistics.
- Separate sulfur oxidation from inorganic carbon fixation. Add methanol and formate oxidation. Replace broad polymer-annotation-count thresholds with the strict extracellular localization candidates; these are different operational traits and should not be directly compared to the old thresholds.
- The original fermentation and two QSAP quorum-sensing columns have not been recovered for all 565 MAGs. They are intentionally omitted rather than inferred from partial tables or treated as absent. To restore them, recover `Biofilm_taxonomy_center_top15_deconvoluted_reanalyzed_v2_per_MAG_feature_matrix.tsv` (the original alluvial input), then reconcile its MAG identifiers and calls with the frozen sources. S6 contains only a subset of MAGs and is not an adequate replacement for the full fermentation matrix. The revised figure is suitable for review now; the decision on whether those three historical traits should be reinstated remains open.
- Node height is a layout quantity, not a second biological encoding. All original guilds remain unchanged; this figure represents separate, nonexclusive trait flags. The six archaeal MAGs remain in the abundance denominator; unrecovered bacterial interaction-system evidence is not proof of biological absence.

## Reproduce

`python plot_figure3.py` (pandas, numpy, matplotlib) rebuilds the link data, summaries, vector PDF, editable SVG and 400-dpi PNG from the bundled MAG matrix. The parent package builder reconstructs the revised matrix from the previous Figure 3 source matrix and final metabolic checkpoint. The original four-source manifest is retained as historical provenance; the parent source_SHA256.tsv records this revision’s inputs. The source hashes are in `source_data/source_manifest.tsv`. No modifications were made to the underlying workbooks, frozen checkpoints or GitHub.
