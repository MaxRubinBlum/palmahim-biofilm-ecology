# RuBisCO-centered carbon fixation interpretation — revision v2

## Adopted definition
Use validated, catalytically supported RuBisCO Form I/II as evidence of RuBisCO-mediated inorganic carbon fixation potential, even when PRK is not recovered. Maintain the separate RuBisCO + PRK and regeneration-marker tiers for CBB pathway support. This is not evidence of autotrophic growth, a complete regenerative cycle or net carbon assimilation. Alternative carbon fixation candidates remain qualified according to their original evidence tiers.

The new descriptive carbon_potential flag is the union of Rubisco_I_II_strict and Inorganic_carbon_fixation_core_proxy from the frozen MAG_metabolic_traits_final.tsv. The latter already contains the narrower alternative pathway proxies. The carbon_potential_expanded flag instead uses the previous inclusive alternative-pathway proxy unioned with the same validated RuBisCO flag. These are distinct from the historical core and inclusive flags: the old inclusive proxy did not include RuBisCO-only MAGs. Strict and inclusive RuBisCO flags agree for all 565 MAGs.

## Numerical consequences (all 19 metagenomes, equal sample weights)
- 107 MAGs encode validated RuBisCO I/II; 94 have the inclusive RuBisCO–PRK core; 93 have additional regeneration evidence.
- New descriptive carbon potential: 116 MAGs, mean MAG-relative carrier abundance 18.4121%, versus 102 and 17.2442% under the previous narrower proxy. Fourteen MAGs are added, 13 without recovered inclusive CBB core and one (MAG447) with CBB core but no additional regeneration marker.
- Expanded potential: 130 MAGs, 19.5551% mean MAG-relative carrier abundance; previous inclusive proxy: 117 MAGs, 18.3976%.
- Sulfur oxidation + carbon potential: 75 MAGs, 12.6551% mean MAG-relative carrier abundance, versus 67 and 12.0420% using previous narrower proxy.
- MAG517: validated RuBisCO I, no recovered PRK, 56 mapped fragments and 37.414329 TPM in PM39; 0.115046% of its own transcript pool. MAG124 lacks validated RuBisCO and is unchanged biologically.

## Figure changes
Figure 3: update the carbon fixation potential ribbons only; keep all other traits and the previous layout rules. Figure 6 and 7: replace CBB with a RuBisCO-specific quantitative column, using the same log-diameter scale and >=5-fragment rule as other individual-marker categories. Update genomic strategy labels while preserving methane-oxidizer priority and all other plotted values. The two egg libraries retain paired bars and the earlier TPM-weighted functional summary. Figure 4 remains a narrower core-defined subset; its caption must explicitly state this, not imply all potential sulfur-oxidizing carbon fixers are represented. Figure 5 already separates RuBisCO and CBB core; no new artwork needed for this change.

## Manuscript and supplement implications
Use carbon fixation potential for the broader descriptive inference, CBB core for RuBisCO + PRK, and supported alternative pathway proxy for other routes. Avoid calling all carrier populations autotrophs or interpreting RuBisCO expression as net CO2 assimilation. Retain previous ecological guilds and all frozen statistical tests with their exact historical trait definitions. In particular, the null-model and recurrence results have not been calculated with the new RuBisCO-inclusive definitions; label them as the original core/inclusive proxies, not as tests of the new flag. The four TSVs in this package provide the data for appending new flags and descriptive summaries to supplementary tables; existing S4/S5 Excel files and manuscript text are unchanged. No new mapping, phylogenies, gene annotation, permutations or inference were performed. No repository changes.

## Reproduction
Plot scripts rerender the bundled source tables. To reconstruct from archived inputs: run `python build_carbon_revision.py --root /path/to/input_directory --out /path/to/new_output` (requires pandas, numpy, matplotlib). Exact input hashes in source_SHA256.tsv. The figure-specific README files describe the unchanged encodings and sources. PDF renderings inspected for Figures 3, 6 and 7.
