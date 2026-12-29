# Supplementary Fig. S6 — CAJXQU01 expanded phylogeny

This revision retains the original 20 genomes and tests all seven CAJXQU01
assemblies recovered from Bay et al. (2025), Supplementary Data 4c. The assemblies
were matched by BioSample under NCBI BioProject PRJNA1048116. Bay et al. use
the name Ca. Methylocavales for CAJXQU01. PmoA counts in cave_reference_audit.tsv
are the authors' counts, not independent verification of substrate specificity.
The original habitat and lineage metadata are carried forward from the prior
figure; cave habitats are from Supplementary Data 4c.

## Run and QC
GToTree v1.7.10; 172 Gammaproteobacteria single-copy markers; 20% gene length
filter; minimum 50% marker recovery; FastTreeMP v2.1.11, JTT+CAT, SH-like local
support from 1,000 resamples. Command and exact software versions in the log
and citations. Retained 26 of 27 input genomes (20 original + 6 cave MAGs).
GCA_050740895.1 failed the marker threshold (61/172 after length filtering).
The final concatenated amino-acid alignment has 37,429 positions.
The audit column SCG_hits_after_length_filter reflects the number in
GToTree's length-filtered summary, which is also the exclusion metric for
GCA_050740895.1.

## Display
plot_S6.py renders the original inferred tree after rooting with the original
outgroup, the combined JACCXJ01 and USCg-Taylor references. The root is placed
at the midpoint of the outgroup stem for display. Every unrooted nontrivial
split and support is checked against the FastTree tree. No branch lengths,
topology or support values are reestimated. Solid small nodes denote SH-like
support >=0.95; open node denotes 0.90 to <0.95. Exact support values are in
the original and rooted Newick files. The retained six cave genomes form a
single clade sister to the remaining CAJXQU01 assemblages with SH-like local
support of 1.00; MAG249 and MAG287 occupy separate branches within the latter
clade. MAG439 is sister to GCA_965224825.1, and MAG485 is sister to that pair.

The gene annotations and physiology are not inferred from marker phylogeny.
Do not label all cave MAGs canonical methanotrophs: Bay et al. report divergent
PmoA sequences and the supplied table has no PmoA hits for GCA_050740935.1.

## Suggested caption
Supplementary Fig. 6 | Phylogenomic relationships of CAJXQU01 (Ca. Methylocavales).
We inferred the tree from concatenated alignments of 172 targeted single-copy
gammaproteobacterial markers using GToTree and FastTreeMP. We included the
four Palmahim MAGs (blue), published CAJXQU01 references, and six additional
cave-associated CAJXQU01 MAGs from Bay et al. (2025; orange). One of seven cave
MAGs failed the minimum marker recovery threshold (50%). The combined
JACCXJ01 and USCg-Taylor references served as the outgroup. Filled and open
circles indicate SH-like local support of >=0.95 and 0.90 to <0.95, respectively.
The scale indicates amino-acid substitutions per site.

Source: Bay SK et al. (2025), doi:10.1038/s41467-025-65209-w
https://pmc.ncbi.nlm.nih.gov/articles/instance/12638822/bin/41467_2025_65209_MOESM6_ESM.xlsx
https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1048116
