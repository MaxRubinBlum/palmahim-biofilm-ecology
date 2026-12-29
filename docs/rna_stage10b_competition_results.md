# Stage 10b matched-read and CDS overlap audit — completed (2026-12-17)

## Inputs and validation

Returned archive `RNA_competitive_stage10b_results.tar.gz` SHA256 `a339395137bfd30c2d2bbfde7c497d7eea85192a05b96086d9d220f6ca513239`. All four package file checksums passed. Bowtie2 2.4.5, same Stage 10 indices, --very-sensitive, default and -k 10; 30 pairs maximum per selected gene. Megablast completed. This is the targeted deliberately selected panel of 78 sample–CDS combinations (53 unique genes), not a random sample of community RNA. No frozen count tables or figures were modified.

All 2,197 selected pairs were recovered. 2,196 matched the original baseline alignment and passed the replay gate; a single PM39 pair was excluded. Default competitive alignments were concordant for every accepted pair. The gene-specific sums equal deduplicated sample totals for this run (no double-counting across the selected genes).

| Sample | Accepted pairs | Same original MAG, both mates Q20 | Observed equal-scoring assembly alternative (no better observed) | Observed better-scoring assembly alternative | No equal/better assembly alternative observed | Reached k=10 |
|---|---:|---:|---:|---:|---:|---:|
| PT9 | 761 | 180 | 450 | 131 | 180 | 304 |
| PT10 | 744 | 22 | 621 | 95 | 28 | 419 |
| PM39 | 691 | 94 | 528 | 67 | 96 | 490 |
| Total | 2196 | 296 | 1599 | 293 | 304 | 1213 |

Observed equal/better assembly alternative for 1,892/2,196 (86.16%) sampled pairs. Of these 1,599 (84.51%) had an equal-scoring assembly alternative without a better one observed, and 293 (15.49%) had a better-scoring alternative. The default competitive placement was on the original contig for 563 pairs and additional assembly contigs for 1,633; 293 default alignments scored better, 1,903 scored equally, none scored worse than baseline. No equally good or better placement on a different retained MAG was observed in default or capped alternative search. This does not establish uniqueness (55.24% of pairs reached the -k reporting cap). Controls selected for >=50% retention behaved as expected: 193/201 retained original MAG Q20, eight equal-scoring assembly alternatives, no better-scoring alternative. Controls are deliberately selected, not an independent estimate.

## Sequence overlap and provenance

Among the top observed gene/competitor combinations selected for megablast, 152/186 (81.72%) satisfy >=99% nucleotide identity, >=95% query CDS coverage and overlap with the envelope of observed read1 positions. 126/186 (67.74%) have exactly 100% nucleotide identity and full query coverage with envelope overlap. Another 16/186 pass the close-full-CDS criterion (>=95% identity, >=90% query coverage, envelope overlap); remaining 18 are partial/more divergent HSPs. At least one near-identical HSP was recovered for 42 of the 44 distinct genes with selected competitor sequence checks. These are selected top observed competitors, not all assembly contigs. HSP envelope overlap is approximate; no genome-level or strain-level identity is inferred.

Overall, 689 gene/competitor/sample records encompass 309 distinct competing contigs from 18 assemblies. Redundant-bin provenance accounts for 602/689 records, 258/309 distinct contigs, and 11,539/12,835 read-pair–contig associations (89.90%). Association counts can include the same read pair across multiple competing contigs, so these are not percentages of distinct reads. All 24 distinct genes with any observed better-scoring assembly placement also have at least one near-identical CDS competitor in the selected sequence audit (not necessarily the same read/locus as every better-scoring alternative; genome/population origin uncertain).

Marker-specific targeted paired-read evidence (sample/gene counts; not whole-community expression estimates):

| Marker | Tested pairs | Equal-scoring assembly alternative only | Better-scoring assembly alternative | Distinct genes checked | Distinct genes with full exact CDS copy in competitor |
|---|---:|---:|---:|---:|---:|
| PmoABC | 610 | 557 | 28 | 11 | 10 |
| XoxF5 | 186 | 184 | 2 | 3 | 3 |
| DsrAB | 141 | 117 | 24 | 4 | 3 |
| NarG | 180 | 156 | 24 | 3 | 3 |
| Nap | 106 | 68 | 8 | 3 | 1 |
| RuBisCO/PRK | 180 | 143 | 35 | 5 | 4 |
| SoeABC/SQR/FccAB/Sox pooled | 160 | 120 | 40 | 5 | 5 |
| T4aP/T2SS | 210 | 89 | 56 | 6 | 3 |

MAG124 is particularly important: 179 of 420 tested gene-associated pairs across PT9/PT10 had a better-scoring assembly placement. Its DsrAB and NarG each had 60 tested pairs, all with observed equal or better assembly placement; identical full-length copies were recovered among the competitors. Therefore transcription of homologous metabolic genes is supported, but exact population/strain attribution and the original quantitative rank of MAG124 are uncertain.

## Revision decision

The loss of MAPQ20 MAG recruitment after expanding the reference is strongly consistent with the large number of identical/nearly identical gene sequences present on nonidentical assembly contigs, especially redundant-bin contigs. Better-scoring alternatives also reveal that a subset of reads is better represented outside the original MAG catalogue; the RNA signal must not be presented as unambiguous specific MAG or strain expression. No inference that the added contigs constitute independent taxa; no automatic reassignment of ambiguous reads to MAGs. The audit does not estimate MAG completeness for community RNA, absolute transcriptional contribution, or transcript abundance of an entire functional gene family.

Keep the original frozen reference-conditional expression figures as descriptive recruitment to MAG-encoded CDS, with explicit caveat in Results, Methods and captions. Avoid wording that equates MAG-only TPM with community expression or species/strain-specific transcription. If the narrative requires dominance of an exact MAG as measured by RNA, qualify/remove that quantitative claim. At the level of functional interpretation, evidence supports transcripts recruiting to genes encoding C1 oxidation, sulfur oxidation, nitrate/denitrification and other selected functions; the DNA-based functional repertoire and ecological guild analysis are independently unaffected. Include aggregate Stage 10/10b validation in Supplementary Information and reviewer response. No further whole-community RNA remapping or strain-resolved analysis required for this revision unless the editor asks for it.
