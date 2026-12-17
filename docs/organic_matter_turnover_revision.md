# Organic-matter turnover revision: genomic consolidation and RNA handoff

Branch: revision-singlem. Original guild assignments unchanged. Main ecological question: partitioning of organic-matter processing potential across taxonomically distinct seep biofilms, not primarily the heterotrophic physiology of methane/sulfur oxidizers.

## Completed evidence

- 565 MAGs; primary summaries across 18 biofilms, excluding AnemPM22.
- 11,917 unique GH/PL proteins, including 181 strict extracellular candidates; 25,989 unique MEROPS proteins, including 992 inhibitor candidates. 24,997 non-inhibitor proteins, 40 strict extracellular non-inhibitor candidates.
- Strict localization: complete ORF, SignalP Sec/Tat SPI, PSORTb extracellular. Family-level annotations and predicted transport specificity are not experimental substrate or activity validation.
- Focused GH16/PL extracellular candidates: 76 MAGs, mean 26.68% of represented MAG abundance; S8/M12/M28 candidates: 10 MAGs, 1.09%; selected peptide acquisition: 274 MAGs, 63.11%; selected oligosaccharide acquisition: 128 MAGs, 33.29%. Eight remapping alternatives retained; broader localization is a sensitivity analysis. Housekeeping traits remain in the data, not highlighted in the figure.
- Fermentation audit: legacy METABOLIC acetogenesis label accepts acdA, ack or pta. No phenotype inference. Replace generic fermentation annotations with route-specific evidence.
- Revised S6–S8 workbooks cover all MAGs and retain legacy tables separately. MAG106, MAG186, MAG259 are explicitly retained as unclassified order, fixing the denominator omission in the earlier order summary. Prior focused figure retains historical grouping of orders; overall carrier abundance profiles unaffected.
- Targeted MAG124 GH16 evidence: both retain catalytic motifs, one GH16_3 with CBM99 candidates; other GH16 regions partial. dbCAN/local SignalP discrepancy unresolved; exact substrate specificity unknown.

## Preliminary RNA result

Historical top50_egg_MAGs_counts.unique_ids.txt, 196,416 CDS, 50 MAGs, featureCounts 1.6.2 with no explicit paired fragment flag. Exact SHA-256: 70e3a8d43240c64e1da3b1eda78eaaaf136760b8fb8e3ccb83b4016b474a02a6. Two GH16 targets match original Prodigal CDS ID, contig, start, end and strand exactly. Both have substantial count assignments in PT9 and PT10. See the committed pilot TSV. TPM denominator is the entire historical top-50 count table only, NOT all 565 MAGs. No cross-habitat comparison or differential-expression inference yet.

Next: count all three libraries PT9/PT10/PM39 against the same original 565-MAG CDS catalogue; require original reference provenance, unique Prodigal IDs, both primary proper-pair records MAPQ >=20, modern featureCounts paired-fragment counting and recorded parameters. Preliminary gene registry (6,094 unique targets) includes localization-supported enzyme candidates, selected transport evidence and KO-only central metabolic markers. Merge independently curated MDH, FDH, pMMO/sMMO, sulfur/carbon fixation, B12 and interaction-system target IDs before manuscript figure generation. TPM normalization must include all counted CDS and missing targets must remain NA. RNA transcripts do not establish activity or metabolite exchange.

## Bulk import status

Full archive prepared locally: Organic_matter_GitHub_import.zip, SHA-256 b5ba179e41201b486a9b00cdc115953ce8b921543ea02d108c6aba590bd510c9. It contains results/organic_matter_revision/ with eight extracted checkpoint stages, source tables, final S6–S8 workbooks, focused figure, reproducible scripts and historical RNA pilot, plus per-file SHA256SUMS. The full archive is not transferred by this commit: the connector cannot directly import the local binary files. Import the verified archive into a clean revision-singlem checkout. Never modify main. The commit adds this handoff, the pilot result and the count integration script.
