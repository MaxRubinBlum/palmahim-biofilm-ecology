# Palmahim biofilm revision — checkpoint 2026-12-15

Status: working revision, not submission-final. Continue on `revision-singlem`, draft PR #3; do not merge into main. This checkpoint supplements [revision_freeze_v1.md](revision_freeze_v1.md) and the frozen scripts committed on December 8 (f4a0720). It records analysis decisions and archival dependencies; raw reads, unpublished biological tables, protein sequences and binary research archives remain external.

## Completed since the first freeze

- Supplementary tables v2: original S1–S8 retained for traceability, provisional S9 for reverse-stranded RNA, competitive recruitment integrated into S3. S3/S4 numerical reconciliation supports current workbooks but does not recover historical workbook bytes. Separate revised organic-matter S6 and later carbon/respiration additions still require consolidation and final editorial review.
- Main figures: Fig. 1 retained; Fig. 2 combines MAG taxonomic composition with assembly-independent SingleM diversity/ordination; marker representation and aggregation-aware null comparisons are supplementary. Fig. 3 uses descriptive carrier-abundance ribbons; Fig. 4 uses the revised C1 network; Fig. 5 retains the original phylogeny and updated metabolic tracks. Legacy nitrogen fixation, urease and oxidase tracks in Fig. 5 require reconciliation/removal. Figure 4 PDF and B12 artwork provenance require final reconciliation.
- Carbon fixation: validated Form I/II RuBisCO supports inorganic carbon fixation potential even without recovered PRK. Preserve separate RuBisCO+PRK and regeneration tiers and alternative pathway proxies. Original null/recurrence analyses retain original definitions; do not imply they test the new broader flag. MAG124 lacks recovered validated RuBisCO but transcribes PRK; MAG517 has Form I RuBisCO without recovered PRK.
- Annotation-level oxidative TCA screen: eight KEGG M00009 reaction blocks, including alternate enzyme routes; not a diagnostic heterotrophy classification or sequence-validated pathway reconstruction. Retain in source data, not the main RNA plots.
- Figures 6–7: separate shark egg libraries PT9/PT10 and plastic PM39; retain population-level MAG-assigned transcript bars, MAG-relative DNA abundance and short genomic strategy labels. C1, sulfur oxidation, RuBisCO/PRK, oxygen respiration and nitrogen oxide reduction only. Distinguish PmoA/B/C, XoxF5/MxaF, soluble/respiratory FDH, SQR/FccAB/oxidative DsrAB/SoeABC/Sox, RuBisCO I/II/PRK, CoxA/CcoN/CydA, NarG/NapA/Nir/Nor/Nos. No triangles, no corrinoid, CAZyme or interaction columns in main panels. Keep clean headers a/b and compact size key.
- RNA stage 7: legacy KO-based respiratory candidates quantified from accepted reverse-stranded counts. Targeted MAG124 follow-up recovered a compact NarGHJI cluster supported by alignments to characterized E. coli proteins, conserved catalytic residues and RNA co-detection. This exposed a systematic annotation-source omission.
- RNA stage 7b: original METABOLIC workbook HMMHitNum exact CDS registry, 3,658 distinct CDS / 3,780 memberships, 565 MAGs. Legacy K00370/K00371 assignments correspond to Nxr rather than the missed custom Nar marker. TIGR01580 NarG recovered independently; nine focal carriers have adjacent same-strand NarH candidates. Other plotted respiratory marker memberships agree in focal MAGs. NosZ TIGR04246 is a narrower subset catalogue-wide. The latest integration audit reports 176 passed checks, including 3,329 overlapping stage-7 CDS and 393 NarG carrier/sample summaries. Nitrogenase remains outside the figure (no focal NifHDK set). No new mapping or HMM searches performed. Broader Nar/Nxr phylogenetic validation remains outstanding.

## Canonical quantitative conventions

Use the empirically supported reverse-stranded featureCounts matrix from stage 4b, not historical unstranded summaries. TPM denominator is all assigned MAG CDS; each library remains separate. Plot circle diameter on the existing logarithmic scale for 100 * sum(TPM of qualifying CDS) / (number of all distinct recovered curated CDS * total MAG TPM). Qualifying CDS have >=5 mapped fragments; below-threshold CDS contribute zero to numerator but count in denominator. Open circle = genomic target recovered but below threshold; blank = no qualifying target recovered, not definitive absence. The metric is not whole-system expression, per-cell activity or flux. No habitat differential expression inference with three libraries.

## Archive identities (SHA256)

| External artifact | SHA256 |
|---|---|
| Palmahim_Supplementary_Tables_revision_v2.zip | ee8942e06928df2a1aaae53a2344e38d3715257f5d361b08344962eb5cddf0d5 |
| Palmahim_carbon_interpretation_v2.zip | dee0b4fc401eed05623ee31c5ceb1a53bb4e9ede5df1f2f8d13339ec440dbbae |
| RNA_respiration_stage7.zip | a5765b2fa9584b9e4ab2b36e1d6531d0ac100908d98b4d5bcc33ada5197749b5 |
| RNA_respiration_stage7_results.tar.gz | 9c14465f4b25712781ffd3d6acbbacff34deb6e3157694c982459837fb888f93 |
| MAG124_Nar_followup.zip | 20de7079392c41597d756ea76fd03f4b104de8aa6adf97687901bdc9d17237e0 |
| MAG124_Nar_followup_results.tar.gz | 27200f4cd7c4e22a364496c8207606da9373f204e7d7d366428f4b4285a927ca |
| METABOLIC_result(20261215-060934).xlsx | 1b53a84c15d46d87f936d442e1388f3c726515b7f76883bcb06c9020c060884d |
| RNA_respiration_stage7b.zip | e6912716faa1ee395357228a3f7f7272ca4b5f80fbea85d23df1d8185eb12883 |
| RNA_respiration_stage7b_results.tar.gz | d42036e170bbde5f414a8ab35f3ad871bb4ea1b661037c0fd8d61e177f925211 |
| Palmahim_Figures6_7_Nar_reconciled.zip | 7de4a9159bd36eaeb3df1610617fe461ca11ce4997f8a964e2cc11aecc50c5a1 |

Latest main RNA artwork: Palmahim_Figures6_7_Nar_reconciled.zip (accepted working design). The figure archive includes source tables, integration and plotting code, audit, and legends. Older figure versions are historical. The external scripts and manifests must be archived separately; this documentation commit alone does not synchronize them.

## Next work (resume here)

1. Stage 8: recover exact CDS for existing organic-substrate transporter reconstructions (POT/PTR, Opp/Dpp, selected sugar ABC and oligosaccharide permeases, SusCD/RagAB-like pairs). Use existing annotation sources and exact strand-2 count matrix; check all required roles, preserve specificity caveats, avoid generic transportome reannotation. SusCD/RagAB specificity unresolved. Extract RNA and verify against frozen MAG totals and existing CDS. Stage 8 is planned, not executed.
2. Supplementary expression figures: separate interaction/colonization, CAZymes, peptidases, and transporters only if informative. Include MAGs >=0.2% MAG-assigned TPM in any library OR >=1% of qualifying category community TPM in any library; additionally include all strict extracellular enzyme transcript carriers in relevant enzyme figure. Review resulting size, keep selection reproducible. Use stage 6 archived gene memberships and strict localization (complete ORF + SignalP Sec/Tat SPI + PSORTb extracellular), not new substrate claims. QSAP optional pending exact registry. Preserve three individual libraries. Include category-level contributions by canonical methanotrophs, sulfur oxidizers with carbon fixation potential, other sulfur oxidizers and remaining populations; use disjoint groups with explicit precedence and sum distinct CDS within category. Do not sum overlapping category totals.
3. Complete full-assembly competitive RNA recruitment audit (reviewer 1; strand correction alone does not solve reference selection bias) and focused Nar/Nxr classification check. Validate library orientation from protocol if available. Focused MAG124/Kentron comparison is optional and hypothesis-generating; no demonstrated lithoheterotrophy, complete denitrification or nitrate-dependent methane oxidation. Avoid broad new TCA/fermentation screens.
4. Consolidate supplementary tables, finalize all figure artwork/legends and provenance, update software/database versions and manuscript, reviewer response, final audit. Keep PR draft.

## Workstation and continuity

Revision root: `/media/bioinf/C_12TB/26_biofilms/revision`. Existing clone: `palmahim_revision_sync`. Use clean branch, fetch/pull --ff-only before staging new scripts; never force push. Reuse the external freeze and stage archives. In a new chat, request this checkpoint and supply the relevant archived input files if needed. Chat context and file access are not guaranteed to persist; GitHub documentation and local checksummed archives are the durable handover.
