# Final corrinoid (B12) revision

Status: annotation, ecological integration, mapping sensitivity, and revised supplementary figure generation completed locally on 2026-12-06. This document supersedes the B12 interpretation of the original vitamin workflow, not the original scripts or ecological guilds. Original manuscript branch remains unchanged. The accompanying checkpoint archives and figure source files are maintained separately until imported; this document is not by itself a complete executable archive.

## Annotation and classification

- Original M00122 describes late conversion of cobinamide to cobamide; do not equate recovery of this module with de novo biosynthesis. Audit upstream anaerobic/aerobic corrin-ring synthesis (M00924/M00925), nucleotide-loop assembly, salvage, and lower ligands separately.
- Targeted KOfam search of the original 565-MAG proteome, with model-specific full-sequence/domain thresholds; 67 profiles. Independent Pfam/TIGRFAM validation; model-specific trusted cutoffs and >=70% model coverage for the independent evidence tier. Provisional CobC candidates use conserved motif and nearby corrinoid genes, not relaxed thresholds alone. Report these as sensitivity evidence. 
- Primary bacterial classification is a reaction-level KO adaptation of Shelton et al. (2019), not their exact IMG annotation implementation. Very likely, likely and possible producers are grouped as potential producers; likely/very likely are the higher-confidence subset. Cobinamide salvagers and predicted non-producers are separate. Six archaeal MAGs are kept in abundance denominators but excluded from bacterial classification. Strict complete upstream/downstream modules are a conservative sensitivity tier. Original guilds unchanged.
- Acquisition: BtuB outer-membrane receptor candidates, BtuFCD components, CbrT candidate and BtuM. BtuB is not proof of cytoplasmic uptake. BtuM reference Q3SFD8: 72 strong candidates (E <= 1e-10, query coverage >=70%, length 140–260 aa); all conserve the aligned Asp/Cys/Tyr residues (reference positions 66/79/84); 48 directly adjacent to BtuB. Sequence-supported predictions, not experimental transport measurements.
- BluB: 94 KO-supported MAGs, 93 with independent TIGRFAM evidence. Record Bza and CobT separately. CbiZ/CbiR are remodeling markers, not proof of activity. Ordinary CobS alone is not evidence of remodeling.
- Utilization: MetH/MetE and class II NrdJ versus independent class I/III RNR alternatives. Five conflicting NrdJ/NrdA/E proteins excluded from the conservative catalytic calls. Class I supported alpha plus KO beta; class III supported NrdD/NrdG2. For the conservative requirement proxy count even candidate independent RNR pairs as alternatives. Absence of recovered genes does not establish obligate auxotrophy.

## Final ecological results

565 MAGs, 19 samples. Equal weight per sample. All percentages describe represented MAG abundance, not total microbial cells, activity or flux. Counts of biosynthetic classes refer to bacteria, with archaea reported separately.

| Capacity | MAGs | Mean abundance (%) |
| --- | ---: | ---: |
| Potential producers | 97 | 31.87 |
| Higher-confidence producers | 61 | 15.65 |
| Possible producers | 36 | 16.23 |
| Potential cobinamide salvagers | 75 | 17.74 |
| Predicted non-producers | 387 | 49.48 |
| Archaea (unclassified by bacterial scheme) | 6 | 0.91 |
| Strict complete de novo pathway (bacteria) | 9 | 0.82 |
| BtuB | 139 | 33.04 |
| Sequence-supported BtuM | 72 | 22.60 |
| BtuM adjacent to BtuB | 48 | 11.87 |
| Acquisition marker union | 189 | 42.34 |
| Potential producers with BluB | 62 | 28.82 |
| CbiZ or CbiR | 22 | 2.10 |
| MetH | 441 | 91.41 |
| MetH without recovered MetE | 318 | 70.15 |
| Unambiguous NrdJ | 318 | 43.47 |
| NrdJ without candidate independent RNR pair | 236 | 23.05 |
| MetH or NrdJ | 506 | 96.29 |
| Either dependent enzyme without recovered independent alternative | 421 | 79.93 |
| Bacterial non-producers (including salvagers) with above requirement proxy | 338 | 48.97 |
| Excluding salvagers as well | 275 | 36.19 |

MAG-level association tests compare BtuB and BtuM in salvagers vs producers or predicted non-producers; exact conditional hypergeometric null, Mantel–Haenszel common odds ratio, BH within four-comparison cohort/adjustment panel. Order, order × completeness bins, family and quality-restricted sensitivity analyses. BtuB and BtuM enrichment among salvagers vs producers survives adjustment. BtuM association is concentrated in Methylococcales: order-controlled leave-one-out P=0.0556 after excluding this order. Exploratory association, not phylogenetic proof or demonstrated exchange.

## Mapping and metadata

**PM39 is plastic, not carbonate** (SAMN61857634; SRR39757673). Corrected metadata: carbonate Bio1–4 and Bio6–9; plastic PM27–30 and PM39; shark egg EGGPM35–36; ARMS PBB/PBT; CrabPM21; AnemPM22. Earlier carbonate/plastic summaries are superseded; sample-level results and MAG-level tests unaffected.

Original ATLAS plus eight alternative mapping matrices (19 × 565 × 8 = 85,880 remapped rows). All 171 sample–mapping combinations show higher abundance of dependent enzyme carriers, even those without a recovered independent alternative, than potential producers; minimum difference for the latter comparison 14.70 percentage points. Remapped means: MetH/NrdJ 89.30–96.57%, potential producers 17.06–31.91%, bacterial non-producers with requirement proxy 48.65–58.32%. Producer enrichment in shark egg and plastic and methanotroph contribution are sensitive to competitive MAPQ20; do not claim invariant substrate-specific ranking. Mapping variants use the same samples; ranges are not confidence intervals.

## Revised supplementary figures

- Fig. 7: order contribution heatmap for carbonate, plastic, shark egg. B12 = revised potential bacterial producers; B9/B1/B2 = METABOLIC M00126/M00127/M00125 presence calls. Earlier B1 values numerically reproduce the union of M00127, M00191 and M00192; revised excludes transport-only modules. This is a numeric audit rather than recovery of the legacy trait matrix. No equally extensive revalidation of B1/B2/B9. Orders retained at >=5% in any displayed habitat–vitamin combination.
- Fig. 8: (a) five mutually exclusive biosynthetic classes; (b) taxonomic order shares among potential producers; (c) original four ecological guild shares among potential producers; (d) heatmap of MetH, MetH without MetE, NrdJ, NrdJ without candidate independent RNR, BtuB, BtuM and CbiZ/CbiR. Panels b/c sum to 100% among predicted producers; panels a/d refer to represented MAG-relative abundance. Panel d traits overlap. Order retention >=5% in any habitat. Separate mapping sensitivity figure (number to assign). No original supplement edited.
- For Fig. 8 use all six habitats and original abundance estimates; report sensitivity separately. Avoid claiming that gene content proves secretion, uptake, flux, dependence or realized cross-feeding.

## Reproducibility inputs and checkpoints

Keep the exact original filenames and upstream archive structures; scripts expect these names. SHA256 below for locally executed checkpoint archives. The separate repository import bundle contains archived checkpoints, scripts, final source data and final figures. Raw search outputs remain in the workstation B12_validation directory and are not intended for routine version control. See each checkpoint's README for its invocation, dependencies, evidence decisions and limitations. Do not replace archived files with regenerated zip containers when checking archive hashes.

| Archive | SHA256 |
| --- | --- |
| B12_KO_stage.zip | 4223db22aa9954bb3f971f40dd7e8840d3323a9c085e5768715b26a7226f3006 |
| B12_independent_HMM_audit.zip | 5f3d4aae183fd4d52e05a151db88c3ec3dc3719fa967f632937bb804f05b6a14 |
| B12_integrated_checkpoint.zip | df2602f78b88d5a649c7883ed980c863c677ed8562f53423321087940ae86bfa |
| B12_CobC_context_audit.zip | 1833303aad13c32bba11fbc8681264f73caf7d70519422ee24e2fce89b8deea2 |
| B12_Shelton_stage.zip | fccffcb3d8f6a6118182300cfaa6828ec1acfeac7244cf32d643b5f8ea341b6a |
| B12_transport_stage.zip | 8d868dd479e7fe6c215ab6f18235bf65d86155b34282ec327156950678622c2e |
| B12_transport_validation_checkpoint.zip | 44e7c9e222e86b64ef5535ea37ce87c65b652d07fabb11b040a4625b4e3376fc |
| B12_BtuM_residue_checkpoint.zip | 6ac208b7710a54676ab6a7ebcd1692a61af55287497cbfcf606a8cd59efff70e |
| B12_lower_ligand_checkpoint.zip | d894601bb57e4d53a6a73a4dbde0a7fb43387487e09b26159897f88aa1b43239 |
| B12_RNR_checkpoint.zip | e93aec3999e73fb3baa8a44caf628beefd475fb0f633a79b925d69627f467fc9 |
| B12_RNR_final_checkpoint.zip | 8bb33188a1a2200687b2ecb98444df3982b3ea4da8b9cd932ce1410df87a2f13 |
| B12_ecology_checkpoint.zip | 7af4d5e7108f791ebe071e9603cc5fe2c31247ed6337f9e662d94dbd65b143b0 |
| B12_mapping_checkpoint.zip | 145d14d572de0fbc6b500074a3a62f087b5c0231a843848394876bb6fb820ea7 |
| B12_revised_figures.zip | 3a3efd1c3892b9d283cbf9da410d75f4b312a7a881bb5dcd2d9fdc1dc82c4ece |

Main original/remapping inputs: Supplementary_Tables.zip (5010713666d65bb6bae71ca57e7ff2942cde8532af888d7cff55be7183000eae); MAG_abundance_long.tsv.gz (7dad85c843c2a2df9e153c13825d3aa0db882515b8e75f81b824d4d71372245d). For downstream analyses, prefer the final integrated MAG_B12_integrated.tsv and corrected mapping-stage sample_habitat_metadata.tsv over preliminary B12 files.

Next: CAZyme/MEROPS localization and transport, then metatranscriptomic support and manuscript integration.
