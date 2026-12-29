# Stage 8–9 results — 2026-12-15

Continues [stage 8 registry handoff](rna_stage8_transport.md). Stage 8 workstation results received; stage 9 supplementary expression working artwork exported. Main Figures 6–7 unchanged; PR remains draft.

## Audit and archive provenance

- RNA_transport_stage8_results.tar.gz SHA256 5d21e99a30cd4ea5f6e1c0dd8a0bf531f0778b3632f12f8b4c8f7644eb53c08b.
- Palmahim_supplementary_expression.zip SHA256 8138b1503b755f47e414f1ab766acc1369855d91f22422168ec998c5791cdcf0.
- 44 integration checks passed: package hashes, accepted count/proteome recorded hashes, 565 MAG reference rows identical to stage6, all 7,094 returned CDS identities/protein hashes/coordinates, 42,375 nonempty transporter summary rows reconciled numerically and 25,425 zero-membership rows checked. One overlapping stage6/freeze CDS reproduced. Full raw reference not independently available here; returned whole-system co-detection table retained, not independently reconstructed. All four PDF renderings visually inspected.
- Archives remain external, with exact source hashes, source tables, build_data.py, plot_figures.py, README, selection and guild contributions. Documentation commit only, not individual script synchronization or research data upload.

## Results

Qualifying community summed TPM for PT9/PT10/PM39, genome-complete tier:
POT/PTR 199.72/126.58/19.12; Opp/Dpp 3.68/5.66/0; SusCD/RagAB-like 39.69/39.16/206.24; selected sugar ABC 0/0/0; ambiguous peptide/nickel 344.50/306.40/172.03. MAG124 supplies 94.62%/89.84% of qualifying POT/PTR TPM in eggs. MAG034 transcribes a POT/PTR candidate in all three libraries. No specific Opp/Dpp system meets >=5-fragment co-detection of all required components. Seven PM39 MAGs meet local SusCD/RagAB co-detection. SusCD/RagAB specificity unresolved; POT/PTR is original KO-level tier; sequence-validated POT registry not recovered. Do not infer substrate uptake, transport rates or whole-system activity.

## Supplementary figures

Four figures each with egg and plastic panels; PT9/PT10 remain separate. Counts of displayed MAGs (eggs/plastic): interaction 31/55; CAZymes 26/45; peptidases 26/44; transporters 29/50. Retain original focal set plus >=0.2% MAG-assigned TPM OR >=1% qualifying community marker TPM in any library in corresponding panel, plus all qualifying strict extracellular carriers in enzyme panels. Daggers denote additional MAGs. Sort by maximum RNA share per panel. Same mean CDS TPM (% MAG TPM), log diameter, >=5 fragment threshold and open/blank distinctions as main. CAZymes: original GH/PL family categories plus strict extracellular GH16 and other extracellular GH/PL. Peptidases: original eligible MEROPS bins, inhibitors excluded, strict extracellular subset. Interaction: mandatory/accessory TXSScan/TFFscan hits deduplicated per category; T6SSi/iii pooled, MSH shown MSHA; no QSAP or conjugation. Transporters: POT/PTR, Opp/Dpp, SusCD/RagAB-like, ambiguous peptide/nickel; sugar ABC and empty markers retained only in source data. Genome-complete tier shown, local tier archived. All categories may overlap; do not sum across them.

Guild contributions use disjoint priority from Figure3 validated trait matrix: complete canonical MMO cluster, sulfur oxidation plus expanded carbon fixation potential, other sulfur oxidizers, remaining populations. Residual group is not exclusively heterotrophs. All qualifying community TPM per category, regardless of figure selection. SusCD/RagAB-like qualifying TPM exclusively in remaining populations; MAG124 dominates strict extracellular GH16 in eggs. Descriptive results; no habitat differential expression. Figure numbering pending.

Next: review working supplementary figures and integrate into S9 / final supplements; full-assembly competitive RNA recruitment (reviewer 1) and Nar/Nxr classification remain outstanding. No additional mapping or genome searches done. Source synchronization of post-freeze scripts still pending; preserve external archives and hashes. Continue on revision-singlem, do not merge.
