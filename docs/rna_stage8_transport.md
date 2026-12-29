# RNA stage 8 — selected organic-substrate transporters (2026-12-15)

Continuation of [December 15 revision checkpoint](revision_checkpoint_2026-12-15.md). Genomic preflight complete; workstation RNA extraction pending. No new read mapping, annotations, figure changes or RNA values.

Recovered the original Polymer_localization_checkpoint.zip from RNA_stage6_inputs.zip. The original transport_system_definitions.tsv, transport_system_screen.tsv and transport_KO_hits.tsv were reused. Exact match to all.hits(6).txt: 8,491 KO–CDS assignments, 7,094 unique CDS including auxiliary K02784/K02785; 9,279 role/KO/CDS memberships across 6,906 role CDS. Reproduced all 7,345 MAG–system states, exact role lists and original local-cluster calls. Enumerated all compatible distinct-role assignments rather than only the first archived cluster. Local criterion: same contig, ORF-index span <= required role count + 4. No inference of complete functional operons. Screened 315 HMMHitNum rows in the supplied METABOLIC workbook for selected exact KOs and relevant names; no dedicated entries matched. This is not an exhaustive transporter annotation or a negative sequence search.

Recovered complete/local MAG counts: POT/PTR 244/244 (single gene), Opp 8/3, Dpp 23/17, SusCD/RagAB-like 55/54, Mal 8/1, Mdx/Gan 5/2, Chitobiose ABC 2/0, ambiguous peptide/nickel ABC 219/125. LacY, cellobiose PTS EII, alternative Dpp, Mus, cellobiose ABC have no complete set in archived screen. Maintain separate ambiguous category; SusCD/RagAB-like substrate unresolved. Shared sugar ATPases K10111/K10112 are retained in role evidence and co-detection but excluded from diagnostic summary TPM. Two tiers: genome-wide complete distinct roles versus local complete cluster. Deduplicate genes within categories; report role co-detection separately. POT is the K03305 annotation tier, not the independent sequence-validated primary-producer tier; the exact latter registry was not recovered.

## External runnable archive

RNA_transport_stage8.zip SHA256:
624bf7da76299fe787d60405aa214f0249f7cdab722a81188698e4a037d4e5b1

Source script SHA256:
- build_registry.py: 9ddd3e770141490df8c9fe84af2923462073a20a7653836ae70569ec7d3e532c
- extract_stage8.py: eefc36dd28eea45fb9ccee94a5cb7addf09f15f793eaac42711e5be79be99219
- quantify_reference.py: 80ce01eeb9001d7c0ef9805c477f9c365643f08e6a37e3ac4f81b02559f4ffe9
- run_stage8.sh: b6b1a7fea028395316fa9d9328b853ab05f3ef3e66faaaf2462798d6c43a60ee

Archive contains source definitions, checksums, registry, original source KO and genomic screen tables, reference RNA summaries and scripts. Archive remains external; new documentation does not transfer the code files or unpublished biological tables to GitHub. Archive scripts during next source synchronization.

Run from /media/bioinf/C_12TB/26_biofilms/revision:
```bash
conda activate rps3
unzip RNA_transport_stage8.zip
bash RNA_transport_stage8/run_stage8.sh
```

Return RNA_transport_stage8_results.tar.gz. Uses exact stage 4b strand-2 count matrix and stage 7b proteome hashes. Must verify all 565 MAG TPM values, 628 C1 reference CDS, 1 overlapping frozen transporter CDS, all 7,094 transporter target IDs, protein coordinates and lengths. Syntax and synthetic full-registry aggregation smoke test passed (67,800 rows); no synthetic RNA values distributed. Actual RNA quantification remains pending.

## Resume

Once results returned, audit all references and inspect expression. Supplementary panels: interaction/colonization, CAZymes, peptidases, transporter only if informative. Include MAGs >=0.2% total MAG-assigned TPM in any library or >=1% qualifying community marker TPM in any library; include qualifying strict extracellular carriers in relevant enzyme panels. Apply unchanged >=5-fragment threshold and mean qualifying TPM per recovered target CDS divided by total MAG TPM. Keep PT9/PT10/PM39 separate. Summed community marker contributions separately. Main Figures 6–7 unchanged. Full-assembly competitive RNA recruitment and Nar/Nxr classification remain outstanding.
