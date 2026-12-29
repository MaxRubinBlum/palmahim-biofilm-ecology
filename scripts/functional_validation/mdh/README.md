# MDH placement and residue audit

This checkpoint is part of the manuscript revision only. The three scripts use the existing MDH query-tree and EPA-ng stage archives, with Biopython and pandas. They do not revise the original ecological guilds.

Run from the common parent directory after extracting the original archives:
```bash
python scripts/functional_validation/mdh/classify_placements.py MDH_placement_stage MDH_query_tree_stage MDH_inputs.zip rerun
python scripts/functional_validation/mdh/audit_residues.py MDH_query_tree_stage rerun
python scripts/functional_validation/mdh/summarize_context.py rerun CuMMO_A_final_classification.zip functional_candidate_catalogue.tar.gz
```

The placement audit checks exact unrooted bipartition agreement, requires strong family crown support (SH-aLRT >=80, UFBoot >=95) and >=0.95 reported likelihood weight on interior edges in both fixed topologies. Stem edges are kept separate. Expanded family affiliations are retained as additional evidence, not substituted for crown assignments. These are operational cutoffs; placement likelihood weights are not probabilities of enzyme activity. The residue audit checks homologous positions E192/N276/D318/D320 in AM1 XoxF1 (ACS39584.1), including the corresponding Ala in MxaF. Source: Good et al. 2020, PMID 32366463. The catalogue context audit is limited to previously screened HMMs. No absence or full-pathway claim is inferred from it.

The scripts have been executed on the actual study archives. Generated classification tables and upstream data remain in the research archive pending the complete revision release. The reference retrieval, tree reconstruction and placement preparation scripts are not yet included in this GitHub checkpoint.
