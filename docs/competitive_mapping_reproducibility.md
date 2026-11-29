# Competitive mapping: revision reproducibility

## Scope

Compare read recruitment to the original 565 dereplicated MAGs and the pooled, independently assembled ATLAS metagenomes (19 samples). The upstream workflow ran on the lab workstation; this directory contains the downstream analysis and figure code from the verified export. No raw sequence data, unpublished source tables, results figures or reviewer correspondence are committed here. The archival data deposit must include the required inputs below.

## Reproduce the downstream analysis

Python 3.13.5, pandas 2.2.3, NumPy 2.3.5, openpyxl 3.1.5 and Matplotlib 3.10.8 were available in the verification environment. SciPy is not needed for the competitive analysis: Spearman correlation is Pearson correlation of average ranks.

From the repository root, with the original archive and manuscript tables staged outside the Git checkout:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install pandas==2.2.3 numpy==2.3.5 openpyxl==3.1.5 matplotlib==3.10.8
python scripts/competitive_mapping/analyze_competitive.py \
  --archive /path/to/competitive_mapping_results.tar.gz \
  --s3 /path/to/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx \
  --s4 /path/to/Supplementary_Table_S4_ecological_annotation_final.xlsx \
  --rps3 /path/to/primary_bacterial_results.tsv \
  --out scripts/competitive_mapping/source_data
python scripts/competitive_mapping/plot_competitive.py
```

The source_data and figures directories are generated locally. The analysis checks 19 samples, four mapping conditions, 565 MAGs, matched input read totals, recovery-category read and aligned-base sums, cluster-level mass conservation, genome-length division, and normalization of the abundance profiles. On the actual exported input it completed successfully; all 15 regenerated TSV outputs (including the decompressed abundance TSV) matched the original derived tables within numerical tolerance (rtol 1e-9, atol 1e-10). This validates downstream computations, not the entire upstream pipeline.

## Required archival inputs

| Input | SHA256 of analyzed version |
|---|---|
| competitive_mapping_results.tar.gz | 202135211bf09aec4130c26e89adc4d8d443b8a6a504551c60c3e4d32002e44e |
| Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx | d97d0c33ac1f9fe3c24755215c763d1fff63399a26b26ac678ca277efb3dd928 |
| Supplementary_Table_S4_ecological_annotation_final.xlsx | 8f825847286105a12261239f6dd99e9073f44155edc22bf452eec3739ffbe98b |
| primary_bacterial_results.tsv | 58915ff8ffdf307e7f0a8f55ae35593ea5551c21713e5017027acbba6d76d4e9 |

S3: sheet genome_quality, MAG index, per-sample relative abundance (%) columns. S4: sheet S4_Ecological_Annotation, header row 2, MAG index, curated Ecological_guild, Methanotroph, Sulfur_oxidizing_autotroph, Domain and order columns. The rpS3 table is the bacterial AA99/NT97 primary export, with Sample, AA, NT, Domain, Direct_pct, Linked_pct and SingleM_pct. SingleM uses imperfect matching; the two marker estimates have different denominators. The original rpS3 workstation scripts are archived in [scripts/workstation_revision/](../scripts/workstation_revision/); the remaining interactive commands and inputs still require archival deposition.

Archive members consumed:

- combined_results/competitive_recruitment.tsv, recovery_categories.tsv, MAG_abundance_long.tsv.gz, MAG_abundance_comparison.tsv, MAG_only_mapping_summary.tsv and assembly_mapping_summary.tsv;
- reference/MAG_lengths.tsv;
- summary/{sample}_cluster_recruitment.tsv for all 19 samples.

The cluster tables contain condition-specific Reads_ID97_MQ0 / Bases_ID97_MQ0 etc. columns and sparse rows from concatenation; extract only the columns matching each row's Identity and MAPQ before summation. All input percentages use individual read records, not paired fragments.

### Generate the rpS3 input

The original downstream script used to generate primary_bacterial_results.tsv is included at [scripts/rps3/analyze_rps3.py](../scripts/rps3/analyze_rps3.py). It additionally requires SciPy. Stage the original rpS3 and SingleM export archives and run:

```bash
mkdir -p /path/to/work/rps3_input /path/to/work/singlem_input
tar -xzf /path/to/rps3_figure_data.tar.gz -C /path/to/work/rps3_input
tar -xzf /path/to/singlem_figure_data.tar.gz -C /path/to/work/singlem_input
python -m pip install scipy
python scripts/rps3/analyze_rps3.py \
  /path/to/work/rps3_input/rps3 \
  /path/to/work/singlem_input \
  /path/to/work/rps3_results
```

This script reconstructs the six AA97/99/100 × NT97/99 abundance matrices from the independent mate equivalence-class counts and checks parity with the exported matrices. It uses average fractional allocation to distinct compatible OTUs and effective-length normalization; exact MAG-contig linkage is distinguished from bin linkage. The primary bacterial marker table uses AA99/NT97, 100 rarefaction draws at each depth (seed 42, 10,000 records primary), and SingleM imperfect marker representation. OTUs are sequence clusters, not species. The companion dispersion test can be run with `Rscript scripts/rps3/dispersion.R /path/to/work/rps3_results`; its execution is still pending. The byte-identical downstream script and the original upstream marker search/mapping scripts are archived. This upload does not constitute a new rpS3 rerun; database checksums, input manifests and interactive index/clustering commands remain to be preserved.

## Upstream workflow (recorded commands and specifications)

ATLAS v2.18.11 assemblies (metaSPAdes v3.15.3) and original VAMB v3.0.4 bin assignments and dRep 97.5% ANI cluster membership. Use original assembly FASTAs, original final MAG FASTAs, and the original raw paired FASTQs (same reads for both references). The assembly pool contains all 19 sample assemblies, including contigs outside bins; the final MAG reference contains the 565 dereplicated genomes. Do not substitute only the cobinning reference (which excluded shorter contigs). Verify unique contig identifiers in both reference FASTAs. The exact sequence audit uses uppercase sequences and canonical SHA256 of forward/reverse-complement DNA to identify exact full-contig counterparts; distinguish physical exact MAG counterparts from other contigs in representative/redundant bins. Preserve the original exact matches, contig-to-bin/cluster mapping, and MAG lengths with their checksums.

Minimap2 2.31-r1302, single-part short-read indices for both references. Index commands:

```bash
minimap2 -x sr -I16G -t12 -d MAG_catalogue.mmi MAG_catalogue.fasta
minimap2 -x sr -I16G -t12 -d all_assemblies.mmi all_assemblies.fasta
```

For each sample and each reference, stream SAM (including unmapped records) into the original Python counter:

```bash
set -o pipefail
minimap2 -ax sr -t14 REFERENCE.mmi SAMPLE_1.fastq.gz SAMPLE_2.fastq.gz \
  | python COUNTER.py --sample SAMPLE --reference REFERENCE_NAME \
      --lookup CONTIG_TO_MAG.tsv --outdir OUTPUT_DIR
```

The recorded pilot used 12 mapper threads; production used 14. Retain primary records only (exclude secondary and supplementary), require at least 80% query aligned, and nucleotide identity 1-NM/(M+I+D+=+X) at thresholds 0.97 or 0.99. Count aligned bases using M, = and X CIGAR operations, and apply minimum MAPQ 0 or 20. Individual mates are counted, not only proper pairs. Primary analysis is 97%/MAPQ0, with all three other conditions retained as sensitivity checks. The historical ATLAS mapping inputs underwent QC; new mappings use identical raw inputs across the two references and are not an exact repetition of historical mapping.

Partition passing pooled-reference recruitment by exact MAG match, other representative-bin contig, redundant bin assigned to a recovered MAG cluster, excluded bin, or remaining assembly. Exact match takes precedence; check for conflicts between exact and cluster-based assignments. Use per-MAG lengths to divide aligned-base counts and normalize the resulting depth proxies within the MAG catalogue for each reference. Use aligned mass alone for cluster recruitment; never divide summed redundant-bin recruitment by one representative genome length. Consolidate and reconcile all four threshold outputs per sample.

The exact original upstream workstation scripts are now archived, with Git blob and SHA-256 verification, in [scripts/workstation_revision/](../scripts/workstation_revision/). See [workstation snapshot documentation](workstation_revision_reproducibility.md). Before the final archival release, preserve the remaining interactive reference-preparation commands, index/mapping logs, software versions and input manifests. No new raw-read mapping was performed during downstream verification; full upstream executable parity remains untested.

## Outputs and interpretation

Figures A–H: recruitment comparison, category partition, marker representation comparison, distance to original MAG profiles, combined primary-producer fraction, MAG124 case study, descriptive MAG/guild dissimilarity, and threshold sensitivity. All but H use ID97/MQ0. G uses the manuscript's 18-sample subset (exclude AnemPM22), H all four conditions, other panels use all 19 samples or the two egg samples in F. Source tables retain all threshold conditions and full precision.

MAPQ0 includes ambiguous primary assignments in a redundant reference. MAPQ20 is a sensitivity analysis, not an unbiased population estimator. The MAG-cluster recruitment ratio compares aggregate read counts, not matched read identities. Exact-MAG depth proxies depend on competing contigs; neither within-MAG relative abundance nor cluster-associated base mass measures community-wide cellular abundance. Guild labels assigned to redundant clusters inherit the representative MAG classification rather than independently validating every redundant bin's traits. Marker representation measures are descriptive, with different denominators, and are computed from the same samples. Reduced four-guild dissimilarity relative to 565 MAGs is descriptive; aggregation alone can produce this result. The aggregation-aware null model and assembly-wide functional/transcriptomic gene validation are separate work.

## Sample manifest

Carbonate: Bio1 Bio2 Bio3 Bio4 Bio6 Bio7 Bio8 Bio9; plastic: PM27 PM28 PM29 PM30 PM39; shark egg: EGGPM35 EGGPM36; ARMS: PBB PBT; crab: CrabPM21; anemone: AnemPM22. Bio5 and Bio10 are not in the analyzed set.

Raw reads and genome assemblies are intended for the manuscript's archival data release, linked from the final data-availability statement.
