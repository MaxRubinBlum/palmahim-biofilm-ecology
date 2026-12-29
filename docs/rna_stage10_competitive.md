# Stage 10 — controlled competitive RNA recruitment (2026-12-15)

Continues [stage 8–9](rna_stage8_9_results.md). User accepted four supplementary figures. Main Figures 6–7 and four supplementary figures are frozen as working artwork, pending reference-bias sensitivity results. No actual mapping performed in this stage's preparation.

External runnable archive: RNA_competitive_stage10.zip, SHA256 b91f7d3132bcc06ec9118c437e7a9d2fca8b9216bf0091c22411bd34fc89084c. Contains preflight, reference builder, paired SAM filter, count comparison, run script, source archive hashes, 86,032 unique CDS with frozen counts from RNA freeze/stage7b/stage8, 70,743 unique figure/marker/MAG/gene memberships and frozen 565-MAG TPM reference. Source overlaps agree exactly in CDS coordinates and counts; all membership genes found. Python/Bash syntax and synthetic reference (565 toy MAGs/19 toy assemblies), exact reverse-complement copy removal, pair partition, count normalization and baseline failure tests passed. No actual Bowtie2/featureCounts runs performed here.

## Design

Use original paired RNA FASTQs for PT9/PT10/PM39, not DNA reads or inferred filenames. Preflight recovers candidate exact paths from original filtered BAM @PG, leaves unresolved paths blank; inspect original mapping commands and sample/reference manifests. Defaults point to previously built DNA MAG catalogue, all_assemblies.fasta and contig_mapping/assembly_contig_mapping.tsv.gz. Prefer original RNA Bowtie2 index inspected as FASTA if available. MAG IDs/lengths and order must reconcile with original BAM SQ dictionary; assembly IDs/lengths and 19 samples must reconcile with assembly metadata. Original sequence identity should be checked independently; dictionary parity alone is insufficient.

Controlled arms: original MAG catalogue and MAG-plus-assembly union retaining all original MAG contigs plus every nonidentical contig of 19 assemblies. Exact full-length forward or reverse-complement assembly counterparts of MAG contigs omitted by canonical SHA256 to prevent artificial duplicate competition. Duplicate MAG sequences and duplicate non-MAG assembly sequences retained. Extra contigs prefixed ASM__, with original recovery category. Report exact copies omitted, MAG contigs without exact counterpart, additional contig counts/bases; this is not a literal unmodified assembly-only reference. No projection of nonidentical CDS onto MAGs.

Both arms Bowtie2 --very-sensitive default paired parameters, --reorder, same read inputs and per-record proper mapped MAPQ>=20 filter. Check original Bowtie2 version where recorded. Separate strict pair-level recruitment metrics (both primary mates concordant on same contig, MAPQ0 and both MAPQ>=20) partition MAG and additional assembly categories. featureCounts BAM retains historical per-record filter, so the pair-level metric is distinct from the historical counting rule. Frozen SAF SHA256 a5680af9905a4dbaf6639a9c360dcc280c331d722447e1aa2fab63fe30fdc9a1; frozen strand_2.tsv SHA256 552e4275c812f30ec9462cba6c0a3a4c63674e5909c0e8dc72c718e84061bf89; featureCounts v1.6.2 -p -B -C -s 2 -F SAF. Baseline requires exact CDS IDs/coordinates/order and counts for all 1,954,679 CDS; if fails, stop and return baseline review archive. Compare input pair counts across arms. Preserve source hashes, reference hashes, logs, pair counts and gene summaries; large BAMs/indexes/FASTA/full counts stay local.

Both TPM denominators include only original MAG CDS. Thus compare MAG-relative transcription and marker detection (>=5 fragments), not whole-community RNA TPM; no functional annotation of non-MAG transcripts or inference of read-specific reassignment from aggregate counts. No habitat differential expression.

## Run from revision root

```bash
conda activate rps3
unzip RNA_competitive_stage10.zip
bash RNA_competitive_stage10/run_stage10.sh preflight
# inspect samples.tsv, references.tsv and preflight/original_mapping_commands.tsv; resolve paths and flags
bash RNA_competitive_stage10/run_stage10.sh run
```

Return RNA_competitive_stage10_results.tar.gz or RNA_competitive_stage10_baseline_review.tar.gz. If preflight unresolved return manifest TSVs and original_mapping_commands.tsv. No existing results overwritten. Actual input paths, index builds and baseline parity remain unverified. Documentation committed, code in external archive pending source synchronization. After results, evaluate MAG124/major methanotrophs, overall recruitment and retention of marker expression before changing figures. Nar/Nxr classification, final supplements and manuscript/reviewer response remain pending. Keep PR draft.
