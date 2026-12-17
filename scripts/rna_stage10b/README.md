# Stage 10b: focused matched-read competition audit

**Purpose:** resolve the large decrease in confident MAG RNA assignments in Stage 10 for the revision, not initiate a new whole-community RNA analysis. Preserve existing mapping/counts/figures and use the existing reference indexes. Do not change the reference, the MAPQ filter, or the RNA count matrix.

## Run on the workstation

From the same revision directory as Stage 10, after activating the original environment:

```bash
cd /media/bioinf/C_12TB/26_biofilms/revision
conda activate rps3
export PATH="$HOME/bin/bowtie2-2.4.5-linux-x86_64:$PATH"
unzip RNA_competitive_stage10b.zip
bash RNA_competitive_stage10b/run_stage10b.sh
```

Requires Python 3, samtools 1.25 (as used in Stage 10), Bowtie2 **2.4.5** and existing Stage 10 results and indexes under `RNA_competitive_stage10/`. Optional BLAST+ `blastn` allows a targeted CDS sequence check (if absent, read-pair diagnosis still runs). No new index, database, full remap or full-assembly annotation. `THREADS=16` default; set `THREADS=24` if desired. Existing output or archive is never overwritten. Return **RNA_competitive_stage10b_results.tar.gz** only. Raw reconstructed reads and SAM records stay in the workstation output's `work/` directory. If the run stops, return its error message.

## Design

Stage 10 baseline full-matrix parity is required. Actual Stage 10 marker membership and target comparison selected 26 PT9, 27 PT10 and 25 PM39 sample–CDS combinations. Includes top two target CDS in the four priority MAGs (MAG124, MAG034, MAG054, MAG100) and top three baseline MAGs in each library where detected; up to two top baseline-expressed representatives from different MAGs per marker category (PmoA, PmoBC, XoxF5, DsrAB, other sulfur oxidation, separate NarG and Nap, carbon fixation, denitrification, T4aP/T2SS); and up to three high-retention controls (baseline >=20 fragments, at least 50% competitive count retention). Baseline expression >=5 fragments for selection. This is a targeted, deliberately nonrandom gene panel, not a representative estimate of all community RNA.

Select up to 30 baseline read pairs per sample–CDS using deterministic QNAME hash sampling of primary, proper, MAPQ20 read1 alignments wholly contained in the annotated CDS and antisense to the gene (strand-2 protocol). This may miss short CDS or pairs overlapping only by read2; report eligible read1 and sampled names, not featureCounts assignment. Recover complete both-mate sequences and qualities from the original end-to-end baseline BAM (reverse-complement reverse aligned sequences, reverse quality order, reject hard clips). Deduplicate names across genes, require both mates proper/mapped and Q20 in the original BAM, require >=90% recovery. The 78 combinations imply at most 2,340 distinct pairs across libraries, fewer if overlap or low counts.

Replay each sampled pair against the existing Stage 10 MAG-only index with the same Bowtie2 version and default --very-sensitive settings. Require matching original contig, mate starts, orientations, CIGARs, per-mate AS and both MAPQ>=20 for >=95% of recovered pairs per library; exclude failed individual replays and report denominators. If the gate fails, stop. Re-align the same pairs against the expanded index under default alignment reporting and separately with -k 10 to observe alternative concordant alignments. Compute pair score as AS + YS for read1 (equivalent to the sum of mate scores). For default, report placement and both-mate Q20. For -k, use alignment scores, not MAPQ. Both default and -k results contribute to observed equal/better competitors. -k mode is nonexhaustive and might not report all or highest-scoring alternatives; absence of an observed competitor is NOT proof of uniqueness. A pair with any better assembly hit is classified as better, otherwise equal if any equal assembly hit. Report other-MAG alternatives and reached-k counts independently. Gene rows can share selected pairs; sample QC counts each pair once across genes.

Optional targeted megablast: for each selected gene, choose up to five assembly contigs with strongest observed equal/better pair support pooled across libraries (ties by contig ID). Extract CDS and those contigs from the existing combined FASTA, then query each CDS versus its chosen sequences. Report highest-bit-score single HSP identity and query coverage, and whether subject coordinates overlap the envelope of observed read1 positions for that gene and contig in any library. The envelope is not exact locus proof. Near-identical CDS means >=99% identity, >=95% query coverage and envelope overlap; close full CDS means >=95% identity and >=90% query coverage with overlap. A partial or missing megablast HSP does not establish a distinct source; no HSP chaining or whole-genome ANI. Assembly labels are provenance, not taxonomic assignments. BLAST is omitted if not installed. No sequence content leaves the workstation.

## Outputs

- `audit/selected_genes.tsv`: exact gene selections, counts and markers;
- `audit/sample_replay_qc.tsv`: deduplicated pairs, recovery, replay, Q20 original MAG and observed alternatives;
- `audit/gene_read_audit.tsv`: per-CDS replay and diagnostic breakdown;
- `audit/observed_assembly_competitors.tsv`: contig-level observed equal/better alternatives, status and assembly sample from the Stage 10 metadata; one pair counts once for each competing contig;
- `audit/CDS_overlap.tsv`, `sequence_check_status.txt`: optional near-full CDS evidence;
- logs, versions, parameters, source and checksum manifest.

## Revision decision

1. Frequent equal-score assembly alternatives and near-identical CDS provide evidence for redundant/strain-similar sequence competition, not proof of independent populations or unique MAG attribution.
2. Frequent higher-scoring assembly alternatives identify cases where MAG-only recruitment used a lower-scoring placement than an observed competitor. Retain explicitly reference-conditional interpretation; do not assign all ambiguous reads back to MAGs.
3. Neither scenario estimates fraction of whole-community transcription; MAG-only TPM remains conditional on assigned gene counts.
4. If key markers have defensible family-level evidence, keep the genome-based functional narrative and express RNA evidence at that supported resolution. If evidence does not support strain-level assignment, qualify or simplify figures and manuscript. No further computational expansion unless the results require it.

Source: Bowtie2 manual (https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml), alignment reporting and AS/YS definitions. Stage 10 archive SHA256 2fa0618f638f600df895b4f61ca14acb0017b70151db68c4feb18ec66018eaa4. Tested selection on actual Stage 10 exported audit and original membership. Five synthetic tests for sampling, reverse read recovery, replay gate, score classification, SAM parsing and overlap. External executables and workstation BAMs/indexes not available in development environment, so actual remapping and megablast still require workstation run.
