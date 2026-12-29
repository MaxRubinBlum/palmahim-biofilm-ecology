# Sampling-object inventory and marker dissimilarities
Reviewer 2, major comment 3 (revision, 27 December 2026).

Sample grouping was confirmed by the authors: eight carbonate subsamples from one piece; five plastic subsamples from one large piece; opposite sides of one ARMS plate; two distinct shark egg capsules; one crab carapace; one reference anemone. The object IDs in this file are bookkeeping labels, not field specimen identifiers.

The 18 biofilm metagenomes represent six sampled objects. The anemone is a separate reference, giving 19 metagenomic profiles. Most categories have one sampled object, precluding substrate-level hypothesis tests based on exchangeability of samples. Neither individual samples nor their pairwise distances are independent replicates of a substrate category.

The distances are untransformed Bray–Curtis distances from archived SingleM mean marker-specific and assembly-derived rpS3 matrices; no sequences were reprocessed. The square root used for descriptive ordination is **not** applied here. Results are descriptive (no significance tests).

Run:
```bash
python analyze_marker_distances.py --singlem 'SingleM_Fig2_revision(1).zip' --rps3 'rpS3_revision(1).zip' --out .
```
The script requires only Python 3 and the two archived analysis packages; the precise members used are in the script. The inventory and both output tables are included for inspection. The two egg profiles come from different objects; the ARMS pair comes from the same plate.
