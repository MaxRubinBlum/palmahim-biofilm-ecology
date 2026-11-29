#!/usr/bin/env bash

set -euo pipefail

BASE=/media/bioinf/C_12TB/26_biofilms
OUT="$BASE/revision/competitive_mapping"
READS="$BASE/revision/reads"
SCRIPTS="$BASE/revision/scripts"

THREADS="${THREADS:-12}"

mkdir -p "$OUT"/{counts,counts_v2,logs,summary}

for sample in "$@"; do

    R1="$READS/${sample}_1.fastq.gz"
    R2="$READS/${sample}_2.fastq.gz"

    [[ -s "$R1" ]]
    [[ -s "$R2" ]]

    for ref in MAG_catalogue all_assemblies; do

        tag="${sample}_${ref}"

        if [[ "$ref" == "MAG_catalogue" ]]; then

            counter="$SCRIPTS/count_competitive_mapping.py"
            dest="$OUT/counts"
            lookup="$OUT/reference/MAG_contig2MAG.tsv"

        else

            counter="$SCRIPTS/count_competitive_mapping_v2.py"
            dest="$OUT/counts_v2"
            lookup="$OUT/reference/assembly_contig2MAG.tsv"

        fi

        if [[ -f "$dest/${tag}.done" ]]; then
            echo "Skipping completed mapping: $tag"
            continue
        fi

        [[ -s "$counter" ]]
        [[ -s "$lookup" ]]
        [[ -s "$OUT/reference/${ref}.mmi" ]]

        echo "$(date) Starting $tag"

        minimap2 -ax sr \
            -t "$THREADS" \
            "$OUT/reference/${ref}.mmi" \
            "$R1" "$R2" \
            2> "$OUT/logs/${tag}_production_mapping.log" \
        | python "$counter" \
            --sample "$sample" \
            --reference "$ref" \
            --lookup "$lookup" \
            --outdir "$dest" \
            > "$OUT/logs/${tag}_production_counting.log" 2>&1

        touch "$dest/${tag}.done"

        echo "$(date) Completed $tag"

    done

    python "$SCRIPTS/analyze_competitive_clusters.py" \
        "$sample" \
        > "$OUT/logs/${sample}_cluster_analysis.log" 2>&1

    touch "$OUT/summary/${sample}.done"

    echo "$(date) Completed cluster analysis: $sample"

done
