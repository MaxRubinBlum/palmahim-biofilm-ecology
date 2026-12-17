#!/usr/bin/env bash

set -euo pipefail

BASE=/media/bioinf/C_12TB/26_biofilms
OUT="$BASE/revision/competitive_mapping"
READS="$BASE/revision/reads"

THREADS="${THREADS:-12}"

mkdir -p "$OUT"/{counts,logs}

# Validate required inputs before launching mapping.

for file in \
    "$OUT/reference/MAG_catalogue.mmi" \
    "$OUT/reference/all_assemblies.mmi" \
    "$OUT/reference/MAG_contig2MAG.tsv" \
    "$OUT/reference/assembly_contig2MAG.tsv" \
    "$OUT/reference/MAG_lengths.tsv" \
    "$BASE/revision/scripts/count_competitive_mapping.py"
do
    if [[ ! -s "$file" ]]; then
        echo "ERROR: Missing or empty input: $file" >&2
        exit 1
    fi
done

for sample in "$@"; do

    R1="$READS/${sample}_1.fastq.gz"
    R2="$READS/${sample}_2.fastq.gz"

    [[ -s "$R1" ]]
    [[ -s "$R2" ]]

    for ref in MAG_catalogue all_assemblies; do

        tag="${sample}_${ref}"

        if [[ -f "$OUT/counts/${tag}.done" ]]; then
            echo "Skipping completed job: $tag"
            continue
        fi

        if [[ "$ref" == "MAG_catalogue" ]]; then
            lookup="$OUT/reference/MAG_contig2MAG.tsv"
        else
            lookup="$OUT/reference/assembly_contig2MAG.tsv"
        fi

        echo "$(date) Starting $tag"

        minimap2 -ax sr \
            -t "$THREADS" \
            "$OUT/reference/${ref}.mmi" \
            "$R1" "$R2" \
            2> "$OUT/logs/${tag}_mapping.log" \
        | python "$BASE/revision/scripts/count_competitive_mapping.py" \
            --sample "$sample" \
            --reference "$ref" \
            --lookup "$lookup" \
            --outdir "$OUT/counts" \
            > "$OUT/logs/${tag}_counting.log" 2>&1

        touch "$OUT/counts/${tag}.done"

        echo "$(date) Completed $tag"

    done

done
