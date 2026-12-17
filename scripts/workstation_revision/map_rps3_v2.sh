#!/usr/bin/env bash

set -euo pipefail

BASE=/media/bioinf/C_12TB/26_biofilms
OUT="$BASE/revision/rps3"
READS="$BASE/revision/reads"

cd "$OUT"

for tag in "$@"; do

    for mate in 1 2; do

        prefix="mapping/counts_eq/${tag}_R${mate}"

        if [[ -f "${prefix}.done" ]]; then
            echo "Already completed: ${tag}_R${mate}"
            continue
        fi

        [[ -s "$READS/${tag}_${mate}.fastq.gz" ]]

        echo "$(date) Processing ${tag}_R${mate}"

        bowtie2 \
            -x mapping/ref/rpS3_all_variants \
            -U "$READS/${tag}_${mate}.fastq.gz" \
            --end-to-end \
            --very-sensitive \
            --ignore-quals \
            --score-min L,0,-0.24 \
            -a \
            --no-unal \
            --reorder \
            -p 12 \
            2> "mapping/logs_eq/${tag}_R${mate}.log" \
        | python "$BASE/revision/scripts/count_rps3_reads_v2.py" \
            clusters/rpS3_99_cluster.tsv \
            "$prefix"

        touch "${prefix}.done"

        echo "$(date) Completed ${tag}_R${mate}"

    done

done
