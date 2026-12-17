#!/usr/bin/env bash

set -euo pipefail

BASE=/media/bioinf/C_12TB/26_biofilms
ASM="$BASE/atlas/Assembly/fasta"
OUT="$BASE/revision/rps3"

mkdir -p "$OUT"/{genes,hits,logs,markers}

# Locate HMM files
declare -A MODELS

for domain in Bacteria Archaea Eukaryotes; do

    MODELS[$domain]=$(find "$OUT/hmm" \
        -name "${domain}_90_trimmed.hmm" \
        -print -quit)

    if [[ ! -s "${MODELS[$domain]}" ]]; then
        echo "Missing HMM: $domain"
        exit 1
    fi

    echo "$domain: ${MODELS[$domain]}"

done

# Process complete metagenome assemblies
for fasta in "$ASM"/*.fasta; do

    tag=$(basename "$fasta" .fasta)

    echo "$(date) Processing $tag"

    # Gene prediction
    if [[ ! -f "$OUT/logs/${tag}_prodigal.done" ]]; then

        prodigal \
            -i "$fasta" \
            -a "$OUT/genes/${tag}.faa" \
            -d "$OUT/genes/${tag}.fna" \
            -o "$OUT/genes/${tag}.gff" \
            -f gff \
            -p meta \
            -m \
            > "$OUT/logs/${tag}_prodigal.log" 2>&1

        touch "$OUT/logs/${tag}_prodigal.done"

    fi

    # Search domain-specific rpS3 HMMs
    for domain in Bacteria Archaea Eukaryotes; do

        prefix="$OUT/hits/${tag}_${domain}"

        if [[ -f "$prefix.done" ]]; then
            continue
        fi

        hmmsearch \
            --cpu 4 \
            --noali \
            -E 1e-5 \
            --domE 1e-5 \
            --tblout "$prefix.tbl" \
            --domtblout "$prefix.domtbl" \
            "${MODELS[$domain]}" \
            "$OUT/genes/${tag}.faa" \
            > "$OUT/logs/${tag}_${domain}_hmmsearch.log" 2>&1

        touch "$prefix.done"

    done

    echo "$(date) Completed $tag"

done

echo "All assemblies completed"

