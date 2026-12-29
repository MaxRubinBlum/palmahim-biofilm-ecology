#!/usr/bin/env bash

set -euo pipefail

BASE=/media/bioinf/C_12TB/26_biofilms
OUT="$BASE/revision/singlem"
ASM="$BASE/atlas/Assembly/fasta"
MAG="$BASE/atlas/genomes/genomes"

export SINGLEM_METAPACKAGE_PATH=/media/bioinf/Data/singlem/S4.3.0.GTDB_r220.metapackage_20240523.smpkg.zb

THREADS=8

mkdir -p "$OUT"/{assemblies,genomes,logs,appraisal}

# MAG catalogue

genomes=("$MAG"/MAG*.fasta)

if [[ "${#genomes[@]}" -ne 565 ]]; then
    echo "ERROR: Expected 565 MAGs, found ${#genomes[@]}"
    exit 1
fi

if [[ ! -f "$OUT/logs/MAG_catalogue.done" ]]; then

    echo "$(date) Processing 565 MAGs"

    singlem pipe \
        --genome-fasta-files "${genomes[@]}" \
        --metapackage "$SINGLEM_METAPACKAGE_PATH" \
        --threads "$THREADS" \
        --otu-table "$OUT/genomes/MAG_catalogue_otu.tsv" \
        > "$OUT/logs/MAG_catalogue.log" 2>&1

    touch "$OUT/logs/MAG_catalogue.done"

    echo "$(date) MAG catalogue completed"

fi

# Original ATLAS assemblies

for fasta in "$ASM"/*.fasta; do

    tag=$(basename "$fasta" .fasta)

    if [[ -f "$OUT/logs/assembly_${tag}.done" ]]; then
        continue
    fi

    echo "$(date) Processing assembly $tag"

    singlem pipe \
        --genome-fasta-files "$fasta" \
        --metapackage "$SINGLEM_METAPACKAGE_PATH" \
        --threads "$THREADS" \
        --otu-table "$OUT/assemblies/${tag}_otu.tsv" \
        > "$OUT/logs/assembly_${tag}.log" 2>&1

    touch "$OUT/logs/assembly_${tag}.done"

    echo "$(date) Completed assembly $tag"

done

echo "All reference analyses completed"
