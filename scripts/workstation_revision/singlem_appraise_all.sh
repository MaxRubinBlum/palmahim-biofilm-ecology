#!/usr/bin/env bash

set -euo pipefail

BASE=/media/bioinf/C_12TB/26_biofilms
OUT="$BASE/revision/singlem"

export SINGLEM_METAPACKAGE_PATH=/media/bioinf/Data/singlem/S4.3.0.GTDB_r220.metapackage_20240523.smpkg.zb

reads=("$OUT"/otu/*_otu.tsv)
assemblies=("$OUT"/assemblies/*_otu.tsv)
genomes="$OUT/genomes/MAG_catalogue_otu.tsv"

[[ "${#reads[@]}" -eq 19 ]]
[[ "${#assemblies[@]}" -eq 19 ]]
[[ -s "$genomes" ]]

for mode in exact imperfect; do

    args=()

    if [[ "$mode" == "imperfect" ]]; then
        args=(--imperfect --sequence-identity 0.9666666666666667)
    fi

    # --------------------------------------------------
    # 1. MAG catalogue
    # --------------------------------------------------

    dest="$OUT/appraisal/$mode/MAGs"
    mkdir -p "$dest"

    if [[ ! -f "$dest/.done" ]]; then

        echo "$(date) $mode MAG appraisal"

        singlem appraise \
            --metapackage "$SINGLEM_METAPACKAGE_PATH" \
            --metagenome-otu-tables "${reads[@]}" \
            --genome-otu-tables "$genomes" \
            "${args[@]}" \
            --output-binned-otu-table "$dest/binned.tsv" \
            --output-unaccounted-for-otu-table "$dest/unaccounted.tsv" \
            > "$dest/summary.tsv" \
            2> "$dest/appraise.log"

        touch "$dest/.done"

    fi

    # --------------------------------------------------
    # 2. Pooled assemblies and MAG catalogue
    # --------------------------------------------------

    dest="$OUT/appraisal/$mode/pooled"
    mkdir -p "$dest"

    if [[ ! -f "$dest/.done" ]]; then

        echo "$(date) $mode pooled assembly appraisal"

        singlem appraise \
            --metapackage "$SINGLEM_METAPACKAGE_PATH" \
            --metagenome-otu-tables "${reads[@]}" \
            --genome-otu-tables "$genomes" \
            --assembly-otu-tables "${assemblies[@]}" \
            "${args[@]}" \
            --output-binned-otu-table "$dest/binned.tsv" \
            --output-assembled-otu-table "$dest/assembled.tsv" \
            --output-unbinned-otu-table "$dest/unbinned.tsv" \
            --output-unaccounted-for-otu-table "$dest/unaccounted.tsv" \
            > "$dest/summary.tsv" \
            2> "$dest/appraise.log"

        touch "$dest/.done"

    fi

    # --------------------------------------------------
    # 3. Individual assembly recovery
    # --------------------------------------------------

    for file in "${reads[@]}"; do

        tag=$(basename "$file" _otu.tsv)

        dest="$OUT/appraisal/$mode/individual/$tag"
        mkdir -p "$dest"

        if [[ -f "$dest/.done" ]]; then
            continue
        fi

        echo "$(date) $mode individual appraisal: $tag"

        singlem appraise \
            --metapackage "$SINGLEM_METAPACKAGE_PATH" \
            --metagenome-otu-tables "$file" \
            --assembly-otu-tables "$OUT/assemblies/${tag}_otu.tsv" \
            "${args[@]}" \
            --output-assembled-otu-table "$dest/assembled.tsv" \
            --output-unaccounted-for-otu-table "$dest/unaccounted.tsv" \
            > "$dest/summary.tsv" \
            2> "$dest/appraise.log"

        touch "$dest/.done"

    done

done

echo "$(date) All appraisal analyses completed"

