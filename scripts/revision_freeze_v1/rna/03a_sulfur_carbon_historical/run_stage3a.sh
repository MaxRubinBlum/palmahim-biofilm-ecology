#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
RNA="$REV/Metatranscriptomics"
OUT="$HERE/results"
if [[ -e "$OUT" ]]; then echo "Results already exist: $OUT. Rename the previous results directory before rerunning." >&2; exit 1; fi
mkdir "$OUT"
exec > >(tee "$OUT/run.log") 2>&1
[[ -s "$RNA/counts/all_MAGs_RNA_counts.tsv" ]]
[[ -s "$REV/../methylo/pmmo/all_MAGs.faa" ]]
python "$HERE/collect_final_evidence.py" --revision "$REV" --out "$OUT/final_evidence"
if python "$HERE/extend_prk.py" --revision "$REV" --stage "$HERE" --out "$OUT"; then
    echo 'PRK source audit passed (check PRK_unresolved.tsv).'
else
    echo 'PRK source audit failed; using only independently verified seed. CBB core not evaluable in this run.'
    cp "$HERE/seed_registry.tsv" "$OUT/registry.tsv"
    echo 'PRK source audit failed; see run.log' > "$OUT/PRK_source_failed.txt"
fi
python "$HERE/match_curated_C1.py" --faa "$REV/../methylo/pmmo/all_MAGs.faa" --contigs "$RNA/reference_contigs.tsv" --registry "$OUT/registry.tsv" --out "$OUT/crosswalk.tsv"
python "$HERE/integrate_stage3a.py" --stage "$HERE" --rna-root "$RNA" --out "$OUT"
# Archive from outside results so that no recursive inclusion can occur.
(cd "$HERE" && zip -q -r "$REV/RNA_sulfur_carbon_stage3a_results.zip" results seed_registry.tsv MAG_traits_reference.tsv C1_curated_gene_expression_reference.tsv *.py run_stage3a.sh README.md)
echo "Created $REV/RNA_sulfur_carbon_stage3a_results.zip"
