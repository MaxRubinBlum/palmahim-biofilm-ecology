#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
RNA="$REV/Metatranscriptomics"
PRIOR="$REV/RNA_sulfur_carbon_stage3a"
OUT="$HERE/results"
if [[ -e "$OUT" ]]; then echo "Results already exist: $OUT. Rename incomplete output before rerunning." >&2; exit 1; fi
[[ -s "$PRIOR/results/crosswalk.tsv" && -s "$RNA/counts/all_MAGs_RNA_counts.tsv" && -s "$REV/../methylo/pmmo/all_MAGs.faa" ]]
mkdir "$OUT"
exec > >(tee "$OUT/run.log") 2>&1
python "$HERE/prepare_stage3b.py" --revision "$REV" --stage "$HERE" --prior "$PRIOR" --out "$OUT"
cp "$PRIOR/results/PRK_unresolved.tsv" "$OUT/"
python "$HERE/match_curated_C1.py" --faa "$REV/../methylo/pmmo/all_MAGs.faa" --contigs "$RNA/reference_contigs.tsv" --registry "$OUT/registry_new_ready.tsv" --out "$OUT/crosswalk_new.tsv"
python "$HERE/combine_crosswalks.py" --prior "$PRIOR" --out "$OUT"
python "$HERE/integrate_stage3b.py" --stage "$HERE" --rna-root "$RNA" --out "$OUT"
python "$HERE/audit_stage3b.py" --stage "$HERE" --prior "$PRIOR" --out "$OUT"
(cd "$HERE" && zip -q -r "$REV/RNA_sulfur_carbon_stage3b_results.zip" results *.py *.tsv README.md run_stage3b.sh)
echo "Created $REV/RNA_sulfur_carbon_stage3b_results.zip"
