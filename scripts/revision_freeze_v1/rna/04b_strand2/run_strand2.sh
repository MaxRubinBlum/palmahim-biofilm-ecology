#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
OLD="$REV/RNA_sulfur_carbon_stage3b"
QC="$REV/RNA_stage4_QC/results"
OUT="$HERE/results"
[[ ! -e "$OUT" ]] || { echo "Results exist: $OUT; archive before rerunning." >&2; exit 1; }
[[ -s "$QC/strand_2.tsv" ]]
(cd "$OLD" && sha256sum -c "$HERE/stage3b_SHA256.txt")
mkdir "$OUT"
exec > >(tee "$OUT/run.log") 2>&1
cp "$OLD/results/"{registry.tsv,crosswalk.tsv,PRK_unresolved.tsv} "$OUT/"
python "$HERE/integrate_strand2.py" --stage "$OLD" --rna-root "$REV/Metatranscriptomics" --countfile "$QC/strand_2.tsv" --out "$OUT"
python "$HERE/audit_strand2.py" --stage "$OLD" --prior "$OLD" --out "$OUT"
python "$HERE/summarize_C1.py" "$OUT"
(cd "$HERE" && zip -q -r "$REV/RNA_stage4b_strand2_results.zip" results *.py *.sh *.txt README.md)
echo "Created $REV/RNA_stage4b_strand2_results.zip"
