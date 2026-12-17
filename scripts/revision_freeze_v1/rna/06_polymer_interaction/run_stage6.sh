#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
OUT="$HERE/results"
[[ ! -e "$OUT" ]] || { echo "Results exist: $OUT; archive before rerunning." >&2; exit 1; }
[[ -s "$REV/RNA_stage4_QC/results/strand_2.tsv" ]] || { echo "Run from revision directory; strand_2.tsv missing." >&2; exit 1; }
mkdir "$OUT"
exec > >(tee "$OUT/run.log") 2>&1
python "$HERE/integrate_stage6.py" --countfile "$REV/RNA_stage4_QC/results/strand_2.tsv" --inputs "$HERE" --out "$OUT"
(cd "$HERE" && zip -q -r "$REV/RNA_stage6_final_results.zip" results *.tsv *.tsv.gz *.py *.sh *.md)
echo "Created $REV/RNA_stage6_final_results.zip"
