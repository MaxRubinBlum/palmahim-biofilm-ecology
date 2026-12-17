#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
RNA="$REV/Metatranscriptomics"
OUT="$HERE/results"
[[ ! -e "$OUT" ]] || { echo "Results exist: $OUT; archive before rerunning." >&2; exit 1; }
cd "$RNA"
for f in annotation/all_MAGs_CDS.saf counts/all_MAGs_RNA_counts.tsv filtered/{PT9,PT10,PM39}.bam; do [[ -s "$f" ]] || { echo "Missing $f" >&2; exit 1; }; done
command -v featureCounts >/dev/null
mkdir -p "$OUT"
featureCounts -v > "$OUT/featureCounts_version.txt" 2>&1
head -n 2 counts/all_MAGs_RNA_counts.tsv > "$OUT/original_count_header.txt"
sha256sum counts/all_MAGs_RNA_counts.tsv annotation/all_MAGs_CDS.saf > "$OUT/input_SHA256.txt"
# Retain original v1.6.2 counting semantics: -p -B -C and SAF; change only -s.
# Abort on different version rather than silently compare different counting behavior.
if ! grep -Eq 'v1\.6\.2([^0-9]|$)' "$OUT/featureCounts_version.txt"; then
  echo 'Original counts used featureCounts v1.6.2; current version differs. Stop and inspect.' >&2
  exit 1
fi
for s in 1 2; do
  featureCounts -T "${THREADS:-24}" -p -B -C -s "$s" -F SAF \
    -a annotation/all_MAGs_CDS.saf -o "$OUT/strand_${s}.tsv" \
    filtered/PT9.bam filtered/PT10.bam filtered/PM39.bam \
    > "$OUT/strand_${s}.log" 2>&1
done
python "$HERE/summarize_QC.py" --original counts/all_MAGs_RNA_counts.tsv --out "$OUT" | tee "$OUT/QC.log"
(cd "$HERE" && zip -q "$REV/RNA_stage4_QC_results.zip" results/*.log results/*.txt results/*.summary results/QC_*.tsv README.md run_QC.sh summarize_QC.py)
echo "Created $REV/RNA_stage4_QC_results.zip (full stranded matrices retained on server)."
