#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
OUT="$HERE/results"
[[ ! -e "$OUT" ]] || { echo "Results exist: $OUT. Rename before rerunning." >&2; exit 1; }
(cd "$HERE" && sha256sum -c package_SHA256.txt)
python "$HERE/extract_respiration.py" --revision "$REV" "$@"
(cd "$HERE" && tar -czf "$REV/RNA_respiration_stage7_results.tar.gz" results marker_panel.tsv respiratory_registry.tsv displayed_populations.tsv genomic_marker_counts_displayed.tsv genomic_marker_counts_all.tsv KO_source_SHA256.txt package_SHA256.txt README.md *.py run_stage7.sh)
echo "Upload $REV/RNA_respiration_stage7_results.tar.gz"
