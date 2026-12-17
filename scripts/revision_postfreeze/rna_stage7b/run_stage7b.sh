#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
(cd "$HERE" && sha256sum -c package_SHA256.txt)
python "$HERE/extract_stage7b.py" --revision "$REV" "$@"
(cd "$HERE" && tar -czf "$REV/RNA_respiration_stage7b_results.tar.gz" results *.tsv *.txt *.py README.md run_stage7b.sh)
echo "Upload $REV/RNA_respiration_stage7b_results.tar.gz"
