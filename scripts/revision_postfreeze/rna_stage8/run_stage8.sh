#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
(cd "$HERE" && sha256sum -c package_SHA256.txt)
python "$HERE/extract_stage8.py" --revision "$REV" "$@"
(cd "$HERE" && tar -czf "$REV/RNA_transport_stage8_results.tar.gz" results source *.tsv *.txt *.py README.md run_stage8.sh)
echo "Upload $REV/RNA_transport_stage8_results.tar.gz"
