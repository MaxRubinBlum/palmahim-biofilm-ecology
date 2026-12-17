#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
python "$HERE/extract_Nar.py" "$@"
tar -czf MAG124_Nar_followup_results.tar.gz -C "$HERE" results
