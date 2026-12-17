#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
REV="$(pwd -P)"
STAGE="${STAGE10_DIR:-$REV/RNA_competitive_stage10}"
OUT="${STAGE10B_OUT:-$REV/RNA_competitive_stage10b_results}"
ARCHIVE="$REV/RNA_competitive_stage10b_results.tar.gz"
[[ ! -e "$ARCHIVE" ]] || { echo "Existing archive: $ARCHIVE; move it before rerunning." >&2; exit 1; }
(cd "$HERE" && sha256sum -c package_SHA256.txt)
python "$HERE/test_audit.py"
python "$HERE/audit_read_competition.py" --stage10 "$STAGE" --out "$OUT" --threads "${THREADS:-16}" --pairs-per-gene "${PAIRS_PER_GENE:-30}" --k "${K_ALIGNMENTS:-10}"
# Return only audit tables, tool logs and exact analysis source. No reads or SAMs.
(cd "$OUT" && tar -czf "$ARCHIVE" audit ./*.log -C "$HERE" audit_read_competition.py test_audit.py run_stage10b.sh README.md package_SHA256.txt)
echo "Return $ARCHIVE"
