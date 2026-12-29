#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
OUT="$ROOT/rubisco_tree_results"
mkdir -p "$OUT"
python "$ROOT/scripts/prepare_references.py" --out "$OUT"
cat "$OUT/reference_panel.faa" "$ROOT/results/Rubisco_queries.faa" > "$OUT/combined.faa"
mafft --auto --thread "${THREADS:-12}" "$OUT/combined.faa" > "$OUT/combined.aln.faa" 2> "$OUT/mafft.log"
python "$ROOT/scripts/mask_alignment.py" "$OUT/combined.aln.faa" "$OUT/combined.masked.faa" "$OUT/occupancy.tsv"
IQ=$(command -v iqtree2 || command -v iqtree)
"$IQ" -s "$OUT/combined.masked.faa" -m LG+F+G4 -alrt 1000 -B 1000 -T "${THREADS:-12}" -seed 42 -pre "$OUT/Rubisco" > "$OUT/iqtree.stdout.log" 2>&1
sha256sum "$ROOT/results/Rubisco_queries.faa" "$OUT/reference_panel.faa" "$OUT/combined.masked.faa" > "$OUT/inputs_SHA256.txt"
