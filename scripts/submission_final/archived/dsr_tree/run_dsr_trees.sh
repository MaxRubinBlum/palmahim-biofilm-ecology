#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
THREADS="${THREADS:-12}"
DISCO="${DISCO:-$HERE/../DSR_stage/third_party/DiSCo}"
RESULT="$HERE/tree_results"
mkdir -p "$RESULT"
for f in "$DISCO/tool/DiSCo.pl" "$DISCO/tool/filter_DiSCo.pl" "$DISCO/tool/DiSCo_HMMlib" "$DISCO/example_files/input/A.vinosum.faa" "$DISCO/example_files/input/D.vulgaris.faa"; do
    [[ -s "$f" ]] || { echo "Missing DiSCo resource: $f" >&2; exit 1; }
done
for prog in mafft hmmsearch perl python; do command -v "$prog" >/dev/null || { echo "Missing $prog" >&2; exit 1; }; done
IQ="$(command -v iqtree2 || command -v iqtree || true)"
[[ -n "$IQ" ]] || { echo 'IQ-TREE2 not found' >&2; exit 1; }
git -C "$DISCO" rev-parse HEAD > "$RESULT/DiSCo_commit.txt"
sha256sum "$DISCO/tool/DiSCo_HMMlib" "$DISCO/tool/DiSCo.pl" "$DISCO/tool/filter_DiSCo.pl" > "$RESULT/DiSCo_SHA256.txt"
"$IQ" --version > "$RESULT/IQTREE_version.txt"
mafft --version > "$RESULT/MAFFT_version.txt" 2>&1
python "$HERE/scripts/prepare_controls.py" "$DISCO" "$RESULT"
for sub in A B; do
    P="$RESULT/Dsr${sub}"
    cat "$HERE/inputs/Dsr${sub}_SILVA_refs.faa" "$P.controls.faa" > "$P.references.faa"
    cat "$P.references.faa" "$HERE/inputs/Dsr${sub}_queries_all.faa" > "$P.combined.faa"
    # Label reference sequences by the same published HMM tool; these labels
    # are not independent of query DiSCo calls. The experimentally known
    # control identities and the resulting tree topology are separate evidence.
    (
      cd "$DISCO/tool"
      perl DiSCo.pl -i "$P.references.faa" -p "Dsr${sub}_references" -n "$THREADS" -d "$RESULT" > "$P.reference_DiSCo.log" 2>&1
    )
    gzip -f "$RESULT/Dsr${sub}_references.DiSCo.txt"
    mafft --auto --thread "$THREADS" "$P.combined.faa" > "$P.aln.faa" 2> "$P.mafft.log"
    python "$HERE/scripts/filter_alignment.py" "$P.aln.faa" "$P.references.faa" "$P.masked.faa" "$P.occupancy.tsv"
    "$IQ" -s "$P.masked.faa" -m LG+F+G4 -nt "$THREADS" -seed 42 -alrt 1000 -bb 1000 -pre "$P" > "$P.iqtree.stdout.log" 2>&1
done
sha256sum "$HERE"/inputs/*.faa > "$RESULT/input_SHA256.txt"
echo "DsrA and DsrB trees complete."
