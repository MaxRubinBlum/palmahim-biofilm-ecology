#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd "$(dirname "$0")" && pwd)
BASE=${BASE:-/media/bioinf/C_12TB/26_biofilms}
THREADS=${THREADS:-12}
OUT="$ROOT/workstation_results"
DB="$ROOT/third_party/DiSCo"
mkdir -p "$OUT/references" "$OUT/disco" "$ROOT/third_party"
for x in python perl hmmsearch git curl gzip; do command -v "$x" >/dev/null; done
if [[ ! -d "$DB/.git" ]]; then git clone https://github.com/Genome-Evolution-and-Ecology-Group-GEEG/DiSCo.git "$DB"; fi
# Preserve upstream version and exact model files used.
git -C "$DB" rev-parse HEAD > "$OUT/disco/DiSCo_commit.txt"
(cd "$DB/tool" && sha256sum DiSCo.pl DiSCo_HMMlib filter_DiSCo.pl) > "$OUT/disco/DiSCo_SHA256.txt"
hmmsearch -h > "$OUT/disco/HMMER_version.txt"
python "$ROOT/scripts/export_focal_proteomes.py" --base "$BASE" --out "$OUT/disco" | tee "$OUT/disco/export.log"
# Example reference controls and all original ORFs in Dsr-containing MAGs.
for organism in A.vinosum D.vulgaris; do
  (cd "$DB/tool" && perl DiSCo.pl -i "$DB/example_files/input/$organism.faa" -p "$organism" -n "$THREADS" -d "$OUT/disco") > "$OUT/disco/$organism.log" 2>&1
  test -s "$OUT/disco/$organism.DiSCo.filtered.txt"
done
(cd "$DB/tool" && perl DiSCo.pl -i "$OUT/disco/focal_proteins.faa" -p focal -n "$THREADS" -d "$OUT/disco" -o) > "$OUT/disco/focal.log" 2>&1
test -s "$OUT/disco/focal.DiSCo.filtered.txt"
for f in "$OUT/disco/"*.DiSCo.txt; do gzip -f "$f"; done
# Large transient ORF FASTA omitted; exact input reconstruction and candidate FASTA preserved.
rm "$OUT/disco/focal_proteins.faa"
# Published SILVA dsrAB reference data, verified with distributed checksums.
cd "$OUT/references"
URL=https://www.arb-silva.de/fileadmin/silva_databases/dsrAB
for f in dsrA.fasta.gz dsrB.fasta.gz Reference_dsrA_taxonomy_file_GTDB_r214.txt.gz Reference_dsrB_taxonomy_file_GTDB_r214.txt.gz; do
  curl --fail --location --retry 3 "$URL/$f" -o "$f"
  curl --fail --location --retry 3 "$URL/$f.md5" -o "$f.md5"
  python - "$f" <<'PY'
import sys, pathlib, hashlib, re
p=pathlib.Path(sys.argv[1]); t=pathlib.Path(str(p)+'.md5').read_text(); h=re.findall(r'\b[0-9A-Fa-f]{32}\b',t);assert len(h)==1 and hashlib.md5(p.read_bytes()).hexdigest()==h[0].lower(),p
PY
  gzip -t "$f"
done
curl --fail --location --retry 3 "$URL/README.txt" -o README.txt
sha256sum *.gz README.txt > SHA256SUMS.txt
printf 'Done. Package %s\n' "$OUT"
