#!/usr/bin/env bash
set -euo pipefail
REV="$(pwd -P)"
HERE="$(cd "$(dirname "$0")" && pwd -P)"
RNA="$REV/Metatranscriptomics"
OUT="$HERE/results"
REF="$HERE/reference"
THREADS="${THREADS:-24}"
SORT_THREADS="${SORT_THREADS:-8}"
SAF="$RNA/annotation/all_MAGs_CDS.saf"
FROZEN="$REV/RNA_stage4_QC/results/strand_2.tsv"
MODE="${1:-preflight}"
for t in python samtools bowtie2 bowtie2-build featureCounts; do command -v "$t" >/dev/null || { echo "Missing $t in active environment" >&2; exit 1; }; done
if [[ "$MODE" == preflight ]]; then
    python "$HERE/preflight.py"
    exit 0
fi
[[ "$MODE" == run ]] || { echo 'Use preflight or run'; exit 1; }
[[ -s "$HERE/samples.tsv" && -s "$HERE/references.tsv" && -s "$HERE/preflight/original_reference_dictionary.tsv" ]] || { echo 'Run preflight first.'; exit 1; }
[[ ! -e "$OUT" && ! -e "$REF" ]] || { echo 'Existing results/reference directories; archive or rename before another run. Do not overwrite.' >&2; exit 1; }
(cd "$HERE" && sha256sum -c package_SHA256.txt)
printf '%s  %s\n' 'a5680af9905a4dbaf6639a9c360dcc280c331d722447e1aa2fab63fe30fdc9a1' "$SAF" '552e4275c812f30ec9462cba6c0a3a4c63674e5909c0e8dc72c718e84061bf89' "$FROZEN" | sha256sum -c -
# Require exact historical featureCounts version, not a modern change in -p semantics.
featureCounts -v 2>&1 | grep -Eq 'v1\.6\.2([^0-9]|$)' || { echo 'Need featureCounts v1.6.2, as in stage 4.'; exit 1; }
python - "$HERE" <<'PY'
import csv,sys,pathlib,subprocess,re,shlex
h=pathlib.Path(sys.argv[1]);p=h/'samples.tsv';rows=list(csv.DictReader(p.open(),delimiter='\t'));assert [r['sample'] for r in rows]==['PT9','PT10','PM39']
files=[]
for r in rows:
    a=r['R1'].split(',');b=r['R2'].split(',');assert len(a)==len(b) and all(x and pathlib.Path(x).is_absolute() and pathlib.Path(x).is_file() for x in a+b),r
    files.extend(str(pathlib.Path(x).resolve()) for x in a+b)
assert len(files)==len(set(files)), 'A read input is reused; inspect sample manifest'
refs=dict((r['key'],r['path']) for r in csv.DictReader((h/'references.tsv').open(),delimiter='\t'))
assert set(refs)=={'MAG_fasta','assembly_fasta','assembly_metadata'} and all(pathlib.Path(x).is_file() for x in refs.values()),refs
# Verify Bowtie2 version when recoverable from original BAM header.
current=subprocess.check_output(['bowtie2','--version'],text=True).splitlines()[0]
ver=re.search(r'version\s+(\S+)',current)
for s in ['PT9','PT10','PM39']:
    versions=set()
    for line in (h/'preflight'/f'{s}.header.sam').read_text().splitlines():
        if not line.startswith('@PG\t'): continue
        fields=dict(x.split(':',1) for x in line.split('\t')[1:] if ':' in x)
        name=pathlib.Path(fields.get('PN',fields.get('ID',''))).name.lower()
        if re.fullmatch(r'bowtie2(?:-align-[sl])?(?:\.\d+)?',name):
            if fields.get('VN'): versions.add(fields['VN'])
    if not ver or versions != {ver.group(1)}:
        raise SystemExit(f'Bowtie2 version mismatch or unresolved provenance {s}: {sorted(versions)} vs {current}; reconcile before running')
    print(f'{s}: historical Bowtie2 {ver.group(1)} verified')
print('Manifest checks passed. Original command inspection remains required.')
PY
mkdir -p "$OUT"/{logs,baseline,competitive,audit}
exec > >(tee "$OUT/logs/run.log") 2>&1
cp "$HERE"/{samples.tsv,references.tsv} "$OUT/audit/"
cp "$HERE/preflight/"{original_mapping_commands.tsv,*_version.txt} "$OUT/audit/"
sha256sum "$SAF" "$FROZEN" > "$OUT/audit/source_SHA256.txt"
# Hash exact FASTQs and reference inputs, preserving lane order in samples.tsv.
python - "$HERE" <<'PY' | while IFS= read -r f; do sha256sum "$f"; done >> "$OUT/audit/source_SHA256.txt"
import csv,sys,pathlib
h=pathlib.Path(sys.argv[1]);
for r in csv.DictReader((h/'samples.tsv').open(),delimiter='\t'):
    for k in ('R1','R2'):
        for f in r[k].split(','):print(f)
for r in csv.DictReader((h/'references.tsv').open(),delimiter='\t'):print(r['path'])
PY
getref(){ awk -F '\t' -v k="$1" '$1==k{print $2}' "$HERE/references.tsv"; }
python "$HERE/build_reference.py" --mag "$(getref MAG_fasta)" --assembly "$(getref assembly_fasta)" --metadata "$(getref assembly_metadata)" --dictionary "$HERE/preflight/original_reference_dictionary.tsv" --out "$REF" | tee "$OUT/logs/build_reference.log"
cp "$REF/reference_summary.tsv" "$OUT/audit/"
sha256sum "$REF/"{MAG_baseline.fasta,MAG_plus_assembly.fasta,assembly_crosswalk.tsv.gz,reference_categories.tsv.gz} > "$OUT/audit/generated_reference_SHA256.txt"
# featureCounts receives exactly the frozen MAG-only SAF in both arms, even when competitors are in the BAM.
map_count(){
    local arm="$1" fasta="$2" dest="$OUT/$1"
    bowtie2-build --threads "$THREADS" "$fasta" "$REF/$arm" > "$OUT/logs/${arm}_index.log" 2>&1
    while IFS=$'\t' read -r sample r1 r2; do
        [[ "$sample" == sample ]] && continue
        echo "$(date -Is) Mapping $sample $arm"
        bowtie2 --very-sensitive --reorder -p "$THREADS" -x "$REF/$arm" -1 "$r1" -2 "$r2" 2> "$OUT/logs/${arm}_${sample}_bowtie2.log" \
        | python "$HERE/filter_pairs.py" --categories "$REF/reference_categories.tsv.gz" --out "$dest/$sample" --sample "$sample" --reference "$arm" \
        | samtools sort -@ "$SORT_THREADS" -o "$dest/$sample.bam" -
        samtools quickcheck "$dest/$sample.bam"
        samtools flagstat "$dest/$sample.bam" > "$dest/$sample.flagstat.txt"
    done < "$HERE/samples.tsv"
    featureCounts -T "$THREADS" -p -B -C -s 2 -F SAF -a "$SAF" -o "$dest/counts.tsv" "$dest/PT9.bam" "$dest/PT10.bam" "$dest/PM39.bam" > "$OUT/logs/${arm}_featureCounts.log" 2>&1
}
archive(){
    # Deliberately omit large BAMs, indexes, full matrices and reference crosswalk; keep them on the workstation.
    tar -czf "$REV/$1" -C "$HERE" results/audit results/logs \
        --exclude='*.bam' --exclude='counts.tsv' results/baseline results/competitive \
        README.md preflight.py build_reference.py filter_pairs.py analyze_counts.py run_stage10.sh package_SHA256.txt source_SHA256.tsv
}
map_count baseline "$REF/MAG_baseline.fasta"
if ! python "$HERE/analyze_counts.py" --frozen "$FROZEN" --baseline "$OUT/baseline/counts.tsv" --targets "$HERE/targets.tsv.gz" --membership "$HERE/membership.tsv.gz" --mag-ref "$HERE/MAG_reference.tsv" --out "$OUT/audit"; then
    echo 'Baseline reproduction did not pass. Do not interpret a competitive change until resolved.'
    archive RNA_competitive_stage10_baseline_review.tar.gz
    exit 2
fi
map_count competitive "$REF/MAG_plus_assembly.fasta"
python "$HERE/analyze_counts.py" --frozen "$FROZEN" --baseline "$OUT/baseline/counts.tsv" --competitive "$OUT/competitive/counts.tsv" --targets "$HERE/targets.tsv.gz" --membership "$HERE/membership.tsv.gz" --mag-ref "$HERE/MAG_reference.tsv" --out "$OUT/audit"
python - "$OUT" <<'PY'
import pandas as pd,sys,pathlib
out=pathlib.Path(sys.argv[1]);d=pd.concat([pd.read_csv(f,sep='\t') for arm in ['baseline','competitive'] for f in (out/arm).glob('*.pairs.tsv')]);p=d[d.metric.eq('input_pairs')].pivot(index='sample',columns='reference',values='count');assert len(p)==3 and p.baseline.eq(p.competitive).all();d.to_csv(out/'audit/pair_recruitment.tsv',sep='\t',index=False)
PY
archive RNA_competitive_stage10_results.tar.gz
echo "Created $REV/RNA_competitive_stage10_results.tar.gz"
