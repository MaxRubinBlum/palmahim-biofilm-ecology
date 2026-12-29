#!/usr/bin/env python3
"""Locate exact original RNA inputs from BAM provenance. Never guess sample names."""
import csv, pathlib, subprocess, shlex, sys, re
from collections import defaultdict
P=pathlib.Path
rev=P.cwd(); here=P(__file__).resolve().parent; out=here/'preflight';out.mkdir(exist_ok=True)
samples=['PT9','PT10','PM39']; base=rev.parent
rna=rev/'Metatranscriptomics'; cfg=here/'samples.tsv'; refcfg=here/'references.tsv'
commands=[]; dicts=[]; options=[]
for s in samples:
    bam=rna/'filtered'/f'{s}.bam'
    if not bam.is_file(): raise SystemExit(f'Missing original BAM {bam}')
    header=subprocess.check_output(['samtools','view','-H',str(bam)],text=True)
    (out/f'{s}.header.sam').write_text(header)
    sq=[]
    for line in header.splitlines():
        if line.startswith('@SQ\t'):
            fields=dict(x.split(':',1) for x in line.split('\t')[1:]);sq.append((fields['SN'],int(fields['LN'])))
        if line.startswith('@PG\t'):
            fields=dict(x.split(':',1) for x in line.split('\t')[1:] if ':' in x)
            name=P(fields.get('PN',fields.get('ID',''))).name.lower()
            if re.fullmatch(r'bowtie2(?:-align-[sl])?(?:\.\d+)?',name) and fields.get('CL'):
                commands.append((s,fields['CL']))
    dicts.append(sq)
if not dicts[0] or any(d!=dicts[0] for d in dicts[1:]): raise SystemExit('Original RNA BAM reference dictionaries disagree')
with open(out/'original_reference_dictionary.tsv','w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['Contig','Length']);w.writerows(dicts[0])
with open(out/'original_mapping_commands.tsv','w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['sample','command']);w.writerows(commands)
# Use exact name from @PG; only auto-select a unique candidate. Multi-lane lists supported.
def resolve(raw):
    p=P(raw)
    if p.is_absolute() and p.is_file(): return str(p.resolve())
    candidates=set()
    for root in [rna,rev,base,rna/'mapping',rna/'reads']:
        q=root/p
        if q.is_file(): candidates.add(str(q.resolve()))
    if len(candidates)==1:return next(iter(candidates))
    if len(candidates)>1:return ''
    matches={str(q.resolve()) for q in base.rglob(p.name) if q.is_file()}
    return next(iter(matches)) if len(matches)==1 else ''
def resolve_list(raw):
    a=[resolve(x) for x in raw.split(',')];return ','.join(a) if all(a) else ''
if not cfg.exists():
    with cfg.open('w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['sample','R1','R2'])
        for s in samples:
            candidates=set()
            for ss,cl in commands:
                if ss!=s:continue
                args=shlex.split(cl)
                if '-1' in args and '-2' in args:
                    candidates.add((args[args.index('-1')+1],args[args.index('-2')+1]))
            a,b=next(iter(candidates)) if len(candidates)==1 else ('','')
            w.writerow([s,resolve_list(a) if a else '',resolve_list(b) if b else ''])
if not refcfg.exists():
    with refcfg.open('w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['key','path']);w.writerows([
        ('MAG_fasta',str(rev/'competitive_mapping/reference/MAG_catalogue.fasta')),
        ('assembly_fasta',str(rev/'competitive_mapping/reference/all_assemblies.fasta')),
        ('assembly_metadata',str(rev/'contig_mapping/assembly_contig_mapping.tsv.gz'))])
# Record versions and input candidates; no mapping in preflight.
for cmd in [['bowtie2','--version'],['bowtie2-build','--version'],['samtools','--version'],['featureCounts','-v']]:
    r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True);(out/(cmd[0]+'_version.txt')).write_text(r.stdout)
    if r.returncode and cmd[0]!='featureCounts':raise SystemExit(f'{cmd[0]} failed')
with open(cfg) as f:rows=list(csv.DictReader(f,delimiter='\t'))
if [r['sample'] for r in rows]!=samples:raise SystemExit('samples.tsv must contain PT9, PT10, PM39 in that order')
missing=[]
for r in rows:
    for k in ['R1','R2']:
        if not r[k] or any(not P(p).is_file() for p in r[k].split(',')):missing.append(f'{r["sample"]} {k}')
    if r['R1'] and len(r['R1'].split(','))!=len(r['R2'].split(',')):missing.append(f'{r["sample"]}: lane mismatch')
with open(refcfg) as f:refs=dict((r['key'],r['path']) for r in csv.DictReader(f,delimiter='\t'))
for k in ['MAG_fasta','assembly_fasta','assembly_metadata']:
    if not P(refs.get(k,'')).is_file():missing.append(k)
if missing: print('EDIT samples.tsv / references.tsv before running: '+', '.join(missing))
else: print('Paths resolved. Inspect samples.tsv, references.tsv and preflight/original_mapping_commands.tsv before run.')
print('Preflight finished; no reads mapped.')
