#!/usr/bin/env python3
"""Read-only file verification; writes a new TSV report, never changes source data."""
import csv, hashlib, argparse, sys
from pathlib import Path
from datetime import datetime, timezone

here=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--revision',type=Path,default=here.parent)
p.add_argument('--report',type=Path,default=None)
a=p.parse_args()
rev=a.revision.resolve()
report=a.report or rev/('RNA_freeze_verification_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')+'.tsv')
rows=[]
def check(scope,path,expected,display):
    if not path.is_file(): actual=''; status='MISSING'
    else:
        h=hashlib.sha256()
        with path.open('rb') as f:
            for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
        actual=h.hexdigest(); status='PASS' if actual==expected else 'MISMATCH'
    rows.append([scope,display,expected,actual,status])
with (here/'archive_manifest.tsv').open() as f:
    for r in csv.DictReader(f,delimiter='\t'):
        check('bundled_archive',here/'archives'/r['archive'],r['sha256'],r['archive'])
seen=set()
with (here/'runtime_input_manifest.tsv').open() as f:
    for r in csv.DictReader(f,delimiter='\t'):
        prefix='/media/bioinf/C_12TB/26_biofilms/revision/'
        if not r['file'].startswith(prefix): raise ValueError(r['file'])
        rel=r['file'][len(prefix):]
        if rel in seen: continue
        seen.add(rel)
        check('workstation_input',rev/rel,r['sha256'],rel)
with report.open('x') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['scope','file','expected_sha256','actual_sha256','status']);w.writerows(rows)
from collections import Counter
print('Verification:',dict(Counter(r[-1] for r in rows)))
print('Report:',report)
if any(r[-1]!='PASS' for r in rows): sys.exit(1)
