#!/usr/bin/env python3
"""Patch Stage 10 provenance parser, preserving strict mapper version checks."""
from pathlib import Path
import hashlib
import re
import subprocess

h = Path('RNA_competitive_stage10')
manifest = h / 'package_SHA256.txt'
subprocess.run(['sha256sum', '-c', manifest.name], cwd=h, check=True)
old_run = """    for line in (h/'preflight'/f'{s}.header.sam').read_text().splitlines():
        if line.startswith('@PG\\t') and 'bowtie2' in line.lower():
            v=re.search(r'\\tVN:([^\\t]+)',line)
            if v and ver and v.group(1)!=ver.group(1):raise SystemExit(f'Bowtie2 version mismatch {s}: {v.group(1)} vs {ver.group(1)}; reconcile before running')"""
new_run = """    versions=set()
    for line in (h/'preflight'/f'{s}.header.sam').read_text().splitlines():
        if not line.startswith('@PG\\t'): continue
        fields=dict(x.split(':',1) for x in line.split('\\t')[1:] if ':' in x)
        name=pathlib.Path(fields.get('PN',fields.get('ID',''))).name.lower()
        if re.fullmatch(r'bowtie2(?:-align-[sl])?(?:\\.\\d+)?',name):
            if fields.get('VN'): versions.add(fields['VN'])
    if not ver or versions != {ver.group(1)}:
        raise SystemExit(f'Bowtie2 version mismatch or unresolved provenance {s}: {sorted(versions)} vs {current}; reconcile before running')
    print(f'{s}: historical Bowtie2 {ver.group(1)} verified')"""
old_pre = "        if line.startswith('@PG\\t') and 'bowtie2' in line.lower() and '\\tCL:' in line:\n            cl=line.split('\\tCL:',1)[1].split('\\t')[0];commands.append((s,cl))"
new_pre = """        if line.startswith('@PG\\t'):
            fields=dict(x.split(':',1) for x in line.split('\\t')[1:] if ':' in x)
            name=P(fields.get('PN',fields.get('ID',''))).name.lower()
            if re.fullmatch(r'bowtie2(?:-align-[sl])?(?:\\.\\d+)?',name) and fields.get('CL'):
                commands.append((s,fields['CL']))"""
updates={}
for name,old,new in [('run_stage10.sh',old_run,new_run),('preflight.py',old_pre,new_pre)]:
    p=h/name; content=p.read_text()
    if content.count(old)!=1: raise SystemExit(f'Unexpected original contents: {name}; no changes made')
    updates[p]=content.replace(old,new)
# Validate syntax before writing.
compile(updates[h/'preflight.py'],'preflight.py','exec')
subprocess.run(['bash','-n'],input=updates[h/'run_stage10.sh'],text=True,check=True)
for p,content in updates.items():
    p.write_text(content)
lines=[]
for line in manifest.read_text().splitlines():
    digest,name=line.split(maxsplit=1); p=h/name
    lines.append(f'{hashlib.sha256(p.read_bytes()).hexdigest() if p in updates else digest}  {name}')
manifest.write_text('\n'.join(lines)+'\n')
subprocess.run(['sha256sum','-c',manifest.name],cwd=h,check=True)
print('Patched mapper provenance checks; original inputs and data unchanged.')
