#!/usr/bin/env python3
"""Exact-sequence union: original MAG IDs plus all non-identical assembly contigs."""
import csv, gzip, hashlib, pathlib, argparse, json
from collections import defaultdict, Counter
P=pathlib.Path
TRANS=bytes.maketrans(b'ACGTRYMKSWBDHVN',b'TGCAYRKMSWVHDBN')
def fasta(path):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rb') as f:
        name=None;parts=[]
        for line in f:
            if line.startswith(b'>'):
                if name is not None:yield name,b''.join(parts).upper()
                name=line[1:].split()[0].decode();parts=[]
            else:parts.append(line.strip())
        if name is not None:yield name,b''.join(parts).upper()
def digest(s):
    a=hashlib.sha256(s).digest();b=hashlib.sha256(s.translate(TRANS)[::-1]).digest();return min(a,b)
def emit(f,name,seq):
    f.write(b'>'+name.encode()+b'\n');f.write(seq+b'\n')
def main():
    p=argparse.ArgumentParser();p.add_argument('--mag',required=True);p.add_argument('--assembly',required=True);p.add_argument('--metadata',required=True);p.add_argument('--dictionary',required=True);p.add_argument('--out',required=True);a=p.parse_args();out=P(a.out);out.mkdir(exist_ok=True,parents=True)
    # Preserve original BAM dictionary order; fail if source IDs or lengths differ.
    with open(a.dictionary) as f: order=[(r['Contig'],int(r['Length'])) for r in csv.DictReader(f,delimiter='\t')]
    lens=dict(order); assert len(lens)==len(order)
    # MAG reference is small enough for workstation RAM; exact sequence of the original index should be independently confirmed when possible.
    mags={};hashes=defaultdict(list)
    for name,seq in fasta(a.mag):
        if name in mags or name not in lens or lens[name]!=len(seq) or not seq:raise ValueError(f'MAG dictionary mismatch {name}')
        if not name.startswith('MAG') or name.startswith('ASM__'):raise ValueError(name)
        mags[name]=seq;hashes[digest(seq)].append(name)
    assert set(mags)==set(lens) and len({n.split('_')[0] for n in mags})==565,'MAG reference mismatch'
    op=gzip.open if a.metadata.endswith('.gz') else open
    with op(a.metadata,'rt') as f:
        meta={}
        for r in csv.DictReader(f,delimiter='\t'):
            k=r['Contig'];assert k not in meta;meta[k]=(int(r['Length']),r['Status'],r.get('AssemblySample',''))
    assert len({v[2] for v in meta.values()})==19,'Expected 19 assembly samples'
    c=Counter(); bases=Counter(); seen=set(); exactmag=set()
    with open(out/'MAG_baseline.fasta','wb') as b,open(out/'MAG_plus_assembly.fasta','wb') as h,gzip.open(out/'assembly_crosswalk.tsv.gz','wt') as x, gzip.open(out/'reference_categories.tsv.gz','wt') as cats:
        w=csv.writer(x,delimiter='\t');w.writerow(['original_contig','reference_contig','status','length','exact_MAG_contigs'])
        cw=csv.writer(cats,delimiter='\t');cw.writerow(['contig','category','MAG'])
        for name,_ in order:
            seq=mags[name];emit(b,name,seq);emit(h,name,seq);cw.writerow([name,'MAG',name.split('_')[0]])
        for name,seq in fasta(a.assembly):
            if name in seen or name not in meta or len(seq)!=meta[name][0]:raise ValueError(f'Assembly dictionary mismatch: {name}')
            seen.add(name);status=meta[name][1];matches=hashes.get(digest(seq),[])
            if matches:
                exactmag.update(matches);w.writerow([name,'',status,len(seq),','.join(matches)]);k='exact_MAG_copy_omitted'
            else:
                new='ASM__'+name;emit(h,new,seq);cw.writerow([new,status,'']);w.writerow([name,new,status,len(seq),'']);k='additional:'+status
            c[k]+=1;bases[k]+=len(seq)
    assert seen==set(meta),'Pooled assembly missing contigs'
    with open(out/'reference_summary.tsv','w') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['category','contigs','bases']);w.writerow(['MAG',len(mags),sum(lens.values())]);w.writerow(['MAG_without_exact_assembly_counterpart',len(set(mags)-exactmag),sum(lens[n] for n in set(mags)-exactmag)])
        for k in sorted(c):w.writerow([k,c[k],bases[k]])
    print(f'MAG contigs {len(mags)}; assembly {len(seen)}; exact copies omitted {c["exact_MAG_copy_omitted"]}; MAG sequences with no exact counterpart {len(set(mags)-exactmag)}')
if __name__=='__main__':main()
