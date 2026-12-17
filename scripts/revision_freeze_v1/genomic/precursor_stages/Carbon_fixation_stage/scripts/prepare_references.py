#!/usr/bin/env python3
"""Retrieve pinned SharonLab 80%-identity reference panel; keep annotated I/II and bounded diverse controls."""
import argparse,csv,hashlib,urllib.request,pathlib,collections,random
from Bio import SeqIO
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();o=a.out;o.mkdir(parents=True,exist_ok=True)
base='https://raw.githubusercontent.com/SharonLab/RuBisCO-Annotation/03f48f144429d6bf546ddf8ca8b2de383591da44/for-raxml-tree/'
files=['RuBisCO.300-700.0.8.faa','RuBisCO.300-700.0.8.faa.csv']
for name in files:
 dest=o/name
 if not dest.exists():
  with urllib.request.urlopen(base+name,timeout=120) as r: data=r.read()
  dest.write_bytes(data)
rows=list(csv.DictReader(open(o/files[1]))); seq={s.id:str(s.seq).rstrip('*') for s in SeqIO.parse(o/files[0],'fasta')}; assert len(seq)==len(rows) and set(seq)=={r['tree_name'] for r in rows}
groups=collections.defaultdict(list)
for r in rows:groups[r['annotation']].append(r)
chosen=[]
for family,rr in sorted(groups.items()):
 rr=sorted(rr,key=lambda r:r['tree_name']); keep=rr if (family.startswith('I-') or family in ['I','II','II-III']) else random.Random(42).sample(rr,min(50,len(rr)));chosen.extend(keep)
with open(o/'reference_panel.faa','w') as f, open(o/'reference_metadata.tsv','w') as g:
 w=csv.DictWriter(g,fieldnames=['Reference_ID']+list(rows[0]),delimiter='\t');w.writeheader()
 for r in sorted(chosen,key=lambda x:x['tree_name']):
  ident='REF_'+r['tree_name'];s=seq[r['tree_name']];assert '*' not in s;f.write(f'>{ident}\n{s}\n');w.writerow(dict(Reference_ID=ident,**r))
(o/'reference_provenance.tsv').write_text('URL\tSHA256\n'+''.join(f'{base+n}\t{hashlib.sha256((o/n).read_bytes()).hexdigest()}\n' for n in files));print(collections.Counter(r['annotation'] for r in chosen))
