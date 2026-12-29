#!/usr/bin/env python3
"""Keep columns with >=50% occupancy among reference sequences."""
import sys,csv
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
alignment,refs,output,qc=sys.argv[1:]
records=list(SeqIO.parse(alignment,'fasta'))
refids={r.id for r in SeqIO.parse(refs,'fasta')}
assert len(records)==len({r.id for r in records})
a={r.id:str(r.seq).upper() for r in records}
assert refids<=set(a)
L=len(records[0].seq)
assert all(len(s)==L for s in a.values())
valid=set('ACDEFGHIKLMNPQRSTVWY')
keep=[j for j in range(L) if 2*sum(a[id_][j] in valid for id_ in refids)>=len(refids)]
assert keep
out=[]
with open(qc,'w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['ID','Reference','Masked_columns','Residue_occupancy'])
    for r in records:
        s=''.join(a[r.id][j] for j in keep)
        w.writerow([r.id,r.id in refids,len(s),sum(x in valid for x in s)/len(s)])
        out.append(SeqRecord(Seq(s),id=r.id,description=''))
SeqIO.write(out,output,'fasta')
print('retained',len(keep),'of',L,'columns')
