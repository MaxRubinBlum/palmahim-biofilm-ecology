#!/usr/bin/env python3
import sys
from Bio import SeqIO
import numpy as np
seq=list(SeqIO.parse(sys.argv[1],'fasta')); assert seq and len({s.id for s in seq})==len(seq)
a=np.array([list(str(s.seq)) for s in seq]);ref=np.array([s.id.startswith('REF_') for s in seq]);assert ref.any() and (~ref).any();keep=(a[ref]!='-').mean(0)>=.5;assert keep.sum()>100
with open(sys.argv[2],'w') as f,open(sys.argv[3],'w') as g:
 g.write('ID\tRetained_positions\tOccupancy\n')
 for s,row in zip(seq,a):
  x=''.join(row[keep]);f.write(f'>{s.id}\n{x}\n');g.write(f'{s.id}\t{len(x)}\t{sum(c!="-" for c in x)/len(x):.6f}\n')
