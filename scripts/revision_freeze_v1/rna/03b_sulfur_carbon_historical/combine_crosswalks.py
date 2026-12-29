#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--prior',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
o=a.out;rd=lambda f:pd.read_csv(f,sep='\t',low_memory=False)
old=rd(a.prior/'results/crosswalk.tsv'); new=rd(o/'crosswalk_new.tsv')
un=rd(o/'registry_new_unready.tsv')
keys=['MAG','assembly_gene','assembly_contig_length','sequence_length','sequence_sha256']
stub=un[keys].drop_duplicates().copy()
stub['match_status']='unresolved_independent_contig_length'
for c in old.columns:
    if c not in stub:stub[c]=None
x=pd.concat([old,new,stub[old.columns]],ignore_index=True)
assert not x.duplicated(keys).any()
r=rd(o/'registry.tsv')
assert set(map(tuple,x[keys].to_numpy()))==set(map(tuple,r[keys].drop_duplicates().to_numpy()))
x.to_csv(o/'crosswalk.tsv',sep='\t',index=False)
print(x.match_status.value_counts().to_string())
