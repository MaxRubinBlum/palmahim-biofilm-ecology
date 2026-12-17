#!/usr/bin/env python3
"""Reproduce annotation-level respiratory candidate selection from original KOfam assignments."""
import argparse, hashlib,re
from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('hits',type=Path);a=ap.parse_args()
sha=hashlib.sha256(a.hits.read_bytes()).hexdigest()
assert sha=='12523fa8148a5274ed343436b321a9a3889c787e08463868409bfc6e12bed15f', 'KOfam source differs from TCA source'
panel=pd.read_csv(p/'marker_panel.tsv',sep='\t');assert panel.KO.is_unique
wanted=set(panel.KO); rows=set(); mags=set()
with a.hits.open() as f:
 for l in f:
  x=l.rstrip('\n').split('\t'); k=x[0]
  if len(x)<2 or not x[1]:continue
  for gene in x[1].split(','):
   gene=gene.strip(); m=gene.split('_')[0]
   if not re.fullmatch(r'MAG\d{3}_\d+_\d+',gene):continue
   mags.add(m)
   if k in wanted: rows.add((m,gene,k))
assert len(mags)==565
reg=pd.DataFrame(sorted(rows),columns=['MAG','gene','KO']).merge(panel,on='KO',validate='m:1')
pop=pd.read_csv(p/'displayed_populations.tsv',sep='\t'); focal=set(pop.MAG)
reg['displayed']=reg.MAG.isin(focal);reg.to_csv(p/'respiratory_registry.tsv',sep='\t',index=False)
x=reg[reg.plot_marker==1]; mat=pd.crosstab(x.MAG,x.trait).reindex(index=sorted(mags),columns=panel.trait.unique(),fill_value=0)
# crosstab counts KO memberships; deduplicate CDS within each marker group.
mat=pd.crosstab(x.drop_duplicates(['MAG','gene','trait']).MAG,x.drop_duplicates(['MAG','gene','trait']).trait).reindex(index=sorted(mags),columns=panel.trait.unique(),fill_value=0)
mat.to_csv(p/'genomic_marker_counts_all.tsv',sep='\t');mat.loc[sorted(focal)].to_csv(p/'genomic_marker_counts_displayed.tsv',sep='\t')
print('Candidate CDS',reg.gene.nunique(),'focal',reg.loc[reg.displayed,'gene'].nunique())
print((mat.loc[sorted(focal)]>0).sum().to_string());print(mat.loc[sorted(focal)].to_string())
(p/'KO_source_SHA256.txt').write_text(sha+'  '+a.hits.name+'\n')
