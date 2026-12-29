#!/usr/bin/env python3
"""Summarize archived marker dissimilarities using confirmed object identifiers."""
import argparse,csv,io,itertools,statistics,zipfile
from pathlib import Path
P=argparse.ArgumentParser()
P.add_argument('--singlem',required=True,type=Path)
P.add_argument('--rps3',required=True,type=Path)
P.add_argument('--out',default=Path('.'),type=Path)
a=P.parse_args();a.out.mkdir(parents=True,exist_ok=True)
samples=[(f'Bio{i}','Carbonate','carbonate_1','biofilm') for i in [1,2,3,4,6,7,8,9]]+[(f'PM{i}','Plastic','plastic_1','biofilm') for i in [27,28,29,30,39]]+[('EGGPM35','Shark egg','egg_1','biofilm'),('EGGPM36','Shark egg','egg_2','biofilm'),('PBB','ARMS','arms_plate_1','biofilm'),('PBT','ARMS','arms_plate_1','biofilm'),('CrabPM21','Crab','crab_1','biofilm'),('AnemPM22','Anemone','anemone_1','reference')]
with (a.out/'sample_inventory.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['sample','substrate_category','sampling_object_id','role']);w.writerows(samples)
groups={c:[s for s,g,_,_ in samples if g==c] for c in ['Carbonate','Plastic','Shark egg','ARMS']}
contrasts={'within_carbonate_object':list(itertools.combinations(groups['Carbonate'],2)),
'within_plastic_object':list(itertools.combinations(groups['Plastic'],2)),
'between_carbonate_and_plastic_objects':list(itertools.product(groups['Carbonate'],groups['Plastic'])),
'between_two_egg_capsules':list(itertools.combinations(groups['Shark egg'],2)),
'within_ARMS_plate':list(itertools.combinations(groups['ARMS'],2))}
with (a.out/'marker_dissimilarity_summary.tsv').open('w') as f, (a.out/'marker_dissimilarity_pairs.tsv').open('w') as pf:
 w=csv.writer(f,delimiter='\t');w.writerow(['marker_method','comparison','n_pairs','median','minimum','maximum'])
 wp=csv.writer(pf,delimiter='\t');wp.writerow(['marker_method','comparison','sample_a','sample_b','bray_curtis'])
 for method,path,member in [('SingleM',a.singlem,'SingleM_Fig2_revision/inputs/beta_diversity/bray_mean_min1.tsv'),('rpS3',a.rps3,'rpS3_revision/source_data/bray_curtis.tsv')]:
  with zipfile.ZipFile(path) as z:
   r=csv.reader(io.StringIO(z.read(member).decode()),delimiter='\t');header=next(r)[1:]; m={row[0]:{k:float(v) for k,v in zip(header,row[1:])} for row in r}
  assert set(m)=={s[0] for s in samples}==set(header)
  for label,pairs in contrasts.items():
   vs=[m[x][y] for x,y in pairs];assert all(abs(m[x][y]-m[y][x])<1e-10 for x,y in pairs)
   w.writerow([method,label,len(vs),*(f'{v:.6f}' for v in (statistics.median(vs), min(vs),max(vs)))])
   wp.writerows([method,label,x,y,f'{m[x][y]:.9f}'] for x,y in pairs)
