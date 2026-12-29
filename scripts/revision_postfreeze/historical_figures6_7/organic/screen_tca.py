#!/usr/bin/env python3
"""Annotation-based M00009 eight reaction-block screen, not curated biochemical validation."""
import argparse, hashlib, re
from pathlib import Path
from collections import defaultdict
import pandas as pd
P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('hits',type=Path);a=ap.parse_args()
# KEGG M00009 definition retrieved 2026-12-13; optional subunits do not affect completeness.
# Explicit alternatives expanded into required KO sets.
blocks={
 'citrate_synthase': ['K01647','K05942','K01659'],
 'aconitase': ['K01681','K27802','K01682'],
 'isocitrate_DH': ['K00031','K00030'],
 '2_oxoglutarate_to_succinyl_CoA': ['K00164+K00658+K00382','K01616+K00382','K00174+K00175'],
 'succinyl_CoA_to_succinate': ['K01902+K01903','K01899+K01900','K18118'],
 'succinate_to_fumarate': ['K00234+K00235+K00236+K00237','K00234+K00235+K00236+K25801','K00239+K00240+K00241','K00244+K00245+K00246'],
 'fumarase': ['K01676','K01679','K01677+K01678'],
 'malate_to_oxaloacetate': ['K00026','K00025','K00024','K00116']}
# Include anaplerosis and glyoxylate markers as separate supporting information.
extras={'isocitrate_lyase':['K01637'],'malate_synthase':['K01638'],'PEP_carboxylase':['K01595'],'pyruvate_carboxylase':['K01958','K01959+K01960'],'PEP_carboxykinase':['K01596','K01610']}
ko=set(re.findall(r'K\d{5}',str(blocks)+str(extras)))
hits=defaultdict(lambda:defaultdict(set));seen=set()
with a.hits.open() as f:
 for line in f:
  fields=line.rstrip('\n').split('\t'); k=fields[0];
  if len(fields)<2 or not fields[1]:continue
  for gene in fields[1].split(','):
   gene=gene.strip();mag=gene.split('_')[0]
   if not re.fullmatch(r'MAG\d{3}',mag):continue
   seen.add(mag)
   if k in ko:hits[mag][k].add(gene)
assert len(seen)==565,len(seen)
rows=[];ev=[]
for mag in sorted(seen):
 d=hits[mag]; r={'MAG':mag}
 for block,alts in (blocks|extras).items():
  good=[alt for alt in alts if set(alt.split('+'))<=set(d)]
  r[block]=int(bool(good));r[block+'_matched_alternatives']=';'.join(good)
  for k in sorted(set(re.findall(r'K\d{5}',str(alts)))&set(d)):
   for gene in sorted(d[k]):ev.append((mag,block,k,gene))
 r['TCA_blocks_recovered']=sum(r[b] for b in blocks);r['TCA_M00009_complete_proxy']=int(r['TCA_blocks_recovered']==8);r['TCA_missing_blocks']=';'.join(b for b in blocks if not r[b]);rows.append(r)
df=pd.DataFrame(rows);df.to_csv(P/'TCA_all_MAGs.tsv',sep='\t',index=False);pd.DataFrame(ev,columns=['MAG','block','KO','CDS']).to_csv(P/'TCA_gene_evidence.tsv.gz',sep='\t',index=False,compression='gzip')
pop=pd.concat([pd.read_csv(P/f'Figure_{n}_population_data.tsv',sep='\t')[['MAG','role','taxon']].assign(figure=n).drop_duplicates() for n in [6,7]])
focal=pop.merge(df,on='MAG',validate='many_to_one');focal.to_csv(P/'TCA_displayed_MAGs.tsv',sep='\t',index=False)
pd.DataFrame([(b,' OR '.join(alts)) for b,alts in (blocks|extras).items()],columns=['block','required_KOs']).to_csv(P/'TCA_operational_definition.tsv',sep='\t',index=False)
(P/'TCA_source_SHA256.txt').write_text(hashlib.sha256(a.hits.read_bytes()).hexdigest()+'  '+a.hits.name+'\n')
print(df.TCA_blocks_recovered.value_counts().sort_index());print(focal[['figure','MAG','role','TCA_blocks_recovered','TCA_missing_blocks']].to_string(index=False));print(df[df.MAG=='MAG124'].T.to_string())
