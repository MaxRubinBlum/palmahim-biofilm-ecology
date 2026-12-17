#!/usr/bin/env python3
"""Candidate-level BtuB/BtuM audit. Does not infer validated transport or auxotrophy."""
import argparse, io, tarfile, zipfile
from pathlib import Path
import pandas as pd
import numpy as np
p=argparse.ArgumentParser()
p.add_argument('--root',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
x=p.parse_args();r=x.root;o=x.out;o.mkdir(parents=True,exist_ok=True)
with tarfile.open(r/'B12_transport_validation.tar.gz') as t:
 def read(n): return t.extractfile(n).read().decode()
 hmm=read('BtuB_TIGR01779.hmm')
 assert 'ACC   TIGR01779' in hmm and 'TC    599.70 599.70' in hmm and 'NC    295.65 295.65' in hmm
 assert read('BtuB_TIGRFAM.log').rstrip().endswith('[ok]')
 m=pd.read_csv(io.StringIO(read('BtuM_candidates.tsv')),sep='\t',names='qseqid gene pident length qlen slen qstart qend sstart send evalue bitscore qcovs'.split())
 rows=[]
 for line in read('BtuB_TIGRFAM_hits.domtbl').splitlines():
  if line.startswith('#') or not line.strip():continue
  v=line.split(maxsplit=22)
  rows.append([v[0],int(v[2]),float(v[6]),float(v[7]),float(v[12]),float(v[13]),(int(v[16])-int(v[15])+1)/int(v[5]),v[22] if len(v)>22 else ''])
h=pd.DataFrame(rows,columns=['gene','length','evalue','seqscore','domain_evalue','domscore','coverage','description'])
h=h.sort_values('domscore',ascending=False).drop_duplicates('gene')
for f in [h,m]: f['MAG']=f.gene.str.split('_').str[0]
h['trusted']=(h.seqscore>=599.7)&(h.domscore>=599.7)&(h.coverage>=.7)
h['above_noise']=(h.seqscore>=295.65)&(h.domscore>=295.65)&(h.coverage>=.7)
m['strong']=(m.evalue<=1e-10)&(m.qcovs>=70)&m.slen.between(140,260)
with zipfile.ZipFile(r/'B12_transport_stage.zip') as z:
 def table(name):
  hits=[n for n in z.namelist() if n.split('/')[-1]==name]
  assert len(hits)==1
  return pd.read_csv(z.open(hits[0]),sep='\t')
 b=table('MAG_transport_baseline.tsv').set_index('MAG')
 g=table('transport_original_gene_context.tsv')
with zipfile.ZipFile(r/'B12_integrated_checkpoint.zip') as z:
 d=pd.read_csv(z.open('MAG_corrinoid_evidence_preliminary.tsv'),sep='\t').set_index('MAG')
with zipfile.ZipFile(r/'Supplementary_Tables.zip') as z:
 s=pd.read_excel(z.open('Supplementary_Table_S3_ATLAS_Summary.xlsx')).set_index('MAG')
a=s.filter(like=' relative abundance (%)');a.columns=[i.split()[0] for i in a]
assert a.shape==(565,19) and set(a.index)==set(b.index)==set(d.index) and (a.sum()-100).abs().max()<1e-6
ko_b=set(g[g.roles.str.contains('BtuB')].gene)
h['original_KO']=h.gene.isin(ko_b)
def near(gene,gs):
 ct,n=gene.rsplit('_',1);n=int(n)
 return ';'.join(f'{ct}_{j}' for j in range(max(1,n-5),n+6) if j!=n and f'{ct}_{j}' in gs)
m['near_BtuB_KO_genes']=m.gene.map(lambda v:near(v,ko_b))
m['near_BtuB_KO']=m.near_BtuB_KO_genes.ne('')
m['near_BtuB_trusted']=m.gene.map(lambda v:near(v,set(h[h.trusted].gene)))
m['near_BtuB_noise']=m.gene.map(lambda v:near(v,set(h[h.above_noise].gene)))
m['nearest_BtuB_KO_ORF_distance']=[min(abs(int(v.rsplit('_',1)[1])-int(y.rsplit('_',1)[1])) for y in w.split(';')) if w else np.nan for v,w in zip(m.gene,m.near_BtuB_KO_genes)]
M=b.copy()
for k,ids in [('BtuB_TIGR_trusted',h[h.trusted].MAG),('BtuB_TIGR_above_noise',h[h.above_noise].MAG),('BtuM_candidate',m[m.strong].MAG),('BtuM_near_BtuB_KO',m[m.strong&m.near_BtuB_KO].MAG),('BtuM_near_TIGR_trusted',m[m.strong&m.near_BtuB_trusted.ne('')].MAG)]:
 M[k]=M.index.isin(ids)
M['BtuM_and_BtuB']=M.BtuM_candidate&M.BtuB.astype(bool)
M['BtuM_new_marker']=M.BtuM_candidate&~M.any_substrate_marker.astype(bool)
M['any_marker_plus_BtuM']=M.BtuM_candidate|M.any_substrate_marker.astype(bool)
M['users_nonproducer_no_marker_plus_BtuM']=M.users_nonproducer_no_substrate_marker.astype(bool)&~M.BtuM_candidate
M['BtuM_and_nonproducer_user']=M.BtuM_candidate&d.MetH_or_NrdJ.astype(bool)&M.Domain.eq('Bacteria')&~M.KO_category.isin(['Very likely producer','Likely producer','Possible producer'])
features=M.columns.difference(b.columns,sort=False)
hq=(s['Completeness (%)']>=90)&(s['Contamination (%)']<=5)
meta=pd.read_csv(r/'B12_baseline_sample_abundance.tsv',sep='\t').set_index('sample').habitat
W=a.T@M[features].astype(int).loc[a.index]
h.to_csv(o/'BtuB_TIGRFAM_gene_audit.tsv',sep='\t',index=False)
m.to_csv(o/'BtuM_candidate_audit.tsv',sep='\t',index=False)
M.to_csv(o/'MAG_transport_expanded.tsv',sep='\t')
W.assign(habitat=meta).to_csv(o/'sample_transport_expanded.tsv',sep='\t',index_label='sample')
W.assign(habitat=meta).groupby('habitat').mean().to_csv(o/'habitat_transport_expanded.tsv',sep='\t')
pd.DataFrame([dict(feature=k,MAGs=int(M[k].sum()),HQ_MAGs=int((M[k]&hq).sum()),mean_abundance_pct=W[k].mean()) for k in features]).to_csv(o/'transport_expanded_summary.tsv',sep='\t',index=False)
(o/'BtuM_candidate_gene_ids.txt').write_text('\n'.join(sorted(set(m[m.strong].gene)))+'\n')
(o/'BtuB_extra_above_noise_gene_ids.txt').write_text('\n'.join(sorted(set(h[h.above_noise&~h.original_KO].gene)))+'\n')
