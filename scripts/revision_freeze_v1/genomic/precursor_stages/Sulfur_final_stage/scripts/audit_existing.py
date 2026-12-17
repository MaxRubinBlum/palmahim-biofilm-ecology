#!/usr/bin/env python3
"""Review existing sulfur loci and motifs; no new searches, no guild changes."""
import argparse, hashlib, itertools, io, pathlib, re, tarfile
import pandas as pd
from Bio import SeqIO
P=pathlib.Path
p=argparse.ArgumentParser();p.add_argument('--catalogue',type=P,required=True);p.add_argument('--prior',type=P,required=True);p.add_argument('--out',type=P,required=True);a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=True)
models={k:k for k in ['soxA','soxB','soxC','soxD','soxX','soxY','soxZ','soxYZ_like_carrier','aprA','aprB']}
models.update({'sulfide_quinone_oxidoreductase_sqr':'Sqr','K17218':'Sqr_KO','K17229':'FccB','K17230':'FccA','K00394':'AprA_KO','K00395':'AprB_KO','K00958':'Sat'})
with tarfile.open(a.catalogue) as z:
 h=pd.read_csv(z.extractfile('catalogue/all_candidate_hits.tsv.gz'),sep='\t',compression='gzip',low_memory=False)
 g=pd.read_csv(z.extractfile('catalogue/all_candidate_genes.tsv.gz'),sep='\t',compression='gzip',low_memory=False)
 h=h.merge(g[['Gene','Exact_MAG_count']],on='Gene',validate='many_to_one')
 h=h[h.Model.isin(models)&h.Complete_ORF&h.Representation.eq('Exact_MAG_contig')&h.Exact_MAG_count.eq(1)&~h.Assignment_conflict].copy()
 h=h[h.Full_score.where(h.Score_type.eq('full'),h.Domain_score)>=h.Threshold].copy()
 h['Strict']=h.HMM_coverage>=.7;h['Target_coverage']=(h.Alignment_to-h.Alignment_from+1)/h.Protein_length;h['Inclusive']=h.Strict|(h.Target_coverage>=.85);h=h[h.Inclusive].copy();h['Role']=h.Model.map(models)
 wanted=set(h.Gene);seq={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(io.TextIOWrapper(z.extractfile('catalogue/all_candidate_proteins.faa')),'fasta') if r.id in wanted}
assert set(seq)==wanted and all(len(seq[r.Gene])==r.Sequence_length and r.Protein_length in (len(seq[r.Gene]),len(seq[r.Gene])+1) for r in h.itertuples())
h['C_terminal_12']=h.Gene.map(lambda k:seq[k][-12:]);h['SoxY_canonical_motif']=h.Gene.map(lambda k:'GGCGG' in seq[k][-12:]);h['SoxY_short_variant']=h.Gene.map(lambda k:seq[k].endswith('GGCG'));h['Heme_CxxCH_count']=h.Gene.map(lambda k:len(re.findall('C..CH',seq[k])));h['Sequence_SHA256']=h.Gene.map(lambda k:hashlib.sha256(seq[k].encode()).hexdigest());h.to_csv(a.out/'gene_evidence.tsv',sep='\t',index=False)
# For transparent review of possible fused carriers, do not substitute their HMM labels for SoxY or Z.
h[h.Role.eq('soxYZ_like_carrier')].to_csv(a.out/'alternative_carrier_candidates.tsv',sep='\t',index=False)
m=pd.read_csv(a.prior,sep='\t');assert len(m)==565 and m.MAG.is_unique
all_cl=[]
def clusters(z,roles,span,name,tier):
 rows=[]
 for (mag,contig),part in z[z.Role.isin(roles)].groupby(['Exact_MAGs','Contig']):
  if not set(roles)<=set(part.Role):continue
  # Retain one smallest-span combination per contig. Distinct ORFs required.
  combos=[]
  for start in sorted(part.Gene_number.unique()):
   w=part[part.Gene_number.between(start,start+span)]
   if not set(roles)<=set(w.Role):continue
   for ids in itertools.product(*(sorted(w.loc[w.Role.eq(r),'Gene'].unique()) for r in roles)):
    if len(set(ids))!=len(roles):continue
    coords=[int(x.rsplit('_',1)[1]) for x in ids];combos.append((max(coords)-min(coords),ids))
  if combos:
   width,ids=min(combos);rows.append(dict(MAG=mag,Contig=contig,Tier=tier,System=name,ORF_span=width,**dict(zip(roles,ids))))
 return pd.DataFrame(rows,columns=['MAG','Contig','Tier','System','ORF_span']+roles)
for tier in ['Strict','Inclusive']:
 z=h[h[tier]].copy();tag=tier.lower()
 # Do not count generic c-type cytochromes without Sox/Fcc HMM support.
 sox=z[(~z.Role.eq('soxY')|z.SoxY_canonical_motif|z.SoxY_short_variant)&(~z.Role.isin(['soxA','soxX','soxD'])|z.Heme_CxxCH_count.gt(0))]
 fcc=z[~z.Role.eq('FccA')|z.Heme_CxxCH_count.gt(0)]
 for name,sub,roles,span in [('Sox_core_motif',sox,['soxA','soxX','soxY','soxZ','soxB'],15),('Sox_full_motif',sox,['soxA','soxX','soxY','soxZ','soxB','soxC','soxD'],15),('Sox_CD_YZ',sox,['soxC','soxD','soxY','soxZ'],15),('Fcc_pair_heme',fcc,['FccA','FccB'],3),('AprAB_pair',z,['aprA','aprB'],3)]:
  c=clusters(sub,roles,span,name,tag);all_cl.append(c);m[f'{name}_{tag}']=m.MAG.isin(c.MAG)
 for r in ['Sqr','Sqr_KO','FccB','Sat']:
  m[f'{r}_{tag}_review']=m.MAG.isin(z.loc[z.Role.eq(r),'Exact_MAGs'])
 m[f'Sox_core_plus_CD_YZ_{tag}']=m[f'Sox_core_motif_{tag}']&m[f'Sox_CD_YZ_{tag}']
 m[f'AprAB_Sat_{tag}']=m[f'AprAB_pair_{tag}']&m[f'Sat_{tag}_review']
 m[f'Dsr_or_Sox_{tag}']=m.Dsr_oxidative_pair_phylogeny|m[f'Sox_core_motif_{tag}']
 m[f'Sulfide_entry_only_{tag}']=~m[f'Dsr_or_Sox_{tag}']&(m[f'Sqr_{tag}_review']|m[f'Fcc_pair_heme_{tag}'])
 m[f'Dsr_or_Sox_with_reductive_Dsr_{tag}']=m[f'Dsr_or_Sox_{tag}']&m.Dsr_reductive_family_pair_phylogeny
cl=pd.concat(all_cl,ignore_index=True);cl.to_csv(a.out/'reviewed_clusters.tsv',sep='\t',index=False)
m.to_csv(a.out/'MAG_sulfur_review.tsv',sep='\t',index=False)
flags=['Dsr_oxidative_pair_phylogeny','Dsr_reductive_family_pair_phylogeny']+[c for c in m.columns if c not in pd.read_csv(a.prior,sep='\t',nrows=0).columns]
rows=[]
for name,v in [('All565',m),*m.groupby('Ecological_guild'),('Dsr_oxidative',m[m.Dsr_oxidative_pair_phylogeny]),('Dsr_reductive',m[m.Dsr_reductive_family_pair_phylogeny]),('Dsr_or_Sox_strict',m[m.Dsr_or_Sox_strict])]:
 rows.append(dict(Cohort=name,N=len(v),**{c:int(v[c].sum()) for c in flags},FDH_conservative=int(v.Formate_oxidation_conservative.sum()),FDH_respiratory=int(v.Formate_oxidation_respiratory_candidate.sum()),MDH_complete=int(v.MDH_complete_residue_supported.sum())))
pd.DataFrame(rows).to_csv(a.out/'cohort_summary.tsv',sep='\t',index=False)
# Export nonredundant query candidates only for orthogonal FccB/Sqr domain check.
q=h[h.Role.isin(['FccB','Sqr','Sqr_KO'])];groups={};cross=[]
for r in q.sort_values(['Gene','Role']).itertuples():
 s=seq[r.Gene];ident=groups.setdefault(s,f'SULF_Q{len(groups)+1:04d}');cross.append(dict(Query=ident,Gene=r.Gene,MAG=r.Exact_MAGs,Role=r.Role,Strict=r.Strict,Sequence_SHA256=r.Sequence_SHA256))
with open(a.out/'sulfide_flavoprotein_queries.faa','w') as f:
 for s,i in groups.items():f.write(f'>{i}\n{s}\n')
pd.DataFrame(cross).to_csv(a.out/'sulfide_flavoprotein_crosswalk.tsv',sep='\t',index=False)
# Show disagreements between broad KO and custom SQR model, not interpreted as new SQRs.
sets={k:set(q[q.Role.eq(k)].Gene) for k in ['FccB','Sqr','Sqr_KO']}
print('Unique sulfide flavoprotein queries',len(groups));print({k:len(v) for k,v in sets.items()});print('FccB/custom Sqr overlap',len(sets['FccB']&sets['Sqr']),'FccB/KO Sqr overlap',len(sets['FccB']&sets['Sqr_KO']),'custom Sqr/KO overlap',len(sets['Sqr']&sets['Sqr_KO']));print(pd.DataFrame(rows).to_string(index=False))
