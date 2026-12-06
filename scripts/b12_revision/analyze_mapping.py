#!/usr/bin/env python3
"""B12 prevalence sensitivity to alternative mappings; no new annotation or inference."""
import argparse, hashlib, zipfile
from pathlib import Path
import pandas as pd
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=a.root;o=a.out;o.mkdir(parents=True,exist_ok=True)
files=[r/'B12_ecology_checkpoint.zip',r/'Supplementary_Tables.zip',r/'MAG_abundance_long.tsv.gz']
with zipfile.ZipFile(files[0]) as z:
 def read(n):return pd.read_csv(z.open(next(x for x in z.namelist() if x.split('/')[-1]==n)),sep='\t')
 D=read('MAG_B12_integrated.tsv').set_index('MAG').sort_index();old=read('sample_profiles.tsv').set_index('sample');
with zipfile.ZipFile(files[1]) as z:Q=pd.read_excel(z.open('Supplementary_Table_S3_ATLAS_Summary.xlsx')).set_index('MAG').loc[D.index]
assert len(D)==565 and D.index.is_unique and Q.Domain.equals(D.Domain)
A=Q.filter(like=' relative abundance (%)');A.columns=A.columns.str.replace(' relative abundance (%)','',regex=False);A=A.T.loc[old.index];assert A.shape==(19,565)
traits=old.columns.drop('habitat').tolist();B=D[traits].astype(int);assert B.isin([0,1]).all().all();assert np.allclose(A@B,old[traits],rtol=1e-10,atol=1e-10)
# Partition producer classes separately from overlapping capacity flags.
assert (B[['producer','salvager','predicted_nonproducer','archaea']].sum(axis=1)==1).all()
assert (B['producer']==B.high_confidence_producer+B.possible_producer).all()
L=pd.read_csv(files[2],sep='\t');keys=['Identity','MAPQ','Method'];assert len(L)==85880 and not L.duplicated(keys+['Sample','MAG']).any() and not L.isna().any().any();assert set(L.MAG)==set(D.index) and set(L.Sample)==set(A.index);assert (L[['Aligned_bases','Mean_depth_proxy','Relative_abundance_pct']]>=0).all().all()
assert set(map(tuple,L[keys].drop_duplicates().to_numpy()))=={(i,q,m) for i in [97,99] for q in [0,20] for m in ['MAG_only','Competitive_exact']}
# Verify the abundance formula independently against original genome lengths.
expected=L.Aligned_bases/L.MAG.map(Q['Genome size (bp)']);assert np.allclose(expected,L.Mean_depth_proxy,rtol=1e-8,atol=1e-10)
expected=100*L.Mean_depth_proxy/L.groupby(keys+['Sample']).Mean_depth_proxy.transform('sum');assert np.allclose(expected,L.Relative_abundance_pct,rtol=1e-8,atol=1e-10)
mat={'Original':A};meta=[('Original',None,None,'ATLAS')]
for (i,q,m),g in L.groupby(keys):
 name=f'{m}_{i}_Q{q}';X=g.pivot(index='Sample',columns='MAG',values='Relative_abundance_pct').loc[A.index,D.index];assert X.shape==(19,565) and not X.isna().any().any();mat[name]=X;meta.append((name,i,q,m))
S=[];G=[];guilds=pd.get_dummies(D.original_guild).astype(int)
for name,X in mat.items():
 assert np.allclose(X.sum(axis=1),100,rtol=0,atol=1e-7)
 W=X@B;assert np.allclose(W[['producer','salvager','predicted_nonproducer','archaea']].sum(axis=1),100)
 W['habitat']=old.habitat;W.loc['PM39','habitat']='Plastic';W['mapping']=name;S.append(W.reset_index(names='sample'))
 for g in guilds:
  U=X.mul(guilds[g],axis=1);P=U@B;den=U.sum(axis=1)
  for tr in traits:G.append((name,g,tr,P[tr].mean(),den.mean(),100*P[tr].mean()/den.mean() if den.mean()>0 else np.nan))
S=pd.concat(S,ignore_index=True);
# PM39 metadata correction: source BioSample SAMN61857634, SRR39757673, plastic debris.
metadata=old[['habitat']].rename(columns={'habitat':'previous_habitat'}).copy();metadata['habitat']=metadata.previous_habitat;metadata.loc['PM39','habitat']='Plastic';metadata.to_csv(o/'sample_habitat_metadata.tsv',sep='\t');
S.to_csv(o/'sample_profiles_all_mappings.tsv',sep='\t',index=False)
long=S.melt(id_vars=['mapping','sample','habitat'],value_vars=traits,var_name='trait',value_name='pct');long.to_csv(o/'sample_profiles_long.tsv',sep='\t',index=False)
H=long.groupby(['mapping','habitat','trait'],sort=False).pct.agg(mean_pct='mean',min_sample_pct='min',max_sample_pct='max',n_samples='size').reset_index();H.to_csv(o/'habitat_profiles_all_mappings.tsv',sep='\t',index=False)
M=long.groupby(['mapping','trait'],sort=False).pct.agg(mean_pct='mean',min_sample_pct='min',max_sample_pct='max',samples_ge_1pct=lambda x:(x>=1).sum()).reset_index();M.to_csv(o/'mapping_summary.tsv',sep='\t',index=False)
rem=M[M.mapping!='Original'];orig=M[M.mapping=='Original'].set_index('trait');E=rem.groupby('trait').agg(remap_mean_min=('mean_pct','min'),remap_mean_max=('mean_pct','max'),remap_sample_min=('min_sample_pct','min'),remap_sample_max=('max_sample_pct','max'),remap_samples_ge_1pct_min=('samples_ge_1pct','min'));E.insert(0,'original_mean',orig.mean_pct);E=E.loc[traits];E.to_csv(o/'sensitivity_summary.tsv',sep='\t')
O=long[long.mapping=='Original'][['sample','trait','pct']].rename(columns={'pct':'original_pct'});J=long[long.mapping!='Original'].merge(O,on=['sample','trait'],validate='many_to_one');J['delta_pp']=J.pct-J.original_pct;J['abs_delta_pp']=J.delta_pp.abs();J.to_csv(o/'paired_mapping_differences.tsv',sep='\t',index=False)
J.groupby(['mapping','trait']).abs_delta_pp.agg(median_abs_delta_pp='median',max_abs_delta_pp='max').to_csv(o/'paired_difference_summary.tsv',sep='\t')
pd.DataFrame(G,columns=['mapping','guild','trait','mean_community_pct','guild_mean_community_pct','pct_of_guild_mean_abundance']).to_csv(o/'guild_profiles_all_mappings.tsv',sep='\t',index=False)
# Paired within-profile contrasts; report ranges, not significance tests of mapping variants.
C=[]
for m,g in S.groupby('mapping',sort=False):
 for tr1,tr2 in [('any_unambiguous_dependent_marker','producer'),('either_dependent_without_any_candidate_alternative','producer'),('producer','salvager')]:
  delta=g[tr1]-g[tr2];C.append((m,tr1,tr2,delta.mean(),delta.min(),delta.max(),int((delta>0).sum())))
pd.DataFrame(C,columns=['mapping','trait1','trait2','mean_difference_pp','min_difference_pp','max_difference_pp','samples_trait1_gt_trait2']).to_csv(o/'within_sample_contrasts.tsv',sep='\t',index=False)
pd.DataFrame(meta,columns=['mapping','identity_pct','mapq','method']).to_csv(o/'mapping_metadata.tsv',sep='\t',index=False)
pd.DataFrame([(f.name,hashlib.sha256(f.read_bytes()).hexdigest()) for f in files],columns=['input','sha256']).to_csv(o/'input_sha256.tsv',sep='\t',index=False)
print(E.to_string());print('\nHabitat producer means\n',H[H.trait=='producer'].pivot(index='habitat',columns='mapping',values='mean_pct').round(2).to_string());print('\nBtuM\n',H[H.trait=='BtuM_core_residue_supported'].pivot(index='habitat',columns='mapping',values='mean_pct').round(2).to_string());print('\nUtilization - production\n',pd.DataFrame(C).to_string(index=False))
