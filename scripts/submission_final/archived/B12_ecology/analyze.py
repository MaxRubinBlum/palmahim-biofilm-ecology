import argparse, pathlib, zipfile, tarfile, io, hashlib
import pandas as pd, numpy as np
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
p=argparse.ArgumentParser();p.add_argument('--root',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();r=a.root;o=a.out;o.mkdir(exist_ok=True,parents=True)
inputs=[]
def read(z,n):
 f=r/z;inputs.append(f)
 with zipfile.ZipFile(f) as zz:
  path=next(x for x in zz.namelist() if x.split('/')[-1]==n);d=pd.read_csv(zz.open(path),sep='\t').set_index('MAG').sort_index();assert len(d)==565 and d.index.is_unique;return d
S=read('B12_Shelton_stage.zip','MAG_Shelton_KO_classification.tsv'); T=read('B12_BtuM_residue_checkpoint.zip','MAG_transport_residue_supported.tsv'); L=read('B12_lower_ligand_checkpoint.zip','MAG_lower_ligand_remodeling.tsv'); R=read('B12_RNR_final_checkpoint.zip','MAG_RNR_final.tsv')
for d in [T,L,R]:
 assert d.index.equals(S.index) and d.KO_category.equals(S.KO_category) and d.Domain.equals(S.Domain)
f=r/'Supplementary_Tables.zip';inputs.append(f)
with zipfile.ZipFile(f) as z:
 Q=pd.read_excel(z.open('Supplementary_Table_S3_ATLAS_Summary.xlsx')).set_index('MAG').loc[S.index]
 U=pd.read_excel(z.open('Supplementary_Table_S4_Ecological_Annotation.xlsx'),header=1).set_index('MAG').loc[S.index]
assert Q.Domain.equals(S.Domain)
A=Q.filter(like=' relative abundance (%)');A.columns=A.columns.str.replace(' relative abundance (%)','',regex=False);assert A.shape==(565,19) and np.allclose(A.sum(),100)
f=r/'B12_baseline_sample_abundance.tsv';inputs.append(f);hab=pd.read_csv(f,sep='\t').set_index('sample').habitat.reindex(A.columns);assert hab.notna().all()
f=r/'Ecology_interaction_stage.tar(1).gz';inputs.append(f)
with tarfile.open(f) as t:E=pd.read_csv(t.extractfile('Ecology_interaction_stage/results/input_MAG_table.tsv'),sep='\t').set_index('MAG').reindex(S.index)
assert E.loc[S.Domain.eq('Bacteria'),'Domain'].equals(S.loc[S.Domain.eq('Bacteria'),'Domain'])
D=S.copy(); D['original_guild']=U.Ecological_guild;assert U.loc[S.Domain.eq('Bacteria'),'Ecological_guild'].equals(E.loc[S.Domain.eq('Bacteria'),'Ecological_guild']);D['order_key']=E.order_key;D['family_key']=E.family_key;D['order_quality_key']=E.order_quality_key
for src,cols in [(T,['BtuB','BtuB_TIGR_trusted','BtuB_TIGR_above_noise','BtuF','BtuC','BtuD','BtuFC','BtuFCD','CbrT','BtuM_core_residue_supported','BtuM_core_and_adjacent_BtuB','any_marker_core_BtuM']),(L,['BluB_KO','BluB_concordant','Bza_entry','Bza_complete_DMB','CobT','CobS','CbiZ_union','CbiR_KO','remodeling_marker','producer_DMB','producer_DMB_CobT']),(R,['MetH_supported','MetE_supported','MetH_without_MetE','NrdJ_unambiguous','class_I_pair_supported','class_III_pair_supported','NrdJ_without_any_candidate_I_III_pair','any_unambiguous_dependent_marker','either_dependent_without_any_candidate_alternative','bacterial_nonproducer_without_any_candidate_alternative','bacterial_predicted_nonproducer_without_any_candidate_alternative'])]:
 for c in cols:D[c]=src[c].astype(bool)
D['class_group']=T.class_group;D['producer']=D.Domain.eq('Bacteria')&D.KO_category.str.endswith('producer')&~D.KO_category.str.endswith('non-producer');D['high_confidence_producer']=D.Domain.eq('Bacteria')&D.KO_category.isin(['Very likely producer','Likely producer']);D['possible_producer']=D.producer&~D.high_confidence_producer;D['salvager']=D.Domain.eq('Bacteria')&D.KO_category.eq('Cobinamide salvage candidate');D['predicted_nonproducer']=D.Domain.eq('Bacteria')&D.KO_category.str.endswith('non-producer');D['archaea']=D.Domain.eq('Archaea');assert (D[['producer','salvager','predicted_nonproducer','archaea']].sum(axis=1)==1).all();D['HQ']=(D['Completeness (%)']>=90)&(D['Contamination (%)']<=5);D['quality80']=(D['Completeness (%)']>=80)&(D['Contamination (%)']<=5);D['strict_de_novo_bacteria']=D.de_novo_module_complete.astype(bool)&~D.archaea;D['mean_abundance_pct']=A.mean(axis=1);D.to_csv(o/'MAG_B12_integrated.tsv',sep='\t')
# Retain only named final traits in abundance matrix, not component steps/quality flags.
traits=['producer','high_confidence_producer','possible_producer','salvager','predicted_nonproducer','archaea','strict_de_novo_bacteria','BtuB','BtuB_TIGR_trusted','BtuM_core_residue_supported','BtuM_core_and_adjacent_BtuB','any_marker_core_BtuM','BtuFCD','BluB_KO','producer_DMB','remodeling_marker','MetH_supported','MetH_without_MetE','NrdJ_unambiguous','NrdJ_without_any_candidate_I_III_pair','any_unambiguous_dependent_marker','either_dependent_without_any_candidate_alternative','bacterial_nonproducer_without_any_candidate_alternative','bacterial_predicted_nonproducer_without_any_candidate_alternative']
B=D[traits].astype(int);W=A.T@B;W['habitat']=hab;W.to_csv(o/'sample_profiles.tsv',sep='\t',index_label='sample');W.groupby('habitat').mean().to_csv(o/'habitat_profiles.tsv',sep='\t');pd.DataFrame({'MAGs':B.sum(),'HQ_MAGs':B.loc[D.HQ].sum(),'mean_pct':W[traits].mean(),'min_sample_pct':W[traits].min(),'max_sample_pct':W[traits].max(),'samples_ge_1pct':(W[traits]>=1).sum()}).to_csv(o/'summary.tsv',sep='\t',index_label='trait')
G=[]
for g,x in D.groupby('original_guild'):
 for c in traits:G.append((g,c,len(x),int(x[c].sum()),x.loc[x[c].astype(bool),'mean_abundance_pct'].sum(),x.mean_abundance_pct.sum()))
pd.DataFrame(G,columns=['guild','trait','guild_MAGs','carrier_MAGs','mean_community_pct','guild_mean_community_pct']).to_csv(o/'guild_profiles.tsv',sep='\t',index=False)
# exact conditional tests, matching binary margins. Each MAG is one observation.
rows=[];strata=[]
for cohort,base in [('all_bacteria',D[~D.archaea]),('quality80',D[~D.archaea&D.quality80]),('HQ90',D[~D.archaea&D.HQ])]:
 for scheme in ['unadjusted','order_key','order_quality_key','family_key']:
  for contrast,group1,group0 in [('salvager_vs_producer','salvager','producer'),('salvager_vs_nonproducer','salvager','predicted_nonproducer')]:
   d=base[base[group1]|base[group0]].copy();d['group']=d[group1];d['all']='all'; key='all' if scheme=='unadjusted' else scheme
   for trait in ['BtuB','BtuM_core_residue_supported']:
    obs=0;expect=0;dist=np.array([1.]);lo=0;num=den=rd=wt=0.;k=0;eligible=0;pos=neg=ties=0
    for label,g in d.groupby(key,dropna=False):
     n=len(g);m=int(g.group.sum());t=int(g[trait].sum());a1=int((g.group&g[trait]).sum());b=m-a1;c=t-a1;dd=n-m-c
     if min(m,n-m,t,n-t)==0:continue
     l=max(0,m+t-n);h=min(m,t);v=np.arange(l,h+1);dist=np.convolve(dist,hypergeom.pmf(v,n,t,m));lo+=l;obs+=a1;expect+=m*t/n;k+=1;eligible+=n;num+=a1*dd/n;den+=b*c/n;dif=a1/m-c/(n-m);w=m*(n-m)/n;rd+=w*dif;wt+=w;pos+=dif>0;neg+=dif<0;ties+=dif==0
     strata.append((cohort,scheme,contrast,trait,label,n,a1,b,c,dd,dif))
    prob=float(dist[np.abs(np.arange(len(dist))+lo-expect)>=abs(obs-expect)-1e-10].sum()) if k else np.nan
    rows.append((cohort,scheme,contrast,trait,int(d.group.sum()),int((d.group&d[trait]).sum()),int((~d.group).sum()),int((~d.group&d[trait]).sum()),k,eligible,obs,expect,num/den if den else (np.inf if num else np.nan),rd/wt if wt else np.nan,min(prob,1) if k else np.nan,pos,neg,ties))
F=pd.DataFrame(rows,columns=['cohort','scheme','contrast','trait','n1','positive1','n0','positive0','informative_strata','informative_MAGs','observed_overlap','expected_overlap','MH_OR','weighted_RD','p','positive_strata','negative_strata','tied_strata']);F['q']=np.nan
for _,g in F.groupby(['cohort','scheme']):
 i=g.index[g.p.notna()]; F.loc[i,'q']=multipletests(F.loc[i,'p'],method='fdr_bh')[1] if len(i) else []
F.to_csv(o/'conditional_tests.tsv',sep='\t',index=False);pd.DataFrame(strata,columns=['cohort','scheme','contrast','trait','stratum','n','a','b','c','d','risk_difference']).to_csv(o/'conditional_strata.tsv',sep='\t',index=False)
pd.DataFrame([(str(f.name),hashlib.sha256(f.read_bytes()).hexdigest()) for f in inputs],columns=['input','sha256']).to_csv(o/'input_sha256.tsv',sep='\t',index=False)
print(F[['cohort','scheme','contrast','trait','informative_strata','informative_MAGs','MH_OR','weighted_RD','p','q']].to_string(index=False));print(W.groupby('habitat').mean()[['producer','salvager','any_unambiguous_dependent_marker','bacterial_nonproducer_without_any_candidate_alternative','BtuM_core_residue_supported']].to_string()); print('samples',W[traits].agg(['min','max','mean']).T.to_string())

# Leave-one-order-out diagnostic for the main contrast, using informative strata.
J=pd.DataFrame(strata,columns=['cohort','scheme','contrast','trait','stratum','n','a','b','c','d','risk_difference']);J=J[(J.cohort=='all_bacteria')&(J.scheme=='order_key')&(J.contrast=='salvager_vs_producer')];out=[]
for tr,g in J.groupby('trait'):
 for excluded in g.stratum:
  x=g[g.stratum!=excluded];dist=np.array([1.]);lo=0;obs=0;expect=0
  for _,k in x.iterrows():
   n=int(k.n);m=int(k.a+k.b);t=int(k.a+k.c);l=max(0,m+t-n);h=min(m,t);dist=np.convolve(dist,hypergeom.pmf(np.arange(l,h+1),n,t,m));lo+=l;obs+=k.a;expect+=m*t/n
  prob=float(dist[np.abs(np.arange(len(dist))+lo-expect)>=abs(obs-expect)-1e-10].sum());out.append((tr,excluded,len(x),x.n.sum(),min(prob,1)))
pd.DataFrame(out,columns=['trait','excluded_order','remaining_informative_orders','remaining_informative_MAGs','p_unadjusted_diagnostic']).to_csv(o/'leave_one_order_out.tsv',sep='\t',index=False)
