#!/usr/bin/env python3
"""Taxonomy-stratified interaction repertoire analysis; not a tree-based test."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, fisher_exact
from scipy.signal import convolve
from statsmodels.stats.multitest import multipletests

TRAITS=['T4a_pili','Tad_pili','T1SS','T2SS','T3SS','T5SS','T6SS']
p=argparse.ArgumentParser()
for a in ('s3','s4','traits','out'):p.add_argument('--'+a,required=True,type=Path)
p.add_argument('--permutations',type=int,default=9999);p.add_argument('--seed',type=int,default=20261205)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
s=pd.read_excel(a.s4,sheet_name='S4_Ecological_Annotation',header=1).set_index('MAG');q=pd.read_excel(a.s3,sheet_name='genome_quality').set_index('MAG');t=pd.read_csv(a.traits,sep='\t').set_index('MAG')
assert all(d.index.is_unique for d in (s,q,t)) and len(s)==565 and set(s.index)==set(q.index)==set(t.index)
t=t.loc[s.index];q=q.loc[s.index]
assert s.Ecological_guild.equals(t.Ecological_guild)
assert s[TRAITS].isin([0,1]).all().all()
assert s.Domain.equals(q.Domain)
d=s.join(q[['Completeness (%)','Contamination (%)','Genome size (bp)','Contigs']]);d=d.join(t[['Canonical_MMO_cluster','Sulfur_and_carbon_core_proxy','Sulfur_and_carbon_inclusive_proxy','Canonical_MMO_alpha']]);d=d[d.Domain=='Bacteria'].copy()
assert len(d)==559
roles={'original_MOB':'Methanotroph','original_SOB':'Sulfur_oxidizing_autotroph','revised_MMO_cluster':'Canonical_MMO_cluster','revised_SOB_core':'Sulfur_and_carbon_core_proxy','revised_MMO_alpha':'Canonical_MMO_alpha','revised_SOB_inclusive':'Sulfur_and_carbon_inclusive_proxy'}
# Fully nested keys. Unknown ranks are not pooled as if they represented one clade.
for rank in ['class','order','family','genus']:
    path=['phylum','class','order','family','genus']; cols=path[:path.index(rank)+1]
    d[rank+'_key']=d[cols].fillna('').agg('|'.join,axis=1)
    missing=d[cols].isna().any(axis=1);d.loc[missing,rank+'_key']='unresolved:'+d.index[missing]
d['order_quality_key']=d.order_key+'|Q'+pd.cut(d['Completeness (%)'],[-np.inf,80,90,95,np.inf],right=False,labels=['lt80','80to90','90to95','ge95']).astype(str)
cohorts={'all_bacteria':d,'quality80_contam5':d[(d['Completeness (%)']>=80)&(d['Contamination (%)']<=5)]}
assert a.permutations>=99
rng=np.random.default_rng(a.seed)
summary=[];prevalence=[];pairs=[];strata=[];tests=[];nulls=[];orders=[];loo=[]
def dispersion(counts,n):
    return (2*counts*(n-counts)).sum(axis=-1)/(n*(n-1)*len(TRAITS))
for cohort,dd in cohorts.items():
    X=dd[TRAITS].to_numpy(dtype=np.int64);nall=len(dd)
    for role,col in roles.items():
        z=dd[col].to_numpy(dtype=bool);n=int(z.sum());assert n>1
        A=X[z];obs=dispersion(A.sum(0),n)
        assert np.isclose(obs, np.mean(np.abs(A[:,None,:]-A[None,:,:]).sum(2)[np.triu_indices(n,1)])/len(TRAITS))
        for trait,j in zip(TRAITS,range(len(TRAITS))):
            prevalence.append([cohort,role,trait,n,int(A[:,j].sum()),float(A[:,j].mean()),nall-n,int(X[~z,j].sum()),float(X[~z,j].mean())])
        keys=dd.order_key.to_numpy();active=np.flatnonzero(z);p1,p2=np.triu_indices(n,1);same=keys[active[p1]]==keys[active[p2]];h=np.abs(A[p1]-A[p2]).mean(axis=1)
        for label,mask in [('all',np.ones(len(h),bool)),('same_order',same),('different_order',~same)]:
            pairs.append([cohort,role,label,int(mask.sum()),float(h[mask].mean()) if mask.any() else np.nan])
        for key,idx in dd.groupby('order_key',sort=True).indices.items():
            k=int(z[idx].sum());
            if k:orders.append([cohort,role,key,k,len(idx),k<len(idx)])
        for rank in ('global','class','order','family','order_quality'):
            groups={'all':np.arange(nall)} if rank=='global' else dd.groupby(rank+'_key',sort=True).indices
            counts=np.zeros((a.permutations,len(TRAITS)),np.int64);mixed=0;mixed_carriers=0;mixed_noncarriers=0
            for key,idx in groups.items():
                k=int(z[idx].sum());m=len(idx)
                if k==0:continue
                if k==m:counts+=X[idx].sum(0);continue
                mixed+=1;mixed_carriers+=k;mixed_noncarriers+=m-k
                # independent uniform samples without replacement, via random ranks
                draws=rng.random((a.permutations,m));chosen=np.argpartition(draws,k-1,axis=1)[:,:k]
                counts+=X[idx][chosen].sum(axis=1)
            vals=dispersion(counts,n);sd=vals.std(ddof=1);p_low=(1+np.count_nonzero(vals<=obs+1e-12))/(a.permutations+1)
            summary.append([cohort,role,rank,n,nall,int(dd.loc[z,'order_key'].nunique()),mixed,mixed_carriers,mixed_noncarriers,obs,float(vals.mean()),float(sd),float(np.quantile(vals,.025)),float(np.quantile(vals,.975)),float(p_low),float((obs-vals.mean())/sd) if sd>1e-12 else np.nan])
            nulls.append(pd.DataFrame({'cohort':cohort,'role':role,'stratification':rank,'replicate':np.arange(1,a.permutations+1),'dispersion':vals}))
            # Exact conditional trait association, conditional on fixed row and column margins in each stratum.
            for j,trait in enumerate(TRAITS):
                pmf=np.array([1.]);offset=0;observed=0;ex=0.;num=den=0.;delta_num=delta_den=0.;inform=0;info_carriers=info_controls=0
                for key,idx in groups.items():
                    m=len(idx);k=int(z[idx].sum());r=int(X[idx,j].sum());h=int(X[idx,j][z[idx]].sum());
                    if not (0<k<m and 0<r<m):continue
                    lo=max(0,k+r-m);hi=min(k,r);pr=hypergeom.pmf(np.arange(lo,hi+1),m,r,k)
                    pmf=convolve(pmf,pr,method='direct');offset+=lo;observed+=h;ex+=k*r/m;inform+=1;info_carriers+=k;info_controls+=m-k
                    b=k-h;c=r-h;dd0=m-k-c;num+=h*dd0/m;den+=b*c/m;w=k*(m-k)/m;delta_num+=w*(h/k-c/(m-k));delta_den+=w
                    if rank=='order':strata.append([cohort,role,trait,key,m,k,r,h,h/k,c/(m-k)])
                if inform:
                    grid=np.arange(len(pmf))+offset;pmf/=pmf.sum();p_two=float(pmf[np.abs(grid-ex)>=abs(observed-ex)-1e-10].sum());OR=num/den if den>0 else (np.inf if num>0 else np.nan);rd=delta_num/delta_den
                else:p_two=OR=rd=np.nan
                tests.append([cohort,role,rank,trait,inform,info_carriers,info_controls,OR,rd,p_two])
        # Leave-one-order-out of raw repertoire dispersion, only if >=2 carrier orders.
        for key in sorted(set(keys[z])):
            keep=z & (keys!=key);nn=keep.sum();
            if nn>=2:loo.append([cohort,role,key,int(nn),dispersion(X[keep].sum(0),nn)])

def save(name,rows,cols):
    df=pd.DataFrame(rows,columns=cols);df.to_csv(a.out/(name+'.tsv'),sep='\t',index=False);return df
sdf=save('dispersion_null_summary',summary,['cohort','role','stratification','n_carriers','n_pool','carrier_orders','mixed_strata','mixed_carriers','mixed_noncarriers','observed_mean_hamming','null_mean','null_sd','null_q025','null_q975','P_lower','SES'])
save('trait_prevalence',prevalence,['cohort','role','trait','n_carriers','positive_carriers','prevalence_carriers','n_noncarriers','positive_noncarriers','prevalence_noncarriers'])
save('pairwise_dispersion_by_order',pairs,['cohort','role','pair_type','n_pairs','mean_hamming'])
save('role_order_counts',orders,['cohort','role','order_key','carriers','all_MAGs','mixed'])
save('order_trait_strata',strata,['cohort','role','trait','order_key','n','n_carriers','n_trait_positive','n_both','carrier_prevalence','control_prevalence'])
save('leave_one_order_out',loo,['cohort','role','excluded_order_key','remaining_carriers','mean_hamming'])
f=pd.DataFrame(tests,columns=['cohort','role','stratification','trait','informative_strata','informative_carriers','informative_controls','MH_OR','weighted_risk_difference','P_exact_two_sided']);f['q_BH']=np.nan
# Separately report the 14 tests for each original/revised/sensitivity definition pair, within each cohort and rank.
f['definition_set']=f.role.map({k:('original' if k.startswith('original') else 'revised_primary' if k in ['revised_MMO_cluster','revised_SOB_core'] else 'revised_inclusive') for k in roles})
for _,g in f.groupby(['cohort','stratification','definition_set']):
    idx=g.index[g.P_exact_two_sided.notna()];
    if len(idx):f.loc[idx,'q_BH']=multipletests(f.loc[idx,'P_exact_two_sided'],method='fdr_bh')[1]
f.to_csv(a.out/'trait_associations.tsv',sep='\t',index=False)
draws_all=pd.concat(nulls,ignore_index=True)
draws_all.to_csv(a.out/'dispersion_null_draws.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
contrasts=[]
for cohort,dd in cohorts.items():
    for left,right in [('original_MOB','original_SOB'),('revised_MMO_cluster','revised_SOB_core'),('revised_MMO_alpha','revised_SOB_inclusive')]:
        for rank in ['order','family','order_quality']:
            # Pools for the two roles must be disjoint for independent conditional draws.
            lset=set(dd.loc[dd[roles[left]].astype(bool),rank+'_key']);rset=set(dd.loc[dd[roles[right]].astype(bool),rank+'_key'])
            assert not lset.intersection(rset)
            l=draws_all[(draws_all.cohort==cohort)&(draws_all.role==left)&(draws_all.stratification==rank)].dispersion.to_numpy()
            r=draws_all[(draws_all.cohort==cohort)&(draws_all.role==right)&(draws_all.stratification==rank)].dispersion.to_numpy()
            vals=r-l
            obs_l=sdf[(sdf.cohort==cohort)&(sdf.role==left)&(sdf.stratification==rank)].observed_mean_hamming.iloc[0]
            obs_r=sdf[(sdf.cohort==cohort)&(sdf.role==right)&(sdf.stratification==rank)].observed_mean_hamming.iloc[0]
            obs=obs_r-obs_l
            contrasts.append([cohort,left,right,rank,obs,float(vals.mean()),float(np.quantile(vals,.025)),float(np.quantile(vals,.975)),(1+int((vals>=obs-1e-12).sum()))/(len(vals)+1)])
save('dispersion_contrasts',contrasts,['cohort','MOB_role','SOB_role','stratification','observed_SOB_minus_MOB','null_mean','null_q025','null_q975','P_upper'])
d.to_csv(a.out/'input_MAG_table.tsv',sep='\t');
with open(a.out/'input_sha256.tsv','w') as out:
    out.write('input\tsha256\n');
    for name in ['s3','s4','traits']:
        file=getattr(a,name);out.write(f'{name}\t{hashlib.sha256(file.read_bytes()).hexdigest()}\n')
(a.out/'settings.json').write_text(json.dumps({'seed':a.seed,'permutations':a.permutations,'traits':TRAITS,'bacterial_only':True},indent=2)+'\n')
print(sdf.query("cohort=='all_bacteria' and stratification in ['global','order','family']").to_string(index=False))
