#!/usr/bin/env python3
"""Abundance-weighted traits and aggregation-aware label permutations. No remapping."""
import argparse, hashlib, json, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist

P=argparse.ArgumentParser()
P.add_argument('--s3',required=True,type=Path); P.add_argument('--s4',required=True,type=Path)
P.add_argument('--traits',required=True,type=Path); P.add_argument('--out',required=True,type=Path)
P.add_argument('--competitive',type=Path,help='Optional original competitive_mapping_results.tar.gz or MAG_abundance_long.tsv.gz')
P.add_argument('--permutations',type=int,default=9999); P.add_argument('--seed',type=int,default=20261205)
args=P.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
assert args.permutations>=99
hab={**{f'Bio{i}':'carbonate' for i in [1,2,3,4,6,7,8,9]},**{f'PM{i}':'plastic' for i in [27,28,29,30,39]},'EGGPM35':'shark_egg_capsule','EGGPM36':'shark_egg_capsule','PBB':'ARMS','PBT':'ARMS','CrabPM21':'crab_carapace','AnemPM22':'anemone'}
S3=pd.read_excel(args.s3,sheet_name='genome_quality').set_index('MAG'); S4=pd.read_excel(args.s4,sheet_name='S4_Ecological_Annotation',header=1).set_index('MAG'); T=pd.read_csv(args.traits,sep='\t').set_index('MAG')
assert S3.index.is_unique and S4.index.is_unique and T.index.is_unique and len(T)==565 and set(T.index)==set(S3.index)==set(S4.index)
ids=sorted(T.index); S3=S3.loc[ids]; S4=S4.loc[ids]; T=T.loc[ids]
assert S4.Ecological_guild.equals(T.Ecological_guild)
assert S4['order'].fillna('Unknown').equals(T['order'].fillna('Unknown'))
samples=list(hab); main=[s for s in samples if s!='AnemPM22']
A0=S3[[f'{s} relative abundance (%)' for s in samples]].T; A0.index=samples; A0=A0/100

def validate(A):
    assert A.index.is_unique and A.columns.is_unique and set(A.index)==set(samples) and set(A.columns)==set(ids)
    A=A.loc[samples,ids].astype(float); assert np.isfinite(A).all().all() and A.ge(0).all().all(); np.testing.assert_allclose(A.sum(axis=1),1,atol=1e-6)
    return A.div(A.sum(axis=1),axis=0)
A0=validate(A0)
As={'Original':A0}
if args.competitive:
    if tarfile.is_tarfile(args.competitive):
        with tarfile.open(args.competitive) as f:
            ns=[n for n in f.getnames() if n.endswith('/MAG_abundance_long.tsv.gz') or n=='MAG_abundance_long.tsv.gz']; assert len(ns)==1,ns
            rem=pd.read_csv(f.extractfile(ns[0]),compression='gzip',sep='\t')
    else: rem=pd.read_csv(args.competitive,sep='\t')
    assert not rem.duplicated(['Sample','MAG','Identity','MAPQ','Method']).any()
    assert set(rem.Identity)=={97,99} and set(rem.MAPQ)=={0,20} and set(rem.Method)=={'MAG_only','Competitive_exact'}
    for (m,i,q),g in rem.groupby(['Method','Identity','MAPQ']):
        As[f'{m}_ID{i}_MQ{q}']=validate(g.pivot(index='Sample',columns='MAG',values='Relative_abundance_pct')/100)

def flags(cols):
    d=T[cols]; assert d.isin([True,False,0,1]).all().all(); return d.astype(int)
core=['Canonical_MMO_cluster','MDH_complete_residue_supported','Formate_oxidation_conservative','Sulfur_oxidation_multicomponent_proxy','Dsr_reductive_family_pair_phylogeny','Inorganic_carbon_fixation_core_proxy']
incl=['Canonical_MMO_alpha','MDH_complete_residue_supported','Formate_oxidation_inclusive','Sulfur_oxidation_multicomponent_proxy','Dsr_reductive_family_pair_phylogeny','Inorganic_carbon_fixation_inclusive_candidate']
G=pd.get_dummies(S4.Ecological_guild,dtype=int); assert G.sum(axis=1).eq(1).all() and sorted(G.sum())==[56,56,68,385]
oldp=S4[['Methanotroph','Sulfur_oxidizing_autotroph','Autotrophic_carbon_fixation']].astype(int); assert oldp.isin([0,1]).all().all()
newp=flags(['Canonical_MMO_cluster','Sulfur_and_carbon_core_proxy','Inorganic_carbon_fixation_core_proxy'])
newpi=flags(['Canonical_MMO_alpha','Sulfur_and_carbon_inclusive_proxy','Inorganic_carbon_fixation_inclusive_candidate'])
panels={'original_guild':G,'original_primary':oldp,'revised_primary_core':newp,'revised_primary_inclusive':newpi,'metabolic_core':flags(core),'metabolic_inclusive':flags(incl)}
for name,f in panels.items(): f.to_csv(args.out/f'panel_{name}.tsv',sep='\t')
# Report all boolean trait prevalences separately, not as independent replicate data.
allf=flags([c for c in T if T[c].dtype==bool and c!='Alternative_carbon_focal_screened'])
profiles=[]; union=[]; distances=[]; nullrows=[]; draws=[]; blocks=[]

def metric(v,kind):
    if kind=='mean_absolute_pp':return 100*np.abs(v[...,ii,:]-v[...,jj,:]).mean(axis=(-2,-1))
    # Original manuscript: closure then square-root and Bray-Curtis. Zero rows explicitly handled.
    sums=v.sum(axis=-1,keepdims=True); z=np.sqrt(np.divide(v,sums,out=np.zeros_like(v),where=sums>0)); u=z[...,ii,:]; w=z[...,jj,:]; den=(u+w).sum(axis=-1); num=np.abs(u-w).sum(axis=-1)
    return np.divide(num,den,out=np.zeros_like(num),where=den>0).mean(axis=-1)

def grouping(labels):
    return [np.flatnonzero(labels==x) for x in np.unique(labels)]

def group_stats(g, f):
    # fraction of MAGs in groups with at least two distinct complete trait vectors
    varying=[a for a in g if len(a)>1 and np.unique(f[a],axis=0).shape[0]>1]
    return len(g),sum(len(a) for a in g if len(a)>1),sum(len(a) for a in varying)

def saveprof(method, panel, A, F):
    z=100*(A@F); z.index.name='sample'; z=z.reset_index().melt(id_vars='sample',var_name='trait',value_name='abundance_pct_MAG_catalogue'); z['mapping']=method; z['panel']=panel; z['habitat']=z['sample'].map(hab); profiles.append(z)

for method,A in As.items():
    saveprof(method,'all_traits',A,allf)
    for panel,F in panels.items():saveprof(method,panel,A,F)
    old=G['Methanotroph'].astype(bool)|G['Sulfur-oxidizing autotroph'].astype(bool)
    for n,v in [('old_MOB_or_SOB',old),('revised_MMO_or_sulfur_carbon_core',newp.iloc[:,0].astype(bool)|newp.iloc[:,1].astype(bool)),('revised_MMO_or_sulfur_carbon_inclusive',newpi.iloc[:,0].astype(bool)|newpi.iloc[:,1].astype(bool))]:
        for s,y in (100*(A@v.astype(int))).items():union.append([method,s,hab[s],n,y])
    a=A.loc[main].to_numpy(); ii,jj=np.triu_indices(len(main),1)
    # Strata fixed using the abundance matrix across included samples. Equal-sized bins by rank;
    # ties are kept together (quantile cut), including absent MAGs.
    bins=pd.qcut(a.mean(axis=0),5,duplicates='drop',labels=False); bins=np.nan_to_num(bins,nan=-1).astype(int).astype(str)
    domain=S4.Domain.fillna('Unknown').astype(str).to_numpy(); order=(S4.Domain.fillna('Unknown').astype(str)+'|'+S4['order'].fillna('Unknown').astype(str)).to_numpy()
    strata={'global':grouping(np.repeat('all',len(ids))), 'domain_abundance':grouping(np.char.add(np.char.add(domain.astype(str),'|'),bins)), 'within_order':grouping(order)}
    for name,v in [('taxonomic',a)]+[(n,a@f.to_numpy()) for n,f in panels.items()]:
        ss=v.sum(axis=1,keepdims=True); z=np.sqrt(np.divide(v,ss,out=np.zeros_like(v),where=ss>0)); num=np.abs(z[ii]-z[jj]).sum(axis=1); den=(z[ii]+z[jj]).sum(axis=1); d=np.divide(num,den,out=np.zeros_like(num),where=den>0)
        for k,(i,j) in enumerate(zip(ii,jj)): distances.append([method,name,main[i],main[j],hab[main[i]]==hab[main[j]],d[k],100*np.abs(v[i]-v[j]).mean() if name!='taxonomic' else np.nan])
    # One permutation assigns whole trait vectors to MAGs, same assignment across all samples.
    # Each null preserves trait prevalence and all co-occurrence patterns, not observed abundance-weighted prevalence.
    # Use a common draw sequence for panels and mapping variants. Chunking bounds memory.
    for panel,F in panels.items():
        f=F.to_numpy(dtype=float); v=a@f
        kinds=['hellinger_bray'] if panel.startswith('original') else ['hellinger_bray','mean_absolute_pp']
        for scheme,groups in strata.items():
            ng,nmove,nvar=group_stats(groups,f); blocks.append([method,panel,scheme,ng,nmove,nvar])
            rng=np.random.default_rng(args.seed); vals={k:[] for k in kinds}
            # Batch permutations of rows restricted to the prescribed strata.
            for start in range(0,args.permutations,128):
                b=min(128,args.permutations-start); perm=np.tile(np.arange(len(ids)),(b,1))
                for g in groups:
                    if len(g)>1:perm[:,g]=g[np.argsort(rng.random((b,len(g))),axis=1)]
                sim=np.einsum('sm,bmt->bst',a,f[perm],optimize=True)
                for k in kinds: vals[k].append(metric(sim,k))
            for k in kinds:
                x=np.concatenate(vals[k]); obs=float(metric(v,k)); assert np.isfinite(x).all() and np.isfinite(obs)
                mu=x.mean(); sd=x.std(ddof=1); p=(1+(x<=obs+1e-12).sum())/(len(x)+1)
                nullrows.append([method,panel,scheme,k,len(x),obs,mu,sd,*np.quantile(x,[.025,.5,.975]),(obs-mu)/sd if sd>1e-12 else np.nan,p,(1+(x>=obs-1e-12).sum())/(len(x)+1),ng,nvar])
                if method=='Original':draws.extend(zip([panel]*len(x),[scheme]*len(x),[k]*len(x),range(1,len(x)+1),x))
    print('Completed',method,flush=True)

def write(df,name):df.to_csv(args.out/name,sep='\t',index=False)
prof=pd.concat(profiles,ignore_index=True);write(prof,'sample_trait_profiles.tsv');write(prof.groupby(['mapping','panel','habitat','trait']).abundance_pct_MAG_catalogue.agg(['count','mean','median','min','max']).reset_index(),'habitat_trait_summary.tsv')
write(pd.DataFrame(union,columns=['mapping','sample','habitat','definition','abundance_pct_MAG_catalogue']),'producer_union.tsv')
write(pd.DataFrame(distances,columns=['mapping','panel','sample1','sample2','same_habitat','hellinger_bray','mean_absolute_pp']),'pairwise_distances.tsv')
write(pd.DataFrame(nullrows,columns=['mapping','panel','null','metric','n_permutations','observed','null_mean','null_sd','null_q025','null_median','null_q975','SES','p_lower','p_upper','n_strata','n_variable_MAGs']),'null_summary.tsv')
write(pd.DataFrame(blocks,columns=['mapping','panel','null','n_strata','n_MAGs_in_nonsingleton_strata','n_MAGs_in_variable_strata']),'null_strata.tsv')
pd.DataFrame(draws,columns=['panel','null','metric','draw','value']).to_csv(args.out/'original_null_draws.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
write(pd.DataFrame({'sample':samples,'habitat':[hab[s] for s in samples],'in_main_null':[s in main for s in samples]}),'sample_manifest.tsv')
write(pd.DataFrame([{'input':p.name,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in [args.s3,args.s4,args.traits]+([args.competitive] if args.competitive else [])]),'input_sha256.tsv')
print('PASS',len(ids),len(samples),len(main),len(As),'mapping datasets')
