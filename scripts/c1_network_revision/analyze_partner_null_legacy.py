#!/usr/bin/env python3
"""Descriptive complete-network analysis and exploratory conditional co-occurrence null.
Run from /mnt/data equivalent with --base PATH. No reduced network used for inference.
"""
import argparse, hashlib, tarfile, io
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser(); p.add_argument('--base',type=Path,default=Path('.'));p.add_argument('--out',type=Path,required=True);p.add_argument('--draws',type=int,default=499);p.add_argument('--model',choices=['habitat','order','both'],default='habitat');p.add_argument('--null-cutoffs',nargs='+',type=float,default=[.01,.1]);p.add_argument('--trades',type=int,default=20);a=p.parse_args(); b=a.base;o=a.out;o.mkdir(parents=True,exist_ok=True)
paths={'roles':b/'C1_network_revision/results/MAG_network_roles.tsv','s3':b/'files/Supplementary_Table_S3_ATLAS_Summary_FINAL.xlsx','mapping':b/'competitive_mapping_results.tar(1).gz','complete':b/'C1_no_MOB_MOB/complete_no_MOB_MOB.tsv','display':b/'C1_no_MOB_MOB/balanced_no_MOB_MOB.tsv'}
R=pd.read_csv(paths['roles'],sep='\t').set_index('MAG').sort_index(); assert len(R)==565 and R.index.is_unique
mags=R.index.to_numpy(); pos={m:i for i,m in enumerate(mags)}
def f(k):
    v=R[k];assert set(v.unique())<={True,False};return v.to_numpy(bool)
mmo=f('methanol_generation_inclusive');ms=f('methanol_generation_candidate');mdh=f('methanol_oxidative_conversion');fs=f('formate_generation_union');fdh=f('formate_oxidative_utilization');resp=f('formate_respiratory_FDH');sc=f('sulfur_oxidation_multicomponent')&f('inorganic_carbon_fixation_proxy');pfl=f('PFL_formate_generation_candidate');mdhs=f('methanol_to_formate_candidate')
assert (ms.sum(),mmo.sum(),mdh.sum(),fs.sum(),fdh.sum(),sc.sum(),resp.sum())==(45,51,96,77,138,67,56)
s3=pd.read_excel(paths['s3'],sheet_name='genome_quality').set_index('MAG').loc[mags]; cols=[k for k in s3 if k.endswith(' relative abundance (%)')]; samples=[k.split(' relative abundance (%)')[0] for k in cols]; assert len(samples)==19
hab=np.array(['carbonate' if s.startswith('Bio') else 'plastic' if s.startswith('PM') else 'shark egg capsule' if s.startswith('EGG') else 'ARMS' if s in ('PBB','PBT') else 'crab carapace' if s=='CrabPM21' else 'anemone' if s=='AnemPM22' else 'unknown' for s in samples]); assert 'unknown' not in hab
A0=s3[cols].to_numpy(float).T; matrices={'Original':A0}
with tarfile.open(paths['mapping']) as t:
    d=pd.read_csv(t.extractfile('combined_results/MAG_abundance_long.tsv.gz'),sep='\t',compression='gzip')
    for (i,m,method),g in d.groupby(['Identity','MAPQ','Method']):
        matrices[f'{method}_{i}_MQ{m}']=g.pivot(index='Sample',columns='MAG',values='Relative_abundance_pct').loc[samples,mags].to_numpy(float)
assert len(matrices)==9
for A in matrices.values():assert np.isfinite(A).all() and (A>=0).all() and np.allclose(A.sum(axis=1),100)
# Hypotheses/classes fixed before running. Routes are not inferred compound provenance.
groups={
 'Methanol: MDH recipients lacking canonical MMO evidence':(ms,mdh&~mmo),
 'Formate: recipients lacking canonical MMO and MDH':(fs,fdh&~mmo&~mdh),
 'Formate: sulfur oxidation + carbon fixation recipients':(fs,fdh&sc),
 'Formate: sulfur oxidation + carbon fixation, respiratory FDH':(fs,fdh&sc&resp),
}
def eligible(s,t):
    z=s[:,None]&t[None,:]&~(mmo[:,None]&mmo[None,:]);np.fill_diagonal(z,False);return z
valid={k:eligible(*v) for k,v in groups.items()}
# verify principal full filtered edge universe by reconstructing from original abundance
P=A0>=.01; shared=P.astype(np.int16).T@P.astype(np.int16); full=pd.read_csv(paths['complete'],sep='\t'); disp=pd.read_csv(paths['display'],sep='\t')
assert len(full)==10146 and len(disp)==523
keys=['source','target','metabolite'];assert set(disp[keys].itertuples(index=False,name=None))<=set(full[keys].itertuples(index=False,name=None))
for met,s,t in [('methanol',ms,mdh),('formate',fs,fdh)]:
    ii,jj=np.where(eligible(s,t)&(shared>0));actual={(mags[i],mags[j]) for i,j in zip(ii,jj)}; sub=full[full.metabolite==met];assert actual==set(zip(sub.source,sub.target));assert np.array_equal(sub.shared_samples.to_numpy(),np.array([shared[pos[i],pos[j]] for i,j in zip(sub.source,sub.target)]))
rows=[]; summary=[]; routes=[]
for mapping,A in matrices.items():
    for cutoff in (.01,.1,1.):
        P=A>=cutoff; Sh=P.astype(np.int16).T@P.astype(np.int16)
        for k,(s,t) in groups.items():
            V=valid[k]; relevant=V&(Sh>0);sample_rows=[]
            for n,(pres,ab) in enumerate(zip(P,A)):
                ix=np.where(pres&s)[0];jx=np.where(pres&t)[0]; vp=V[np.ix_(ix,jx)];nsource=vp.sum(axis=0);linked=jx[nsource>0];multiple=jx[nsource>=2];eligible_mass=ab[jx].sum();linked_mass=ab[linked].sum();allmass=ab[t].sum();
                q=dict(mapping=mapping,threshold_pct=cutoff,role=k,sample=samples[n],habitat=hab[n],present_sources=len(ix),present_targets=len(jx),linked_targets=len(linked),linked_targets_multiple_sources=len(multiple),target_abundance_all_pct=allmass,target_abundance_above_threshold_pct=eligible_mass,linked_target_abundance_pct=linked_mass,linked_target_abundance_multiple_sources_pct=ab[multiple].sum(),fraction_above_threshold_target_mass_linked=linked_mass/eligible_mass if eligible_mass else np.nan,median_sources_per_linked_target=np.median(nsource[nsource>0]) if len(linked) else np.nan,pair_sample_records=int(vp.sum()))
                rows.append(q);sample_rows.append(q)
                if k=='Formate: sulfur oxidation + carbon fixation recipients':
                    # Mutually exclusive potential donor classes; recipient may have multiple classes available.
                    masks=[ms&mdhs,~ms&mdhs,pfl];labels=['MMO-cluster and MDH-linked','Other MDH-linked (no complete MMO cluster)','PFL candidate']
                    for mask,label in zip(masks,labels):
                        av=(vp[mask[ix],:].sum(axis=0)>0);routes.append(dict(mapping=mapping,threshold_pct=cutoff,sample=samples[n],habitat=hab[n],source_class=label,linked_targets=int(av.sum()),linked_target_abundance_pct=ab[jx[av]].sum()))
            z=pd.DataFrame(sample_rows);summary.append(dict(mapping=mapping,threshold_pct=cutoff,role=k,source_catalogue=int(s.sum()),target_catalogue=int(t.sum()),eligible_pairs=int(V.sum()),observed_pairs=int(relevant.sum()),pairs_in_two_or_more_samples=int((V&(Sh>=2)).sum()),unique_targets_linked=int(relevant.any(axis=0).sum()),samples_with_linked_targets=int((z.linked_targets>0).sum()),min_linked_abundance_pct=z.linked_target_abundance_pct.min(),median_linked_abundance_pct=z.linked_target_abundance_pct.median(),max_linked_abundance_pct=z.linked_target_abundance_pct.max(),median_sources_per_linked_target=z.median_sources_per_linked_target.median(),median_fraction_above_threshold_target_mass_linked=z.fraction_above_threshold_target_mass_linked.median(),pair_sample_records=z.pair_sample_records.sum()))
pd.DataFrame(rows).to_csv(o/'sample_target_coverage.tsv',sep='\t',index=False);pd.DataFrame(summary).to_csv(o/'coverage_summary.tsv',sep='\t',index=False);pd.DataFrame(routes).to_csv(o/'sulfur_carbon_formate_source_classes.tsv',sep='\t',index=False)
# Exploratory null: Curveball trades within a substrate, preserving per-sample richness and each MAG's substrate-specific occupancy. Singleton samples fixed. Pair-sample totals (not independent edge observations).
# Four chains, each with 200 burn-in trades per replicated substrate, 20 trades per draw per substrate.
# Use simple exact count identity (source count * target count minus self and MMO-to-MMO, adding back MMO self). All four groups overlap; fourth is descriptive subset only, not a separate test.
Hs=[np.where(hab==h)[0] for h in sorted(set(hab)) if (hab==h).sum()>1]; G=list(groups)[:3]; S=np.stack([groups[k][0] for k in G],axis=1).astype(np.int32); T=np.stack([groups[k][1] for k in G],axis=1).astype(np.int32); M=mmo[:,None]
def stat(P):
    P=P.astype(np.int32); return ((P@S)*(P@T)-P@(S*T)-(P@(S*M))*(P@(T*M))+P@(S*T*M)).sum(axis=0)
orders=pd.factorize(R["order"].fillna("Unassigned"),sort=True)[0];norders=orders.max()+1
def trade(P,rng,indices,n,order_matched=False):
    for _ in range(n):
        i,j=rng.choice(indices,2,replace=False);diff=np.flatnonzero(P[i]!=P[j]); k=int(P[i,diff].sum());
        if k==0 or k==len(diff):continue
        if order_matched:
            group=orders[diff]; counts=np.bincount(group,minlength=norders); left=np.bincount(group,weights=P[i,diff],minlength=norders).astype(int)
            starts=np.cumsum(counts)-counts
            diff=diff[np.lexsort((rng.random(len(diff)),group))];group=orders[diff]
            pick=(np.arange(len(diff))-starts[group])<left[group]
            P[i,diff]=pick;P[j,diff]=~pick
        else:
            rng.shuffle(diff);P[i,diff]=False;P[j,diff]=True;P[i,diff[:k]]=True;P[j,diff[:k]]=False
null=[];ns=[]
for model,order_matched in [('habitat_richness',False),('habitat_richness_order',True)]:
    if a.model!='both' and order_matched!=(a.model=='order'):continue
    for mapping in ['Original','Competitive_exact_97_MQ0']:
        for cutoff in a.null_cutoffs:
            P0=matrices[mapping]>=cutoff;obs=stat(P0);assert all(obs[i]==int((P0.astype(np.int16).T@P0.astype(np.int16))[valid[k]].sum()) for i,k in enumerate(G))
            chains=[]
            for c in range(4):
                rng=np.random.default_rng(12062026+c);P=P0.copy();z=[]
                for ids in Hs:trade(P,rng,ids,200,order_matched)
                for draw in range(a.draws):
                    for ids in Hs:trade(P,rng,ids,a.trades,order_matched)
                    z.append(stat(P))
                assert np.array_equal(P.sum(axis=1),P0.sum(axis=1));assert all(np.array_equal(P[hab==h].sum(axis=0),P0[hab==h].sum(axis=0)) for h in set(hab));
                if order_matched:
                    assert all(np.array_equal(P[:,orders==q].sum(axis=1),P0[:,orders==q].sum(axis=1)) for q in range(norders))
                chains.append(np.array(z))
            Z=np.concatenate(chains);n=len(Z)
            for j,k in enumerate(G):
                v=Z[:,j]; hi=(1+(v>=obs[j]).sum())/(1+n);lo=(1+(v<=obs[j]).sum())/(1+n);rho=[np.corrcoef(z[:-1,j],z[1:,j])[0,1] if z[:,j].std()>0 else 0 for z in chains];mu=v.mean();sd=v.std(ddof=1)
                ns.append(dict(null_model=model,mapping=mapping,threshold_pct=cutoff,role=k,observed_pair_sample_count=obs[j],null_mean=mu,null_sd=sd,null_q025=np.quantile(v,.025),null_q975=np.quantile(v,.975),observed_expected_ratio=obs[j]/mu if mu else np.nan,p_enrichment=hi,p_depletion=lo,draws=n,chain_mean_min=min(z[:,j].mean() for z in chains),chain_mean_max=max(z[:,j].mean() for z in chains),max_abs_lag1=max(abs(x) for x in rho)))
                for c,z in enumerate(chains):
                    for i,vv in enumerate(z[:,j]):null.append((model,mapping,cutoff,k,c,i,vv))
N=pd.DataFrame(ns)
# Holm adjustment across three exploratory enrichment tests within each mapping/threshold configuration.
N['p_enrichment_Holm']=np.nan
for _,g in N.groupby(['null_model','mapping','threshold_pct']):
    ix=g.p_enrichment.sort_values().index;N.loc[ix,'p_enrichment_Holm']=np.minimum(1,np.maximum.accumulate(N.loc[ix,'p_enrichment'].to_numpy()*np.arange(len(ix),0,-1)))
N.to_csv(o/'conditional_null_summary.tsv',sep='\t',index=False);pd.DataFrame(null,columns=['null_model','mapping','threshold_pct','role','chain','draw','pair_sample_count']).to_csv(o/'conditional_null_draws.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame([(k,str(v.relative_to(b)),hashlib.sha256(v.read_bytes()).hexdigest()) for k,v in paths.items()],columns=['input','relative_path','sha256']).to_csv(o/'input_sha256.tsv',sep='\t',index=False)
print(pd.DataFrame(summary).query("mapping=='Original'").to_string(index=False));print(N.to_string(index=False))
