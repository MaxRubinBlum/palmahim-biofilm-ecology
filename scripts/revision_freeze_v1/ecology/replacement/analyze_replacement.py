#!/usr/bin/env python3
"""Descriptive abundance-weighted taxonomic turnover among carriers of functional traits."""
import argparse, hashlib, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import combinations

p=argparse.ArgumentParser()
for k in ['s3','s4','traits','competitive','previous','out']:
    p.add_argument('--'+k,required=True,type=Path)
a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
S3=pd.read_excel(a.s3,sheet_name='genome_quality').set_index('MAG')
S4=pd.read_excel(a.s4,sheet_name='S4_Ecological_Annotation',header=1).set_index('MAG')
T=pd.read_csv(a.traits,sep='\t').set_index('MAG')
meta=pd.read_csv(a.previous/'sample_manifest.tsv',sep='\t').set_index('sample')
ids=sorted(T.index); samples=list(meta.index)
assert len(ids)==565 and len(samples)==19 and all(x.index.is_unique and set(x.index)==set(ids) for x in [S3,S4,T])
S3=S3.loc[ids]; S4=S4.loc[ids]; T=T.loc[ids]
assert S4.Ecological_guild.equals(T.Ecological_guild)
assert S4['order'].fillna('Unknown').equals(T['order'].fillna('Unknown'))
assert meta.index.is_unique and meta.in_main_null.sum()==18
inputs=[a.s3,a.s4,a.traits,a.competitive]
prevsha=pd.read_csv(a.previous/'input_sha256.tsv',sep='\t').set_index('input').sha256
hashes={x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in inputs}
assert set(hashes.values())==set(prevsha.values)
A0=S3[[s+' relative abundance (%)' for s in samples]].T; A0.index=samples
As={'Original':A0/100}
with tarfile.open(a.competitive) as f:
    name=[n for n in f.getnames() if n.endswith('/MAG_abundance_long.tsv.gz')]; assert len(name)==1
    R=pd.read_csv(f.extractfile(name[0]),sep='\t',compression='gzip')
assert len(R)==19*565*8 and not R.duplicated(['Sample','MAG','Identity','MAPQ','Method']).any()
for (m,i,q),g in R.groupby(['Method','Identity','MAPQ']):
    As[f'{m}_ID{i}_MQ{q}']=g.pivot(index='Sample',columns='MAG',values='Relative_abundance_pct')/100
assert len(As)==9
for name,A in As.items():
    assert A.index.is_unique and A.columns.is_unique and set(A.index)==set(samples) and set(A.columns)==set(ids)
    A=A.loc[samples,ids]; assert np.isfinite(A).all().all() and A.ge(0).all().all()
    np.testing.assert_allclose(A.sum(axis=1),1,atol=1e-6)
    As[name]=A.div(A.sum(axis=1),axis=0)
# Report selected biological traits, not independent dimensions; no panel optimization.
traits={
 'methane_oxidation':('Canonical_MMO_cluster','Canonical_MMO_alpha'),
 'methanol_oxidation':('MDH_complete_residue_supported','MDH_complete_residue_supported'),
 'formate_oxidation':('Formate_oxidation_conservative','Formate_oxidation_inclusive'),
 'sulfur_oxidation':('Sulfur_oxidation_multicomponent_proxy','Sulfur_oxidation_multicomponent_proxy'),
 'reductive_Dsr':('Dsr_reductive_family_pair_phylogeny','Dsr_reductive_family_pair_phylogeny'),
 'inorganic_C_fixation':('Inorganic_carbon_fixation_core_proxy','Inorganic_carbon_fixation_inclusive_candidate'),
 'sulfur_plus_C_fixation':('Sulfur_and_carbon_core_proxy','Sulfur_and_carbon_inclusive_proxy'),
 'respiratory_FDH':('Formate_oxidation_respiratory_candidate','Formate_oxidation_respiratory_candidate'),
 'sulfur_C_fixation_plus_FDH':('Sulfur_and_carbon_core_with_FDH','Sulfur_and_carbon_core_with_FDH'),
}
# Last joint trait uses core definition only. Original interaction assignments are descriptive/provisional.
interaction=['T4a_pili','Tad_pili','T1SS','T2SS','T3SS','T5SS','T6SS']
# Only known order labels grouped; unknown order is left separate for each MAG.
orders=(S4.Domain.fillna('Unknown').astype(str)+'|'+S4['order'].fillna('Unknown').astype(str)).to_numpy(dtype=object)
for i,ident in enumerate(ids):
    if pd.isna(S4.loc[ident,'order']): orders[i]='Unresolved|'+ident
orderlabels, orderidx=np.unique(orders,return_inverse=True)
O=np.eye(len(orderlabels))[orderidx]
F={}
for label,(c,inc) in traits.items():
    for tier,col in [('core',c),('inclusive',inc)]:
        if tier=='inclusive' and c==inc: continue
        assert T[col].isin([0,1,True,False]).all()
        F[(label,tier)]=T[col].astype(bool).to_numpy()
for col in interaction:
    assert S4[col].isin([0,1,True,False]).all(),col
    F[(col,'original_interaction')]=S4[col].astype(bool).to_numpy()
profile=[]; pairs=[]; inv=[]; orderrows=[]
for (trait,tier),flag in F.items():
    inv.append([trait,tier,int(flag.sum()),len(set(orders[flag])),','.join(np.array(ids)[flag])])

def effective(x):
    if x.sum()<=0:return np.nan,np.nan,np.nan
    p=x/x.sum(); p=p[p>0]; return np.exp(-np.sum(p*np.log(p))),1/np.sum(p*p),p.max()
for name,A in As.items():
    X=A.to_numpy()
    for (trait,tier),flag in F.items():
        v=X*flag; w=v@O; tot=v.sum(axis=1)
        for i,s in enumerate(samples):
            e1,e2,dom=effective(v[i]); o1,o2,odom=effective(w[i]); im=int(v[i].argmax()); io=int(w[i].argmax())
            profile.append([name,trait,tier,s,meta.loc[s,'habitat'],bool(meta.loc[s,'in_main_null']),100*tot[i],(v[i]>0).sum(),(w[i]>0).sum(),e1,e2,dom,ids[im] if tot[i]>0 else '',o1,o2,odom,orderlabels[io] if tot[i]>0 else ''])
            for k in np.flatnonzero(w[i]>0):
                orderrows.append([name,trait,tier,s,orderlabels[k],100*w[i,k],w[i,k]/tot[i]])
        for i,j in combinations(range(len(samples)),2):
            s,t=samples[i],samples[j]; l,h=sorted([tot[i],tot[j]])
            ov=np.minimum(v[i],v[j]).sum(); oo=np.minimum(w[i],w[j]).sum()
            assert -1e-12<=ov<=oo+1e-12 and oo<=l+1e-12
            # Identity of equivalent capacity is a mathematical overlap, not realized turnover or activity.
            if l>0:
                same=ov/l; within=(oo-ov)/l; across=(l-oo)/l
                assert abs(same+within+across-1)<1e-10
                cb=.5*np.abs(v[i]/tot[i]-v[j]/tot[j]).sum()
                co=.5*np.abs(w[i]/tot[i]-w[j]/tot[j]).sum()
                assert co<=cb+1e-12
            else: same=within=across=cb=co=np.nan
            bc_total=.5*np.abs(X[i]-X[j]).sum()
            # |v_i-v_j| = |tot_i-tot_j| + 2*(min(tot_i,tot_j)-overlap)
            np.testing.assert_allclose(np.abs(v[i]-v[j]).sum(),h-l+2*(l-ov),atol=1e-12)
            pairs.append([name,trait,tier,s,t,meta.loc[s,'habitat'],meta.loc[t,'habitat'],meta.loc[s,'habitat']==meta.loc[t,'habitat'],bool(meta.loc[s,'in_main_null'] and meta.loc[t,'in_main_null']),100*tot[i],100*tot[j],100*l,100*h,l/h if h>0 else np.nan,100*ov,100*oo,100*(l-ov),same,within,across,cb,co,bc_total])
P=pd.DataFrame(profile,columns=['mapping','trait','tier','sample','habitat','main_sample','prevalence_pct','detected_MAGs','detected_orders','effective_MAGs_Shannon','effective_MAGs_Simpson','dominant_MAG_fraction','dominant_MAG','effective_orders_Shannon','effective_orders_Simpson','dominant_order_fraction','dominant_order'])
D=pd.DataFrame(pairs,columns=['mapping','trait','tier','sample1','sample2','habitat1','habitat2','same_habitat','main_pair','prevalence1_pct','prevalence2_pct','min_prevalence_pct','max_prevalence_pct','prevalence_ratio','shared_MAG_mass_pp','shared_order_mass_pp','unmatched_shared_capacity_pp','same_MAG_share','within_order_unmatched_share','between_order_unmatched_share','conditional_MAG_BC','conditional_order_BC','whole_community_BC'])
# Validate prevalence against previous results for all selected metabolic columns, across nine mappings.
old=pd.read_csv(a.previous/'sample_trait_profiles.tsv',sep='\t').query("panel=='all_traits'")
for (trait,tier),f in F.items():
    if tier=='original_interaction':continue
    col=traits[trait][tier=='inclusive']; z=P[(P.trait==trait)&(P.tier==tier)].merge(old[old.trait==col],on=['mapping','sample'],validate='one_to_one')
    assert len(z)==19*9
    np.testing.assert_allclose(z.prevalence_pct,z.abundance_pct_MAG_catalogue,atol=1e-10)
# Threshold sensitivity, not selected on outcome: 0.1, 1, 5% of MAG-relative abundance in both samples.
# Main comparison is between substrate classes, 18 original samples; all 19 preserved and separately summarized.
rows=[]; occ=[]
for (name,trait,tier),g in D.groupby(['mapping','trait','tier'],sort=False):
    for scope,h in [('main18',g[g.main_pair]),('all19',g)]:
        for typ,k in [('all_pairs',h),('between_habitats',h[~h.same_habitat]),('within_habitat',h[h.same_habitat])]:
            for cutoff in [.1,1,5]:
                j=k[k.min_prevalence_pct>=cutoff-1e-12]
                cols=['min_prevalence_pct','prevalence_ratio','same_MAG_share','within_order_unmatched_share','between_order_unmatched_share','conditional_MAG_BC','conditional_order_BC','unmatched_shared_capacity_pp','whole_community_BC']
                vals=j[cols].median().tolist()
                rows.append([name,trait,tier,scope,typ,cutoff,len(k),len(j),*vals])
for (name,trait,tier),g in P.groupby(['mapping','trait','tier'],sort=False):
    for scope,h in [('main18',g[g.main_sample]),('all19',g)]:
        for cutoff in [.1,1,5]:
            k=h[h.prevalence_pct>=cutoff-1e-12]
            # Per habitat minimum is more informative than pooling a rare trait from one sample.
            counts=k.groupby('habitat').size(); allcounts=h.groupby('habitat').size()
            occ.append([name,trait,tier,scope,cutoff,len(h),len(k),len(allcounts),len(counts),int((counts.reindex(allcounts.index,fill_value=0)==allcounts).sum()),h.prevalence_pct.min(),h.prevalence_pct.median(),h.prevalence_pct.max(),k.effective_MAGs_Shannon.median(),k.effective_orders_Shannon.median(),k.dominant_MAG_fraction.median()])
Q=pd.DataFrame(rows,columns=['mapping','trait','tier','scope','pair_type','cutoff_pct','n_possible_pairs','n_eligible_pairs']+['median_'+c for c in cols])
U=pd.DataFrame(occ,columns=['mapping','trait','tier','scope','cutoff_pct','n_samples','n_occupied_samples','n_habitats','n_occupied_habitats','n_habitats_all_samples_occupied','min_prevalence_pct','median_prevalence_pct','max_prevalence_pct','median_effective_MAGs','median_effective_orders','median_dominant_MAG_fraction'])
H=P.groupby(['mapping','trait','tier','habitat']).agg(n_samples=('sample','size'),min_prevalence_pct=('prevalence_pct','min'),median_prevalence_pct=('prevalence_pct','median'),max_prevalence_pct=('prevalence_pct','max')).reset_index()
# Full joint metabolic profile prevalence: all six core traits, mutually exclusive combinations.
keys=['methane_oxidation','methanol_oxidation','formate_oxidation','sulfur_oxidation','reductive_Dsr','inorganic_C_fixation']
B=np.column_stack([F[(k,'core')] for k in keys]); codes=np.array([''.join(map(str,row.astype(int))) for row in B]); joint=[]
for mapping,A in As.items():
    for code in sorted(set(codes)):
        mask=codes==code
        for s,x in (100*A.loc[:,mask].sum(axis=1)).items():joint.append([mapping,s,meta.loc[s,'habitat'],code,','.join(k for k,v in zip(keys,code) if v=='1') or 'none_of_six_recovered',int(mask.sum()),x])
J=pd.DataFrame(joint,columns=['mapping','sample','habitat','profile_code','profile_traits','catalogue_MAGs','prevalence_pct'])
np.testing.assert_allclose(J.groupby(['mapping','sample']).prevalence_pct.sum(),100)
# Save deterministic tables.
for n,df in [('trait_inventory',pd.DataFrame(inv,columns=['trait','tier','catalogue_MAGs','catalogue_order_groups','MAGs'])),('sample_carrier_profiles',P),('pairwise_carrier_turnover',D),('pair_summary',Q),('occupancy_summary',U),('habitat_prevalence',H),('order_contributions',pd.DataFrame(orderrows,columns=['mapping','trait','tier','sample','order','prevalence_pct','share_of_trait'])),('joint_metabolic_profiles',J),('input_sha256',pd.DataFrame(list(hashes.items()),columns=['input','sha256']))]:
    df.to_csv(a.out/(n+'.tsv'),sep='\t',index=False,float_format='%.12g')
print('PASS',len(As),'matrices',len(F),'trait definitions',len(P),'sample rows',len(D),'pairwise rows',len(Q),'summary rows')
# Compact reporting tables, distinct from underlying pairwise observations.
main=Q.query("scope=='main18' and pair_type=='between_habitats' and cutoff_pct==1").copy()
main['median_unmatched_MAG_share']=1-main.median_same_MAG_share
main['median_between_order_unmatched_share']=main.median_between_order_unmatched_share.clip(0,1)
metrics=['n_eligible_pairs','median_unmatched_MAG_share','median_between_order_unmatched_share','median_conditional_MAG_BC','median_conditional_order_BC','median_prevalence_ratio','median_unmatched_shared_capacity_pp']
compact=main.groupby(['trait','tier'])[metrics].agg(['min','max']); compact.columns=['_'.join(c) for c in compact.columns]; compact.reset_index().to_csv(a.out/'mapping_turnover_ranges.tsv',sep='\t',index=False,float_format='%.12g')
main.query("mapping=='Original'").to_csv(a.out/'original_between_habitat_turnover.tsv',sep='\t',index=False,float_format='%.12g')
metrics=['n_occupied_samples','n_occupied_habitats','median_effective_MAGs','median_effective_orders','median_prevalence_pct']
occ=U.query("scope=='all19' and cutoff_pct==1").groupby(['trait','tier'])[metrics].agg(['min','max']); occ.columns=['_'.join(c) for c in occ.columns]; occ.reset_index().to_csv(a.out/'mapping_occupancy_ranges.tsv',sep='\t',index=False,float_format='%.12g')
