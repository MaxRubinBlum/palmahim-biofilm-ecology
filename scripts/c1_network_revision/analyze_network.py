#!/usr/bin/env python3
"""Revised C1 potential metabolic complementarity; no inferred flux."""
import argparse, hashlib, io, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HAB={**{f'Bio{i}':'carbonate' for i in [1,2,3,4,6,7,8,9]},**{f'PM{i}':'plastic' for i in [27,28,29,30,39]},'EGGPM35':'shark_egg_capsule','EGGPM36':'shark_egg_capsule','PBB':'ARMS','PBT':'ARMS','CrabPM21':'crab_carapace','AnemPM22':'anemone'}
CUTOFFS=[0,0.001,0.01,0.1,1.0] # percentage points, 0 = strictly positive
PRIMARY=.01

def save(d,p):
    d.to_csv(p,sep='\t',index=False,compression={'method':'gzip','mtime':0} if str(p).endswith('.gz') else None,float_format='%.12g')
def flag(t,c):
    v=t[c]; assert v.notna().all() and set(v.unique())<={True,False,0,1};return v.astype(bool).to_numpy()
def read_inputs(args):
    t=pd.read_csv(args.traits,sep='\t').set_index('MAG').sort_index(); assert len(t)==565 and t.index.is_unique
    s3=pd.read_excel(args.s3,sheet_name='genome_quality').set_index('MAG');assert s3.index.is_unique and set(s3.index)==set(t.index)
    s4=pd.read_excel(args.s4,sheet_name='S4_Ecological_Annotation',header=1).set_index('MAG').reindex(t.index);assert s4.index.is_unique and s4.Ecological_guild.equals(t.Ecological_guild) and s4.order.equals(t.order)
    samples=sorted(HAB);mats={}
    x=s3.loc[t.index,[s+' relative abundance (%)' for s in samples]].T;x.index=samples;mats['Original']=x.to_numpy(float)
    with tarfile.open(args.mapping) as ar:
        a=pd.read_csv(io.BytesIO(ar.extractfile('combined_results/MAG_abundance_long.tsv.gz').read()),compression='gzip',sep='\t')
        lengths=pd.read_csv(ar.extractfile('reference/MAG_lengths.tsv'),sep='\t').set_index('MAG').Length
    assert set(a.MAG)==set(t.index) and set(a.Sample)==set(samples) and len(a)==19*565*8
    assert not a.duplicated(['MAG','Sample','Identity','MAPQ','Method']).any()
    np.testing.assert_allclose(a.Aligned_bases/a.MAG.map(lengths),a.Mean_depth_proxy,rtol=1e-8,atol=1e-12)
    assert set(a.Method)=={'MAG_only','Competitive_exact'}
    for (method,i,q),g in a.groupby(['Method','Identity','MAPQ']):
        mats[f'{method}_{i}_MQ{q}']=g.pivot(index='Sample',columns='MAG',values='Relative_abundance_pct').loc[samples,t.index].to_numpy(float)
    assert len(mats)==9
    for A in mats.values():
        assert np.isfinite(A).all() and (A>=0).all();np.testing.assert_allclose(A.sum(axis=1),100,atol=1e-6)
    return t,s4,samples,mats

def main():
    p=argparse.ArgumentParser()
    for name in ['traits','s3','s4','mapping','out']:p.add_argument('--'+name,required=True,type=Path)
    args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    t,s4,samples,mats=read_inputs(args); mags=t.index.to_numpy();n=len(mags)
    f=lambda c:flag(t,c)
    mdh=f('MDH_complete_residue_supported');mmo=f('Canonical_MMO_cluster');mmoi=f('Canonical_MMO_alpha');fdh=f('Formate_oxidation_conservative');fdhi=f('Formate_oxidation_inclusive');resp=f('Formate_oxidation_respiratory_candidate');sol=f('Formate_oxidation_soluble_conservative');c1=f('Formate_production_C1_candidate');pfl=f('Formate_production_PFL_candidate');cf=f('Inorganic_carbon_fixation_core_proxy');cfi=f('Inorganic_carbon_fixation_inclusive_candidate');sox=f('Sulfur_oxidation_multicomponent_proxy');ru=f('Assimilation_RuMP_module_proxy');ser=f('Assimilation_serine_module_proxy');fas=f('Assimilation_formate_serine_candidate');h4f=f('Formate_H4F_link_candidate');
    assert np.array_equal(f('Methane_to_formate_candidate'),mmo&c1) and np.array_equal(f('Methane_to_formate_inclusive_candidate'),mmoi&c1)
    assert np.array_equal(c1|pfl,f('Formate_production_any_candidate')) and np.array_equal(resp|sol,fdh)
    assert (c1<=mdh).all() and (mmo<=mmoi).all() and (fdh<=fdhi).all() and (cf<=cfi).all()
    # One role per substrate conversion; route tags preserve overlaps without double counting edges.
    roles={
      'methanol_generation_candidate':mmo,'methanol_generation_inclusive':mmoi,
      'methanol_oxidative_conversion':mdh,'methanol_to_formate_candidate':c1,
      'methanol_to_CO2_oxidation_marker_chain':c1&fdh,
      'methane_derived_formate_candidate':mmo&c1,'methane_derived_formate_inclusive':mmoi&c1,
      'PFL_formate_generation_candidate':pfl,'formate_generation_union':c1|pfl,
      'formate_oxidative_utilization':fdh,'formate_oxidative_utilization_inclusive':fdhi,
      'formate_soluble_FDH':sol,'formate_respiratory_FDH':resp,
      'formate_FocA_candidate':f('FocA_candidate'),
      'methanol_assimilation_RuMP_proxy':mdh&ru,'methanol_assimilation_serine_proxy':mdh&ser,
      'methanol_assimilation_proxy_union':mdh&(ru|ser),
      'formate_assimilation_serine_H4F_proxy':fas,'formate_H4F_only_not_assimilation_evidence':h4f&~fas,
      'inorganic_carbon_fixation_proxy':cf,'inorganic_carbon_fixation_inclusive':cfi,
      'sulfur_carbon_FDH':sox&cf&fdh,'sulfur_carbon_respiratory_FDH':sox&cf&resp,
      'sulfur_carbon_MDH':sox&cf&mdh,'WL_direction_unresolved':f('WL_direction_unresolved_cluster'),
      'RuMP_entry_only_not_pathway':f('Assimilation_RuMP_entry_markers')&~ru}
    node=pd.DataFrame({'MAG':mags,'order':t.order,'genus':t.genus,'original_guild':t.Ecological_guild,'sulfur_oxidation_multicomponent':sox},index=t.index)
    for k,v in roles.items():node[k]=v
    node['original_mean_abundance_pct']=mats['Original'].mean(0);node['original_samples_at_0.01pct']=(mats['Original']>=PRIMARY).sum(0)
    save(node.reset_index(drop=True),out/'MAG_network_roles.tsv')
    # Bipartite edges are individual genomic capacities, independent of abundance. Formaldehyde is an internal intermediate, not a donor pool.
    specs=[('methanol_generation_candidate','generation','methanol','MAG_to_pool','candidate; export not demonstrated'),('methanol_oxidative_conversion','oxidative_conversion','methanol','pool_to_MAG','MDH; not necessarily energy-only'),('methanol_to_formate_candidate','generation','formate','MAG_to_pool','MDH plus downstream formaldehyde oxidation candidates'),('PFL_formate_generation_candidate','generation','formate','MAG_to_pool','PFL plus activase-family neighbor'),('formate_oxidative_utilization','oxidative_utilization','formate','pool_to_MAG','supported FDH oxidation potential; uptake and direction not measured'),('methanol_assimilation_RuMP_proxy','assimilation_proxy','methanol','pool_to_MAG','MDH plus canonical RuMP proxy; provisional'),('methanol_assimilation_serine_proxy','assimilation_proxy','methanol','pool_to_MAG','MDH plus canonical serine proxy; provisional'),('formate_assimilation_serine_H4F_proxy','assimilation_proxy','formate','pool_to_MAG','serine plus H4F proxy; provisional'),('inorganic_carbon_fixation_proxy','assimilation_proxy','environmental_DIC','pool_to_MAG','CBB/rTCA/HP-HB proxy; DIC origin unspecified')]
    bip=[]
    for role,layer,met,direction,note in specs:
        for j in np.flatnonzero(roles[role]):
            bip.append([mags[j],met,layer,direction,role,note])
    save(pd.DataFrame(bip,columns=['MAG','metabolite','layer','direction','role','interpretation']),out/'metabolite_role_edges_complete.tsv')
    prof=[];sumrows=[];all_edges=[];sample_edges=[];primary_edges=[];rankrows=[];orderrows=[];targetrows=[]
    primary_id={}; bymap={};
    for mapping,A in mats.items():
        for role,v in roles.items():
            for k,s in enumerate(samples):
                prof.append([mapping,s,HAB[s],role,int(v.sum()),int(((A[k]>=PRIMARY)&v).sum()),A[k,v].sum()])
        for tier,ms,fs in [('narrower',mmo,fdh),('inclusive',mmoi,fdhi)]:
            for metabolite,src,tgt in [('methanol',ms,mdh),('formate',c1|pfl,fs)]:
                si,ti=np.meshgrid(np.flatnonzero(src),np.flatnonzero(tgt),indexing='ij');si=si.ravel();ti=ti.ravel();keep=si!=ti;si,ti=si[keep],ti[keep]
                S=A[:,si];T=A[:,ti];geom=np.sqrt(S*T);mn=np.minimum(S,T)
                for subset,inc in [('all19',np.ones(len(samples),bool)),('without_anemone',np.array([s!='AnemPM22' for s in samples]))]:
                    ss=S[inc];tt=T[inc];gg=geom[inc];mm=mn[inc];names=np.array(samples)[inc];habs=np.array([HAB[s] for s in names]);
                    for cutoff in CUTOFFS:
                        ps=ss>0 if cutoff==0 else ss>=cutoff;pt=tt>0 if cutoff==0 else tt>=cutoff
                        co=ps&pt;k=co.sum(0);hab=np.zeros(len(si),bool)
                        for h in sorted(set(habs)):
                            ih=habs==h;hab|=ps[ih].any(0)&pt[ih].any(0)
                        assert (hab[k>0]).all()
                        gscore=(gg*co).mean(0);mscore=(mm*co).mean(0)
                        for required in (1,2):
                            sel=k>=required
                            sumrows.append([mapping,tier,subset,metabolite,cutoff,required,len(si),int(sel.sum()),int(hab.sum()),int((hab&(k==0)).sum()),len(set(si[sel])),len(set(ti[sel])),float(np.median(k[sel])) if sel.any() else np.nan,float(np.median(gscore[sel])) if sel.any() else np.nan])
                        if subset!='all19' or cutoff!=PRIMARY:continue
                        sel=k>0;idx=np.flatnonzero(sel)
                        d=pd.DataFrame({'mapping':mapping,'tier':tier,'metabolite':metabolite,'source':mags[si[idx]],'target':mags[ti[idx]],'source_order':t.order.to_numpy()[si[idx]],'target_order':t.order.to_numpy()[ti[idx]],'shared_samples':k[idx], 'shared_sample_names':[';'.join(names[co[:,j]]) for j in idx], 'mean_geometric_abundance_pct_all_samples':gscore[idx],'mean_min_abundance_pct_all_samples':mscore[idx],'mean_geometric_abundance_pct_shared_samples':(gg*co).sum(0)[idx]/k[idx], 'source_methane_linked':(ms[si[idx]] if metabolite=='methanol' else (ms&c1)[si[idx]]),'source_MDH_linked':(c1[si[idx]] if metabolite=='formate' else np.zeros(len(idx),bool)),'source_PFL_linked':(pfl[si[idx]] if metabolite=='formate' else np.zeros(len(idx),bool)),'target_respiratory_FDH':(resp[ti[idx]] if metabolite=='formate' else np.zeros(len(idx),bool)),'target_soluble_FDH':(sol[ti[idx]] if metabolite=='formate' else np.zeros(len(idx),bool)),'target_sulfur_and_carbon':(sox& (cf if tier=='narrower' else cfi))[ti[idx]],'target_lacking_canonical_MMO_and_MDH':(~mmoi&~mdh)[ti[idx]],'target_also_generates_same_metabolite':src[ti[idx]],'source_also_uses_same_metabolite':tgt[si[idx]]})
                        all_edges.append(d)
                        key=(mapping,tier,metabolite);bymap[key]=d
                        # Scores are ranking aids only; compare alternate ranking and edge sets.
                        if len(d)>1:
                            gtop=set(d.nlargest(min(100,len(d)),'mean_geometric_abundance_pct_all_samples')[['source','target']].itertuples(index=False,name=None))
                            for metric in ['shared_samples','mean_min_abundance_pct_all_samples','mean_geometric_abundance_pct_shared_samples']:
                                alt=d.sort_values([metric,'source','target'],ascending=[False,True,True]).head(100);atop=set(alt[['source','target']].itertuples(index=False,name=None))
                                rankrows.append([mapping,tier,metabolite,metric,float(spearmanr(d['mean_geometric_abundance_pct_all_samples'],d[metric]).statistic),len(gtop&atop),len(gtop|atop)])
                        if mapping=='Original' and tier=='narrower':
                            primary_edges.append(d)
                            for i,j in zip(*np.nonzero(co)):
                                sample_edges.append([names[i],habs[i],metabolite,mags[si[j]],mags[ti[j]],ss[i,j],tt[i,j],gg[i,j]])
                        # Independently quantify carriers with at least one eligible partner per sample.
                        for i,s in enumerate(names):
                            source_ids=np.unique(si[co[i]]);target_ids=np.unique(ti[co[i]]);st=target_ids[(sox& (cf if tier=='narrower' else cfi))[target_ids]]
                            targetrows.append([mapping,tier,metabolite,s,HAB[s],len(source_ids),len(target_ids),ss[i,co[i]].size,A[samples.index(s),source_ids].sum(),A[samples.index(s),target_ids].sum(),len(st),A[samples.index(s),st].sum(),int((~mmoi[target_ids]&~mdh[target_ids]).sum())])
    prof=pd.DataFrame(prof,columns=['mapping','sample','habitat','role','MAGs_with_role','MAGs_above_0.01pct','carrier_abundance_pct']);save(prof,out/'sample_role_profiles.tsv')
    r=prof.groupby(['mapping','role']).carrier_abundance_pct.agg(['min','median','max']).reset_index();save(r,out/'mapping_role_prevalence.tsv')
    sums=pd.DataFrame(sumrows,columns=['mapping','tier','sample_subset','metabolite','cutoff_pct','minimum_shared_samples','compatible_nonself_pairs','same_sample_edges','shared_habitat_edges','habitat_only_edges','source_MAGs','target_MAGs','median_shared_samples','median_geometric_score_pct']);save(sums,out/'edge_definition_sensitivity.tsv')
    all_e=pd.concat(all_edges,ignore_index=True);save(all_e,out/'all_mapping_primary_threshold_edges.tsv.gz')
    pe=pd.concat(primary_edges,ignore_index=True);save(pe,out/'projected_edges_complete.tsv');assert not pe.duplicated(['metabolite','source','target']).any() and not pe.source.eq(pe.target).any()
    samp=pd.DataFrame(sample_edges,columns=['sample','habitat','metabolite','source','target','source_abundance_pct','target_abundance_pct','geometric_abundance_pct']);save(samp,out/'projected_edges_by_sample.tsv.gz')
    assert len(samp)==pe.shared_samples.sum()
    target=pd.DataFrame(targetrows,columns=['mapping','tier','metabolite','sample','habitat','source_MAGs_with_partner','target_MAGs_with_partner','pair_count','source_abundance_pct_unique','target_abundance_pct_unique','sulfur_carbon_target_MAGs','sulfur_carbon_target_abundance_pct_unique','targets_lacking_MMO_and_MDH']);save(target,out/'sample_partner_summary.tsv')
    save(pd.DataFrame(rankrows,columns=['mapping','tier','metabolite','alternative_weight','spearman','top100_overlap','top100_union']),out/'weight_sensitivity.tsv')
    # Complete versus compact display: select 50 top edges per metabolite plus one best per carrier; deterministic tie break.
    displays=[]
    for met,g in pe.groupby('metabolite'):
        z=g.sort_values(['mean_geometric_abundance_pct_all_samples','source','target'],ascending=[False,True,True]);sel=set(z.head(50).index)|set(z.groupby('source',sort=False).head(1).index)|set(z.groupby('target',sort=False).head(1).index);displays.append(z.loc[z.index.isin(sel)])
    display=pd.concat(displays);save(display,out/'projected_edges_display.tsv');assert set(display.index)<=set(pe.index)
    for (mapping,tier,met),d in bymap.items():
        orig=bymap[('Original',tier,met)];a=set(orig[['source','target']].itertuples(index=False,name=None));b=set(d[['source','target']].itertuples(index=False,name=None));primary_id[(mapping,tier,met)]=len(a&b)
        if len(a|b):orderrows.append([mapping,tier,met,len(a),len(b),len(a&b),len(a|b),len(a&b)/len(a|b)])
    save(pd.DataFrame(orderrows,columns=['mapping','tier','metabolite','original_edges','mapping_edges','intersection','union','jaccard']),out/'mapping_edge_overlap.tsv')
    # Order-level display aggregations: number of compatible pairs, not independent interactions or flux.
    order=pe.groupby(['metabolite','source_order','target_order']).agg(compatible_pairs=('source','size'),sum_shared_sample_counts=('shared_samples','sum')).reset_index();save(order,out/'order_pair_summary.tsv')
    # Use a concise role summary rather than thousands of edge lines for main figure.
    rolecounts=pd.DataFrame([(k,int(v.sum())) for k,v in roles.items()],columns=['role','MAGs']);save(rolecounts,out/'role_counts.tsv')
    save(pd.DataFrame([(str(getattr(args,k)),hashlib.sha256(getattr(args,k).read_bytes()).hexdigest()) for k in ('traits','s3','s4','mapping')],columns=['input','SHA256']),out/'input_SHA256.tsv')
    print(f'PASS: {n} MAGs, {len(samples)} samples, {len(mats)} abundance matrices; {len(pe)} primary edges, {len(samp)} sample-pair records, {len(display)} display edges.')
if __name__=='__main__':main()
