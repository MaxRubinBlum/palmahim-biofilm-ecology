#!/usr/bin/env python3
"""Final Figure 4 network: restrict recipients, never infer flux."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx
from analyze_network import read_inputs, flag, HAB

KEYS=['source','target','metabolite']
WEIGHT='mean_geometric_abundance_pct_all_samples'

def balanced(d):
    d=d.sort_values([WEIGHT,'shared_samples','source','target','metabolite'],ascending=[False,False,True,True,True]).reset_index(drop=True)
    nodes=sorted(set(d.source)|set(d.target)); g=nx.Graph(); g.add_nodes_from(nodes)
    keep=set(d.groupby('metabolite').head(30).index)
    g.add_edges_from(d.loc[sorted(keep),['source','target']].itertuples(index=False,name=None))
    incident={n:d.index[(d.source==n)|(d.target==n)].tolist() for n in g}
    while min(dict(g.degree()).values())<4:
        n=min(g,key=lambda n:(g.degree(n),n)); cand=[]
        for rank,i in enumerate(incident[n]):
            r=d.loc[i]; other=r.target if r.source==n else r.source
            if not g.has_edge(n,other):
                cand.append(((rank+1)*(1+g.degree(other))**1.5,i,other))
        if not cand: raise ValueError(f'No eligible new neighbor: {n}')
        _,i,other=min(cand); keep.add(i); g.add_edge(n,other)
    for _,group in list(d.groupby(['metabolite','source']))+list(d.groupby(['metabolite','target'])):
        if not set(group.index)&keep:
            best=min(enumerate(group.itertuples()),key=lambda v:(v[0]+1)*(1+g.degree(v[1].source)+g.degree(v[1].target))**1.5)[1]
            keep.add(best.Index); g.add_edge(best.source,best.target)
    z=d.loc[sorted(keep)].copy(); graph=nx.from_pandas_edgelist(z,'source','target')
    assert set(graph)==set(nodes) and nx.is_connected(graph)
    assert not z.duplicated(KEYS).any()
    for endpoint in ['source','target']:
        assert set(zip(d.metabolite,d[endpoint]))==set(zip(z.metabolite,z[endpoint]))
    return z

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('traits','s3','s4','mapping','complete','out'): p.add_argument('--'+k,required=True,type=Path)
    a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
    t,_,samples,mats=read_inputs(a); mags=t.index.to_numpy(); f=lambda k:flag(t,k)
    mmo=f('Canonical_MMO_alpha'); ms=f('Canonical_MMO_cluster'); mdh=f('MDH_complete_residue_supported')
    fs=f('Formate_production_any_candidate'); fdh=f('Formate_oxidation_conservative'); resp=f('Formate_oxidation_respiratory_candidate')
    sc=f('Sulfur_oxidation_multicomponent_proxy')&f('Inorganic_carbon_fixation_core_proxy')
    assert (mmo.sum(),ms.sum(),mdh.sum(),fs.sum(),fdh.sum(),resp.sum(),sc.sum())==(51,45,96,77,138,56,67)
    d=pd.read_csv(a.complete,sep='\t'); assert len(d)==13244 and not d.duplicated(KEYS).any()
    assert (d.source!=d.target).all() and (set(d.source)|set(d.target))<=set(mags)
    full=d.loc[~d.target.isin(mags[mmo])].copy(); disp=balanced(full)
    assert (len(full),len(disp),len(set(disp.source)|set(disp.target)))==(8611,490,162)
    assert disp.metabolite.value_counts().to_dict()=={'formate':352,'methanol':138}
    full.to_csv(a.out/'complete_non_MMO_recipients.tsv',sep='\t',index=False)
    disp.to_csv(a.out/'01_edges.tsv',sep='\t',index=False)
    def eligible(s,t):
        z=s[:,None]&(t&~mmo)[None,:]; np.fill_diagonal(z,False); return z
    P=mats['Original']>=.01; shared=P.astype(np.int16).T@P.astype(np.int16); pos={m:i for i,m in enumerate(mags)}
    for met,s,v in [('methanol',ms,mdh),('formate',fs,fdh)]:
        i,j=np.where(eligible(s,v)&(shared>0)); z=full[full.metabolite==met]
        assert set(zip(mags[i],mags[j]))==set(zip(z.source,z.target))
        assert np.array_equal(z.shared_samples.to_numpy(),[shared[pos[x],pos[y]] for x,y in zip(z.source,z.target)])
    groups={
        'Methanol: MDH recipients lacking canonical MMO evidence':(ms,mdh&~mmo),
        'Formate: recipients lacking canonical MMO and MDH':(fs,fdh&~mmo&~mdh),
        'Formate: sulfur oxidation + carbon fixation recipients':(fs,fdh&sc),
        'Formate: sulfur oxidation + carbon fixation, respiratory FDH':(fs,fdh&sc&resp)}
    # All four previous target sets already exclude canonical MMO in these data.
    # Thus the earlier MMO-to-MMO-filtered null and coverage results for these
    # groups remain numerically applicable; verify that identity explicitly.
    assert all(not (v&mmo).any() for s,v in groups.values())
    rows=[]; summary=[]; counts=[]
    for mapping,A in mats.items():
        for cutoff in (.01,.1,1.):
            P=A>=cutoff; Sh=P.astype(np.int16).T@P.astype(np.int16)
            for met,s,v in [('methanol',ms,mdh),('formate',fs,fdh)]:
                V=eligible(s,v); counts.append([mapping,cutoff,met,int(V.sum()),int((V&(Sh>0)).sum()),int((V&(Sh>=2)).sum()),int(Sh[V].sum())])
            for role,(s,v) in groups.items():
                V=eligible(s,v); sample_rows=[]
                for n,(pres,ab) in enumerate(zip(P,A)):
                    ix=np.flatnonzero(pres&s); jx=np.flatnonzero(pres&v&~mmo)
                    vp=V[np.ix_(ix,jx)]; ns=vp.sum(0); linked=jx[ns>0]; multiple=jx[ns>=2]
                    mass=ab[jx].sum(); lm=ab[linked].sum()
                    q=dict(mapping=mapping,threshold_pct=cutoff,role=role,sample=samples[n],habitat=HAB[samples[n]],present_sources=len(ix),present_targets=len(jx),linked_targets=len(linked),linked_targets_multiple_sources=len(multiple),target_abundance_all_pct=ab[v].sum(),target_abundance_above_threshold_pct=mass,linked_target_abundance_pct=lm,linked_target_abundance_multiple_sources_pct=ab[multiple].sum(),fraction_above_threshold_target_mass_linked=lm/mass if mass else np.nan,median_sources_per_linked_target=np.median(ns[ns>0]) if len(linked) else np.nan,pair_sample_records=int(vp.sum()))
                    rows.append(q); sample_rows.append(q)
                z=pd.DataFrame(sample_rows); relevant=V&(Sh>0)
                summary.append(dict(mapping=mapping,threshold_pct=cutoff,role=role,source_catalogue=int(s.sum()),target_catalogue=int(v.sum()),eligible_pairs=int(V.sum()),observed_pairs=int(relevant.sum()),pairs_in_two_or_more_samples=int((V&(Sh>=2)).sum()),unique_targets_linked=int(relevant.any(0).sum()),samples_with_linked_targets=int((z.linked_targets>0).sum()),min_linked_abundance_pct=z.linked_target_abundance_pct.min(),median_linked_abundance_pct=z.linked_target_abundance_pct.median(),max_linked_abundance_pct=z.linked_target_abundance_pct.max(),median_sources_per_linked_target=z.median_sources_per_linked_target.median(),median_fraction_above_threshold_target_mass_linked=z.fraction_above_threshold_target_mass_linked.median(),pair_sample_records=int(z.pair_sample_records.sum())))
    for name,table in [('sample_target_coverage',pd.DataFrame(rows)),('coverage_summary',pd.DataFrame(summary)),('focused_edge_sensitivity',pd.DataFrame(counts,columns=['mapping','threshold_pct','metabolite','eligible_pairs','observed_pairs','pairs_in_two_or_more_samples','pair_sample_records']))]:
        table.to_csv(a.out/(name+'.tsv'),sep='\t',index=False)
    print('PASS: 8611 focused edges, 490 display edges, 162 MAGs; all four prior recipient groups exclude canonical MMO.')

if __name__=='__main__': main()
