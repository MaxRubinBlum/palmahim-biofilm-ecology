#!/usr/bin/env python3
"""Select two deterministic visualization subsets, not statistical networks."""
import sys
from pathlib import Path
import pandas as pd
import networkx as nx
src=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(src,sep='\t'); w='mean_geometric_abundance_pct_all_samples'
d=d.sort_values([w,'shared_samples','source','target','metabolite'],ascending=[False,False,True,True,True]).reset_index(drop=True)
assert not d.duplicated(['metabolite','source','target']).any()
assert (d.source!=d.target).all()
allnodes=sorted(set(d.source)|set(d.target))
top=pd.concat([d.groupby(['metabolite','source'],sort=False).head(3),d.groupby(['metabolite','target'],sort=False).head(3)]).drop_duplicates(['metabolite','source','target']).sort_index()
g=nx.Graph(); g.add_nodes_from(allnodes)
keep=set(d.groupby('metabolite').head(30).index)
g.add_edges_from(d.loc[sorted(keep),['source','target']].itertuples(index=False,name=None))
incident={n:d.index[(d.source==n)|(d.target==n)].tolist() for n in g}
while min(dict(g.degree()).values())<4:
    n=min(g,key=lambda n:(g.degree(n),n)); cand=[]
    for rank,i in enumerate(incident[n]):
        r=d.loc[i]; other=r.target if r.source==n else r.source
        if g.has_edge(n,other):continue
        cand.append(((rank+1)*(1+g.degree(other))**1.5,i,other))
    if not cand:raise ValueError(f'No eligible new neighbor: {n}')
    _,i,other=min(cand);keep.add(i);g.add_edge(n,other)
for keys,group in list(d.groupby(['metabolite','source']))+list(d.groupby(['metabolite','target'])):
    if not set(group.index)&keep:
        best=min(enumerate(group.itertuples()),key=lambda v:(v[0]+1)*(1+g.degree(v[1].source)+g.degree(v[1].target))**1.5)[1]
        keep.add(best.Index);g.add_edge(best.source,best.target)
for name,z in [('04_projected_edges_balanced',d.loc[sorted(keep)]),('05_projected_edges_top3',top)]:
    graph=nx.from_pandas_edgelist(z,'source','target'); deg=pd.Series(dict(graph.degree()))
    assert set(graph)==set(allnodes) and nx.is_connected(graph)
    assert not z.duplicated(['metabolite','source','target']).any()
    for endpoint in ['source','target']:
        assert set(zip(d.metabolite,d[endpoint]))==set(zip(z.metabolite,z[endpoint]))
    z.to_csv(out/(name+'.tsv'),sep='\t',index=False)
    print(name,len(z),z.metabolite.value_counts().to_dict(),len(graph),deg.min(),deg.median(),deg.max())
