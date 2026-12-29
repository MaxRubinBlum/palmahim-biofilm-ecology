#!/usr/bin/env python3
"""Verify archived competitive abundance inputs, then summarize ecology sensitivity."""
import argparse, hashlib, tarfile
from pathlib import Path
import pandas as pd
import numpy as np
p=argparse.ArgumentParser()
p.add_argument('--archive',type=Path,required=True)
p.add_argument('--out',type=Path,required=True,help='Existing analyze_ecology.py output directory')
args=p.parse_args()
with tarfile.open(args.archive) as t:
    rem=pd.read_csv(t.extractfile('combined_results/MAG_abundance_long.tsv.gz'),sep='\t',compression='gzip')
    lengths=pd.read_csv(t.extractfile('reference/MAG_lengths.tsv'),sep='\t').set_index('MAG').Length
    assert len(lengths)==565 and lengths.index.is_unique and lengths.gt(0).all()
    assert len(rem)==19*565*4*2 and not rem.duplicated(['Sample','MAG','Identity','MAPQ','Method']).any()
    np.testing.assert_allclose(rem.Aligned_bases/rem.MAG.map(lengths),rem.Mean_depth_proxy)
    np.testing.assert_allclose(rem.groupby(['Sample','Identity','MAPQ','Method']).Relative_abundance_pct.sum(),100)
    for (m,i,q),g in rem.groupby(['Method','Identity','MAPQ']):
        wide=pd.read_csv(t.extractfile(f'combined_results/{m}_abundance_ID{i}_MQ{q}.tsv'),sep='\t',index_col=0)
        x=g.pivot(index='MAG',columns='Sample',values='Relative_abundance_pct')
        assert x.shape==wide.shape==(565,19) and set(x.index)==set(wide.index) and set(x.columns)==set(wide.columns)
        np.testing.assert_allclose(x.loc[wide.index,wide.columns],wide)
print('PASS: archive depth proxies, normalization, all eight wide matrices and long table reconcile.')
r=args.out
ns=pd.read_csv(r/'null_summary.tsv',sep='\t')
assert len(ns)==270 and ns.n_permutations.eq(9999).all()
d=pd.read_csv(r/'pairwise_distances.tsv',sep='\t')
d.groupby(['mapping','panel']).hellinger_bray.mean().unstack().to_csv(r/'mapping_mean_dissimilarity.tsv',sep='\t')
ns.groupby(['panel','metric','null']).agg(observed_min=('observed','min'),observed_max=('observed','max'),p_lower_min=('p_lower','min'),p_lower_max=('p_lower','max'),n_nominal_below_005=('p_lower',lambda x:(x<.05).sum())).to_csv(r/'mapping_null_ranges.tsv',sep='\t')
u=pd.read_csv(r/'producer_union.tsv',sep='\t')
u.groupby(['mapping','definition']).abundance_pct_MAG_catalogue.agg(['min','median','max']).to_csv(r/'mapping_producer_summary.tsv',sep='\t')
uw=u.pivot(index=['mapping','sample'],columns='definition',values='abundance_pct_MAG_catalogue')
rows=[]
for col in ['revised_MMO_or_sulfur_carbon_core','revised_MMO_or_sulfur_carbon_inclusive']:
    x=(uw[col]-uw.old_MOB_or_SOB).abs().groupby('mapping').agg(['median','max']).reset_index()
    x['definition']=col
    rows.append(x)
pd.concat(rows).to_csv(r/'mapping_reannotation_absolute_difference_pp.tsv',sep='\t',index=False)
print('PASS: 270 null summaries, 9 mapping conditions.')
