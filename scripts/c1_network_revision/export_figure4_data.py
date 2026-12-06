#!/usr/bin/env python3
"""Generate Figure 4c,d source data from validated traits and original S3."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

SAMPLES = [f'Bio{i}' for i in (1,2,3,4,6,7,8,9)] + [f'PM{i}' for i in (27,28,29,30,39)] + ['EGGPM35','EGGPM36','PBB','PBT','CrabPM21','AnemPM22']


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ('traits','roles','s3','out'):
        p.add_argument('--'+arg, type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(a.traits, sep='\t').set_index('MAG')
    r = pd.read_csv(a.roles, sep='\t').set_index('MAG')
    s3 = pd.read_excel(a.s3, sheet_name='genome_quality').set_index('MAG')
    assert all(x.index.is_unique and len(x)==565 for x in (t,r,s3))
    assert set(t.index)==set(r.index)==set(s3.index)
    r = r.reindex(t.index)
    def flag(df, col):
        v = df[col]
        assert v.notna().all() and set(v.unique()) <= {True,False,0,1}, col
        return v.astype(bool)
    m = flag(t,'Canonical_MMO_alpha')
    mdh = flag(t,'MDH_validated_complete')
    fdh = flag(t,'Formate_oxidation_conservative')
    resp = flag(r,'formate_respiratory_FDH')
    s = flag(t,'Sulfur_and_carbon_core_proxy')
    assert (resp <= fdh).all()
    A = s3.loc[t.index,[k+' relative abundance (%)' for k in SAMPLES]].copy()
    A.columns = SAMPLES
    assert np.isfinite(A.to_numpy()).all() and (A>=0).all().all()
    np.testing.assert_allclose(A.sum(),100,atol=1e-6)
    c = {'Canonical MMO α':m, 'MDH, no canonical MMO α':mdh&~m,
         'FDH, neither MMO α nor MDH':fdh&~m&~mdh}
    d = {'MDH + respiratory FDH':s&mdh&resp, 'MDH + other FDH':s&mdh&fdh&~resp,
         'MDH only':s&mdh&~fdh, 'Respiratory FDH, no MDH':s&~mdh&resp,
         'Other FDH, no MDH':s&~mdh&fdh&~resp, 'Neither recovered':s&~mdh&~fdh}
    for name, masks, union, counts in [('c',c,m|mdh|fdh,[51,53,60]),('d',d,s,[7,2,2,13,11,32])]:
        membership = pd.DataFrame(masks)
        assert (membership.sum(axis=1)==union.astype(int)).all()
        assert list(membership.sum())==counts
        out = pd.DataFrame([A.loc[v].sum() for v in masks.values()],index=list(masks))
        out.index.name = 'category'
        np.testing.assert_allclose(out.sum(), A.loc[union].sum())
        out.insert(0,'n_MAGs',counts)
        out.to_csv(a.out/f'panel_{name}_source.tsv',sep='\t',float_format='%.10g')
        membership.to_csv(a.out/f'panel_{name}_membership.tsv',sep='\t')
    print('PASS: 565 MAGs, 19 samples; mutually exclusive classes and abundance totals verified.')

if __name__=='__main__':
    main()
