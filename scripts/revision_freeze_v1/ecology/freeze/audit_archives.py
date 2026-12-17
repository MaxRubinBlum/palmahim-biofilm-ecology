#!/usr/bin/env python3
"""Audit archived numerical summaries without re-running ecological models."""
from pathlib import Path
import hashlib, tarfile, gzip, io, csv
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
A=ROOT/'archives'
def get(name):
    f=list(A.glob(name+'.tar*.gz')); assert len(f)==1, f
    return f[0]
def load(stage,file):
    with tarfile.open(get(stage)) as t:
        b=t.extractfile(stage+'/results/'+file).read()
    if file.endswith('.gz'): b=gzip.decompress(b)
    return pd.read_csv(io.BytesIO(b),sep='\t')
def close(x,y):
    np.testing.assert_allclose(x,y,rtol=1e-9,atol=2e-10,equal_nan=True)
M='Ecology_mapping_sensitivity'; R='Ecology_replacement_stage'; I='Ecology_interaction_stage'
reports=[]
def passed(check,n):
    reports.append((check,n,'PASS')); print('PASS',check,n)
with (ROOT/'archive_manifest.tsv').open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        p=ROOT/row['path']; assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']
        with tarfile.open(p) as t:
            for item in t:
                if item.isfile(): t.extractfile(item).read()
passed('archive_checksums_and_readability',3)
a=load(M,'input_sha256.tsv'); b=load(R,'input_sha256.tsv'); c=load(I,'input_sha256.tsv'); pd.testing.assert_frame_equal(a,b)
assert a.sha256.iloc[:3].tolist()==c.sha256.tolist()
passed('shared_recorded_source_hashes',4)
s=load(M,'null_summary.tsv'); d=load(M,'original_null_draws.tsv.gz'); assert len(s)==270 and s.mapping.nunique()==9 and len(d)==299970
for k,g in d.groupby(['panel','null','metric']):
    z=s[(s.mapping=='Original')&(s.panel==k[0])&(s['null']==k[1])&(s.metric==k[2])]; assert len(z)==1
    z=z.iloc[0]; v=g.value.to_numpy(); assert len(v)==9999 and g.draw.nunique()==9999
    close([z.null_mean,z.p_lower,z.p_upper,z.null_q025,z.null_median,z.null_q975],[v.mean(),(1+(v<=z.observed).sum())/10000,(1+(v>=z.observed).sum())/10000,*np.quantile(v,[.025,.5,.975])])
passed('original_null_summary_groups',30)
x=load(R,'pairwise_carrier_turnover.tsv'); p=load(R,'sample_carrier_profiles.tsv'); q=load(R,'pair_summary.tsv'); o=load(R,'occupancy_summary.tsv'); assert len(x)==30780 and len(p)==3420
v=x[x.min_prevalence_pct>0]
close(v.same_MAG_share+v.within_order_unmatched_share+v.between_order_unmatched_share,1)
close(x.min_prevalence_pct-x.shared_MAG_mass_pp,x.unmatched_shared_capacity_pp)
assert (x.shared_MAG_mass_pp<=x.shared_order_mass_pp+2e-10).all() and (x.shared_order_mass_pp<=x.min_prevalence_pct+2e-10).all()
passed('carrier_overlap_decompositions',len(x))
keys=['mapping','trait','tier']; groups=dict(tuple(x.groupby(keys))); pg=dict(tuple(p.groupby(keys)))
for row in q.itertuples(index=False):
    h=groups[(row.mapping,row.trait,row.tier)]
    if row.scope=='main18': h=h[h.main_pair]
    if row.pair_type=='between_habitats': h=h[~h.same_habitat]
    if row.pair_type=='within_habitat': h=h[h.same_habitat]
    j=h[h.min_prevalence_pct>=row.cutoff_pct-1e-12]; assert len(h)==row.n_possible_pairs and len(j)==row.n_eligible_pairs
    for col in ['min_prevalence_pct','prevalence_ratio','same_MAG_share','within_order_unmatched_share','between_order_unmatched_share','conditional_MAG_BC','conditional_order_BC','unmatched_shared_capacity_pp','whole_community_BC']:
        close(getattr(row,'median_'+col),j[col].median() if len(j) else np.nan)
passed('carrier_pair_summary_rows',len(q))
for row in o.itertuples(index=False):
    h=pg[(row.mapping,row.trait,row.tier)]
    if row.scope=='main18': h=h[h.main_sample]
    j=h[h.prevalence_pct>=row.cutoff_pct-1e-12]
    counts=j.groupby('habitat').size(); allcounts=h.groupby('habitat').size()
    assert (len(h),len(j),len(allcounts),len(counts),int((counts.reindex(allcounts.index,fill_value=0)==allcounts).sum()))==(row.n_samples,row.n_occupied_samples,row.n_habitats,row.n_occupied_habitats,row.n_habitats_all_samples_occupied)
    close([row.min_prevalence_pct,row.median_prevalence_pct,row.max_prevalence_pct],[h.prevalence_pct.min(),h.prevalence_pct.median(),h.prevalence_pct.max()])
    close([row.median_effective_MAGs,row.median_effective_orders,row.median_dominant_MAG_fraction],[j.effective_MAGs_Shannon.median(),j.effective_orders_Shannon.median(),j.dominant_MAG_fraction.median()] if len(j) else [np.nan]*3)
passed('carrier_occupancy_summary_rows',len(o))
d=load(I,'dispersion_null_draws.tsv.gz'); s=load(I,'dispersion_contrasts.tsv'); g=dict(tuple(d.groupby(['cohort','role','stratification']))); assert len(g)==60 and len(d)==599940
for row in s.itertuples(index=False):
    l=g[(row.cohort,row.MOB_role,row.stratification)].sort_values('replicate'); r=g[(row.cohort,row.SOB_role,row.stratification)].sort_values('replicate'); assert len(l)==len(r)==9999 and np.array_equal(l.replicate,r.replicate)
    v=r.dispersion.to_numpy()-l.dispersion.to_numpy(); close([row.null_mean,row.null_q025,row.null_q975,row.P_upper],[v.mean(),*np.quantile(v,[.025,.975]),(1+(v>=row.observed_SOB_minus_MOB-1e-12).sum())/10000])
passed('interaction_dispersion_contrasts',len(s))
with (ROOT/'audit_summary.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['check','n','status']); w.writerows(reports)
