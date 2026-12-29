from pathlib import Path
import argparse, zipfile, numpy as np,pandas as pd
p=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--previous',type=Path,default=p.parent/'Palmahim_Figures6_7_C1_split.zip');a=ap.parse_args()
with zipfile.ZipFile(a.previous) as z:
    def old(name):return pd.read_csv(z.open(next(k for k in z.namelist() if k.endswith('/'+name) or k==name)),sep='\t',compression='gzip' if name.endswith('.gz') else None)
    v=old('all_MAG_functional_transcription.tsv.gz');w=pd.read_csv(p/'all_MAG_functional_transcription.tsv.gz',sep='\t')
    keys=['MAG','sample','trait'];idx=['MAG','sample'];assert not w.duplicated(keys).any()
    fields=['target_CDS','detected_CDS','CDS_ge5','TPM','TPM_ge5','MAG_TPM','within_MAG_pct_ge5']
    common=set(v.trait)&set(w.trait);x=v[v.trait.isin(common)].set_index(keys).sort_index();y=w[w.trait.isin(common)].set_index(keys).sort_index()
    assert x.index.equals(y.index);np.testing.assert_allclose(x[fields],y[fields],rtol=1e-10,atol=1e-10,equal_nan=True)
    k=['target_CDS','detected_CDS','CDS_ge5','TPM','TPM_ge5','within_MAG_pct_ge5'];b=v[v.trait=='PmoBC'].set_index(idx).sort_index();c=w[w.trait.isin(['PmoB','PmoC'])].groupby(idx)[k].sum(min_count=1).sort_index();assert b.index.equals(c.index);np.testing.assert_allclose(b[k],c[k],rtol=1e-10,atol=1e-10,equal_nan=True)
    oldmem=old('trait_gene_membership.tsv.gz');mem=pd.read_csv(p/'trait_gene_membership.tsv.gz',sep='\t');B=set(mem.loc[mem.trait=='PmoB','gene']);C=set(mem.loc[mem.trait=='PmoC','gene']);assert not B&C and B|C==set(oldmem.loc[oldmem.trait=='PmoBC','gene'])
    np.testing.assert_allclose(w.mean_TPM_per_CDS_ge5,w.TPM_ge5/w.target_CDS.replace(0,np.nan),equal_nan=True);np.testing.assert_allclose(w.mean_within_MAG_pct_per_CDS_ge5,w.within_MAG_pct_ge5/w.target_CDS.replace(0,np.nan),equal_nan=True)
    for n in [6,7]:pd.testing.assert_frame_equal(old(f'Figure_{n}_population_data.tsv'),pd.read_csv(p/f'Figure_{n}_population_data.tsv',sep='\t'))
    lines=[f'PASS: {len(x)*len(fields):,} original numerical fields in {len(common)} unchanged categories.',f'PASS: {len(b)*len(k):,} numerical fields reconstruct original PmoBC; {len(B)} PmoB and {len(C)} PmoC distinct CDS, no overlap.',f'PASS: mean-per-CDS calculations for {len(w):,} MAG/sample/trait rows, all recovered curated CDS included.', 'PASS: population identities, selection, DNA and RNA abundance unchanged.','No new annotation, read mapping or statistical testing.']
    print('\n'.join(lines));(p/'revision_audit.txt').write_text('\n'.join(lines)+'\n')
    print(w[(w.MAG=='MAG054')&(w['sample']=='PM39')&w.trait.isin(['PmoA','PmoB','PmoC'])][['trait','target_CDS','TPM_ge5','mean_within_MAG_pct_per_CDS_ge5']].to_string(index=False))
