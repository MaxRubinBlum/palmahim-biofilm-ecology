#!/usr/bin/env python3
"""Compare frozen/controlled baseline/competitive counts and MAG-normalized TPM."""
import argparse, pathlib, itertools
import numpy as np
import pandas as pd
S=['PT9','PT10','PM39']; K=['Geneid','Chr','Start','End','Strand','Length']
def stream(path):
    for c in pd.read_csv(path,sep='\t',comment='#',chunksize=150000):
        if list(c.columns[:6])!=K or len(c.columns)!=9:raise ValueError(f'Unexpected featureCounts header: {path}')
        c.columns=K+S
        if not c.Length.eq(c.End-c.Start+1).all() or (c[S]<0).any().any():raise ValueError('Invalid CDS length/count')
        yield c
def write(df,p):df.to_csv(p,sep='\t',index=False,float_format='%.10g')
def main():
    p=argparse.ArgumentParser();p.add_argument('--frozen',required=True);p.add_argument('--baseline',required=True);p.add_argument('--competitive');p.add_argument('--targets',required=True);p.add_argument('--membership',required=True);p.add_argument('--mag-ref',required=True);p.add_argument('--out',required=True);p.add_argument('--test',action='store_true',help=argparse.SUPPRESS);a=p.parse_args();out=pathlib.Path(a.out);out.mkdir(exist_ok=True,parents=True)
    names=['frozen','baseline']+(['competitive'] if a.competitive else []);paths=[a.frozen,a.baseline]+([a.competitive] if a.competitive else [])
    target=pd.read_csv(a.targets,sep='\t');assert target.gene.is_unique;wanted=set(target.gene);parts=[];mags=[];tot={n:np.zeros(3,dtype=np.int64) for n in names};den={n:np.zeros(3) for n in names};delta=np.zeros(3,dtype=np.int64);adelta=np.zeros(3,dtype=np.int64);nrow=0
    for cc in itertools.zip_longest(*(stream(x) for x in paths)):
        if any(c is None for c in cc):raise ValueError('CDS row count mismatch')
        first=cc[0]
        for c in cc[1:]:
            if not first[K].equals(c[K]):raise ValueError('CDS identity/coordinate/order mismatch; stop rather than silently reorder')
        nrow+=len(first);mag=first.Geneid.str.split('_').str[0];mask=first.Geneid.isin(wanted);t=first.loc[mask,K].rename(columns={'Geneid':'gene'}).copy();t['MAG']=mag[mask].values
        delta+=(cc[1][S]!=first[S]).sum().to_numpy();adelta+=(cc[1][S]-first[S]).abs().sum().to_numpy(dtype=np.int64)
        for name,c in zip(names,cc):
            rpk=c[S].mul(1000).div(c.Length,axis=0);tot[name]+=c[S].sum().to_numpy(dtype=np.int64);den[name]+=rpk.sum().to_numpy();m=rpk.assign(MAG=mag).groupby('MAG')[S].sum();m.columns=[f'{name}_{s}_RPK' for s in S];mags.append(m)
            for s in S:t[f'{name}_{s}_count']=c.loc[mask,s].values
        parts.append(t)
    if not a.test:assert nrow==1954679 and tot['frozen'].tolist()==[1955119,1586148,783026]
    g=pd.concat(parts,ignore_index=True);assert g.gene.is_unique and set(g.gene)==wanted
    chk=g.merge(target,on=['gene','MAG','Chr','Start','End','Strand','Length'],validate='1:1');assert len(chk)==len(target)
    for s in S:assert chk[f'frozen_{s}_count'].eq(chk[s]).all()
    m=pd.concat(mags).groupby(level=0).sum().reset_index();ref=pd.read_csv(a.mag_ref,sep='\t');m=m.merge(ref,on='MAG',validate='1:1');assert len(m)==len(ref)
    for name in names:
        for j,s in enumerate(S):
            if den[name][j]<=0:raise ValueError(f'No assigned CDS for {name} {s}')
            m[f'{name}_{s}_MAG_TPM']=m[f'{name}_{s}_RPK']/den[name][j]*1e6
            g[f'{name}_{s}_TPM']=g[f'{name}_{s}_count']*1000/g.Length/den[name][j]*1e6
            g[f'{name}_{s}_qualifies']=g[f'{name}_{s}_count']>=5
            if name=='frozen':np.testing.assert_allclose(m[f'{name}_{s}_MAG_TPM'],m[f'{s}_MAG_TPM'],rtol=1e-8,atol=1e-8)
    audit=pd.DataFrame({'sample':S,'frozen_assigned_fragments':tot['frozen'],'baseline_assigned_fragments':tot['baseline'],'CDS_with_different_counts':delta,'absolute_count_difference':adelta});write(audit,out/'baseline_audit.tsv')
    write(m,out/'MAG_comparison.tsv');write(g,out/'target_CDS_comparison.tsv.gz')
    if not a.competitive:
        print(audit.to_string(index=False));return 0 if not delta.any() else 2
    membership=pd.read_csv(a.membership,sep='\t').drop_duplicates(['figure','marker','MAG','gene']);assert set(membership.gene)<=wanted
    j=membership.merge(g,on=['MAG','gene'],validate='m:1');rows=[]
    for name in names:
        for s in S:
            x=j.assign(qualifying_TPM=j[f'{name}_{s}_TPM'].where(j[f'{name}_{s}_qualifies'],0),qualified=j[f'{name}_{s}_qualifies'].astype(int));t=x.groupby(['figure','marker','MAG']).agg(target_CDS=('gene','size'),qualifying_CDS=('qualified','sum'),qualifying_TPM=('qualifying_TPM','sum')).reset_index();t=t.merge(m[['MAG',f'{name}_{s}_MAG_TPM']],on='MAG',validate='m:1').rename(columns={f'{name}_{s}_MAG_TPM':'MAG_TPM'});t['mean_within_MAG_pct']=100*t.qualifying_TPM/t.target_CDS/t.MAG_TPM.replace(0,np.nan);t['sample']=s;t['reference']=name;rows.append(t)
    write(pd.concat(rows,ignore_index=True),out/'marker_MAG_comparison.tsv.gz');write(pd.DataFrame([{'reference':n,'sample':s,'assigned_fragments':tot[n][i],'sum_RPK':den[n][i]} for n in names for i,s in enumerate(S)]),out/'library_CDS_summary.tsv')
    return 0
if __name__=='__main__':raise SystemExit(main())
