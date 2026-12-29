#!/usr/bin/env python3
"""Integrate existing representative MAG gene IDs with the accepted strand-2 matrix."""
import argparse, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
S=['PT9','PT10','PM39']
EXPECTED_SHA='552e4275c812f30ec9462cba6c0a3a4c63674e5909c0e8dc72c718e84061bf89'
EXPECTED_COUNTS=[1955119,1586148,783026]
EXPECTED_ROWS=1954679
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
    return h.hexdigest()
def read(p,**kw):return pd.read_csv(p,sep='\t',**kw)
def write(d,p):d.to_csv(p,sep='\t',index=False,float_format='%.10g')
def quantify(countfile, targets, magref, c1ref):
    totals=np.zeros(3,dtype=np.int64)
    den=np.zeros(3)
    parts=[]; mags=[]; n=0
    wanted=set(targets)|set(c1ref.gene)
    for c in read(countfile,comment='#',chunksize=200000):
        c=c.rename(columns={'Geneid':'gene',**{'filtered/'+s+'.bam':s for s in S}})
        assert c.Length.gt(0).all() and c.Length.eq(c.End-c.Start+1).all()
        assert c[S].ge(0).all().all()
        c['MAG']=c.gene.str.split('_').str[0]
        n+=len(c)
        totals+=c[S].sum().to_numpy(dtype=np.int64)
        rp=c[S].mul(1000).div(c.Length,axis=0)
        den+=rp.sum().to_numpy()
        mags.append(rp.assign(MAG=c.MAG).groupby('MAG')[S].sum())
        a=c[c.gene.isin(wanted)][['gene','MAG','Chr','Start','End','Strand','Length']+S].copy()
        parts.append(a)
    assert n==EXPECTED_ROWS and totals.tolist()==EXPECTED_COUNTS
    x=pd.concat(parts,ignore_index=True)
    assert x.gene.is_unique and set(x.gene)==wanted, 'Missing or duplicated target/C1 CDS'
    for j,s in enumerate(S):x[s+'_TPM']=x[s]*1000/x.Length/den[j]*1e6
    mag=pd.concat(mags).groupby(level=0)[S].sum().div(den,axis=1)*1e6
    mag=mag.rename(columns={s:s+'_MAG_TPM' for s in S}).reset_index()
    assert set(mag.MAG)==set(magref.MAG) and len(mag)==565
    check=mag.merge(magref,on='MAG',validate='1:1',suffixes=('','_ref'))
    for s in S:
        np.testing.assert_allclose(check[s+'_MAG_TPM'],check[s+'_MAG_TPM_ref'],rtol=1e-8,atol=1e-8)
    cols=['gene','MAG','Chr','Start','End','Strand','Length']
    chk=c1ref.merge(x,on=cols,validate='1:1',suffixes=('_ref',''))
    assert len(chk)==len(c1ref)==628
    for s in S:
        assert chk[s].eq(chk[s+'_ref']).all()
        np.testing.assert_allclose(chk[s+'_TPM'],chk[s+'_TPM_ref'],rtol=1e-8,atol=1e-8)
    print('Count totals, 565 MAG TPM values and 628 C1 CDS agree with stage 4b.')
    return x[x.gene.isin(targets)].merge(magref,on='MAG',validate='m:1')
