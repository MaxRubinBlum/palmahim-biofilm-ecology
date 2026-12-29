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
def summarize(x,registry,traits,out):
    assert set(x.gene)==set(registry.gene)
    tcols=['MAG','KO_category','de_novo_module_complete','de_novo_expanded_CobG_only',
           'MetH_supported','MetE_supported','NrdJ_supported','BtuM_candidate']
    x=x.merge(traits[tcols],on='MAG',validate='m:1')
    for s in S:
        x[s+'_within_MAG_pct']=100*x[s+'_TPM']/x[s+'_MAG_TPM'].replace(0,np.nan)
    # Retain length diagnostics without silently filtering real genes.
    lens=registry[['gene','protein_length']].dropna().drop_duplicates()
    audit=lens.merge(x[['gene','Length']],on='gene',validate='m:1')
    audit['CDS_minus_3aa']=audit.Length-3*audit.protein_length
    audit['length_compatible']=audit.CDS_minus_3aa.between(0,3)
    write(audit,out/'B12_CDS_length_audit.tsv')
    # Prodigal CDS partial endpoints can leave 1-2 extra nucleotides.
    if not audit.length_compatible.all():
        print('WARNING: protein/CDS length differences; review B12_CDS_length_audit.tsv before interpreting affected genes.')
    write(x,out/'B12_distinct_CDS_expression.tsv')
    e=registry.merge(x,on=['gene','MAG'],validate='m:1')
    write(e,out/'B12_gene_evidence_expression.tsv')
    # Count each CDS once within a category; source/tier memberships may overlap.
    cat=e.drop_duplicates(['category','gene'])
    marker=e.drop_duplicates(['category','marker','gene'])
    def aggregate(d,keys):
        result=[]
        for key,g in d.groupby(keys,dropna=False):
            if not isinstance(key,tuple):key=(key,)
            for s in S:
                hit=g[g[s]>=5]
                result.append(dict(zip(keys,key),sample=s,CDS=g.gene.nunique(),MAGs=g.MAG.nunique(),
                                   detected_CDS=int(g[s].gt(0).sum()),detected_CDS_ge5=len(hit),
                                   detected_MAGs_ge5=hit.MAG.nunique(),TPM=g[s+'_TPM'].sum(),
                                   TPM_ge5=hit[s+'_TPM'].sum()))
        return pd.DataFrame(result)
    write(aggregate(cat,['category']),out/'B12_category_expression.tsv')
    write(aggregate(marker,['category','marker']),out/'B12_marker_expression.tsv')
    write(aggregate(cat,['category','Ecological_guild']),out/'B12_guild_expression.tsv')
    write(aggregate(cat,['category','KO_category']),out/'B12_producer_category_expression.tsv')
    pop=aggregate(cat,['category','MAG','Ecological_guild','KO_category'])
    # Add MAG transcript denominator for each sample to the MAG-category table.
    den=mag_den=x[['MAG']+[s+'_MAG_TPM' for s in S]].drop_duplicates()
    den=den.melt(id_vars='MAG',var_name='sample',value_name='MAG_TPM')
    den['sample']=den['sample'].str.replace('_MAG_TPM','',regex=False)
    pop=pop.merge(den,on=['MAG','sample'],validate='m:1')
    pop['within_MAG_pct']=100*pop.TPM/pop.MAG_TPM.replace(0,np.nan)
    write(pop,out/'B12_MAG_category_expression.tsv')
    print('Distinct B12 CDS:',len(x),'evidence memberships:',len(e))
    print(aggregate(cat,['category']).to_string(index=False))
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--countfile',type=Path,required=True)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();o=a.out;d=a.inputs
    actual=sha(a.countfile)
    assert actual==EXPECTED_SHA,'Count matrix is not the accepted stage 4b strand-2 input'
    r=read(d/'B12_gene_registry.tsv')
    m=read(d/'MAG_expression_reference.tsv')
    c=read(d/'C1_expression_reference.tsv')
    traits=read(d/'B12_MAG_genomic_traits.tsv')
    assert r.gene.str.split('_').str[0].eq(r.MAG).all()
    assert m.MAG.is_unique and traits.MAG.is_unique and set(m.MAG)==set(traits.MAG)
    assert r.gene.nunique()==5486 and len(r)==6682
    x=quantify(a.countfile,set(r.gene),m,c)
    summarize(x,r,traits,o)
    write(pd.DataFrame([{'file':str(f),'sha256':sha(f)} for f in [a.countfile,*sorted(d.glob('*.tsv'))]]),o/'input_SHA256.tsv')
if __name__=='__main__':main()
