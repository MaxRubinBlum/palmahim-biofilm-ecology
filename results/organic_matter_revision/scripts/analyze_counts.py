#!/usr/bin/env python3
"""Count-table integration: TPM denominator is the entire input count table, not targets.
Coordinates are verified against reference. Missing target = NA, not zero.
For a pilot subset, use --scope subset; final analyses require complete-catalog counts.
"""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np

def main():
    p=argparse.ArgumentParser();p.add_argument('--counts',required=True);p.add_argument('--registry',required=True);p.add_argument('--coordinates',required=True);p.add_argument('--samples',nargs='+',required=True);p.add_argument('--scope',choices=['subset','complete'],required=True);p.add_argument('--outdir',required=True);a=p.parse_args();out=Path(a.outdir);out.mkdir(parents=True,exist_ok=True)
    c=pd.read_csv(a.counts,sep='\t',comment='#',low_memory=False).rename(columns={'Geneid':'gene','GeneID':'gene'}); assert list(c.columns[:6])==['gene','Chr','Start','End','Strand','Length'];assert c.gene.is_unique
    assert len(c.columns[6:])==len(a.samples);c.columns=list(c.columns[:6])+a.samples
    assert c.gene.str.fullmatch(r'MAG\d+_\d+_\d+').all(); assert (c.Length==c.End-c.Start+1).all(); assert (c.Length>0).all();assert np.isfinite(c[a.samples]).all().all() and (c[a.samples]>=0).all().all()
    coord=pd.read_csv(a.coordinates,sep='\t').rename(columns={'GeneID':'gene'});assert coord.gene.is_unique
    keys=['gene','Chr','Start','End','Strand'];check=c[keys].merge(coord[keys],on='gene',suffixes=('_counts','_ref'),how='left',validate='1:1',indicator=True);match=check._merge.eq('both')
    for col in keys[1:]:match &= check[col+'_counts']==check[col+'_ref']
    c['coordinates_verified']=match.values
    if a.scope=='complete': assert len(c)==len(coord) and c.coordinates_verified.all(), 'Full catalogue mismatch'
    c['MAG']=c.gene.str.split('_').str[0]
    for sample in a.samples:
        rpk=c[sample]/(c.Length/1000); assert rpk.sum()>0
        c[sample+'_TPM']=rpk/rpk.sum()*1e6
    c['scope']=a.scope;c.to_csv(out/'all_gene_counts_TPM.tsv.gz',sep='\t',index=False)
    reg=pd.read_csv(a.registry,sep='\t'); assert set(['gene','MAG','axis','marker','evidence'])<=set(reg.columns)
    columns=['gene','Chr','Start','End','Strand','Length','coordinates_verified']+a.samples+[s+'_TPM' for s in a.samples]
    joined=reg.merge(c[columns],on='gene',how='left',validate='m:1');joined['status']=np.select([joined.Length.isna(),joined.coordinates_verified.eq(True)],['not_in_count_table','coordinate_verified'],default='coordinate_unverified'); joined['scope']=a.scope
    for s in a.samples+[s+'_TPM' for s in a.samples]:joined.loc[joined.status!='coordinate_verified',s]=np.nan
    joined.to_csv(out/'target_expression.tsv',sep='\t',index=False)
    distinct=joined.drop_duplicates(['axis','gene']); rows=[]
    for axis,df in distinct.groupby('axis'):
        for sample in a.samples:
            d=df[df.status.eq('coordinate_verified')];rows.append(dict(axis=axis,sample=sample,registry_genes=len(df),verified_genes=len(d),detected_genes=int((d[sample]>0).sum()),sum_verified_TPM=d[sample+'_TPM'].sum(min_count=1),scope=a.scope))
    pd.DataFrame(rows).to_csv(out/'axis_expression_summary.tsv',sep='\t',index=False)
    m=c.groupby('MAG')[[s+'_TPM' for s in a.samples]].sum();m.to_csv(out/'MAG_TPM.tsv',sep='\t');print('Scope',a.scope,'counted genes',len(c),'MAGs',len(m),'verified gene coordinates',c.coordinates_verified.sum(),'of',len(c));print(joined.groupby('status').gene.nunique());print(c.loc[c.gene.isin(['MAG124_5_27','MAG124_290_2']),['gene','coordinates_verified']+a.samples+[s+'_TPM' for s in a.samples]].to_string(index=False))
if __name__=='__main__':main()
