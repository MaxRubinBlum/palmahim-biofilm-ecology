#!/usr/bin/env python3
"""Final descriptive transcript integration; no new predictions or inference of system activity."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from quantify_reference import S, sha, read, write, quantify, EXPECTED_SHA

def aggregate(d, keys):
    d=d.drop_duplicates(keys+['gene'])
    results=[]
    for s in S:
        t=d.assign(sample=s,detected_CDS=d[s].gt(0).astype(int),detected_CDS_ge5=d[s].ge(5).astype(int),TPM=d[s+'_TPM'],TPM_ge5=d[s+'_TPM'].where(d[s].ge(5),0))
        k=keys+['sample']
        g=t.groupby(k,dropna=False).agg(CDS=('gene','size'),MAGs=('MAG','nunique'),detected_CDS=('detected_CDS','sum'),detected_CDS_ge5=('detected_CDS_ge5','sum'),TPM=('TPM','sum'),TPM_ge5=('TPM_ge5','sum')).reset_index()
        h=t[t[s].ge(5)].groupby(k,dropna=False).MAG.nunique().rename('detected_MAGs_ge5').reset_index()
        g=g.merge(h,on=k,how='left',validate='1:1');g['detected_MAGs_ge5']=g.detected_MAGs_ge5.fillna(0).astype(int);results.append(g)
    return pd.concat(results,ignore_index=True)

def with_den(d,mag):
    den=mag[['MAG']+[s+'_MAG_TPM' for s in S]].melt(id_vars='MAG',var_name='sample',value_name='MAG_TPM'); den['sample']=den['sample'].str.replace('_MAG_TPM','',regex=False)
    d=d.merge(den,on=['MAG','sample'],validate='m:1');d['within_MAG_pct']=100*d.TPM/d.MAG_TPM.replace(0,np.nan);return d

def summarize(x,p,m,mag,gr,o):
    assert x.gene.is_unique and set(x.gene)==set(p.gene)|set(m.gene)
    for s in S:x[s+'_within_MAG_pct']=100*x[s+'_TPM']/x[s+'_MAG_TPM'].replace(0,np.nan)
    x=x.merge(gr[['MAG','guild','Domain']],on='MAG',validate='m:1')
    # Polymer headers are from the exact reference protein predictions. Validate coordinates and strand.
    coords=p.original_header.str.extract(r'^([^ ]+) # (\d+) # (\d+) # (-?1) #')
    assert coords[0].eq(p.gene).all() and coords.notna().all().all()
    a=p[['gene','MAG','source','length_aa','partial_flag']].copy();a['expected_start']=coords[1].astype(int);a['expected_end']=coords[2].astype(int);a['expected_strand']=coords[3].map({'1':'+','-1':'-'});a['expected_Chr']=a.gene.str.rsplit('_',n=1).str[0]
    a=a.merge(x[['gene','Chr','Start','End','Strand','Length']],on='gene',validate='1:1');a['coordinates_match']=a.Start.eq(a.expected_start)&a.End.eq(a.expected_end)&a.Strand.eq(a.expected_strand)&a.Chr.eq(a.expected_Chr);a['CDS_minus_3aa']=a.Length-3*a.length_aa;a['length_compatible']=a.CDS_minus_3aa.between(0,3)
    write(a,o/'polymer_CDS_audit.tsv');assert a.coordinates_match.all() and a.length_compatible.all(),'Polymer CDS mismatch; inspect audit'
    # MacSyFinder reports raw sequence lengths, commonly including terminal stop; polymer lengths exclude it.
    b=m[['gene','MAG','hit_seq_len']].drop_duplicates();assert b.gene.is_unique
    b=b.merge(x[['gene','Chr','Length']],on='gene',validate='1:1');b['CDS_minus_3aa']=b.Length-3*b.hit_seq_len;b['length_compatible']=b.CDS_minus_3aa.between(-2,3)&b.Chr.eq(b.gene.str.rsplit('_',n=1).str[0]);write(b,o/'system_CDS_audit.tsv');assert b.length_compatible.all(),'System CDS length/contig mismatch; inspect audit'
    write(x,o/'stage6_distinct_CDS_expression.tsv')
    pe=p.merge(x.drop(columns=['guild','Domain','order','genus']),on=['gene','MAG'],validate='1:1');write(pe,o/'polymer_gene_expression.tsv')
    # Preserve all rows but exclude inhibitor families from enzyme summaries. Nonexclusive tiers, no summed double counts.
    ep=pe[pe.analysis_eligible].copy();tiers=['strict_extracellular','external_lipo','external_no_SP','external_prediction','periplasmic_prediction','envelope_prediction','cytoplasmic_prediction','unresolved','export_destination_unresolved','signal_positive']
    q=pd.concat([ep.assign(tier='all_eligible'),*[ep[ep[t]].assign(tier=t) for t in tiers]],ignore_index=True)
    write(aggregate(q,['source','tier']),o/'polymer_localization_expression.tsv')
    write(aggregate(q,['source','tier','Ecological_guild']),o/'polymer_guild_expression.tsv')
    write(with_den(aggregate(q,['source','tier','MAG','Ecological_guild']),mag),o/'polymer_MAG_expression.tsv')
    f=q[q.tier.isin(['all_eligible','strict_extracellular'])].copy()
    for col in ['families','family_categories']:
        k='family' if col=='families' else 'family_category'; ff=f.assign(**{k:f[col].str.split(';')}).explode(k);ff=ff[ff[k].notna() & ff[k].ne('')]
        write(aggregate(ff,['source','tier',k]),o/f'polymer_{k}_expression.tsv')
        write(aggregate(ff,['source','tier',k,'Ecological_guild']),o/f'polymer_{k}_guild_expression.tsv')
    se=m.merge(x,on=['gene','MAG'],validate='m:1');write(se,o/'system_gene_evidence_expression.tsv')
    # Collapse candidate systems within a named model, then across TXSS/TFF for the same named system.
    # CONJScan models are supplementary and kept distinct from TXSS models (not proof of conjugation).
    model=se.drop_duplicates(['tool','model_fqn','gene']);write(aggregate(model,['tool','model_fqn']),o/'system_model_expression.tsv')
    se['category']=np.where(se.tool.eq('CONJ'),'CONJScan:'+se.system,se.system)
    categories=se.drop_duplicates(['category','gene']);write(aggregate(categories,['category']),o/'system_category_expression.tsv')
    write(aggregate(categories,['category','Ecological_guild']),o/'system_guild_expression.tsv')
    write(with_den(aggregate(categories,['category','MAG','Ecological_guild']),mag),o/'system_MAG_expression.tsv')
    # Primary four categories; T6SS includes both subtypes, overlapping genes counted once.
    primary=se[se.tool.isin(['TXSS','TFF']) & se.system.isin(['T4aP','Tad','T2SS','T6SSi','T6SSiii'])].copy();primary['category']=primary.system.replace({'T6SSi':'T6SS','T6SSiii':'T6SS'});primary=primary.drop_duplicates(['category','gene'])
    write(primary[['category','gene','MAG']].sort_values(['category','gene']),o/'primary_system_CDS_membership.tsv')
    write(aggregate(primary,['category']),o/'primary_system_expression.tsv')
    write(aggregate(primary,['category','Ecological_guild']),o/'primary_system_guild_expression.tsv')
    write(with_den(aggregate(primary,['category','MAG','Ecological_guild']),mag),o/'primary_system_MAG_expression.tsv')
    # Separate primary category evidence based on predictor, for transparency (not independent confirmation).
    ss=se[se.tool.isin(['TXSS','TFF']) & se.system.isin(['T4aP','Tad','T2SS','T6SSi','T6SSiii'])].copy();ss['category']=ss.system.replace({'T6SSi':'T6SS','T6SSiii':'T6SS'});write(aggregate(ss,['tool','category']),o/'primary_system_by_tool_expression.tsv')
    print('Distinct CDS:',len(x),'polymer:',len(p),'system:',m.gene.nunique());print('Polymer coordinates and lengths verified:',len(a),'system lengths verified:',len(b))
    print(aggregate(q[q.tier.isin(['all_eligible','strict_extracellular'])],['source','tier']).to_string(index=False));print(aggregate(primary,['category']).to_string(index=False))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--countfile',type=Path,required=True);ap.add_argument('--inputs',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args(); d=a.inputs;o=a.out
    assert sha(a.countfile)==EXPECTED_SHA,'Count matrix differs from accepted strand-2 input'
    p=read(d/'polymer_registry.tsv.gz',dtype={'partial_flag':str});m=read(d/'system_registry.tsv.gz');mag=read(d/'MAG_expression_reference.tsv');c=read(d/'C1_expression_reference.tsv');gr=read(d/'guild_reference.tsv')
    assert len(p)==37906 and len(m)==53124 and m.gene.nunique()==28731
    targets=set(p.gene)|set(m.gene);x=quantify(a.countfile,targets,mag,c);summarize(x,p,m,mag,gr,o)
    inputs=[a.countfile,*sorted(d.glob('*.tsv')),*sorted(d.glob('*.tsv.gz')),*sorted(d.glob('*.py'))]
    write(pd.DataFrame([{'file':str(f),'sha256':sha(f)} for f in inputs]),o/'input_SHA256.tsv')
if __name__=='__main__':main()
