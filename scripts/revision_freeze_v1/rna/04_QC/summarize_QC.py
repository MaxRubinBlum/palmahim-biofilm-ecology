import argparse
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument('--original', type=Path, required=True)
p.add_argument('--out', type=Path, required=True)
a=p.parse_args()
samples=['PT9','PT10','PM39']
keys=['Geneid','Chr','Start','End','Strand','Length']
counts=['filtered/'+s+'.bam' for s in samples]

def read(f):
    d=pd.read_csv(f,sep='\t',comment='#',usecols=keys+counts)
    assert d.Geneid.is_unique and d.Length.gt(0).all()
    assert d.Length.eq(d.End-d.Start+1).all()
    assert d[counts].ge(0).all().all()
    return d

def save(rows,name):
    pd.DataFrame(rows).to_csv(a.out/('QC_'+name+'.tsv'),sep='\t',index=False,float_format='%.10g')

orig=read(a.original)
f=read(a.out/'strand_1.tsv'); r=read(a.out/'strand_2.tsv')
for d in [f,r]:
    assert orig[keys].equals(d[keys]), 'Feature IDs, order or coordinates differ; stop.'
mag=orig.Geneid.str.split('_',n=1).str[0]
assert len(orig)==1954679 and mag.nunique()==565
focus=mag.eq('MAG124').to_numpy()
length=orig.Length.to_numpy()
strand_rows=[]; length_rows=[]; mag_rows=[]; tops=[]
for s,col in zip(samples,counts):
    u=orig[col].to_numpy(dtype='int64'); x=f[col].to_numpy(dtype='int64'); y=r[col].to_numpy(dtype='int64')
    # Gene counts from the two orientations are not presumed to partition the original counts.
    for scope,mask in [('all',np.ones(len(u),dtype=bool)),('MAG124',focus),('other_MAGs',~focus)]:
        for minbp in [0,300]:
            m=mask&(length>=minbp)
            U,X,Y=int(u[m].sum()),int(x[m].sum()),int(y[m].sum())
            strand_rows.append(dict(sample=s,scope=scope,min_length_bp=minbp,unstranded_fragments=U,strand1_fragments=X,strand2_fragments=Y,strand1_share_of_stranded= X/(X+Y) if X+Y else np.nan,strand1_over_unstranded=X/U if U else np.nan,strand2_over_unstranded=Y/U if U else np.nan,stranded_sum_over_unstranded=(X+Y)/U if U else np.nan))
    for mode,c in [('unstranded',u),('strand1',x),('strand2',y)]:
        rpk=c*1000/length; total_rpk=rpk.sum(); total_frag=c.sum()
        tpm=rpk/total_rpk*1e6 if total_rpk else np.zeros(len(c))
        for cutoff in [0,100,150,300,600]:
            keep=length>=cutoff; short=~keep
            length_rows.append(dict(sample=s,mode=mode,min_length_bp=cutoff,excluded_CDS=int(short.sum()),excluded_detected_CDS=int((short&(c>0)).sum()),excluded_fragments=int(c[short].sum()),excluded_original_TPM=tpm[short].sum(),remaining_fragments=int(c[keep].sum()),MAG124_share_remaining_RPK=rpk[keep&focus].sum()/rpk[keep].sum() if rpk[keep].sum() else np.nan,MAG124_share_remaining_fragments=c[keep&focus].sum()/c[keep].sum() if c[keep].sum() else np.nan))
        tmp=pd.DataFrame({'MAG':mag,'fragments':c,'TPM':tpm,'detected_CDS':c>0})
        tmp=tmp.groupby('MAG',sort=True).sum().reset_index(); tmp.insert(0,'mode',mode); tmp.insert(0,'sample',s); mag_rows.extend(tmp.to_dict('records'))
        # Top loci by count and length-normalized signal, plus strongest short CDS in MAG124 and elsewhere.
        selected=set()
        for score in [c,tpm]:
            for mask in [np.ones(len(c),dtype=bool),focus,~focus,length<300,(length<300)&focus]:
                ix=np.flatnonzero(mask&(c>0))
                if len(ix): selected.update(ix[np.argsort(score[ix])[-30:]])
        for i in sorted(selected,key=lambda i:(-tpm[i],i)):
            row=orig.iloc[i][keys].to_dict(); row.update(sample=s,mode=mode,MAG=mag.iloc[i],fragments=int(c[i]),TPM=float(tpm[i]),unstranded_fragments=int(u[i]),strand1_fragments=int(x[i]),strand2_fragments=int(y[i])); tops.append(row)
    print(s,'unstranded fragments',u.sum(),'strand1',x.sum(),'strand2',y.sum())
save(strand_rows,'strand_summary'); save(length_rows,'length_sensitivity'); save(mag_rows,'MAG_summary'); save(tops,'top_CDS')
print('QC complete; no CDS excluded from original count matrix. Length exclusions are diagnostic only.')
