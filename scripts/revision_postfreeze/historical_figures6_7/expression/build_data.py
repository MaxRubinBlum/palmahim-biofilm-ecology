from pathlib import Path
import argparse,zipfile,hashlib
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,default=P.parent);r=ap.parse_args().root
src=r/'Palmahim_Figures6_7_revision/source_data'
paths=[r/'Palmahim_revision_RNA_freeze_v1.zip',src/'trait_membership.tsv.gz',*[r/'Palmahim_Figures6_7_clean'/f'Figure_{n}_data.tsv' for n in [6,7]]]
with zipfile.ZipFile(paths[0]) as z:
    f=next(x for x in z.namelist() if x.endswith('target_CDS_expression.tsv.gz'))
    g=pd.read_csv(z.open(f),sep='\t',compression='gzip').set_index('gene')
assert len(g)==75281 and g.index.is_unique
mem=pd.read_csv(paths[1],sep='\t');assert (mem.MAG.to_numpy()==g.loc[mem.gene,'MAG'].to_numpy()).all()
cols={'CH4':['Complete MMO clusters','PmoA only'],'C1':['MDH (complete)','FDH'],'Sulfur':['Oxidative-family DsrAB','Oxidative Dsr accessory','SoeABC','FccAB','Sox core'],'CBB':['RuBisCO I/II','PRK'],'Corrin':['Corrin ring biosynthesis'],'BtuB':['BtuB'],'GH/PL':['Extracellular GH/PL'],'Peptidases':['Extracellular peptidases'],'T4aP':['T4aP'],'Tad':['Tad'],'Secretion':['T2SS','T6SS']}
for n,path in zip([6,7],paths[2:]):
    d=pd.read_csv(path,sep='\t');rows=[]
    for rr in d.to_dict('records'):
        mag,s=rr['MAG'],rr['sample'];den=rr['RNA_pct']*10000
        for k,ts in cols.items():
            ids=mem.loc[(mem.MAG==mag)&mem.trait.isin(ts),'gene'].unique();v=g.loc[ids]; raw=v[s+'_TPM'].sum();ge5=v.loc[v[s]>=5,s+'_TPM'].sum()
            if k in ['T4aP','Tad','Secretion']:present=bool(len(ids));det=bool((v[s]>=5).any())
            else:present=bool(rr[k+'_genomic']);det=bool(rr[k+'_transcribed'])
            if k not in ['Sulfur','CBB']:assert present==bool(len(ids)) and det==bool((v[s]>=5).any()),(mag,s,k)
            assert not det or (present and ge5>0)
            assert ge5<=den+1e-5
            rows.append(dict(MAG=mag,sample=s,trait=k,genomic=present,criterion_met=det,all_target_TPM=raw,TPM_ge5=ge5,display_TPM=ge5 if det else 0,MAG_TPM=den,within_MAG_pct_ge5=100*ge5/den if den else np.nan,target_CDS=len(ids),CDS_ge5=int((v[s]>=5).sum())))
    long=pd.DataFrame(rows);long.to_csv(P/f'Figure_{n}_expression_by_library.tsv',sep='\t',index=False)
    agg=long.groupby(['MAG','trait'],sort=False).agg(genomic=('genomic','any'),libraries_supported=('criterion_met','sum'),display_TPM=('display_TPM','sum'),MAG_TPM=('MAG_TPM','sum')).reset_index();agg['display_pct']=100*agg.display_TPM/agg.MAG_TPM.replace(0,np.nan)
    agg.to_csv(P/f'Figure_{n}_bubble_data.tsv',sep='\t',index=False);d.to_csv(P/f'Figure_{n}_population_data.tsv',sep='\t',index=False)
    print(n,agg[agg.display_pct>0].display_pct.describe().to_dict());print(agg[(agg.MAG.isin(['MAG124','MAG291','MAG054','MAG410','MAG116']))&(agg.display_pct>0)][['MAG','trait','display_pct','libraries_supported']].to_string(index=False))
pd.DataFrame([(str(x.relative_to(r)),hashlib.sha256(x.read_bytes()).hexdigest()) for x in paths],columns=['source','sha256']).to_csv(P/'source_SHA256.tsv',sep='\t',index=False)
