#!/usr/bin/env python3
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from quantify_reference import quantify, sha, EXPECTED_SHA, write, S
P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument('--counts',type=Path,default=Path('RNA_stage4_QC/results/strand_2.tsv'))
a=ap.parse_args()
assert sha(a.counts)==EXPECTED_SHA,'Count matrix differs from verified frozen strand-2 matrix'
assert sha(P/'MAG_expression.tsv')=='ecce6fbaa2107a67d9c8c43e19ae4ac94a9370ea08693d11cff8ac6126bed0a3'
assert sha(P/'C1_expression_reference.tsv')=='22c8f733f4dacdef7e9286200e1e543bd05338aa33da5b346ae9a63d5d4f1dbb'
t=pd.read_csv(P/'Nar_targets.tsv',sep='\t',dtype={'partial':str})
m=pd.read_csv(P/'MAG_expression.tsv',sep='\t'); c=pd.read_csv(P/'C1_expression_reference.tsv',sep='\t')
x=quantify(a.counts,set(t.gene),m,c)
keys=['gene','MAG','Chr','Start','End','Strand','Length']
x=x.merge(t,on=keys,validate='1:1');assert len(x)==4
old=pd.read_csv(P/'stage7_overlap.tsv',sep='\t'); overlap=x.merge(old,on=keys,suffixes=('','_old'),validate='1:1');assert len(overlap)==2
for s in S:
 assert overlap[s].eq(overlap[s+'_old']).all()
 np.testing.assert_allclose(overlap[s+'_TPM'],overlap[s+'_TPM_old'],rtol=1e-8,atol=1e-8)
 x[s+'_detected']=x[s]>=5
 x[s+'_within_MAG_pct']=np.where(x[s+'_MAG_TPM']>0,100*x[s+'_TPM']/x[s+'_MAG_TPM'],0)
 x[s+'_plot_pct']=x[s+'_within_MAG_pct'].where(x[s+'_detected'],0)
out=P/'results';out.mkdir(exist_ok=False)
write(x.sort_values('role'),out/'MAG124_Nar_expression.tsv')
write(pd.DataFrame([dict(sample=s,NarG_TPM=float(x.loc[x.role=='NarG',s+'_TPM'].iloc[0]),NarG_plot_pct=float(x.loc[x.role=='NarG',s+'_plot_pct'].iloc[0]),GHJI_co_detected=bool(x[s+'_detected'].all())) for s in S]),out/'MAG124_Nar_summary.tsv')
write(pd.DataFrame([dict(file=str(a.counts),sha256=sha(a.counts))]),out/'input_SHA256.tsv')
print(x[['gene','role']+S+[s+'_TPM' for s in S]].to_string(index=False))
