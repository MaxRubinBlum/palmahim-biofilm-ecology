#!/usr/bin/env python3
"""Integrate targeted KOfam re-screen with archived KO and independent HMM audits.
Run: python B12_integrate.py --root /path/to/archives --outdir /path/to/output
Requires pandas and openpyxl. Uses only original files and preceding audit archives.
"""
import argparse, tarfile, zipfile, shutil, warnings
from pathlib import Path
import pandas as pd
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)
p=argparse.ArgumentParser()
p.add_argument("--root", type=Path, required=True)
p.add_argument("--outdir", type=Path, required=True)
args=p.parse_args()
root=args.root
out=args.outdir
out.mkdir(parents=True,exist_ok=True)
w=out/"_raw"
w.mkdir(exist_ok=True)
z=zipfile.ZipFile(root/"B12_KO_stage.zip")
zi=zipfile.ZipFile(root/"B12_independent_HMM_audit.zip")
ind=pd.read_csv(zi.open("B12_independent_gene_model_evidence.tsv"),sep="\t")
with tarfile.open(root/"B12_HMM_stage1.tar.gz") as ar:
    for m in ar:
        if m.name in {"B12_hits.tbl","B12_hits.domtbl","B12_KOfam_thresholds.tsv","B12_hmmsearch.log"}:
            with ar.extractfile(m) as src,open(w/m.name,"wb") as dst:
                shutil.copyfileobj(src,dst)
with open(w/"B12_hmmsearch.log","rb") as f:
    f.seek(-1000,2)
    assert f.read().rstrip().endswith(b"[ok]")
thr=pd.read_csv(w/"B12_KOfam_thresholds.tsv",sep="\t")
# build compact table all hits and best-domain coverage
from collections import defaultdict
rows=[]
with open(w/'B12_hits.tbl') as f:
 for l in f:
  if l.startswith('#'):continue
  a=l.split(maxsplit=18)
  rows.append((a[0],a[2],float(a[4]),float(a[5]),float(a[7]),float(a[8])))
d=pd.DataFrame(rows,columns=['gene','KO','full_evalue','full_score','best_domain_evalue','best_domain_score'])
print(d.shape,d.KO.nunique())
best={}
with open(w/'B12_hits.domtbl') as f:
 for l in f:
  if l.startswith('#'):continue
  a=l.split(maxsplit=22); k=(a[0],a[3]); score=float(a[13])
  if k not in best or score>best[k][0]:
   best[k]=(score,(int(a[16])-int(a[15])+1)/int(a[5]),(int(a[18])-int(a[17])+1)/int(a[2]),int(a[2]),int(a[5]),a[22] if len(a)>22 else '')
b=pd.DataFrame([(g,k,*v[:5]) for (g,k),v in best.items()],columns=['gene','KO','domain_score','hmm_coverage','protein_coverage','protein_length','model_length'])
d=d.merge(b,on=['gene','KO'],how='left').merge(thr[['knum','threshold','score_type','definition']],left_on='KO',right_on='knum').drop(columns='knum')
d['MAG']=d.gene.str.split('_').str[0]
d['score_used']=d.full_score.where(d.score_type.eq('full'),d.best_domain_score)
d['ratio']=d.score_used/d.threshold
d['pass']=d.ratio.ge(1)
d['pass_cov70']=d['pass']&d.hmm_coverage.ge(.7)
print(d[['pass','pass_cov70']].sum())
old=set()
target=set(thr.knum)
with open(root/'all.hits(6).txt') as f:
 for l in f:
  k,_,ids=l.rstrip('\n').partition('\t')
  if k in target and ids:old.update((g,k) for g in ids.split(','))
d['old']=[(g,k) in old for g,k in zip(d.gene,d.KO)]
d['new_pass']=d['pass']&~d.old
d['old_pass']=d['pass']&d.old
d['new_cov70']=d['new_pass']&d.pass_cov70
s=d.groupby('KO').agg(hits=('gene','size'),pass_genes=('pass','sum'),old_pass=('old_pass','sum'),new_pass=('new_pass','sum'),new_cov70=('new_cov70','sum'),cov70=('pass_cov70','sum'))
s['old_genes']=pd.Series({k:sum(1 for g,ko in old if ko==k) for k in target})
s['old_not_recovered_at_threshold']=s.old_genes-s.old_pass
for c in ['pass','new_pass','new_cov70','pass_cov70']:
 s[c+'_MAGs']=d.loc[d[c]].groupby('KO').MAG.nunique()
s=s.fillna(0).astype(int)
print(s.to_string())
base=pd.read_csv(z.open('B12_KO_stage/B12_KO_MAG_audit.tsv'),sep='\t').set_index('MAG')
s3=pd.read_excel(zipfile.ZipFile(root/'Supplementary_Tables.zip').open('Supplementary_Table_S3_ATLAS_Summary.xlsx')).set_index('MAG')
A=s3.filter(like=' relative abundance (%)');A.columns=[x.split()[0] for x in A]

ig=ind[ind.passed_with_70pct_model_coverage].copy()
assert len(base)==565 and A.shape==(565,19) and (A.sum()-100).abs().max()<1e-6
assert set(d.MAG)<=set(base.index)
assert s.old_not_recovered_at_threshold.sum()==0
# integrate candidate-level features, not automatic reassignments
D=base.copy()
for k,g in d[d['pass']].groupby('KO'):
 D[k]=D.index.isin(g.MAG).astype(int)
for k in target-set(D.columns):D[k]=0
for m,g in ig.groupby('model'):D[m]=D.index.isin(g.MAG).astype(int)
for m in set(ind.model)-set(D.columns):D[m]=0
def flag(name, expr):D[name]=expr.astype(int)
flag('CobG_independent_expanded', D.K02229|D.TIGR02435|D.TIGR02485)
flag('aerobic_complete_expanded_CobG_only',D.M00925_steps-D.M00925_block03+D.CobG_independent_expanded==11)
flag('de_novo_expanded_CobG_only',(D.M00924_complete|D.aerobic_complete_expanded_CobG_only)&D.M00122_current_complete)
flag('near_complete_both',(D[['M00924_steps','M00925_steps']].max(axis=1)>=10)&(D.M00122_current_steps>=6))
flag('BtuF_any',D.K06858|D.K25034)
flag('BtuC_any',D.K06073|D.K25027)
flag('BtuD_any',D.K06074|D.K25028)
flag('BtuFCD_candidate',D.BtuF_any&D.BtuC_any&D.BtuD_any)
flag('BtuFC_candidate',D.BtuF_any&D.BtuC_any)
flag('BtuB_and_BtuFC',D.K16092&D.BtuFC_candidate)
flag('BtuB_and_BtuFCD',D.K16092&D.BtuFCD_candidate)
flag('CbiZ_supported',D.K08260|D.PF01955)
flag('CbiR_KO',D.K25496)
flag('BluB_supported',D.K04719|D.TIGR02476)
flag('MetH_supported',D.K00548|D.K24042|D.PF02965)
# MetE two distinct domains on same protein
metE= set(ig.loc[ig.model.eq('PF08267'),'gene'])&set(ig.loc[ig.model.eq('PF01717'),'gene'])
flag('MetE_supported',D.K00549|D.index.isin({g.split('_')[0] for g in metE}))
flag('NrdJ_supported',D.TIGR02504|D.TIGR02505|D.K00524|D.K00527)
flag('MetH_without_MetE_supported',D.MetH_supported&~D.MetE_supported.astype(bool))
flag('MetH_or_NrdJ',D.MetH_supported|D.NrdJ_supported)
flag('MetH_without_MetE_no_complete_de_novo',D.MetH_without_MetE_supported&~D.de_novo_expanded_CobG_only.astype(bool))
features=['M00924_complete','M00925_complete','M00122_current_complete','de_novo_module_complete','CobG_independent_expanded','aerobic_complete_expanded_CobG_only','de_novo_expanded_CobG_only','near_complete_both','K16092','BtuF_any','BtuC_any','BtuD_any','BtuFC_candidate','BtuFCD_candidate','BtuB_and_BtuFC','BtuB_and_BtuFCD','K16927','CbiZ_supported','CbiR_KO','BluB_supported','MetH_supported','MetE_supported','MetH_without_MetE_supported','NrdJ_supported','MetH_or_NrdJ','MetH_without_MetE_no_complete_de_novo']
weighted=A.T@D[features].loc[A.index]
hq=(D['Completeness (%)']>=90)&(D['Contamination (%)']<=5)
summ=pd.DataFrame({'MAGs':D[features].sum(),'HQ_MAGs':D.loc[hq,features].sum(),'mean_pct':weighted.mean()})
print(summ.to_string())

gap=pd.read_csv(zi.open("B12_gap_candidates.tsv"),sep="\t")
missing=D.index[(D.M00122_current_steps==6)&(D.M00122_current_block06==0)]
q=d[(d.KO=="K02226")&d.MAG.isin(missing)].copy()
qbest=q.sort_values(["MAG","ratio"],ascending=[True,False]).drop_duplicates("MAG")
g=gap[gap.target_step.eq("CobC")].copy()
cand=set(qbest.loc[qbest.ratio.ge(.7),"gene"]) | set(g.loc[g.score_ratio.ge(.7)&g.hmm_coverage.ge(.7),"gene"])
top=qbest.assign(mean_pct=qbest.MAG.map(A.mean(axis=1)),max_pct=qbest.MAG.map(A.max(axis=1)),order=qbest.MAG.map(D.Order),upstream_steps=qbest.MAG.map(D[["M00924_steps","M00925_steps"]].max(axis=1))).sort_values("mean_pct",ascending=False)
priority=pd.DataFrame({"gene":sorted(cand)})
priority["MAG"]=priority.gene.str.split("_").str[0]
priority["Order"]=priority.MAG.map(D.Order)
priority["mean_sample_pct"]=priority.MAG.map(A.mean(axis=1))
priority["max_sample_pct"]=priority.MAG.map(A.max(axis=1))
priority["KOfam_ratio"]=priority.gene.map(q.set_index("gene").ratio)
priority["TIGRFAM_best_ratio"]=priority.gene.map(g.groupby("gene").score_ratio.max())
priority["TIGRFAM_max_coverage"]=priority.gene.map(g.groupby("gene").hmm_coverage.max())
priority=priority.sort_values(["mean_sample_pct","KOfam_ratio"],ascending=False)
# Include positive controls from each source, not just candidates, for later context review.
controls=set(d.loc[d.KO.eq("K02226")&d["pass"],"gene"]) | set(ig.loc[ig.model.eq("TIGR03162"),"gene"])
with open(out/"CobC_context_gene_ids.txt","w") as f:
    f.write("\n".join(sorted(cand|controls))+"\n")
priority.to_csv(out/"CobC_priority_candidates.tsv",sep="\t",index=False)
top.to_csv(out/"CobC_top_per_missing_MAG.tsv",sep="\t",index=False)
d.to_csv(out/"KOfam_gene_model_evidence.tsv.gz",sep="\t",index=False,compression="gzip")
ind.to_csv(out/"independent_gene_model_evidence.tsv.gz",sep="\t",index=False,compression="gzip")
s.to_csv(out/"KOfam_model_audit.tsv",sep="\t")
D.to_csv(out/"MAG_corrinoid_evidence_preliminary.tsv",sep="\t")
weighted.to_csv(out/"corrinoid_sample_abundance.tsv",sep="\t")
summ.to_csv(out/"corrinoid_summary.tsv",sep="\t")
