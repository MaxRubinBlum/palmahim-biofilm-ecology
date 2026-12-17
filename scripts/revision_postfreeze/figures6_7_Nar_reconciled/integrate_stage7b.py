from pathlib import Path
import argparse, hashlib, shutil
import pandas as pd
import numpy as np
from Bio import SeqIO
p=argparse.ArgumentParser();p.add_argument('--previous',type=Path,required=True);p.add_argument('--stage7b',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();old=a.previous;new=a.stage7b;out=a.out;out.mkdir(parents=True,exist_ok=True)
read=lambda f:pd.read_csv(f,sep='\t',dtype={'partial':str});sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
samples=['PT9','PT10','PM39'];audit=[]
def check(label,v,detail=''):
 assert v,label
 audit.append((label,'PASS',str(detail)))
x=read(new/'results/METABOLIC_gene_expression.tsv');z=read(new/'results/distinct_CDS_expression.tsv');reg=read(new/'METABOLIC_gene_registry.tsv');oldg=read(old/'stage7_gene_evidence_expression.tsv');oldn=read(old/'MAG124_Nar_expression.tsv')
check('registry membership',set(zip(x.gene,x.marker,x.model))==set(zip(reg.gene,reg.marker,reg.model)),len(x))
check('distinct CDS',z.gene.is_unique and set(z.gene)==set(x.gene),len(z))
sh=read(new/'results/input_SHA256.tsv');sh0=read(old/'stage7_input_SHA256.tsv');check('count and protein reference recorded hashes',sh.sha256.iloc[:2].tolist()==sh0.sha256.iloc[:2].tolist())
check('registry SHA256',sha(new/'METABOLIC_gene_registry.tsv')==sh.loc[sh.file.str.endswith('/METABOLIC_gene_registry.tsv'),'sha256'].iloc[0]);check('legacy overlap SHA256',sha(new/'legacy_overlap.tsv')==sh.loc[sh.file.str.endswith('/legacy_overlap.tsv'),'sha256'].iloc[0])
cols=['MAG','Chr','Start','End','Strand','Length']+samples+[s+'_TPM' for s in samples]+[s+'_MAG_TPM' for s in samples]
for label,b in [('stage7 shared CDS',oldg),('MAG124 Nar followup',oldn)]:
 m=z.merge(b.drop_duplicates('gene'),on='gene',suffixes=('_new','_old'))
 for c in cols:
  if c in ['MAG','Chr','Strand']: check(label+' '+c,m[c+'_new'].eq(m[c+'_old']).all(),len(m))
  else: check(label+' '+c,np.allclose(m[c+'_new'],m[c+'_old'],rtol=1e-9,atol=1e-8),len(m))
 check(label+' protein hash',m.protein_sha256_new.eq(m.protein_sha256_old).all(),len(m))
# Validate the actual returned protein sequences against the table checksums.
seqs={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(new/'results/marker_proteins.faa','fasta')}
check('protein identity and length',set(seqs)==set(z.gene) and all(len(seqs[r.gene])==r.protein_aa and hashlib.sha256(seqs[r.gene].encode()).hexdigest()==r.protein_sha256 for r in z.itertuples()),len(seqs))
# Crosscheck figure marker summaries (one distinct gene per category).
summary=read(new/'results/all_MAG_marker_expression.tsv'); disp=read(new/'results/displayed_marker_expression.tsv');nar=x[x.marker.eq('narG')].drop_duplicates('gene');nh=x[x.marker.eq('narH')].drop_duplicates('gene');
rows=[]
for mag,d in nar.groupby('MAG'):
 for s in samples:
  t=d[s+'_TPM'];c=d[s];n=len(d);m=d[s+'_MAG_TPM'].iloc[0];v=t[c>=5].sum(); rows.append(dict(MAG=mag,sample=s,marker='narG',target_CDS=n,detected_CDS=int((c>0).sum()),CDS_ge5=int((c>=5).sum()),TPM=t.sum(),TPM_ge5=v,MAG_TPM=m,within_MAG_pct_ge5=100*v/m if m else np.nan,mean_TPM_per_CDS_ge5=v/n,mean_within_MAG_pct_per_CDS_ge5=100*v/n/m if m else np.nan,mean_TPM_per_CDS_unfiltered=t.sum()/n))
calc=pd.DataFrame(rows);ref=summary[summary.marker.eq('narG')].merge(calc,on=['MAG','sample','marker'],suffixes=('_ref','_calc'));check('NarG all catalogue rows',len(ref)==len(calc)==131*3,len(ref))
for c in ['target_CDS','CDS_ge5','TPM','TPM_ge5','MAG_TPM','mean_TPM_per_CDS_ge5','mean_within_MAG_pct_per_CDS_ge5']:
 check('NarG reconstructed '+c,np.allclose(ref[c+'_ref'],ref[c+'_calc'],rtol=1e-9,atol=1e-8,equal_nan=True),len(ref))
# Verify the previously displayed respiratory catalytic marker gene memberships using METABOLIC.
mapt={'CoxA':['coxA'],'Cbb3':['ccoN'],'Bd':['cydA'],'Nap':['napA'],'Nir':['nirK','nirS'],'Nor':['norB'],'Nos':['nosZ']}
for f in [6,7]:
 pop=read(old/f'Figure_{f}_population_data.tsv'); d=read(old/f'Figure_{f}_functional_data.tsv');g=read(old/f'Figure_{f}_gene_data.tsv.gz');mags=set(pop.MAG)
 for trait,markers in mapt.items():
  gg=g[g.trait.eq(trait)];gg1=x[x.marker.isin(markers)&x.MAG.isin(mags)];check(f'Fig{f} {trait} exact gene membership',set(gg.gene)==set(gg1.gene),len(set(gg.gene)))
  k=gg.merge(gg1.drop_duplicates('gene'),on='gene',suffixes=('_old','_new'))
  for s in samples+[s+'_TPM' for s in samples]:check(f'Fig{f} {trait} {s}',np.allclose(k[s+'_old'],k[s+'_new'],rtol=1e-9,atol=1e-8),len(k))
 # Repopulate Nar rows only from independently reconstructed data. All other rows are kept untouched.
 dn=d.copy();gg=nar[nar.MAG.isin(mags)].copy();ridx=dn[dn.trait.eq('NarG')].index;lookup=calc.set_index(['MAG','sample']);
 for i in ridx:
  row=dn.loc[i];key=(row.MAG,row['sample']);
  if key not in lookup.index:continue
  rr=lookup.loc[key];check(f'Fig{f} {key} frozen MAG denominator',np.isclose(rr.MAG_TPM,row.MAG_TPM,rtol=1e-9))
  for c in ['target_CDS','detected_CDS','CDS_ge5','TPM','TPM_ge5','within_MAG_pct_ge5','mean_TPM_per_CDS_ge5','mean_within_MAG_pct_per_CDS_ge5','mean_TPM_per_CDS_unfiltered']:dn.at[i,c]=rr[c]
  dn.at[i,'partial_MDH_only']=False;dn.at[i,'PmoA_without_complete_cluster']=False;dn.at[i,'module_codetected_ge5']=np.nan
 # Exactly preserve non-Nar rows and population files.
 check(f'Fig{f} non-Nar functional rows',d[~d.trait.eq('NarG')].equals(dn[~dn.trait.eq('NarG')]),len(d[~d.trait.eq('NarG')]))
 gnew=gg.assign(trait='NarG',marker='NarG',evidence_tier=np.where(gg.MAG.eq('MAG124'),'targeted_sequence_context_supported','METABOLIC_TIGR01580_context_supported'))[g.columns]
 gn=pd.concat([g[~g.trait.eq('NarG')],gnew],ignore_index=True)
 dn.to_csv(out/f'Figure_{f}_functional_data.tsv',sep='\t',index=False,float_format='%.12g');gn.to_csv(out/f'Figure_{f}_gene_data.tsv.gz',sep='\t',index=False,compression='gzip',float_format='%.12g');shutil.copy2(old/f'Figure_{f}_population_data.tsv',out)
 # check actual exported values against archive displayed summary, treating missing zero-T terms carefully
 q=dn[dn.trait.eq('NarG')].merge(disp[(disp.figure==f)&(disp.marker=='narG')],on=['MAG','sample'],suffixes=('_out','_stage'))
 check(f'Fig{f} NarG rows',len(q)==len(ridx),len(q))
 for c in ['target_CDS','CDS_ge5','TPM','TPM_ge5','mean_within_MAG_pct_per_CDS_ge5']:
  check(f'Fig{f} NarG {c}',np.allclose(q[c+'_out'].fillna(0),q[c+'_stage'].fillna(0),rtol=1e-9,atol=1e-8),len(q))
# Save focal gene pairs and co-detection without conflating it with full complex expression.
foc=nar[nar.displayed.eq(1)].merge(nh[nh.displayed.eq(1)],on='MAG',suffixes=('_G','_H'));foc['adjacent_same_strand']=(foc.Chr_G==foc.Chr_H)&(foc.Strand_G==foc.Strand_H)&(foc.gene_G.str.rsplit('_',n=1).str[-1].astype(int).sub(foc.gene_H.str.rsplit('_',n=1).str[-1].astype(int)).abs()==1)
check('nine focal adjacent NarG/H pairs',len(foc)==9 and foc.adjacent_same_strand.all(),len(foc))
for s in samples:foc[s+'_GH_codetected_ge5']=foc[s+'_G'].ge(5)&foc[s+'_H'].ge(5)
foc.to_csv(out/'focal_NarGH_evidence.tsv',sep='\t',index=False)
calc.to_csv(out/'NarG_all_carrier_MAGs.tsv',sep='\t',index=False);x[x.marker.isin(['narG','narH','nxrA','nxrB','napA','napB'])].to_csv(out/'nitrate_nitrite_oxidoreductase_gene_evidence.tsv.gz',sep='\t',index=False,compression='gzip');disp[disp.marker.isin(['narG','narH','napA','napB','nifH','nifD','nifK'])].to_csv(out/'displayed_nitrogen_marker_expression.tsv',sep='\t',index=False)
for f in ['marker_comparison.tsv','METABOLIC_gene_registry.tsv']:shutil.copy2(new/f,out)
shutil.copy2(new/'results/input_SHA256.tsv',out/'stage7b_input_SHA256.tsv');shutil.copy2(new/'results/displayed_summary.tsv',out/'stage7b_displayed_summary.tsv');shutil.copy2(old/'MAG124_Nar_expression.tsv',out)
plot=(old/'plot_figures.py').read_text().replace('Figure_{n}_Nar.','Figure_{n}_Nar_reconciled.');(out/'plot_figures.py').write_text(plot)
pd.DataFrame(audit,columns=['check','status','detail']).to_csv(out/'integration_audit.tsv',sep='\t',index=False)
print(len(audit),'passed checks');print(foc[['MAG','protein_aa_G','partial_G','protein_aa_H','partial_H']+[s+'_GH_codetected_ge5' for s in samples]].to_string(index=False))
