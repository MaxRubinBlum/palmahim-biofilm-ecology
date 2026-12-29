from pathlib import Path
import pandas as pd,numpy as np,zipfile,hashlib,shutil
from Bio import SeqIO
P=Path('/mnt/data'); B=P/'Palmahim_Figures6_7_final'; R=P/'stage7_review'; D=R/'results'; O=P/'Palmahim_Figures6_7_respiration'; O.mkdir(exist_ok=True)
S=['PT9','PT10','PM39']; read=lambda p:pd.read_csv(p,sep='\t',low_memory=False); sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def ck(name,cond):
 assert cond,name
 checks.append(name+'\tPASS')
# Confirm input archive and source fingerprints.
for line in (R/'package_SHA256.txt').read_text().splitlines():
 h,f=line.split(maxsplit=1); p=R/f if (R/f).exists() else P/'RNA_respiration_stage7'/f
 ck('stage7 input '+f,sha(p)==h)
with zipfile.ZipFile(P/'Palmahim_revision_RNA_freeze_v1.zip') as z:
 pre='Palmahim_revision_RNA_freeze_v1/'; m=pd.read_csv(z.open(pre+'MAG_expression.tsv'),sep='\t').set_index('MAG'); f=pd.read_csv(z.open(pre+'target_CDS_expression.tsv.gz'),sep='\t',compression='gzip').set_index('gene'); h=pd.read_csv(z.open(pre+'runtime_input_manifest.tsv'),sep='\t')
source=read(D/'input_SHA256.tsv'); hs=source[source.file.str.endswith('/strand_2.tsv')].sha256.iloc[0]; ck('strand2 hash matches all freeze records',h.loc[h.file.str.endswith('/strand_2.tsv'),'sha256'].eq(hs).all())
x=read(D/'distinct_CDS_expression.tsv').set_index('gene'); reg=read(R/'respiratory_registry.tsv'); e=read(D/'gene_evidence_expression.tsv'); a=read(D/'all_MAG_respiratory_expression.tsv'); ck('4853 distinct CDS and exact registry membership',len(x)==4853 and x.index.is_unique and set(x.index)==set(reg.gene)); common=x.index.intersection(f.index);ck('55 frozen overlapping CDS',len(common)==55)
for col in ['MAG','Chr','Start','End','Strand','Length']+S:ck('overlap '+col,x.loc[common,col].eq(f.loc[common,col]).all())
for s in S:
 ck('overlap '+s+' TPM',np.allclose(x.loc[common,s+'_TPM'],f.loc[common,s+'_TPM'],rtol=1e-8,atol=1e-8)); ck('all MAG totals '+s,np.allclose(a.loc[a['sample']==s,'MAG_TPM'],a.loc[a['sample']==s,'MAG'].map(m[s+'_MAG_TPM']),rtol=1e-8))
# Independently reconstruct all catalytic marker values from gene-level counts.
markers=e[e.plot_marker==1].drop_duplicates(['trait','gene']); vals=[]
for k in a.trait.unique():
 d=markers[markers.trait==k]
 for s in S:
  v=d.groupby('MAG').agg(target_CDS=(s,'size'),detected_CDS=(s,lambda t:(t>0).sum()),CDS_ge5=(s,lambda t:(t>=5).sum()),TPM=(s+'_TPM','sum'));v['TPM_ge5']=d[s+'_TPM'].where(d[s]>=5,0).groupby(d.MAG).sum();v=v.reindex(m.index,fill_value=0);v['MAG_TPM']=m[s+'_MAG_TPM'];v['mean_TPM_per_CDS_ge5']=v.TPM_ge5/v.target_CDS.replace(0,np.nan);v['mean_within_MAG_pct_per_CDS_ge5']=100*v.mean_TPM_per_CDS_ge5/v.MAG_TPM.replace(0,np.nan);v['mean_TPM_per_CDS_unfiltered']=v.TPM/v.target_CDS.replace(0,np.nan);v['sample']=s;v['trait']=k;vals.append(v.reset_index())
v=pd.concat(vals).set_index(['MAG','sample','trait']).sort_index(); t=a.set_index(['MAG','sample','trait']).sort_index();ck('16950 all-MAG marker rows',len(v)==16950 and v.index.equals(t.index));ck('all 9 numerical fields reproduce',np.allclose(v[t.columns],t,rtol=1e-8,atol=1e-8,equal_nan=True))
# Confirm all sequence checksums from actual exported proteins.
seq={r.id:str(r.seq) for r in SeqIO.parse(D/'respiratory_candidates.faa','fasta')};ck('4853 exported proteins',set(seq)==set(x.index));ck('protein hashes',all(hashlib.sha256(seq[g].encode()).hexdigest()==r.protein_sha256 for g,r in x.iterrows()))
# Keep original curated metabolic data exactly; add candidate marker data.
retain=['PmoA','PmoB','PmoC','XoxF5','MxaF','XoxF1','FDH_soluble','FDH_respiratory','SQR','FccAB','DsrAB','SoeABC','Sox','RuBisCO_I','RuBisCO_II','PRK']
new=['CoxA','Cbb3','Bd','Nap','Nir','Nor','Nos']; allprev=read(B/'all_MAG_functional_transcription.tsv.gz'); old=allprev[allprev.trait.isin(retain)].copy(); newdata=a.copy();newdata['within_MAG_pct_ge5']=100*newdata.TPM_ge5/newdata.MAG_TPM.replace(0,np.nan); allnew=pd.concat([old,newdata],ignore_index=True);allnew.to_csv(O/'all_MAG_functional_transcription.tsv.gz',sep='\t',index=False,compression='gzip');
for n in [6,7]:
 pop=read(B/f'Figure_{n}_population_data.tsv'); orig=read(R/'displayed_populations.tsv'); orig=orig[orig.figure==n].drop(columns='figure').reset_index(drop=True);ck(f'Figure {n} population selection',pop[['MAG','sample','taxon','role','illustrative']].equals(orig[['MAG','sample','taxon','role','illustrative']]) and np.allclose(pop[['DNA_pct','RNA_pct']],orig[['DNA_pct','RNA_pct']]))
 shutil.copy2(B/f'Figure_{n}_population_data.tsv',O); q0=read(B/f'Figure_{n}_functional_data.tsv'); q=q0[q0.trait.isin(retain)].copy(); resp=pop[['MAG','sample']].merge(newdata,on=['MAG','sample'],validate='1:m');pd.concat([q,resp],ignore_index=True).to_csv(O/f'Figure_{n}_functional_data.tsv',sep='\t',index=False); ck(f'Figure {n} unchanged metabolic rows',len(q)==len(pop)*len(retain))
 genes=read(B/f'Figure_{n}_gene_data.tsv.gz'); genes=genes[genes.trait.isin(retain)]; rgenes=markers[markers.MAG.isin(pop.MAG)][['trait','gene','MAG','role','Length']+S+[s+'_TPM' for s in S]].rename(columns={'role':'marker'});rgenes['evidence_tier']='legacy_KOfam_candidate';pd.concat([genes,rgenes],ignore_index=True).to_csv(O/f'Figure_{n}_gene_data.tsv.gz',sep='\t',index=False,compression='gzip')
for name in ['displayed_summary.tsv','displayed_respiratory_expression.tsv','MAG124_respiratory_review.tsv','local_core_evidence.tsv','input_SHA256.tsv','gene_evidence_expression.tsv']:
 shutil.copy2(D/name,O/('stage7_'+name))
shutil.copy2(R/'marker_panel.tsv',O/'stage7_marker_panel.tsv');
# Reuse clean plotting code and exact symbol scale, extend physical width to maintain spacing.
code=(B/'build_figures.py').read_text(); start=code.index('plt.rcParams.update');body=code[start:];body=body.replace('15.7,h','17.7,h').replace('width_ratios=[2.55,11.15]','width_ratios=[2.55,13.15]').replace('18.65','22.65').replace('23.25','27.25').replace('Figure_{n}_final','Figure_{n}_respiration');
head=code[:code.index('if not a.plot_only:')];head=head[:head.index('ap=argparse.ArgumentParser')]+head[head.index('traits='):];head=head.replace("('T4aP','T4aP'),('Tad','Tad'),('Secretion','Secr.')","('CoxA','CoxA'),('Cbb3','cbb₃'),('Bd','bd'),('Nap','NapA'),('Nir','NirK/S'),('Nor','NorB'),('Nos','NosZ')").replace("('Biofilm traits',15,17,'#555b61')","('O₂ respiration',15,17,'#39856d'),('N oxide reduction',18,21,'#9d5361')")
(O/'plot_figures.py').write_text(head+body); (O/'audit.tsv').write_text('check\tresult\n'+'\n'.join(checks)+'\n')
print('\n'.join(checks)); print('Cbb3 MAG124 proportions:',2430.879821/2509.452979,1496.977992/1543.966359)
