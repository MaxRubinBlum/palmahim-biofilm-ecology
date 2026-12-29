from pathlib import Path
import tarfile,zipfile,shutil,hashlib,subprocess,sys
import pandas as pd,numpy as np
import argparse
ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);args=ap.parse_args();R=args.root.resolve();O=args.out.resolve();O.mkdir(parents=True,exist_ok=True)
T=R/'Metabolic_traits_final_checkpoint.tar(1).gz'
with tarfile.open(T) as z:
 g=pd.read_csv(z.extractfile('Metabolic_traits_final_checkpoint/results/MAG_metabolic_traits_final.tsv'),sep='\t').set_index('MAG')
assert len(g)==565 and g.index.is_unique
A=pd.read_csv(R/'Palmahim_Figure3_revision/source_data/MAG_abundance_pct.tsv',sep='\t').set_index('MAG').loc[g.index]
assert np.allclose(A.sum(),100)
core=g.Inorganic_carbon_fixation_core_proxy; incl=g.Inorganic_carbon_fixation_inclusive_candidate; rb=g.Rubisco_I_II_strict; sulfur=g.Sulfur_oxidation_multicomponent_proxy
assert rb.equals(g.Rubisco_I_II_inclusive)
# Add validated Rubisco to existing narrower and inclusive proxies, leaving original flags intact.
broad=core|rb; expanded=incl|rb
flags=pd.DataFrame({'RuBisCO_I':g.Rubisco_I_strict,'RuBisCO_II':g.Rubisco_II_strict,'RuBisCO_I_II':rb,'CBB_core':g.CBB_core_inclusive,'CBB_core_regeneration':g.CBB_core_with_regeneration_candidate,'carbon_previous_core':core,'carbon_previous_inclusive':incl,'carbon_potential':broad,'carbon_potential_expanded':expanded,'sulfur_oxidation':sulfur,'sulfur_carbon_potential':sulfur&broad,'sulfur_carbon_previous_core':sulfur&core,'added_by_RuBisCO':broad&~core})
assert (core<=broad).all() and (broad<=expanded).all()
flags.to_csv(O/'MAG_carbon_evidence.tsv',sep='\t')
S=pd.DataFrame({'MAGs':flags.sum(),'mean_MAG_relative_abundance_pct':{k:A.loc[v].sum().mean() for k,v in flags.items()}});S.to_csv(O/'carbon_summary.tsv',sep='\t');print(S.to_string())
pd.DataFrame({k:A.loc[v].sum() for k,v in flags.items()}).to_csv(O/'sample_carbon_summary.tsv',sep='\t')
old=pd.read_csv(R/'Palmahim_Figure3_revision/source_data/MAG_trait_matrix.tsv',sep='\t').set_index('MAG');assert old['Inorganic carbon fixation'].eq(core.reindex(old.index)).all()
changes=pd.concat([g[['order','genus','Ecological_guild']],flags,A.mean(axis=1).rename('mean_MAG_relative_abundance_pct')],axis=1).loc[broad&~core];changes.to_csv(O/'new_carbon_potential_MAGs.tsv',sep='\t');print(changes[['order','mean_MAG_relative_abundance_pct']].to_string())
F3=O/'Figure3';shutil.copytree(R/'Palmahim_Figure3_revision',F3,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','*.png','*.pdf','*.svg'))
old['Inorganic carbon fixation']=broad.reindex(old.index);old.to_csv(F3/'source_data/MAG_trait_matrix.tsv',sep='\t')
(F3/'prepare_source_data.py').unlink(missing_ok=True)
p=F3/'plot_figure3.py';p.write_text(p.read_text().replace("'Inorganic carbon\\nfixation'","'Carbon fixation\\npotential'"));subprocess.run([sys.executable,str(p)],check=True)
# Source tables for expression figures: replace CBB exclusively with validated RuBisCO.
F=O/'Figures6_7';F.mkdir(exist_ok=True)
P=R/'Palmahim_Figures6_7_expression';src=R/'Palmahim_Figures6_7_revision/source_data'
with zipfile.ZipFile(R/'Palmahim_revision_RNA_freeze_v1.zip') as z:
 f=next(x for x in z.namelist() if x.endswith('target_CDS_expression.tsv.gz')); genes=pd.read_csv(z.open(f),sep='\t',compression='gzip').set_index('gene')
mem=pd.read_csv(src/'trait_membership.tsv.gz',sep='\t');rm=mem[mem.trait.eq('RuBisCO I/II')]; assert set(rm.MAG)==set(g.index[rb]);assert genes.loc[rm.gene,'MAG'].to_numpy().tolist()==rm.MAG.tolist()
for n in [6,7]:
 d=pd.read_csv(P/f'Figure_{n}_population_data.tsv',sep='\t'); long=pd.read_csv(P/f'Figure_{n}_expression_by_library.tsv',sep='\t');out=[]
 for row in d.to_dict('records'):
  m,s=row['MAG'],row['sample']; ids=rm.loc[rm.MAG.eq(m),'gene'].unique(); v=genes.loc[ids]; den=row['RNA_pct']*10000; raw=v[s+'_TPM'].sum(); mask=v[s]>=5; val=v.loc[mask,s+'_TPM'].sum();det=bool(mask.any());assert bool(len(ids))==rb[m]
  out.append(dict(MAG=m,sample=s,trait='RuBisCO',genomic=bool(len(ids)),criterion_met=det,all_target_TPM=raw,TPM_ge5=val,display_TPM=val,MAG_TPM=den,within_MAG_pct_ge5=100*val/den if den else np.nan,target_CDS=len(ids),CDS_ge5=int(mask.sum())))
  d.loc[(d.MAG==m)&(d['sample']==s),'RuBisCO_genomic']=int(rb[m]);d.loc[(d.MAG==m)&(d['sample']==s),'RuBisCO_transcribed']=int(det)
  if row['role'] not in ['Canonical MMO cluster','Canonical MMO α only']:
   role=('Sulfur + C-fixation potential' if broad[m] else 'Sulfur; C-fixation unresolved') if sulfur[m] else ('Other C-fixation potential' if broad[m] else 'Other')
   d.loc[d.MAG==m,'role']=role
 long=pd.concat([long[long.trait.ne('CBB')],pd.DataFrame(out)],ignore_index=True);long.to_csv(F/f'Figure_{n}_expression_by_library.tsv',sep='\t',index=False)
 agg=long.groupby(['MAG','trait'],sort=False).agg(genomic=('genomic','any'),libraries_supported=('criterion_met','sum'),display_TPM=('display_TPM','sum'),MAG_TPM=('MAG_TPM','sum')).reset_index();agg['display_pct']=100*agg.display_TPM/agg.MAG_TPM.replace(0,np.nan);agg.to_csv(F/f'Figure_{n}_bubble_data.tsv',sep='\t',index=False);d.to_csv(F/f'Figure_{n}_population_data.tsv',sep='\t',index=False)
 print(n, long[(long.MAG=='MAG517')&(long.trait=='RuBisCO')].to_string(index=False))
p=F/'plot_expression.py';p.write_text((P/'plot_expression.py').read_text().replace('Sulfur + C-fixation core','Sulfur + C-fixation potential').replace('Sulfur, no C-fixation core','Sulfur; C-fixation unresolved').replace('Other C-fixation core','Other C-fixation potential').replace("('CBB','CBB','#518c56')","('RuBisCO','RuBisCO','#518c56')").replace('sulfur and CBB require co-detection.','sulfur requires co-detection.').replace('fontsize=8.5);bx.xaxis','fontsize=8.0);bx.xaxis'))
subprocess.run([sys.executable,str(p)],check=True)
# Reproducibility: include exact input hashes and copy builder.
paths=[T,R/'Palmahim_revision_RNA_freeze_v1.zip',src/'trait_membership.tsv.gz',R/'Palmahim_Figure3_revision/source_data/MAG_abundance_pct.tsv',R/'Palmahim_Figure3_revision/source_data/MAG_trait_matrix.tsv']+[P/f'Figure_{n}_{k}.tsv' for n in [6,7] for k in ['population_data','expression_by_library']]
pd.DataFrame([(str(x.relative_to(R)),hashlib.sha256(x.read_bytes()).hexdigest()) for x in paths],columns=['input','sha256']).to_csv(O/'source_SHA256.tsv',sep='\t',index=False)
