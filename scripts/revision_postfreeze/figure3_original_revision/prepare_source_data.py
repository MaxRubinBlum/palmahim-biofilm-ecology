from pathlib import Path
from artifact_tool import Blob,SpreadsheetFile
import pandas as pd, numpy as np, zipfile,hashlib,tarfile,argparse
ap=argparse.ArgumentParser()
ap.add_argument('--s3',type=Path,required=True)
ap.add_argument('--s4',type=Path,required=True)
ap.add_argument('--metabolic',type=Path,required=True)
ap.add_argument('--stage6',type=Path,required=True)
args=ap.parse_args()
o=Path(__file__).resolve().parent/'source_data';o.mkdir(exist_ok=True)
def book(name, headerrow):
 p=args.s3 if name=='S3_' else args.s4; sh=SpreadsheetFile.import_xlsx(Blob.load(str(p))).worksheets.items[0]; data=sh.get_range('A1:BD570').values; h=data[headerrow]; ix=[i for i,x in enumerate(h) if x is not None]; d=pd.DataFrame([[row[i] for i in ix] for row in data[headerrow+1:] if isinstance(row[0],str) and row[0].startswith('MAG')], columns=[h[i] for i in ix]); return d,p
s3,p3=book('S3_',0);s4,p4=book('S4_',1)
with tarfile.open(args.metabolic) as tf:
 t=pd.read_csv(tf.extractfile('Metabolic_traits_final_checkpoint/results/MAG_ecological_traits_compact.tsv'),sep='\t').set_index('MAG')
s3=s3.set_index('MAG');s4=s4.set_index('MAG');assert len(t)==len(s3)==len(s4)==565 and t.index.is_unique and set(t.index)==set(s3.index)==set(s4.index)
assert t['order'].fillna('').eq(s3.Order.reindex(t.index).fillna('')).all()
a=s3[[c for c in s3 if c.endswith('relative abundance (%)')]].astype(float); assert a.shape==(565,19) and np.allclose(a.sum(),100)
a.columns=[c.replace(' relative abundance (%)','') for c in a];a.to_csv(o/'MAG_abundance_pct.tsv',sep='\t')
d=pd.DataFrame(index=s3.index);d['order']=s3.Order.fillna('Unresolved');d['mean_MAG_abundance_pct']=a.mean(axis=1);d['guild']=s4.Ecological_guild
assert np.allclose(d.mean_MAG_abundance_pct.sum(),100)
cols={'Methane oxidation':'Canonical_MMO_cluster','Methanol oxidation':'MDH_complete_residue_supported','Formate oxidation':'Formate_oxidation_conservative','Sulfur oxidation':'Sulfur_oxidation_multicomponent_proxy','Inorganic carbon fixation':'Inorganic_carbon_fixation_core_proxy'}
for n,c in cols.items(): assert t[c].dtype==bool;d[n]=t[c].reindex(d.index)
d['Nitrogen fixation']=s4.N2_fix.astype(int).eq(1)
z=zipfile.ZipFile(args.stage6); p=pd.read_csv(z.open('RNA_stage6_final/polymer_registry.tsv.gz'),sep='\t',compression='gzip');m=pd.read_csv(z.open('RNA_stage6_final/system_registry.tsv.gz'),sep='\t',compression='gzip');assert set(p.MAG)<=set(d.index) and set(m.MAG)<=set(d.index)
for n,src in [('Extracellular CAZymes','CAZy'),('Extracellular peptidases','MEROPS')]:
 mask=p.source.eq(src)&p.analysis_eligible&p.strict_extracellular; d[n]=d.index.isin(p.loc[mask,'MAG']); print(n,mask.sum(),d[n].sum())
for n,src in [('Flagellum',['Flagellum']),('Type IVa pili',['T4aP']),('Tad pili',['Tad']),('MSH pili',['MSH']),('Type II secretion',['T2SS']),('Type Va secretion',['T5aSS']),('Type VI secretion',['T6SSi','T6SSiii'])]:
 d[n]=d.index.isin(m.loc[m.system.isin(src),'MAG']);print(n,d[n].sum())
for n,c in [('Type IVa pili','T4a_pili'),('Tad pili','Tad_pili'),('Type II secretion','T2SS'),('Type VI secretion','T6SS')]:print('S4 agreement',n,(d[n]==s4[c].reindex(d.index).astype(int).eq(1)).sum(),s4[c].sum())
print(d.groupby('order').mean_MAG_abundance_pct.sum().sort_values(ascending=False).head(20))
print(d.iloc[:,3:].sum());print(d.loc['MAG124']);d.to_csv(o/'MAG_trait_matrix.tsv',sep='\t')
inputs=[p3,p4,args.metabolic,args.stage6]
pd.DataFrame([{'source':x.name,'sha256':hashlib.sha256(x.read_bytes()).hexdigest()} for x in inputs]).to_csv(o/'source_manifest.tsv',sep='\t',index=False)
