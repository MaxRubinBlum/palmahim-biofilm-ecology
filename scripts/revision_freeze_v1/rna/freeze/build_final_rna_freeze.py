from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from io import BytesIO
import hashlib, csv, gzip, tarfile
import pandas as pd
import numpy as np

out=Path(__file__).resolve().parent
root=out/'archives'
out.mkdir(exist_ok=True)
finals={'C1':('RNA_stage4b_strand2_results.zip','results/C1_curated_gene_expression.tsv'), 'sulfur_carbon':('RNA_stage4b_strand2_results.zip','results/distinct_CDS_expression.tsv'), 'B12':('RNA_stage5_B12_results.zip','results/B12_distinct_CDS_expression.tsv'), 'polymer_interaction':('RNA_stage6_final_results.zip','results/stage6_distinct_CDS_expression.tsv')}
samples=['PT9','PT10','PM39']
countcols=samples
numerics=[s+'_TPM' for s in samples]+[s+'_MAG_TPM' for s in samples]+[s+'_detected_CDS' for s in samples]
base=['gene','MAG','Chr','Start','End','Strand','Length']+countcols+numerics

def read(archive,member):
    with ZipFile(root/archive) as z:
        return pd.read_csv(BytesIO(z.read(member)),sep='\t',low_memory=False)

def sha(b): return hashlib.sha256(b).hexdigest()

def write(df,name): df.to_csv(out/name,sep='\t',index=False)

mag=read(finals['C1'][0],'results/MAG_expression.tsv')
assert len(mag)==565 and mag.MAG.is_unique
for s in samples: assert np.isclose(mag[s+'_MAG_TPM'].sum(),1e6,rtol=1e-8)
write(mag,'MAG_expression.tsv')
frames=[]; audit=[]
for key,(arc,member) in finals.items():
    d=read(arc,member)
    assert d.gene.is_unique,(key,'duplicate CDS')
    assert d[base].notna().all().all()
    assert (d[countcols]>=0).all().all()
    j=d.merge(mag,on='MAG',suffixes=('','_ref'),validate='many_to_one')
    assert len(j)==len(d)
    for c in [s+'_MAG_TPM' for s in samples]+[s+'_detected_CDS' for s in samples]:
        assert np.allclose(j[c],j[c+'_ref'],rtol=1e-8,atol=1e-9),(key,c)
    assert (j.Ecological_guild==j.Ecological_guild_ref).all()
    d=d[base].copy(); d['source_panel']=key; frames.append(d)
    audit.append([key,len(d),d.MAG.nunique(),arc,member])
allgenes=pd.concat(frames,ignore_index=True)
unique=allgenes.drop_duplicates('gene').drop(columns='source_panel')
j=allgenes.merge(unique,on='gene',suffixes=('','_ref'),validate='many_to_one')
for c in ['MAG','Chr','Start','End','Strand','Length']+countcols:
    assert (j[c]==j[c+'_ref']).all(),c
for c in numerics:
    assert np.allclose(j[c],j[c+'_ref'],rtol=1e-8,atol=1e-9),c
flags=pd.crosstab(allgenes.gene,allgenes.source_panel).gt(0).astype(int).add_prefix('panel_').reset_index()
unique=unique.merge(flags,on='gene',validate='one_to_one').merge(mag[['MAG','order','genus','Ecological_guild']],on='MAG',validate='many_to_one')
# Preserve NA when the MAG has no assigned transcripts.
for s in samples:
    unique[s+'_within_MAG_pct']=100*unique[s+'_TPM']/unique[s+'_MAG_TPM'].replace(0,np.nan)
unique=unique.sort_values('gene')
unique.to_csv(out/'target_CDS_expression.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0},float_format='%.12g')
write(pd.DataFrame(audit,columns=['panel','CDS','MAGs','source_archive','source_member']),'panel_inventory.tsv')
write(pd.DataFrame([{'panel_rows':len(allgenes),'unique_target_CDS':len(unique),'redundant_panel_memberships':len(allgenes)-len(unique),'CDS_in_multiple_panels':int((flags.drop(columns='gene').sum(axis=1)>1).sum()),'MAGs_in_target_union':unique.MAG.nunique(),'cross_panel_counts_coordinates':'PASS','cross_panel_TPM_tolerance':'PASS','MAG_reference':'PASS'}]),'cross_panel_audit.tsv')
# Preserve actual files byte-for-byte, not rewritten summaries.
archives=sorted([p for p in root.iterdir() if p.is_file() and (p.suffix=='.zip' or p.name.endswith('.tar(1).gz')) and p.name!='RNA_stage6_final.zip'])
manifest=[]
for p in archives:
    if p.suffix=='.zip':
        with ZipFile(p) as z: assert z.testzip() is None,p.name
    else:
        with tarfile.open(p) as t:
            for m in t:
                if m.isfile(): t.extractfile(m).read()
    role='historical_or_source'
    if p.name in {v[0] for v in finals.values()}: role='final_RNA_results'
    if p.name=='RNA_stage4_QC_results.zip': role='RNA_QC'
    manifest.append({'archive':p.name,'role':role,'bytes':p.stat().st_size,'sha256':sha(p.read_bytes())})
write(pd.DataFrame(manifest),'archive_manifest.tsv')
# Runtime input provenance across final RNA stages.
rows=[]
for arc in sorted({v[0] for v in finals.values()}):
    d=read(arc,'results/input_SHA256.tsv'); d.insert(0,'source_archive',arc); rows.append(d)
runtime=pd.concat(rows,ignore_index=True)
for path,g in runtime.groupby('file'): assert g.sha256.nunique()==1,path
write(runtime,'runtime_input_manifest.tsv')
print(pd.read_csv(out/'cross_panel_audit.tsv',sep='\t').to_string(index=False))
print(pd.read_csv(out/'panel_inventory.tsv',sep='\t').to_string(index=False))
print('archives',len(archives))
