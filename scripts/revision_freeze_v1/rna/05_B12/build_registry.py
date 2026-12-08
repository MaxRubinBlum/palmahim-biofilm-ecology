#!/usr/bin/env python3
"""Rebuild the focused marker registry from the two archived B12 checkpoints."""
import argparse
import zipfile
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser()
p.add_argument("--integrated",type=Path,required=True)
p.add_argument("--transport",type=Path,required=True)
p.add_argument("--out",type=Path,required=True)
a=p.parse_args()
out=a.out
out.mkdir(parents=True,exist_ok=True)
b=zipfile.ZipFile(a.integrated)
t=zipfile.ZipFile(a.transport)
def read(z,n):
    return pd.read_csv(z.open(n),sep="\t",compression="gzip" if n.endswith(".gz") else None)
k=read(b,"KOfam_gene_model_evidence.tsv.gz")
i=read(b,"independent_gene_model_evidence.tsv.gz")
m=read(b,"MAG_corrinoid_evidence_preliminary.tsv")
tr=read(t,"MAG_transport_expanded.tsv")
groups={
 'corrin_ring_biosynthesis':'K00595 K02188 K02189 K02191 K02224 K02228 K02229 K02230 K03394 K03399 K05895 K05934 K05936 K06042 K09882 K09883 K13540 K13541',
 'shared_tetrapyrrole_precursors':'K02190 K02302 K02303 K03795 K13542 K24866',
 'late_assembly_or_salvage':'K00768 K02225 K02226 K02227 K02231 K02232 K02233 K19712',
 'corrinoid_adenosylation':'K00798 K19221',
 'lower_ligand_biosynthesis':'K04719 K22466 K25497',
 'salvage_remodeling':'K08260 K25496',
 'BtuB':'K16092',
 'BtuF':'K06858 K25034',
 'BtuC':'K06073 K25027',
 'BtuD':'K06074 K25028',
 'CbrT_candidate':'K16927',
 'MetH':'K00548 K24042',
 'MetE_comparator':'K00549',
 'NrdJ':'K00524 K00527',
}
# K16927 is used as CbrT in archived transport interpretation, generic ECF substrate-specific KO definition.
ko_map={x:g for g,s in groups.items() for x in s.split()}
assert sum(len(s.split()) for s in groups.values())==len(ko_map)
rows=[]
def add(d,category,marker,source,tier,lengthcol=None):
 for q in d.itertuples(index=False):
  rows.append(dict(gene=q.gene,MAG=q.MAG,category=category,marker=marker,source=source,tier=tier,protein_length=getattr(q,lengthcol,None) if lengthcol else None))
for ko,cat in ko_map.items():
 add(k[k.KO.eq(ko)&k['pass']&k.old],cat,ko,'KOfam_gene_model_evidence','original_KO_reproduced','protein_length')
# Additional independent evidence explicitly used by previous integrated flag definitions.
ind=i[i.passed_with_70pct_model_coverage]
im={'TIGR02435':'corrin_ring_biosynthesis','TIGR02485':'corrin_ring_biosynthesis',
    'TIGR02476':'lower_ligand_biosynthesis','PF01955':'salvage_remodeling',
    'PF02965':'MetH','TIGR02504':'NrdJ','TIGR02505':'NrdJ'}
for mod,cat in im.items():
 add(ind[ind.model.eq(mod)],cat,mod,'independent_gene_model_evidence','independent_cutoff_cov70')
metE=set(ind[ind.model.eq('PF01717')].gene)&set(ind[ind.model.eq('PF08267')].gene)
for mod in ['PF01717','PF08267']:
 add(ind[ind.model.eq(mod)&ind.gene.isin(metE)],'MetE_comparator',mod,'independent_gene_model_evidence','both_MetE_domains_cov70')
h=read(t,'BtuB_TIGRFAM_gene_audit.tsv')
bm=read(t,'BtuM_candidate_audit.tsv')
add(h[h.trusted],'BtuB','TIGR01779','BtuB_TIGRFAM_gene_audit','trusted_cov70','length')
# retain extra above-noise hits as separate candidate sensitivity category, not main BtuB.
add(h[h.above_noise&~h.trusted&~h.original_KO],'BtuB_above_noise_candidate','TIGR01779','BtuB_TIGRFAM_gene_audit','above_noise_not_original_KO','length')
add(bm[bm.strong],'BtuM_candidate','BtuM','BtuM_candidate_audit','BLAST_candidate','slen')
r=pd.DataFrame(rows).drop_duplicates()
r.to_csv(out/'B12_gene_registry.tsv',sep='\t',index=False)
print(r.groupby('category').agg(CDS=('gene','nunique'),MAGs=('MAG','nunique'),memberships=('gene','size')).to_string())
print('totals',len(r),r.gene.nunique(),r.MAG.nunique())
print('length disagreements',r.groupby('gene').protein_length.nunique().gt(1).sum())
# Preserve original MAG flags, transport categories, no changes.
mc=m.merge(tr,on='MAG',validate='1:1',suffixes=('','_transport'))
mc.to_csv(out/'B12_MAG_genomic_traits.tsv',sep='\t',index=False)
