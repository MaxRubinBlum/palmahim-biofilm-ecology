#!/usr/bin/env python3
"""Extend an immutable stage3a checkpoint; only new exact assembly loci are rematched."""
import argparse, hashlib, re
from pathlib import Path
import pandas as pd
from match_curated_C1 import records
p=argparse.ArgumentParser()
p.add_argument('--revision',type=Path,required=True)
p.add_argument('--stage',type=Path,required=True)
p.add_argument('--prior',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args(); root=a.revision; s=a.stage; old=a.prior; o=a.out
rd=lambda f,**kw:pd.read_csv(f,sep='\t',low_memory=False,**kw)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def wr(d,n):d.to_csv(o/n,sep='\t',index=False)
for r in rd(s/'stage3a_reference_SHA256.tsv').itertuples():
    assert sha(old/r.path)==r.sha256, ('Stage3a reference changed',r.path)
reg=rd(old/'results/registry.tsv')
prior=rd(old/'results/crosswalk.tsv')
keys=['MAG','assembly_gene']
assert not prior.duplicated(keys).any()
assert prior.match_status.eq('unique_exact_protein_same_MAG_and_contig_length').all()
meta=rd(s/'additional_locus_metadata.tsv')
mem=rd(s/'additional_membership.tsv')
assert not meta.duplicated(keys).any()
assert len(mem.merge(meta,on=keys,validate='m:1'))==len(mem)
# Validate all shared original traits before using the recovered final matrix.
t=rd(s/'MAG_traits_reference.tsv').set_index('MAG').sort_index()
t0=rd(old/'MAG_traits_reference.tsv').set_index('MAG').sort_index()
pd.testing.assert_frame_equal(t[t0.columns],t0,check_dtype=False)
# Source exact contig mapping; no guessing from ORF length.
rna=root/'Metatranscriptomics'
mp=root/'contig_mapping/exact_MAG_assembly_matches.tsv.gz'
m=rd(mp,dtype=str)
print('Exact mapping columns:',list(m.columns))
ref=rd(rna/'reference_contigs.tsv',header=None,names=['ref','length']).set_index('ref').length.to_dict()
mags=m.groupby('Assembly_contig').MAG.agg(lambda x:set(x.dropna())).to_dict()
needed=set(meta.assembly_gene.str.rsplit('_',n=1).str[0])
lengths={}
from collections import defaultdict
lens=defaultdict(set)
for r in meta.itertuples():
    ct=r.assembly_gene.rsplit('_',1)[0]
    assert mags.get(ct)=={r.MAG}, ('Exact MAG link missing or conflicting',r.MAG,ct,mags.get(ct))
    if pd.notna(r.archived_contig_length):lens[ct].add(int(r.archived_contig_length))
# Recover lengths from prior validated registry, current catalogue, or exact map's reference IDs.
for r in reg.itertuples():lens[r.assembly_contig].add(int(r.assembly_contig_length))
cat_paths=[root/'assembly_functions/catalogue/all_candidate_genes.tsv.gz',root/'catalogue/all_candidate_genes.tsv.gz']
cat=next((p for p in cat_paths if p.is_file()),None)
catg={}
if cat is not None:
    g=rd(cat)
    g=g[g.Representation.eq('Exact_MAG_contig')&g.Exact_MAG_count.eq(1)&~g.Assignment_conflict]
    for r in g[g.Contig.isin(needed)].itertuples():
        if mags.get(r.Contig)=={r.Exact_MAGs} and pd.notna(r.Contig_length):lens[r.Contig].add(int(r.Contig_length))
        catg[(r.Exact_MAGs,r.Gene)]=r
for ct,part in m[m.Assembly_contig.isin(needed)].groupby('Assembly_contig'):
    mag=next(iter(mags[ct]))
    for col in part.columns:
        if col in ['Assembly_contig','MAG']:continue
        vals=part[col].dropna().unique()
        ids={v for v in vals if v in ref and v.startswith(mag+'_')}
        if ids:
            lens[ct].update(ref[v] for v in ids)
        # Exact mapping length fields, not alignment or ORF lengths.
        norm=re.sub('[^a-z]','',col.lower())
        if norm in ['length','contiglength','assemblycontiglength','magcontiglength','representativecontiglength','assemblylength','maglength','referencelength','referencecontiglength']:
            for v in vals:
                if re.fullmatch(r'\d+(?:\.0+)?',v):lens[ct].add(int(float(v)))
for ct in needed:
    assert len(lens[ct])<=1,('Conflicting independent contig lengths',ct,lens[ct])
    if lens[ct]:lengths[ct]=next(iter(lens[ct]))
# Read only the original assembly ORF predictions, never substitute a homolog.
wanted=set(meta.assembly_gene); by_sample=defaultdict(set)
for g in wanted:by_sample[g.split('_',1)[0]].add(g)
seqs={}; inputs=[mp,rna/'reference_contigs.tsv']
if cat is not None:inputs.append(cat)
for sample,targets in sorted(by_sample.items()):
    faa=root/'rps3/genes'/f'{sample}.faa';inputs.append(faa)
    for head,seq in records(faa):
        gene=head.split()[0]
        if gene in targets:
            assert gene not in seqs,gene
            seqs[gene]=seq
assert set(seqs)==wanted, ('Original assembly CDS missing',sorted(wanted-set(seqs)))
info=[]; unresolved=[]
for r in meta.itertuples():
    g=r.assembly_gene; m=r.MAG; ct=g.rsplit('_',1)[0]; seq=seqs[g]; h=hashlib.sha256(seq.encode()).hexdigest()
    if pd.notna(r.archived_sequence_length):assert len(seq)==int(r.archived_sequence_length),(g,'length')
    if pd.notna(r.archived_sequence_sha256):assert h==r.archived_sequence_sha256,(g,'hash')
    if (m,g) in catg:
        v=catg[(m,g)]
        if hasattr(v,'Sequence_length') and pd.notna(v.Sequence_length):assert len(seq)==int(v.Sequence_length),(g,'catalogue length')
        if hasattr(v,'Sequence_SHA256') and pd.notna(v.Sequence_SHA256):assert h==v.Sequence_SHA256,(g,'catalogue hash')
    cl=lengths.get(ct,-1)
    if cl<0:unresolved.append({'MAG':m,'assembly_gene':g,'assembly_contig':ct,'reason':'independent_exact_contig_length_not_recovered'})
    info.append(dict(MAG=m,assembly_gene=g,assembly_contig=ct,assembly_contig_length=cl,sequence_length=len(seq),sequence_sha256=h,input_ready=cl>0))
new=mem.merge(pd.DataFrame(info),on=keys,validate='m:1')
shared=new.merge(reg.drop_duplicates(keys),on=keys,suffixes=('_new','_old'))
for c in ['assembly_contig_length','sequence_length','sequence_sha256']:
    assert shared[c+'_new'].eq(shared[c+'_old']).all(),('shared target conflict',c)
full=pd.concat([reg,new[reg.columns]],ignore_index=True).drop_duplicates()
wr(full,'registry.tsv')
novel=new.merge(prior[keys],on=keys,how='left',indicator=True)
novel=novel[novel._merge.eq('left_only')].drop(columns='_merge')
wr(novel[novel.input_ready][reg.columns],'registry_new_ready.tsv')
wr(pd.DataFrame(unresolved,columns=['MAG','assembly_gene','assembly_contig','reason']),'metadata_unresolved.tsv')
wr(novel[~novel.input_ready][reg.columns],'registry_new_unready.tsv')
wr(pd.DataFrame([{'file':str(f),'sha256':sha(f)} for f in sorted(set(inputs))]),'source_sequence_SHA256.tsv')
print('New unique loci:',len(novel.drop_duplicates(keys)),'ready:',len(novel[novel.input_ready].drop_duplicates(keys)),'unresolved metadata:',len(unresolved))
