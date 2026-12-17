#!/usr/bin/env python3
"""Recover PRK candidates with archived carbon-audit rules; never use KO-only reassignment."""
from pathlib import Path
import argparse, tarfile, hashlib, gzip
import pandas as pd
from match_curated_C1 import records
p=argparse.ArgumentParser();p.add_argument('--revision',type=Path,required=True);p.add_argument('--stage',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
root=a.revision.resolve(); stage=a.stage.resolve(); out=a.out.resolve(); out.mkdir(parents=True,exist_ok=True)
rd=lambda f,**kw:pd.read_csv(f,sep='\t',low_memory=False,**kw)
seed=rd(stage/'seed_registry.tsv'); traits=rd(stage/'MAG_traits_reference.tsv').set_index('MAG')
inputs=[]
def get(paths,archive,member):
    for f in paths:
        if f.is_file():
            inputs.append(f); return rd(f)
    hits=list(root.rglob(archive))
    if len(hits)!=1: raise FileNotFoundError(f'Expected one {archive}, found {hits}; missing {member}')
    f=hits[0]; inputs.append(f)
    with tarfile.open(f) as z:
        exact=[n for n in z.getnames() if n.lstrip('./')==member]
        if len(exact)!=1: raise ValueError((f,member,exact))
        return rd(z.extractfile(exact[0]),compression='gzip' if member.endswith('.gz') else None)
def old(name):return get([root/'assembly_functions/catalogue'/name,root/'catalogue'/name],'functional_candidate_catalogue.tar.gz','catalogue/'+name)
def boolean(d,col):
    s=d[col]; assert s.notna().all() and set(s.unique())<=set([True,False]),(col,s.unique()[:10]);return s.astype(bool)
def exact(d):return d.Representation.eq('Exact_MAG_contig') & d.Exact_MAG_count.eq(1) & ~boolean(d,'Assignment_conflict')
# Match exact historical audit, including best-domain rules for the original catalogue.
g=old('all_candidate_genes.tsv.gz'); assert g.Gene.is_unique
h=old('all_candidate_hits.tsv.gz');h=h[h.Model.isin(['K00855','K28462'])].copy()
if 'Exact_MAG_count' not in h: h=h.merge(g[['Gene','Exact_MAG_count']],on='Gene',validate='m:1')
h=h[exact(h) & h.Full_score.where(h.Score_type.eq('full'),h.Domain_score).ge(h.Threshold)].copy()
h['Strict']=boolean(h,'Complete_ORF') & h.HMM_coverage.ge(.7);h['Inclusive']=boolean(h,'Complete_ORF') & (h.HMM_coverage.ge(.7)|((h.Alignment_to-h.Alignment_from+1)/h.Protein_length).ge(.85));h['source']='original_catalogue'
c=get([root/'C1_integrated_checkpoint/results/marker_hits.tsv.gz'],'C1_integrated_checkpoint.tar.gz','C1_integrated_checkpoint/results/marker_hits.tsv.gz');c=c[c.Model.isin(['K00855','K28462'])].copy();c=c[exact(c)&boolean(c,'Score_pass')].copy();c['Strict']=boolean(c,'HQ');c['Inclusive']=boolean(c,'HQ')|boolean(c,'Domain_candidate');c['source']='C1_integrated_checkpoint'
# Retain all validated PRK markers; compare recovered MAG flags to the exact prior matrix.
meta_cols=['Gene','Model','Exact_MAGs','Strict','Inclusive','source','Contig_length','Sequence_length']
for d in [h,c]:
    for col in meta_cols:
        if col not in d: d[col]=None
z=pd.concat([h[meta_cols],c[meta_cols]],ignore_index=True);z=z[z.Inclusive].copy();z['Contig']=z.Gene.str.rsplit('_',n=1).str[0]
for tier in ['Strict','Inclusive']:
    expected=set(traits.index[traits['CBB_PRK_'+tier.lower()]])
    observed=set(z.loc[z[tier],'Exact_MAGs'])
    assert expected==observed,(tier,'missing',sorted(expected-observed),'unexpected',sorted(observed-expected))
# Original exact contig map independently confirms MAG membership for added targets.
mp=root/'contig_mapping/exact_MAG_assembly_matches.tsv.gz';inputs.append(mp);m=rd(mp,dtype=str)
mm=m.groupby('Assembly_contig').MAG.agg(lambda v:sorted(set(v))); mm={k:v[0] for k,v in mm.items() if len(v)==1}
assert (z.Contig.map(mm)==z.Exact_MAGs).all()
g=g[exact(g)].copy(); lengths=g.groupby('Contig').Contig_length.agg(lambda x:sorted(set(x.dropna().astype(int))))
assert lengths.map(len).le(1).all(); lengthmap={k:v[0] for k,v in lengths.items() if v}
# Exact contigs may contain PRK candidates absent from the original functional catalogue.
# Use independently recorded length in C1/old evidence or an exact reference contig ID, never ORF length.
ref=root/'Metatranscriptomics/reference_contigs.tsv';inputs.append(ref);ref_len=rd(ref,header=None,names=['contig','length']).set_index('contig').length.to_dict()
for col in m.columns:
    if col.lower().replace('_','') in ('magcontig','representativecontig','magcontigid','representativemagcontig'):
        for ct,v in m.groupby('Assembly_contig')[col]:
            lens={ref_len[x] for x in v if x in ref_len}
            if len(lens)==1:
                value=next(iter(lens)); assert ct not in lengthmap or lengthmap[ct]==value;lengthmap[ct]=value
wanted=set(z.Gene); seqs={}; # use original assembly predictions, exactly as archived screens did
for f in sorted((root/'rps3/genes').glob('*.faa')):
    sample=f.stem
    if not any(x.startswith(sample+'_') for x in wanted): continue
    inputs.append(f)
    for head,seq in records(f):
        gene=head.split()[0]
        if gene in wanted:
            assert gene not in seqs;seqs[gene]=seq
assert wanted==set(seqs),('PRK original sequences missing', sorted(wanted-set(seqs)))
rows=[]; missing=[]
for (mag,gene),part in z.groupby(['Exact_MAGs','Gene']):
    ct=part.Contig.iloc[0];seq=seqs[gene]
    known=set(pd.to_numeric(part.Sequence_length,errors='coerce').dropna().astype(int)); assert not known or known=={len(seq)},(gene,known,len(seq))
    lens=set(pd.to_numeric(part.Contig_length,errors='coerce').dropna().astype(int))
    if ct in lengthmap:lens.add(lengthmap[ct])
    if len(lens)!=1:
        missing.append(dict(MAG=mag,assembly_gene=gene,assembly_contig=ct,length_candidates=';'.join(map(str,sorted(lens))),reason='missing_or_conflicting_contig_length')); continue
    for tier in ['strict','inclusive']:
        sub=part[part[tier.capitalize()]]
        if sub.empty:continue
        rows.append(dict(MAG=mag,assembly_gene=gene,assembly_contig=ct,assembly_contig_length=next(iter(lens)),sequence_length=len(seq),sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),axis='PRK',marker='PRK',tier=tier,module_id=f'{mag}|PRK|{tier}',source=';'.join(sorted(set(sub.source))),input_ready=True))
pd.DataFrame(missing,columns=['MAG','assembly_gene','assembly_contig','length_candidates','reason']).to_csv(out/'PRK_unresolved.tsv',sep='\t',index=False)
reg=pd.concat([seed,pd.DataFrame(rows,columns=seed.columns)],ignore_index=True).drop_duplicates();reg.to_csv(out/'registry.tsv',sep='\t',index=False)
with open(out/'PRK_source_SHA256.tsv','w') as f:
    f.write('file\tsha256\n')
    for x in sorted(set(inputs)):
        with x.open('rb') as h:
            digest=hashlib.sha256()
            for block in iter(lambda:h.read(1<<20),b''):digest.update(block)
        f.write(f'{x}\t{digest.hexdigest()}\n')
print('PRK validated original loci:',len(wanted),'ready:',len({r['assembly_gene'] for r in rows}),'unresolved:',len(missing))
