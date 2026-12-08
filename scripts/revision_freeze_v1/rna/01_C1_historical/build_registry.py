#!/usr/bin/env python3
"""Construct C1 target registry from archived, independently validated evidence."""
from pathlib import Path
import sys, re, hashlib
import pandas as pd
root=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(exist_ok=True,parents=True)
def load(p):return pd.read_csv(root/p,sep='\t',low_memory=False)
def fasta(path):
    key=None; parts=[]
    with open(path) as f:
        for l in f:
            if l.startswith('>'):
                if key is not None:yield key,''.join(parts).upper().rstrip('*')
                key=l[1:].split()[0];parts=[]
            else:parts.append(l.strip())
        if key is not None:yield key,''.join(parts).upper().rstrip('*')
rows=[]
def add(m,g,a,marker,tier,source):
    if pd.isna(g):return
    for gene in str(g).split(';'):
        if gene:rows.append(dict(MAG=m,assembly_gene=gene,axis=a,marker=marker,tier=tier,source=source))
c=load('C1_final_checkpoint/results/CuMMO_exact_locus_review.tsv')
for x in c.itertuples(index=False):
    if x.Family=='PmoA-like':
        tier='complete_cluster' if x.Three_distinct_complete_ORFs else ('complete_alpha_only' if x.A_complete else 'partial_alpha')
        add(x.MAG,x.Gene,'pMMO','PmoA',tier,'C1_final_checkpoint')
        if x.Three_distinct_complete_ORFs:
            add(x.MAG,x.B_complete_candidates,'pMMO','PmoB_candidate','complete_cluster','C1_final_checkpoint');add(x.MAG,x.C_complete_candidates,'pMMO','PmoC_candidate','complete_cluster','C1_final_checkpoint')
    else:
        add(x.MAG,x.Gene,'noncanonical_CuMMO',x.Family,'complete_alpha' if x.A_complete else 'partial_alpha','C1_final_checkpoint')
sm=load('C1_final_checkpoint/results/sMMO_exact_locus_review.tsv')
for _,x in sm.iterrows():
    for k in ['K16157','K16158','K16159','K16160','K16161','K16162']:
        add(x.MAG,x[k],'sMMO',k,'complete_six_component_cluster' if x.All_six_complete_candidates else 'archived_partial_cluster','C1_final_checkpoint')
    add(x.MAG,x.MmoX_gene,'sMMO','K16157','complete_six_component_cluster' if x.All_six_complete_candidates else 'archived_partial_cluster','C1_final_checkpoint')
md=load('MDH_classification_checkpoint/results/gene_classification_residues.tsv');md=md[md.Representation.eq('Exact_MAG_contig')&md.Exact_MAG_count.eq(1)&~md.Assignment_conflict&md.Crown_family.isin(['MxaF','XoxF1','XoxF2','XoxF3','XoxF4','XoxF5'])&md.Residue_QC.eq('consistent')]
for x in md.itertuples(index=False):add(x.Exact_MAGs,x.Gene,'MDH',x.Crown_family,'complete_residue_supported' if x.Complete_ORF else 'partial_residue_supported','MDH_classification_checkpoint')
f=load('FDH_final_stage/results/FDH_gene_evidence.tsv')
for x in f.itertuples(index=False):
    if x.FDH_oxidation_inclusive:
        tier='context_supported' if x.FDH_oxidation_context_supported else 'inclusive_only'
        marker='FDH3_respiratory_candidate' if x.FDH3_context_supported else x.Class
        add(x.MAG,x.Gene,'FDH',marker,tier,'FDH_final_stage')
r=pd.DataFrame(rows).drop_duplicates();g=load('catalogue/all_candidate_genes.tsv.gz')
g=g[g.Representation.eq('Exact_MAG_contig')&g.Exact_MAG_count.eq(1)&~g.Assignment_conflict].rename(columns={'Gene':'assembly_gene','Exact_MAGs':'MAG','Contig':'assembly_contig','Contig_length':'assembly_contig_length'})
assert not g.duplicated(['MAG','assembly_gene']).any()
r=r.merge(g[['MAG','assembly_gene','assembly_contig','assembly_contig_length','Sequence_length','Complete_ORF']],on=['MAG','assembly_gene'],how='left',validate='m:1')
seqs=dict(fasta(root/'catalogue/all_candidate_proteins.faa'))
r['sequence_sha256']=r.assembly_gene.map(lambda k:hashlib.sha256(seqs[k].encode()).hexdigest() if k in seqs else '')
r['sequence_length']=r.assembly_gene.map(lambda k:len(seqs[k]) if k in seqs else None)
r['input_ready']=r.sequence_sha256.ne('')&r.assembly_contig_length.notna()&r.sequence_length.eq(r.Sequence_length)
r.sort_values(['axis','MAG','assembly_gene','marker']).to_csv(out/'C1_assembly_registry.tsv',sep='\t',index=False)
with open(out/'C1_target_proteins.faa','w') as fo:
    for k in sorted(set(r.loc[r.input_ready,'assembly_gene'])):fo.write(f'>{k}\n{seqs[k]}\n')
s=r.groupby(['axis','tier']).agg(loci=('assembly_gene','nunique'),MAGs=('MAG','nunique'),ready=('input_ready','sum')).reset_index();s.to_csv(out/'registry_summary.tsv',sep='\t',index=False);print(s.to_string(index=False));print('Unique loci:',r.assembly_gene.nunique(),'Ready:',r.loc[r.input_ready,'assembly_gene'].nunique());print('Not ready:',r.loc[~r.input_ready,['MAG','assembly_gene','axis','Sequence_length','sequence_length']].to_string(index=False))
