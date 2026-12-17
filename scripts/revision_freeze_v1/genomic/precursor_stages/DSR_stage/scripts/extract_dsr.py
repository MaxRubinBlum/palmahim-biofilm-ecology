#!/usr/bin/env python3
"""Extract original Dsr candidates and context from the existing catalogue, no new searches."""
import argparse, hashlib, pathlib, tarfile
import pandas as pd
from Bio import SeqIO
P=pathlib.Path
p=argparse.ArgumentParser();p.add_argument('--catalogue',type=P,required=True);p.add_argument('--c1',type=P,required=True);p.add_argument('--out',type=P,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
with tarfile.open(a.catalogue) as z:
    h=pd.read_csv(z.extractfile('catalogue/all_candidate_hits.tsv.gz'),sep='\t',compression='gzip',low_memory=False)
    g=pd.read_csv(z.extractfile('catalogue/all_candidate_genes.tsv.gz'),sep='\t',compression='gzip',low_memory=False)
    from io import TextIOWrapper
    seq={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(TextIOWrapper(z.extractfile('catalogue/all_candidate_proteins.faa')),'fasta')}
assert g.Gene.is_unique
m=pd.read_csv(a.c1,sep='\t',low_memory=False);assert len(m)==565 and m.MAG.is_unique
h=h.merge(g[['Gene','Exact_MAG_count']],on='Gene',validate='many_to_one')
h=h[h.Representation.eq('Exact_MAG_contig')&h.Exact_MAG_count.eq(1)&~h.Assignment_conflict].copy()
h=h[h.Full_score.where(h.Score_type.eq('full'),h.Domain_score).ge(h.Threshold)].copy(); h['Coverage70']=h.Union_HMM_coverage_iE01.ge(.70)
models={'A':['dsrA','K11180'],'B':['dsrB','K11181']}
meta=[]; maps={}
for k,ms in models.items():
    q=h[h.Model.isin(ms)].copy(); q=q.sort_values(['Gene','Coverage70','Full_score'],ascending=[True,False,False]).drop_duplicates('Gene');
    q['Sequence_SHA256']=q.Gene.map(lambda x:hashlib.sha256(seq[x].encode()).hexdigest());assert all(len(seq[x.Gene])==x.Sequence_length for x in q.itertuples());
    shas=sorted(q.Sequence_SHA256.unique());ids={s:f'Dsr{k}_Q{i+1:04d}' for i,s in enumerate(shas)};q['Query']=q.Sequence_SHA256.map(ids)
    with (a.out/f'Dsr{k}_queries.faa').open('w') as f:
        for r in q.drop_duplicates('Query').sort_values('Query').itertuples():f.write(f'>{r.Query}\n{seq[r.Gene]}\n')
    q.to_csv(a.out/f'Dsr{k}_gene_crosswalk.tsv',sep='\t',index=False); maps[k]=q
    meta.append({'Subunit':k,'Gene_copies':len(q),'Unique_sequences':q.Query.nunique(),'MAGs':q.Exact_MAGs.nunique(),'Complete70_gene_copies':int((q.Complete_ORF&q.Coverage70).sum()),'Complete70_MAGs':q[q.Complete_ORF&q.Coverage70].Exact_MAGs.nunique()})
# retain all potentially adjacent pairs and explicit cross-model overlap, do not force ambiguous assignments
A,B=maps['A'],maps['B'];shared=set(A.Gene)&set(B.Gene);pairs=A.merge(B,on=['Exact_MAGs','Contig'],suffixes=('_A','_B'));pairs=pairs[(pairs.Gene_A!=pairs.Gene_B)&(pairs.Gene_number_A-pairs.Gene_number_B).abs().le(2)].copy()
pairs['ORF_distance']=(pairs.Gene_number_A-pairs.Gene_number_B).abs();pairs['Both_complete70']=pairs.Complete_ORF_A&pairs.Coverage70_A&pairs.Complete_ORF_B&pairs.Coverage70_B;pairs['Cross_model_ambiguous']=pairs.Gene_A.isin(shared)|pairs.Gene_B.isin(shared)
pairs['Unique_partner']=~pairs.Gene_A.duplicated(False)&~pairs.Gene_B.duplicated(False)
pairs[['Exact_MAGs','Contig','Gene_A','Gene_B','Query_A','Query_B','ORF_distance','Both_complete70','Cross_model_ambiguous','Unique_partner']].to_csv(a.out/'DsrAB_pair_candidates.tsv',sep='\t',index=False)
focus=set(A.Exact_MAGs)|set(B.Exact_MAGs)
(a.out/'focal_MAGs.txt').write_text('\n'.join(sorted(focus))+'\n');pd.DataFrame(meta).to_csv(a.out/'candidate_summary.tsv',sep='\t',index=False)
# broad sulfur evidence, preserve raw calls and coverage rather than assign direction
sulfur=h[h.Model.str.startswith(('dsr','apr','sox'))|h.Model.isin(['K11180','K11181','K00394','K00395','K00958','TIGR00339','PF09242','K17218','K17222','K17223','K17224','K17225','K17226','K17227','K17229','K17230','sulfide_quinone_oxidoreductase_sqr'])].copy()
sulfur.to_csv(a.out/'sulfur_candidate_hits.tsv.gz',sep='\t',index=False,compression='gzip')
ctx=[]
for k,q in maps.items():
    for r in q.itertuples():
        sub=sulfur[(sulfur.Contig==r.Contig)&(sulfur.Exact_MAGs==r.Exact_MAGs)&(sulfur.Gene_number-r.Gene_number).abs().le(15)].copy();sub['Focal_gene']=r.Gene;sub['Focal_subunit']=k;sub['ORF_offset']=sub.Gene_number-r.Gene_number;ctx.append(sub)
pd.concat(ctx,ignore_index=True).to_csv(a.out/'Dsr_neighborhood_evidence.tsv.gz',sep='\t',index=False,compression='gzip')
cols=['MAG','order','genus','Ecological_guild','Formate_oxidation_conservative','Formate_oxidation_respiratory_candidate','MDH_complete_residue_supported'];r=m[cols].copy()
for k,q in maps.items():
    r[f'Dsr{k}_candidate']=r.MAG.isin(q.Exact_MAGs);r[f'Dsr{k}_complete70']=r.MAG.isin(q[q.Complete_ORF&q.Coverage70].Exact_MAGs)
r['Both_complete70']=r.DsrA_complete70&r.DsrB_complete70;r['Paired_complete70']=r.MAG.isin(pairs[pairs.Both_complete70&~pairs.Cross_model_ambiguous&pairs.Unique_partner].Exact_MAGs)
for k in ['dsrC','dsrD','dsrE','dsrF','dsrH','dsrJ','dsrK','dsrM','dsrO','dsrP','aprA','aprB','soxA','soxB','soxX','soxY','soxZ','sulfide_quinone_oxidoreductase_sqr']:
    t=sulfur[sulfur.Model.eq(k)&sulfur.Complete_ORF&sulfur.Coverage70];r[k+'_complete70_candidate']=r.MAG.isin(t.Exact_MAGs)
r.to_csv(a.out/'MAG_sulfur_preliminary.tsv',sep='\t',index=False);print(pd.DataFrame(meta).to_string(index=False));print('Focal MAGs',len(focus),'both complete',r.Both_complete70.sum(),'unambiguous adjacent complete pair MAGs',r.Paired_complete70.sum(),'cross-model genes',len(shared));print(r.groupby('Ecological_guild')[['DsrA_candidate','DsrB_candidate','Both_complete70','Paired_complete70','dsrD_complete70_candidate']].sum().to_string())
with (a.out/'source_SHA256.tsv').open('w') as f:
    f.write('File\tSHA256\n');
    for path in [a.catalogue,a.c1]:f.write(f'{path.name}\t{hashlib.sha256(path.read_bytes()).hexdigest()}\n')
