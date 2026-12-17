#!/usr/bin/env python3
"""Preliminary Sox/Sqr/Fcc review using existing catalogue, not new classification.
Usage: audit_sulfur_candidates.py EXTRACTED_CATALOGUE MAG_Dsr_validated.tsv OUTPUT_DIR
"""
import sys,pathlib,itertools
import pandas as pd
root,dsr,out=map(pathlib.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True)
h=pd.read_csv(root/'all_candidate_hits.tsv.gz',sep='\t',low_memory=False);g=pd.read_csv(root/'all_candidate_genes.tsv.gz',sep='\t',low_memory=False)
h=h.merge(g[['Gene','Exact_MAG_count']],on='Gene',validate='many_to_one')
# Use custom Sox and Sqr models to avoid adding broad KO matches to the same role.
models={x:x for x in ['soxA','soxB','soxC','soxD','soxX','soxY','soxZ']};models.update({'sulfide_quinone_oxidoreductase_sqr':'Sqr','K17229':'FccB','K17230':'FccA'})
h=h[h.Model.isin(models)&h.Complete_ORF&h.Representation.eq('Exact_MAG_contig')&h.Exact_MAG_count.eq(1)&~h.Assignment_conflict].copy()
h=h[h.Full_score.where(h.Score_type.eq('full'),h.Domain_score)>=h.Threshold].copy();h['Role']=h.Model.map(models);h['Target_coverage']=(h.Alignment_to-h.Alignment_from+1)/h.Protein_length;h['Strict']=h.HMM_coverage>=.70;h['Inclusive']=h.Strict | (h.Target_coverage>=.85);h=h[h.Inclusive].copy();h.to_csv(out/'sulfur_candidate_gene_evidence.tsv',sep='\t',index=False)
m=pd.read_csv(dsr,sep='\t');assert m.MAG.is_unique and len(m)==565
# For a cluster require distinct ORFs, not one sequence matching multiple models.
def clusters(h,roles,span):
    rows=[]
    for (mag,contig),z in h[h.Role.isin(roles)].groupby(['Exact_MAGs','Contig']):
        if not set(roles)<=set(z.Role):continue
        for a in sorted(z.Gene_number.unique()):
            s=z[z.Gene_number.between(a,a+span)]
            if not set(roles)<=set(s.Role):continue
            sets=[list(s.loc[s.Role==k,'Gene'].unique()) for k in roles]
            chosen=next((p for p in itertools.product(*sets) if len(set(p))==len(roles)),None)
            if chosen:
                rows.append(dict(MAG=mag,Contig=contig,ORF_span=max(int(x.rsplit('_',1)[1]) for x in chosen)-min(int(x.rsplit('_',1)[1]) for x in chosen),**dict(zip(roles,chosen))))
                break
    return pd.DataFrame(rows,columns=['MAG','Contig','ORF_span']+roles)
for tier in ['Strict','Inclusive']:
    z=h[h[tier]]; prefix=tier.lower()
    for role in models.values():m[f'{role}_{prefix}_candidate']=m.MAG.isin(z.loc[z.Role.eq(role),'Exact_MAGs'])
    for name,roles,span in [('Sox_core',['soxA','soxX','soxY','soxZ','soxB'],15),('Sox_full',['soxA','soxX','soxY','soxZ','soxB','soxC','soxD'],15),('Fcc_pair',['FccA','FccB'],3)]:
        c=clusters(z,roles,span);c.to_csv(out/f'{name}_{prefix}_clusters.tsv',sep='\t',index=False);m[f'{name}_{prefix}_cluster_candidate']=m.MAG.isin(c.MAG)
    m[f'Sox_core_{prefix}_MAG_candidates']=m[[f'{k}_{prefix}_candidate' for k in ['soxA','soxX','soxY','soxZ','soxB']]].all(axis=1)
m.to_csv(out/'MAG_sulfur_candidate_review.tsv',sep='\t',index=False)
cols=['Dsr_oxidative_pair_phylogeny','Dsr_reductive_family_pair_phylogeny']+[f'{k}_{t}_candidate' for t in ['strict','inclusive'] for k in ['Sqr']]+[f'{k}_{t}_cluster_candidate' for t in ['strict','inclusive'] for k in ['Sox_core','Sox_full','Fcc_pair']]+[f'Sox_core_{t}_MAG_candidates' for t in ['strict','inclusive']];s=m.groupby('Ecological_guild')[cols].sum();s.to_csv(out/'sulfur_candidate_cohorts.tsv',sep='\t');print(s.T.to_string());print(m[cols].sum().to_string());print('Sox core strict outside oxidative pair',m.loc[m.Sox_core_strict_cluster_candidate&~m.Dsr_oxidative_pair_phylogeny,'MAG'].nunique())
