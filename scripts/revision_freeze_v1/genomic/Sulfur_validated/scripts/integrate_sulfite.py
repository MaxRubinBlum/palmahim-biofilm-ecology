#!/usr/bin/env python3
"""Integrate existing sulfur review with targeted results. Usage: script STAGE_DIR OUTPUT_DIR."""
import sys, pathlib, hashlib, gzip, collections, itertools, re
import pandas as pd
from Bio import SeqIO
p,o=map(pathlib.Path,sys.argv[1:]);o.mkdir(parents=True,exist_ok=True)
def read(f):return pd.read_csv(p/f,sep='\t')
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def save(d,n):d.to_csv(o/n,sep='\t',index=False)
def union(intervals):
    end=n=0
    for a,b in sorted(intervals):n+=max(0,b-max(a-1,end));end=max(end,b)
    return n
s=read('sulfite_results/selected_models.tsv');assert set(s.Model)=={'K21307','K21308','K21309','K05301','K00386'}
assert read('sulfite_results/skipped_models.tsv').empty
assert '[ok]' in (p/'sulfite_results/hmmsearch.log').read_text()[-100:]
sm=s.set_index('HMM_name').to_dict('index');by=collections.defaultdict(list)
for l in gzip.open(p/'sulfite_results/additional.domtblout.gz','rt'):
    if not l.startswith('#'):z=l.split();by[z[0],z[3]].append(z)
raw=[]
for (g,name),ds in by.items():
    r=sm[name];b=max(ds,key=lambda z:float(z[13]));fs,dsco=float(b[7]),float(b[13]);sig=[z for z in ds if float(z[12])<=.01]
    if (fs if r['Score_type']=='full' else dsco)<r['Threshold']:continue
    raw.append((g,r['Model'],fs,dsco,int(b[2]),union([(int(z[15]),int(z[16])) for z in sig])/int(b[5]),union([(int(z[17]),int(z[18])) for z in sig])/int(b[2])))
cols=['Gene','Model','Full_score','Domain_score','Protein_length','Union_HMM_coverage_iE01','Union_target_coverage_iE01']; raw=pd.DataFrame(raw,columns=cols).sort_values(['Gene','Model']).reset_index(drop=True)
h=read('sulfite_results/additional_candidate_hits.tsv.gz').sort_values(['Gene','Model']).reset_index(drop=True);pd.testing.assert_frame_equal(raw,h[cols],check_exact=False,rtol=1e-10)
seq={r.id:str(r.seq) for r in SeqIO.parse(p/'sulfite_results/additional_candidate_proteins.faa','fasta')}; assert set(seq)==set(h.Gene);assert all(len(seq[r.Gene])==r.Sequence_length==r.Protein_length for r in h.itertuples())
assert h.Representation.eq('Exact_MAG_contig').all() and h.Exact_MAG_count.eq(1).all() and not h.Assignment_conflict.any()
h['Strict']=h.Complete_ORF & h.Union_HMM_coverage_iE01.ge(.7);h['Inclusive']=h.Complete_ORF & (h.Union_HMM_coverage_iE01.ge(.7)|h.Union_target_coverage_iE01.ge(.85));h['Gene_number']=h.Gene.str.rsplit('_',n=1).str[-1].astype(int);h['Sequence_SHA256']=h.Gene.map(lambda g:hashlib.sha256(seq[g].encode()).hexdigest());save(h,'sulfite_gene_evidence.tsv')
f=read('results/sulfide_flavoprotein_crosswalk.tsv');query={r.id:str(r.seq) for r in SeqIO.parse(p/'results/sulfide_flavoprotein_queries.faa','fasta')};assert len(query)==685 and set(f.Query)==set(query);assert f.apply(lambda r:hashlib.sha256(query[r.Query].encode()).hexdigest()==r.Sequence_SHA256,axis=1).all()
prov=(p/'fcc_domain_results/provenance.txt').read_text();assert sha(p/'fcc_domain_results/PF09242.hmm') in prov and sha(p/'results/sulfide_flavoprotein_queries.faa') in prov
assert re.search(r'^GA\s+26\s+26;', (p/'fcc_domain_results/PF09242.hmm').read_text(),re.M)
d=[]
for l in (p/'fcc_domain_results/PF09242.domtblout').read_text().splitlines():
    if l.startswith('#'):continue
    z=l.split();assert z[0] in query and int(z[2])==len(query[z[0]]) and float(z[7])>=26 and float(z[13])>=26
    d.append(dict(Query=z[0],Domain=z[4],Full_score=float(z[7]),Domain_score=float(z[13]),HMM_from=int(z[15]),HMM_to=int(z[16]),Alignment_from=int(z[17]),Alignment_to=int(z[18])))
d=pd.DataFrame(d).sort_values('Domain_score',ascending=False).drop_duplicates('Query'); f=f.merge(d,on='Query',how='left',validate='many_to_one');f['PF09242_supported']=f.Domain.notna();save(f,'Fcc_Sqr_domain_evidence.tsv')
m=read('results/MAG_sulfur_review.tsv');assert len(m)==565 and m.MAG.is_unique and set(h.Exact_MAGs)<=set(m.MAG);c=read('results/reviewed_clusters.tsv');cl=[]
for tier in ['Strict','Inclusive']:
    t=tier.lower();q=h[h[tier]];p3=q[q.Model.isin(['K21307','K21308','K21309'])]
    for (mag,contig),v in p3.groupby(['Exact_MAGs','Contig']):
        for a,b,c1 in itertools.product(*(list(v[v.Model.eq(k)].itertuples()) for k in ['K21307','K21308','K21309'])):
            nums=[a.Gene_number,b.Gene_number,c1.Gene_number];span=max(nums)-min(nums)
            if len(set(nums))==3 and span<=3:cl.append(dict(MAG=mag,Contig=contig,Tier=t,ORF_span=span,SoeA=a.Gene,SoeB=b.Gene,SoeC=c1.Gene))
    for ko,name in [('K21307','SoeA'),('K21308','SoeB'),('K21309','SoeC'),('K05301','SorA'),('K00386','SorB')]:m[f'{name}_{t}_candidate']=m.MAG.isin(q[q.Model.eq(ko)].Exact_MAGs)
    m[f'SoeABC_{t}_MAG']=m.MAG.isin(p3.groupby('Exact_MAGs').Model.nunique().loc[lambda x:x==3].index)
    z=c[c.System.eq('Fcc_pair_heme')&c.Tier.eq(t)].copy();z['FccB_PF09242']=z.FccB.isin(f.loc[f.PF09242_supported,'Gene']);save(z,f'Fcc_cluster_domain_{t}.tsv');m[f'Fcc_pair_domain_{t}']=m.MAG.isin(z[z.FccB_PF09242].MAG)
    m[f'SoeABC_cluster_{t}']=m.MAG.isin([r['MAG'] for r in cl if r['Tier']==t]);m[f'Sulfite_terminal_route_{t}']=m[f'SoeABC_cluster_{t}']|m.AprAB_Sat_inclusive
    m[f'Dsr_with_terminal_route_{t}']=m.Dsr_oxidative_pair_phylogeny & m[f'Sulfite_terminal_route_{t}']
    m[f'Sulfite_cluster_without_Dsr_Sox_{t}']=m[f'SoeABC_cluster_{t}']&~m.Dsr_or_Sox_strict
save(pd.DataFrame(cl),'SoeABC_cluster_evidence.tsv');save(m,'MAG_sulfur_validated.tsv')
flags=['Dsr_or_Sox_strict','Sqr_strict_review','Fcc_pair_domain_strict','Fcc_pair_domain_inclusive','SoeABC_cluster_strict','SoeABC_cluster_inclusive','SorA_strict_candidate','SorB_strict_candidate','AprAB_Sat_inclusive','Sulfite_terminal_route_strict','Dsr_with_terminal_route_strict','Sulfite_cluster_without_Dsr_Sox_strict','Formate_oxidation_conservative','Formate_oxidation_respiratory_candidate','MDH_complete_residue_supported']
coh={'All565':m,'Oxidative_Dsr':m[m.Dsr_oxidative_pair_phylogeny],'Dsr_or_Sox':m[m.Dsr_or_Sox_strict],**{k:v for k,v in m.groupby('Ecological_guild')}}
summ=pd.DataFrame([dict(Cohort=k,N=len(v),**{x:int(v[x].sum()) for x in flags}) for k,v in coh.items()]);save(summ,'cohort_summary.tsv');print(summ.to_string(index=False));print('hits',len(h),'domain query proteins',len(d),'Soe cluster rows',len(cl));print(f.groupby(['Role','PF09242_supported']).agg(genes=('Gene','nunique'),queries=('Query','nunique')).to_string())
