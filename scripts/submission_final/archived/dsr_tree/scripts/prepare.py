#!/usr/bin/env python3
"""Audit DiSCo export and curate SILVA reference proteins (no new searches).
Usage: prepare.py DSR_stage_dir workstation_results_dir output_dir
"""
import sys, gzip, hashlib, re
from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

stage,w,out=map(Path,sys.argv[1:])
r=out/'results'; i=out/'inputs'
r.mkdir(parents=True,exist_ok=True); i.mkdir(parents=True,exist_ok=True)
def save(x,n): x.to_csv(r/n,sep='\t',index=False)
for f in (w/'references').glob('*.md5'):
    digest,name=f.read_text().split()
    assert hashlib.md5((f.parent/name).read_bytes()).hexdigest()==digest
for line in (w/'references/SHA256SUMS.txt').read_text().splitlines():
    digest,name=line.split()
    assert hashlib.sha256((w/'references'/name).read_bytes()).hexdigest()==digest
meta=pd.read_csv(w/'disco/focal_ORF_metadata.tsv.gz',sep='\t',dtype={'Prodigal_partial':str})
hits=pd.read_csv(w/'disco/focal.DiSCo.filtered.txt',sep='\t')
h=hits.merge(meta,left_on='#ID',right_on='Gene',validate='one_to_one')
assert len(h)==len(hits) and (h.qlen==h.Protein_length).all()
seqs={x.id:str(x.seq) for x in SeqIO.parse(w/'disco/focal.DiSCo.faa','fasta')}
assert set(h.Gene)==set(seqs) and all(len(seqs[x.Gene])==x.Protein_length for x in h.itertuples())
raw=set()
with gzip.open(w/'disco/focal.DiSCo.txt.gz','rt') as f:
    for l in f:
        if not l.strip() or l.startswith('#'): continue
        q=l.split(maxsplit=22);raw.add((q[0],q[3],float(q[7]),float(q[13])))
assert all((x.Gene,x.protein,float(x.score),float(x.dom_score)) in raw for x in h.itertuples())
h['Complete_ORF']=h.Prodigal_partial.str.zfill(2).eq('00')
m=pd.read_csv(stage/'results/MAG_sulfur_preliminary.tsv',sep='\t')
focal=set(meta.MAG); assert len(m)==565 and m.MAG.is_unique
assert focal==set(m.loc[m.DsrA_candidate|m.DsrB_candidate,'MAG'])
counts=pd.read_csv(w/'disco/focal_protein_counts.tsv',sep='\t').set_index('MAG').Proteins
assert meta.groupby('MAG').size().sort_index().equals(counts.sort_index())
p=pd.read_csv(stage/'results/DsrAB_pair_candidates.tsv',sep='\t')
p=p[p.Both_complete70 & p.Unique_partner & ~p.Cross_model_ambiguous].copy()
qrows=[]
for sub in 'AB':
    original=list(SeqIO.parse(stage/f'results/Dsr{sub}_queries.faa','fasta'))
    qmap={str(x.seq):x.id for x in original}
    assert len(qmap)==len(original)
    a=h[h.protein.str.startswith('Dsr'+sub+'_')].copy()
    a['Query']=a.Gene.map(lambda g:qmap.get(seqs[g]))
    assert set(a.Query.dropna())==set(qmap.values())
    extra={}
    for x in a[a.Query.isna()].itertuples():
        seq=seqs[x.Gene]
        if seq not in extra: extra[seq]=f'Dsr{sub}_DiSCo_extra{len(extra)+1:03d}'
    a['Query']=a.apply(lambda x:x.Query if pd.notna(x.Query) else extra[seqs[x.Gene]],axis=1)
    qrows.append(a)
    queries=original+[SeqRecord(Seq(seq),id=id_,description='DiSCo additional short candidate') for seq,id_ in extra.items()]
    SeqIO.write(queries,i/f'Dsr{sub}_queries_all.faa','fasta')
    # Genome-derived, in-frame nucleotide CDS only; omit short amplicons.
    # Length windows are operational conservative filters, not biochemical criteria.
    bounds=(300,550) if sub=='A' else (270,480)
    tax=pd.read_csv(w/f'references/Reference_dsr{sub}_taxonomy_file_GTDB_r214.txt.gz',sep='\t',header=None,names=['ID','Taxonomy']).set_index('ID').Taxonomy
    refs=list(SeqIO.parse(gzip.open(w/f'references/dsr{sub}.fasta.gz','rt'),'fasta'))
    refseq={}; maprows=[]
    for rec in refs:
        rid=rec.id; status='Retained'; aa=''; label=''
        if not rid.startswith(('GCA_','GCF_')): status='Non-GCA/GCF identifier (excluded)'
        elif len(rec.seq)%3: status='Not in frame'
        else:
            aa=str(rec.seq.translate(table=11)).rstrip('*')
            if '*' in aa: status='Internal stop'
            elif not bounds[0]<=len(aa)<=bounds[1]: status='Length outside window'
            else:
                if aa not in refseq: refseq[aa]=f'Dsr{sub}_R{len(refseq)+1:04d}'
                label=refseq[aa]
        maprows.append(dict(Original_ID=rid,Tree_ID=label,Taxonomy=tax.get(rid,''),Nucleotide_length=len(rec.seq),Protein_length=len(aa),Status=status))
    save(pd.DataFrame(maprows),f'Dsr{sub}_reference_crosswalk.tsv')
    SeqIO.write([SeqRecord(Seq(seq),id=rid,description='') for seq,rid in refseq.items()],i/f'Dsr{sub}_SILVA_refs.faa','fasta')
    print(sub,'references',len(refs),'unique retained',len(refseq),'queries',len(queries))
qa=pd.concat(qrows,ignore_index=True)
save(qa,'DiSCo_catalytic_query_crosswalk.tsv')
for sub in 'AB':
    a=qa[['Gene','MAG','protein','enzyme_type','Complete_ORF','Query']].rename(columns={'Gene':f'Gene_{sub}','MAG':f'MAG_{sub}','protein':f'DiSCo_{sub}','enzyme_type':f'Type_{sub}','Complete_ORF':f'Complete_{sub}','Query':f'DiSCo_query_{sub}'})
    p=p.merge(a,on=f'Gene_{sub}',how='left',validate='many_to_one')
    assert p[f'MAG_{sub}'].eq(p.Exact_MAGs).all() and p[f'DiSCo_query_{sub}'].eq(p[f'Query_{sub}']).all()
    assert p[f'Complete_{sub}'].all()
red={'reductive','reductive_dismutation'}
p['Direction_HMM']='Discordant'
p.loc[p.Type_A.eq('oxidative')&p.Type_B.eq('oxidative'),'Direction_HMM']='Oxidative'
p.loc[p.Type_A.isin(red)&p.Type_B.isin(red),'Direction_HMM']='Reductive family'
c=h[h.Complete_ORF].copy()
for label, models in {'EFH':{'DsrE','DsrF','DsrH'},'L':{'DsrL_SOB'},'D':{'DsrD1','DsrD2','DsrD1_SDM'},'C':{'DsrC_SOB','DsrC_SRO','DsrC_SDM'}}.items():
    g=c.groupby('MAG').protein.agg(set)
    p[label+'_MAG']=p.Exact_MAGs.map(lambda mag: models<=g.get(mag,set()) if label=='EFH' else bool(models&g.get(mag,set())))
    vals=[]
    for x in p.itertuples():
        lo=min(int(x.Gene_A.rsplit('_',1)[1]),int(x.Gene_B.rsplit('_',1)[1]))-15
        hi=max(int(x.Gene_A.rsplit('_',1)[1]),int(x.Gene_B.rsplit('_',1)[1]))+15
        z=c[(c.MAG==x.Exact_MAGs)&(c.Contig==x.Contig)]
        z=z[z.Gene.str.rsplit('_',n=1).str[-1].astype(int).between(lo,hi)]
        zz=set(z.protein)
        vals.append(models<=zz if label=='EFH' else bool(models&zz))
    p[label+'_near_pair']=vals
save(h,'DiSCo_gene_evidence.tsv')
save(p,'DiSCo_paired_direction.tsv')
for label, condition in {'Oxidative_pair':p.Direction_HMM.eq('Oxidative'),'Reductive_family_pair':p.Direction_HMM.eq('Reductive family'),'Discordant_pair':p.Direction_HMM.eq('Discordant')}.items():
    m[label]=m.MAG.isin(p.loc[condition,'Exact_MAGs'])
    for col in ['EFH_MAG','L_MAG','D_MAG','C_MAG','EFH_near_pair','L_near_pair','D_near_pair','C_near_pair']:
        v=p[condition].groupby('Exact_MAGs')[col].any()
        m[label+'_'+col]=m.MAG.map(v).eq(True)
m['DiSCo_screened']=m.MAG.isin(focal)
m['DiSCo_oxidative_alpha_or_beta']=m.MAG.isin(h[h.protein.str.match(r'Dsr[AB]_SOB')].MAG)
m['DiSCo_reductive_family_alpha_or_beta']=m.MAG.isin(h[h.protein.str.match(r'Dsr[AB]_S(R|D)[OM]')].MAG)
m['DiSCo_complete_DsrL_candidate']=m.MAG.isin(c[c.protein.eq('DsrL_SOB')].MAG)
save(m,'MAG_Dsr_context.tsv')
flags=['DiSCo_screened','DiSCo_oxidative_alpha_or_beta','DiSCo_reductive_family_alpha_or_beta','Oxidative_pair','Reductive_family_pair','Discordant_pair','Oxidative_pair_EFH_MAG','Oxidative_pair_L_MAG','Oxidative_pair_EFH_near_pair','Oxidative_pair_L_near_pair','Reductive_family_pair_D_near_pair','Reductive_family_pair_L_near_pair']
cohort=m.groupby('Ecological_guild')[flags].sum().reset_index()
save(cohort,'cohort_summary.tsv')
print(cohort.to_string(index=False))
