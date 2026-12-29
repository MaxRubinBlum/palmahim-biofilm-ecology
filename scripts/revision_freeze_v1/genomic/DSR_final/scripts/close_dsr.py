#!/usr/bin/env python3
"""Audit returned Dsr trees against the input stage; no new searches.
Usage: close_dsr.py EXTRACTED_DSR_tree_stage OUTPUT_DIR
"""
import sys, hashlib, pathlib
import pandas as pd
from Bio import SeqIO, Phylo
from collections import Counter
root,out=map(pathlib.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True)
t=root/'tree_results'; r=root/'results'
def read(p):return pd.read_csv(p,sep='\t',low_memory=False)
def save(df,name):df.to_csv(out/name,sep='\t',index=False)
def seqs(p):
    rec=list(SeqIO.parse(p,'fasta')); d={x.id:str(x.seq).upper() for x in rec};assert len(d)==len(rec),p;return d
def direction(s):
    assert s in ('oxidative','reductive','reductive_dismutation'),s
    return 'oxidative' if s=='oxidative' else 'reductive_family'
for line in (t/'input_SHA256.txt').read_text().splitlines():
    sha,p=line.split(maxsplit=1); assert hashlib.sha256((root/'inputs'/pathlib.Path(p).name).read_bytes()).hexdigest()==sha,p
assert (t/'DiSCo_commit.txt').read_text()==(r/'DiSCo_commit.txt').read_text()
assert {pathlib.Path(x.split()[1]).name:x.split()[0] for x in (t/'DiSCo_SHA256.txt').read_text().splitlines()}=={pathlib.Path(x.split()[1]).name:x.split()[0] for x in (r/'DiSCo_SHA256.txt').read_text().splitlines()}
q=read(r/'DiSCo_catalytic_query_crosswalk.tsv'); evidence=[]; summaries=[]
for sub in 'AB':
    p='Dsr'+sub; prefix=t/p
    rr=seqs(root/'inputs'/f'{p}_SILVA_refs.faa'); queries=seqs(root/'inputs'/f'{p}_queries_all.faa'); controls=seqs(str(prefix)+'.controls.faa'); refs=seqs(str(prefix)+'.references.faa'); combined=seqs(str(prefix)+'.combined.faa'); aln=seqs(str(prefix)+'.aln.faa'); masked=seqs(str(prefix)+'.masked.faa')
    assert refs==rr|controls and combined==refs|queries and set(aln)==set(combined)==set(masked)
    assert all(aln[k].replace('-','')==combined[k] for k in combined)
    valid=set('ACDEFGHIKLMNPQRSTVWY'); L=len(next(iter(aln.values()))); keep=[j for j in range(L) if 2*sum(aln[k][j] in valid for k in refs)>=len(refs)]
    assert all(masked[k]==''.join(aln[k][j] for j in keep) for k in aln)
    occ=read(str(prefix)+'.occupancy.tsv').set_index('ID'); assert set(occ.index)==set(combined)
    assert all(abs(occ.loc[k,'Residue_occupancy']-sum(c in valid for c in masked[k])/len(keep))<1e-12 for k in combined)
    h=read(str(prefix)+'_references.DiSCo.filtered.txt'); h=h[h.protein.str.startswith(p)]; assert h['#ID'].is_unique and set(h['#ID'])==set(refs)
    qs=q[q.Query.isin(queries)].copy(); assert set(qs.Query)==set(queries) and qs.groupby('Query').enzyme_type.nunique().max()==1
    labels={k:direction(v) for k,v in zip(h['#ID'],h.enzyme_type)};labels.update({k:direction(v) for k,v in zip(qs.Query,qs.enzyme_type)})
    oc=next(k for k in controls if 'CONTROL_oxidative' in k);rc=next(k for k in controls if 'CONTROL_reductive' in k); assert labels[oc]=='oxidative' and labels[rc]=='reductive_family'
    allids=set(combined); ox={k for k,v in labels.items() if v=='oxidative'}; assignments={}
    # An unrooted edge bipartition, not an assumed root. Look for the split
    # separating the two known controls and matching all DiSCo family labels.
    for kind in ['treefile','contree']:
        tree=Phylo.read(str(prefix)+'.'+kind,'newick');tips=[x.name for x in tree.get_terminals()];assert len(tips)==len(allids) and set(tips)==allids
        matches=[]
        for n in tree.get_nonterminals():
            a={x.name for x in n.get_terminals()}; a=a if oc in a else allids-a
            if a==ox:matches.append(n)
        assert matches, (p,kind,'no clean direction split')
        n=matches[0]; support=n.name if kind=='treefile' else n.confidence
        assignments[kind]={k:('oxidative' if k in ox else 'reductive_family') for k in queries}
        summaries.append(dict(Subunit=p,Tree=kind,Reference_sequences=len(refs),Study_queries=len(queries),Tips=len(tips),Alignment_columns=L,Masked_columns=len(keep),Oxidative_reference_including_control=sum(labels[k]=='oxidative' for k in refs),Reductive_family_reference_including_control=sum(labels[k]=='reductive_family' for k in refs),Oxidative_queries=sum(labels[k]=='oxidative' for k in queries),Reductive_family_queries=sum(labels[k]=='reductive_family' for k in queries),Oxidative_split_support=support,Discordant_queries=0,Queries_below_70pct_occupancy=int((occ.loc[list(queries),'Residue_occupancy']<.7).sum())))
    for k in sorted(queries):evidence.append(dict(Query=k,Subunit=p,DiSCo_family=labels[k],ML_split=assignments['treefile'][k],Consensus_split=assignments['contree'][k],Protein_length=len(queries[k]),Masked_occupancy=occ.loc[k,'Residue_occupancy']))
e=pd.DataFrame(evidence);save(e,'Dsr_query_phylogenetic_evidence.tsv');save(pd.DataFrame(summaries),'tree_QC.tsv')
g=q.merge(e,on='Query',validate='many_to_one');assert (g.enzyme_type.map(direction)==g.ML_split).all();save(g,'Dsr_gene_phylogenetic_evidence.tsv')
pairs=read(r/'DiSCo_paired_direction.tsv');pairs=pairs[pairs.Both_complete70 & ~pairs.Cross_model_ambiguous & pairs.Unique_partner].copy(); idx=e.set_index('Query')
for sub in 'AB':
    pairs['Tree_family_'+sub]=pairs['DiSCo_query_'+sub].map(idx.ML_split);pairs['Occupancy_'+sub]=pairs['DiSCo_query_'+sub].map(idx.Masked_occupancy)
assert pairs[['Tree_family_A','Tree_family_B']].notna().all().all();assert (pairs.Tree_family_A==pairs.Tree_family_B).all();assert (pairs[['Occupancy_A','Occupancy_B']]>=.7).all().all();save(pairs,'DsrAB_paired_phylogenetic_evidence.tsv')
m=read(r/'MAG_Dsr_context.tsv');assert len(m)==565 and m.MAG.is_unique
m['Dsr_oxidative_pair_phylogeny']=m.MAG.isin(pairs.loc[pairs.Tree_family_A=='oxidative','Exact_MAGs']);m['Dsr_reductive_family_pair_phylogeny']=m.MAG.isin(pairs.loc[pairs.Tree_family_A=='reductive_family','Exact_MAGs']);assert (m.Dsr_oxidative_pair_phylogeny==m.Oxidative_pair).all() and (m.Dsr_reductive_family_pair_phylogeny==m.Reductive_family_pair).all()
m['Dsr_oxidative_pair_EFH_or_L_near']=m.Dsr_oxidative_pair_phylogeny & (m.Oxidative_pair_EFH_near_pair|m.Oxidative_pair_L_near_pair)
m['Dsr_reductive_family_D_near']=m.Dsr_reductive_family_pair_phylogeny&m.Reductive_family_pair_D_near_pair
m['Dsr_reductive_family_L_near']=m.Dsr_reductive_family_pair_phylogeny&m.Reductive_family_pair_L_near_pair
m['Dsr_direction_evidence']='Not screened by DiSCo';m.loc[m.DiSCo_screened,'Dsr_direction_evidence']='Catalytic evidence without complete paired tier';m.loc[m.Dsr_oxidative_pair_phylogeny,'Dsr_direction_evidence']='Oxidative family, paired';m.loc[m.Dsr_reductive_family_pair_phylogeny,'Dsr_direction_evidence']='Reductive family, paired';m.loc[m.Dsr_reductive_family_L_near,'Dsr_direction_evidence']='Reductive family, paired, DsrL also nearby; direction unresolved'
save(m,'MAG_Dsr_validated.tsv')
cols=['DiSCo_screened','DiSCo_oxidative_alpha_or_beta','Dsr_oxidative_pair_phylogeny','Dsr_oxidative_pair_EFH_or_L_near','Dsr_reductive_family_pair_phylogeny','Dsr_reductive_family_D_near','Dsr_reductive_family_L_near']; c=m.groupby('Ecological_guild')[cols].sum(); c['N_MAGs']=m.groupby('Ecological_guild').size();c.to_csv(out/'cohort_summary.tsv',sep='\t');print(pd.DataFrame(summaries).to_string(index=False));print(c.to_string());print('Pairs:',pairs.Tree_family_A.value_counts().to_dict());print('Min pair occupancy:',pairs[['Occupancy_A','Occupancy_B']].min().to_dict());print('C1 overlap',m.loc[m.Dsr_oxidative_pair_phylogeny,['Formate_oxidation_conservative','Formate_oxidation_respiratory_candidate','MDH_complete_residue_supported']].sum().to_dict())
