#!/usr/bin/env python3
"""Audit focal carbon HMM return and freeze overlapping metabolic traits.
Usage: python close_metabolism.py Carbon_validated_checkpoint.tar.gz Carbon_focal_results.tar.gz functional_candidate_catalogue.tar.gz OUTPUT
"""
import sys,tarfile,gzip,io,hashlib,re
from pathlib import Path
from collections import defaultdict
import pandas as pd
import numpy as np
from Bio import SeqIO

prior,returned,catalogue,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
a,t,c=[tarfile.open(p) for p in (prior,returned,catalogue)]
def member(z,s):
    matches=[x for x in z.getmembers() if x.isfile() and (x.name==s or x.name.endswith('/'+s))]
    assert len(matches)==1,(s,len(matches))
    return z.extractfile(matches[0]).read()
def tab(z,s):
    b=member(z,s)
    return pd.read_csv(io.BytesIO(gzip.decompress(b) if s.endswith('.gz') else b),sep='\t',low_memory=False)
def save(df,name):
    df.to_csv(out/name,sep='\t',index=False)
def sha(b):return hashlib.sha256(b).hexdigest()
def fsha(p):
    x=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):x.update(b)
    return x.hexdigest()
def union(xs):
    n=end=0
    for l,r in sorted(xs):
        n+=max(0,r-max(l-1,end));end=max(end,r)
    return n
m=tab(a,'MAG_carbon_validated.tsv')
focal=tab(a,'Alternative_carbon_focal_MAGs.tsv')
prev=tab(a,'Focal_previous_marker_evidence.tsv')
panel=tab(a,'focal_marker_panel.tsv')
h=tab(t,'additional_candidate_hits.tsv.gz')
sel=tab(t,'selected_models.tsv')
skip=tab(t,'skipped_models.tsv')
requested=set(member(a,'focal_additional_KOs.txt').decode().split())
assert len(m)==565 and m.MAG.is_unique and len(focal)==32 and focal.MAG.is_unique
assert set(sel.Model)|set(skip.Model)==requested and not set(sel.Model)&set(skip.Model)
assert set(h.Exact_MAGs)<=set(focal.MAG)
assert h.Representation.eq('Exact_MAG_contig').all() and h.Exact_MAG_count.eq(1).all() and not h.Assignment_conflict.any()
manifest=tab(t,'source_SHA256.tsv')
cat_hash=fsha(catalogue)
assert manifest.loc[manifest.Source.str.endswith('/functional_candidate_catalogue.tar.gz'),'SHA256'].tolist()==[cat_hash]
assert len(sel)==46 and len(skip)==6
models=sel.set_index('HMM_name').to_dict('index')
blocks=re.findall(rb'HMMER3[^\n]*\n.*?^//\s*?(?:\n|$)',member(t,'carbon_markers.hmm'),re.M|re.S)
assert len(blocks)==len(sel)
for b in blocks:
    name=re.search(rb'^NAME\s+(\S+)',b,re.M).group(1).decode()
    assert sha(b)==models[name]['SHA256']
raw=gzip.decompress(member(t,'additional.domtblout.gz')).decode()
by=defaultdict(list)
for l in raw.splitlines():
    if l.strip() and not l.startswith('#'):
        z=l.split();by[(z[0],z[3])].append(z)
rec=[]
for (g,k),ds in by.items():
    r=models[k];b=max(ds,key=lambda z:float(z[13]))
    if float(b[7 if r['Score_type']=='full' else 13])<r['Threshold']:continue
    sig=[z for z in ds if float(z[12])<=.01]
    rec.append((g,k,float(b[7]),float(b[13]),union([(int(z[15]),int(z[16])) for z in sig])/int(b[5]),union([(int(z[17]),int(z[18])) for z in sig])/int(b[2]),int(b[2]),int(b[5]),float(b[6]),float(b[12]),int(b[17]),int(b[18])))
q=pd.DataFrame(rec,columns=['Gene','Model','Full_score','Domain_score','Union_HMM_coverage_iE01','Union_target_coverage_iE01','Protein_length','HMM_length','Full_evalue','Domain_iEvalue','Alignment_from','Alignment_to'])
z=h.merge(q,on=['Gene','Model'],suffixes=('_export','_raw'),validate='one_to_one')
assert len(z)==len(h)==len(q)
for k in q.columns[2:]:
    assert np.allclose(z[k+'_export'],z[k+'_raw'],rtol=1e-10,atol=0)
for r in h.itertuples():
    assert r.Threshold==models[r.Model]['Threshold'] and r.Score_type==models[r.Model]['Score_type']
seqs={s.id:str(s.seq) for s in SeqIO.parse(io.StringIO(member(t,'additional_candidate_proteins.faa').decode()),'fasta')}
assert set(seqs)==set(h.Gene)
assert all(len(seqs[g])==l==n for g,l,n in zip(h.Gene,h.Protein_length,h.Sequence_length))
h['Strict']=h.Complete_ORF & (h.Union_HMM_coverage_iE01>=.7)
h['Inclusive']=h.Complete_ORF & ((h.Union_HMM_coverage_iE01>=.7)|(h.Union_target_coverage_iE01>=.85))
h['ORF']=h.Gene.str.rsplit('_',n=1).str[-1].astype(int)
h['Protein_SHA256']=h.Gene.map(lambda g:sha(seqs[g].encode()))
old=tab(c,'all_candidate_genes.tsv.gz')
old=old[(old.Representation=='Exact_MAG_contig')&(old.Exact_MAG_count==1)&~old.Assignment_conflict]
cm=old.groupby('Contig').Exact_MAGs.agg(lambda x:set(x))
h['Contig_in_prior_candidate_catalogue']=h.Contig.isin(cm.index)
assert all(mag in cm[ct] for ct,mag in h.loc[h.Contig_in_prior_candidate_catalogue,['Contig','Exact_MAGs']].itertuples(index=False,name=None))
assert h.Gene.str.rsplit('_',n=1).str[0].eq(h.Contig).all()
log=member(t,'hmmsearch.log').decode()
n=int(tab(t,'screen_input_counts.tsv').Exact_MAG_proteins.sum())
assert log.rstrip().endswith('[ok]') and len(re.findall(r'Target sequences:\s+'+str(n)+r'\b',log))==len(sel)
save(h,'Focal_new_gene_evidence.tsv')
merged=pd.concat([prev.assign(Source='previous'),h[prev.columns].assign(Source='focal')],ignore_index=True)
assert not merged.duplicated(['Gene','Model']).any()
save(merged,'Focal_combined_gene_evidence.tsv')
model_summary=sel[['Model','Annotation']].merge(h.groupby('Model').agg(Hits=('Gene','size'),Strict=('Strict','sum'),Inclusive=('Inclusive','sum')).reset_index(),how='left',on='Model').fillna(0)
save(model_summary,'Focal_model_summary.tsv')
save(skip,'Focal_unavailable_models.tsv')
# Reaction blocks are marker proxies, not proof of pathway completeness or direction.
# Based on KEGG M00173; ACL includes prior custom-HMM evidence.
# The optional subunits in the KEGG definition are not mandatory here.
rblocks={
 'PFOR_canonical':[{'K00169','K00170','K00171','K00172'},{'K03737'},{'K28726','K28727','K28728','K28729'}],
 'Anaplerotic_carboxylation':[{'K01007','K01595'},{'K01006','K01595'},{'K01959','K01960'},{'K01958'}],
 'MDH':[{'K00024'}],
 'Fumarase':[{'K01676'},{'K01679'},{'K01677','K01678'}],
 'Fumarate_reductase_family':[{'K00239','K00240'},{'K18556','K18557','K18558','K18559','K18560'}],
 'Succinyl_CoA_synthetase':[{'K01902','K01903'}],
 'OGOR_core':[{'K00174','K00175'}],
 'IDH_K00031':[{'K00031'}],
 'Aconitase_tested':[{'K27802'},{'K01682'}],
}
records=[]
for r in focal.itertuples(index=False):
    mag=r.MAG
    x=merged[(merged.Exact_MAGs==mag)&merged.Inclusive]
    k=set(x.Model)
    nr=h[(h.Exact_MAGs==mag)&h.Inclusive]
    row={'MAG':mag,'order':r.order,'genus':r.genus,'Ecological_guild':r.Ecological_guild,
         'Focal_new_hits':int(h.Exact_MAGs.eq(mag).sum()),'Focal_new_inclusive_hits':len(nr),
         'Combined_inclusive_KOs':';'.join(sorted(k))}
    for key,alts in rblocks.items():
        row['rTCA_'+key]=any(alt<=k for alt in alts) if r.rTCA_ACL_pair_inclusive else None
    row['rTCA_ACL_prior_pair']=bool(r.rTCA_ACL_pair_inclusive)
    row['rTCA_marker_blocks_recovered']=sum(row['rTCA_'+key] for key in rblocks)+1 if r.rTCA_ACL_pair_inclusive else None
    row['rTCA_marker_blocks_total']=len(rblocks)+1 if r.rTCA_ACL_pair_inclusive else None
    row['HP_HB_K18602']=('K18602' in k) if r.order=='Nitrososphaerales' else None
    row['HP_HB_K15019']=('K15019' in k) if r.order=='Nitrososphaerales' else None
    row['HP_HB_K14534']=('K14534' in k) if r.order=='Nitrososphaerales' else None
    row['HP_HB_K15016']=('K15016' in k) if r.order=='Nitrososphaerales' else None
    row['HP_HB_mutase_pair']=({'K01848','K01849'}<=k) if r.order=='Nitrososphaerales' else None
    row['HP_HB_K05606']=('K05606' in k) if r.order=='Nitrososphaerales' else None
    row['HP_HB_canonical_carboxylase_set']=({'K01964','K15036','K15037'}<=k) if r.order=='Nitrososphaerales' else None
    row['WL_additional_optional_subunits']=(';'.join(sorted(set(nr.Model)&{'K25123','K25124','K25007','K25008'}))) if r.WL_CODH_ACS_inclusive else None
    records.append(row)
f=pd.DataFrame(records)
save(f,'Focal_pathway_marker_review.tsv')
# Preserve all previous columns. Explicit assessment scope in the full matrix.
m['Alternative_carbon_focal_screened']=m.MAG.isin(focal.MAG)
m['CBB_core_weak_no_regeneration']=m.CBB_core_inclusive & m.CBB_regeneration_count_inclusive.eq(0)
m['CBB_core_with_regeneration_candidate']=m.CBB_core_inclusive & ~m.CBB_core_weak_no_regeneration
m['rTCA_multi_enzyme_proxy']=m.rTCA_core_inclusive
m['rTCA_ACL_candidate']=m.rTCA_ACL_pair_inclusive
m['HP_HB_lineage_K18602_candidate']=m.MAG.isin(f.loc[f.HP_HB_K18602.eq(True),'MAG'])
m['HP_HB_multimarker_candidate']=m.HP_HB_lineage_K18602_candidate&m.HB_core_marker_set_inclusive
m['WL_direction_unresolved_cluster']=m.WL_distinct_cluster_inclusive
m['WL_direction_unresolved_methyl_proxy']=m.WL_distinct_cluster_methyl_proxy
m['Inorganic_carbon_fixation_core_proxy']=m.CBB_core_with_regeneration_candidate|m.rTCA_multi_enzyme_proxy|m.HP_HB_multimarker_candidate
m['Inorganic_carbon_fixation_inclusive_candidate']=m.CBB_core_inclusive|m.rTCA_ACL_candidate|m.HP_HB_lineage_K18602_candidate
m['Sulfur_oxidation_multicomponent_proxy']=m.Dsr_or_Sox_strict
m['Sulfur_and_carbon_core_proxy']=m.Sulfur_oxidation_multicomponent_proxy&m.Inorganic_carbon_fixation_core_proxy
m['Sulfur_and_carbon_inclusive_proxy']=m.Sulfur_oxidation_multicomponent_proxy&m.Inorganic_carbon_fixation_inclusive_candidate
m['Sulfur_and_carbon_core_with_FDH']=m.Sulfur_and_carbon_core_proxy&m.Formate_oxidation_conservative
m['Sulfur_and_carbon_core_with_respiratory_FDH']=m.Sulfur_and_carbon_core_proxy&m.Formate_oxidation_respiratory_candidate
m['Sulfur_and_carbon_core_with_MDH']=m.Sulfur_and_carbon_core_proxy&m.MDH_complete_residue_supported
save(m,'MAG_metabolic_traits_final.tsv')
fields=['Canonical_MMO_cluster','Canonical_MMO_alpha','MDH_complete_residue_supported','Methane_to_formate_candidate','Formate_production_C1_candidate','Formate_production_PFL_candidate','FocA_candidate','Formate_oxidation_conservative','Formate_oxidation_inclusive','Formate_oxidation_respiratory_candidate','Assimilation_RuMP_module_proxy','Assimilation_RuMP_entry_markers','Assimilation_serine_module_proxy','Assimilation_formate_serine_candidate','Formate_H4F_link_candidate','Dsr_oxidative_pair_phylogeny','Dsr_reductive_family_pair_phylogeny','Sox_core_motif_strict','Fcc_pair_domain_strict','Sqr_strict_review','SoeABC_cluster_strict','Sulfur_oxidation_multicomponent_proxy','CBB_core_inclusive','CBB_core_with_regeneration_candidate','CBB_core_weak_no_regeneration','rTCA_multi_enzyme_proxy','rTCA_ACL_candidate','HP_HB_multimarker_candidate','HP_HB_lineage_K18602_candidate','WL_direction_unresolved_cluster','WL_direction_unresolved_methyl_proxy','Inorganic_carbon_fixation_core_proxy','Inorganic_carbon_fixation_inclusive_candidate','Sulfur_and_carbon_core_proxy','Sulfur_and_carbon_inclusive_proxy','Sulfur_and_carbon_core_with_FDH','Sulfur_and_carbon_core_with_respiratory_FDH','Sulfur_and_carbon_core_with_MDH']
assert all(m[k].dtype==bool for k in fields)
save(m[['MAG','order','genus','Ecological_guild','MOB_evidence_tier','Dsr_direction_evidence','Alternative_carbon_focal_screened']+fields],'MAG_ecological_traits_compact.tsv')
summary=m.groupby('Ecological_guild')[fields].sum()
summary.insert(0,'MAG_count',m.groupby('Ecological_guild').size())
summary.loc['ALL']=summary.sum()
save(summary.reset_index(),'Cohort_summary.tsv')
save(pd.DataFrame([(str(p.name),fsha(p)) for p in (prior,returned,catalogue)],columns=['Input','SHA256']),'Input_SHA256.tsv')
(out/'audit_log.txt').write_text(f'Focal targets: {len(focal)} MAGs\nProteins screened: {n}\nHMMs: {len(sel)} run, {len(skip)} skipped; profile hashes verified\nThreshold-passing gene-model pairs: {len(h)}; unique genes: {len(seqs)}; MAGs with hits: {h.Exact_MAGs.nunique()}\nStrict hits: {h.Strict.sum()}; inclusive hits: {h.Inclusive.sum()}\nHits on contigs previously in candidate catalogue: {h.Contig_in_prior_candidate_catalogue.sum()}; all agree with MAG assignment\nSource full proteomes and exact-contig mapping not independently available; preserve workstation source manifest\nAll previous MAG matrix columns unchanged\n')
