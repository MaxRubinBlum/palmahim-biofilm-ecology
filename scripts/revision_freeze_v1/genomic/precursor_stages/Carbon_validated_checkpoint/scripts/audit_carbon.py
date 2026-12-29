#!/usr/bin/env python3
import argparse, pathlib as P, pandas as pd, numpy as np, hashlib, tarfile, gzip, io, re, collections
from Bio import Phylo, SeqIO
p=argparse.ArgumentParser();p.add_argument('stage',type=P.Path);p.add_argument('catalogue',type=P.Path);p.add_argument('c1',type=P.Path);p.add_argument('sulfur',type=P.Path);p.add_argument('c1final',type=P.Path);p.add_argument('out',type=P.Path);a=p.parse_args();o=a.out;o.mkdir(parents=True,exist_ok=True)
r=a.stage/'rubisco_tree_results';d=a.stage/'additional_results';pre=a.stage/'results'
def read(path):return pd.read_csv(path,sep='\t',low_memory=False)
def tr(t,n):return pd.read_csv(t.extractfile(n),sep='\t',compression='gzip' if n.endswith('.gz') else None,low_memory=False)
def fa(path):return {x.id:str(x.seq).rstrip('*') for x in SeqIO.parse(path,'fasta')}
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
def save(df,name):df.to_csv(o/name,sep='\t',index=False)
q=fa(pre/'Rubisco_queries.faa');ref=fa(r/'reference_panel.faa');comb=fa(r/'combined.faa');aln=fa(r/'combined.aln.faa');mask=fa(r/'combined.masked.faa');assert len(q)==132 and not set(q)&set(ref) and comb=={**q,**ref};assert set(aln)==set(mask)==set(comb);assert all(s.replace('-','')==comb[k] for k,s in aln.items()); cols=[i for i in range(len(next(iter(aln.values())))) if sum(aln[k][i]!='-' for k in ref)>=len(ref)/2];assert all(''.join(aln[k][i] for i in cols)==mask[k] for k in comb)
for line in (r/'inputs_SHA256.txt').read_text().splitlines():
 expected,name=line.split(maxsplit=1);name=P.Path(name.strip()).name;path=pre/name if name=='Rubisco_queries.faa' else r/name;assert hashlib.sha256(path.read_bytes()).hexdigest()==expected
meta=read(r/'reference_metadata.tsv').set_index('Reference_ID');assert set(meta.index)==set(ref)
raw_meta=pd.read_csv(r/'RuBisCO.300-700.0.8.faa.csv').set_index('tree_name');assert all(raw_meta.loc[z.tree_name,'annotation']==z.annotation and raw_meta.loc[z.tree_name,'seed']==z.seed for z in meta.itertuples())
for x in read(r/'reference_provenance.tsv').itertuples():assert hashlib.sha256((r/x.URL.split('/')[-1]).read_bytes()).hexdigest()==x.SHA256
raw=fa(r/'RuBisCO.300-700.0.8.faa');assert all(ref[k]==raw[meta.loc[k,'tree_name']] for k in ref)
labels={k:('I' if v.startswith('I-') or v=='I' else 'IV' if v.startswith('IV-') or v=='IV' else v) for k,v in meta.annotation.items()};allids=set(comb)
# Root-independent edge bipartitions, classified by pure broad-family reference membership. Unknown references excluded from support labels, retained as counts.
def tree_evidence(path):
 t=Phylo.read(path,'newick');assert {x.name for x in t.get_terminals()}==allids
 desc={};splits=[]
 for c in t.find_clades(order='postorder'):
  desc[c]={c.name} if c.is_terminal() else set().union(*(desc[x] for x in c.clades))
  if c==t.root or c.is_terminal():continue
  for side in (desc[c],allids-desc[c]):
   rs=side&set(ref);labs={labels[x] for x in rs}-{'Unknown'}
   if len(labs)==1 and rs and side&set(q):
    fam=next(iter(labs));n=sum(labels[x]==fam for x in rs)
    splits.append((side,fam,n,sum(labels[x]=='Unknown' for x in rs),str(c.name or c.confidence or '')))
 out={}
 for k in q:
  hits=[(fam,n,u,sup,len(side&set(q))) for side,fam,n,u,sup in splits if k in side and n>=1]
  hits.sort(key=lambda x:(x[1],-x[2],x[4]),reverse=True)
  if hits:out[k]=hits[0]
  else:out[k]=('Unresolved',0,0,'',0)
 return out
ml=tree_evidence(r/'Rubisco.treefile');ct=tree_evidence(r/'Rubisco.contree')
# Map the carbamylation/metal-binding motif to an annotated Form I-A reference: KDDE at 198-201 in this reference; analogous to spinach K201/D203/E204.
anchor='REF_I-A.1';assert ref[anchor][197:201]=='KDDE';ac=[i for i,c in enumerate(aln[anchor]) if c!='-'];sites=[ac[j-1] for j in (198,200,201)];assert ''.join(aln[anchor][i] for i in sites)=='KDE'
rows=[]
for k,s in q.items():
 fam,n,u,sup,nq=ml[k];cf,cn,cu,cs,cq=ct[k];res=''.join(aln[k][i] for i in sites);occ=sum(c!='-' for c in mask[k])/len(mask[k]);rows.append(dict(Query=k,ML_family=fam,ML_reference_count=n,ML_unknown_refs=u,ML_split_support=sup,Consensus_family=cf,Consensus_reference_count=cn,Consensus_unknown_refs=cu,Consensus_split_support=cs,Family=fam if fam==cf and min(n,cn)>=2 else 'Unresolved',Alignment_occupancy=occ,Metal_binding_triad=res,Triad_intact=res=='KDE',Sequence_SHA256=sha(s)))
tree=pd.DataFrame(rows);save(tree,'Rubisco_query_evidence.tsv');x=read(pre/'Rubisco_gene_crosswalk.tsv');assert all(sha(q[z.Query])==z.Sequence_SHA256 for z in x.itertuples());x=x.merge(tree,on=['Query','Sequence_SHA256'],validate='many_to_one');x['Supported_I_II']=x.Family.isin(['I','II'])&x.Triad_intact&x.Alignment_occupancy.ge(.7)&x.Complete_ORF;x['Strict_I_II']=x.Supported_I_II&x.Strict;x['Inclusive_I_II']=x.Supported_I_II&x.Inclusive;save(x,'Rubisco_gene_evidence.tsv')
# Recreate raw HMM threshold-passing keys and union coverage, verify against exported sequences.
h=read(d/'additional_candidate_hits.tsv.gz');sm=read(d/'selected_models.tsv').set_index('HMM_name');groups=collections.defaultdict(list)
assert len(sm)==21 and set(sm.Model)|set(read(d/'skipped_models.tsv').Model)==set((pre/'additional_KOs.txt').read_text().split())
for item in read(d/'source_SHA256.tsv').itertuples():
 if P.Path(item.Source).name==a.catalogue.name:assert hashlib.sha256(a.catalogue.read_bytes()).hexdigest()==item.SHA256
hmmblocks=[x+b'//\n' for x in (d/'carbon_markers.hmm').read_bytes().split(b'//\n') if x.strip()];assert len(hmmblocks)==len(sm)
for block in hmmblocks:
 name=re.search(rb'^NAME\s+(\S+)',block,re.M).group(1).decode();assert hashlib.sha256(block).hexdigest()==sm.loc[name,'SHA256']
with gzip.open(d/'additional.domtblout.gz','rt') as f:
 for l in f:
  if l.startswith('#') or not l.strip():continue
  z=l.split(maxsplit=22);groups[(z[0],z[3])].append(z)
def union(v):
 n=end=0
 for i,j in sorted(v):n+=max(0,j-max(i-1,end));end=max(end,j)
 return n
checks=[]
for (g,k),ds in groups.items():
 z=max(ds,key=lambda x:float(x[13]));s=sm.loc[k];score=float(z[7 if s.Score_type=='full' else 13]);
 if score<s.Threshold:continue
 sig=[y for y in ds if float(y[12])<=.01];checks.append((g,s.Model,float(z[7]),float(z[13]),union([(int(y[15]),int(y[16])) for y in sig])/int(z[5]),union([(int(y[17]),int(y[18])) for y in sig])/int(z[2])))
ck=pd.DataFrame(checks,columns=['Gene','Model','Full_score','Domain_score','Union_HMM_coverage_iE01','Union_target_coverage_iE01']);assert len(ck)==len(h);jj=h.merge(ck,on=['Gene','Model'],suffixes=('_a','_b'),validate='one_to_one');assert len(jj)==len(h)
for col in ck.columns[2:]:assert np.allclose(jj[col+'_a'],jj[col+'_b'])
seq=fa(d/'additional_candidate_proteins.faa');assert set(seq)==set(h.Gene);assert all(len(seq[z.Gene])==z.Sequence_length==z.Protein_length for z in h.itertuples());assert h.Exact_MAG_count.eq(1).all() and not h.Assignment_conflict.any();h['Strict']=h.Complete_ORF&h.Union_HMM_coverage_iE01.ge(.7);h['Inclusive']=h.Complete_ORF&(h.Union_HMM_coverage_iE01.ge(.7)|h.Union_target_coverage_iE01.ge(.85));h['Sequence_SHA256']=h.Gene.map(lambda g:sha(seq[g]));save(h,'Additional_carbon_gene_evidence.tsv');save(h.groupby(['Model','Annotation']).agg(Hits=('Gene','size'),MAGs=('Exact_MAGs','nunique')).reset_index().merge(h[h.Strict].groupby('Model').Exact_MAGs.nunique().rename('Strict_MAGs'),on='Model',how='left').merge(h[h.Inclusive].groupby('Model').Exact_MAGs.nunique().rename('Inclusive_MAGs'),on='Model',how='left').fillna(0),'Additional_marker_summary.tsv')
# Read previous KO hits, preserving exact unique MAG linkage, coverage and calibrated scores.
with tarfile.open(a.catalogue) as t:
 old=tr(t,'catalogue/all_candidate_hits.tsv.gz');g=tr(t,'catalogue/all_candidate_genes.tsv.gz');old=old.merge(g[['Gene','Exact_MAG_count']],on='Gene',validate='many_to_one');old=old[old.Representation.eq('Exact_MAG_contig')&old.Exact_MAG_count.eq(1)&~old.Assignment_conflict];old=old[old.Full_score.where(old.Score_type.eq('full'),old.Domain_score).ge(old.Threshold)];old['Strict']=old.Complete_ORF&old.HMM_coverage.ge(.7);old['Inclusive']=old.Complete_ORF&(old.HMM_coverage.ge(.7)|((old.Alignment_to-old.Alignment_from+1)/old.Protein_length).ge(.85));models=set(tr(t,'hmms/functional_HMM_manifest.tsv').Model)|set(tr(t,'complementary/hmms/functional_HMM_manifest.tsv').Model)
with tarfile.open(a.c1) as t:
 c=tr(t,'C1_integrated_checkpoint/results/marker_hits.tsv.gz');models|=set(tr(t,'C1_integrated_checkpoint/results/selected_models.tsv').Model)
print('C1 columns',list(c.columns))
# use C1 additional screen actual coverage columns
c=c[c.Score_pass&c.Representation.eq('Exact_MAG_contig')&c.Exact_MAG_count.eq(1)&~c.Assignment_conflict];c['Strict']=c.HQ;c['Inclusive']=c.HQ|c.Domain_candidate;models|=set(sm.Model)
cols=['Gene','Model','Exact_MAGs','Strict','Inclusive'];allh=pd.concat([old[cols],c[cols],h[cols]],ignore_index=True).groupby(cols[:3],as_index=False)[cols[3:]].max();allh['Contig']=allh.Gene.str.rsplit('_',n=1).str[0];allh['ORF']=allh.Gene.str.rsplit('_',n=1).str[1].astype(int)
m=read(a.sulfur);cf=read(a.c1final);assert m.MAG.is_unique and cf.MAG.is_unique and set(m.MAG)==set(cf.MAG) and len(m)==565
for col in cf:
 if col not in m:m=m.merge(cf[['MAG',col]],on='MAG',validate='one_to_one')
for k in ['Strict','Inclusive']:
 s=k.lower();sub=allh[allh[k]];b={mag:set(z.Model) for mag,z in sub.groupby('Exact_MAGs')};rb=x[x[k+'_I_II']];m['Rubisco_I_II_'+s]=m.MAG.isin(rb.Exact_MAGs);m['Rubisco_I_'+s]=m.MAG.isin(rb[rb.Family.eq('I')].Exact_MAGs);m['Rubisco_II_'+s]=m.MAG.isin(rb[rb.Family.eq('II')].Exact_MAGs)
 # CBB marker logic allows canonical bifunctional FBP/SBPase and transaldolase alternative separately, not forced completion.
 cbb={'PRK':['K00855','K28462'],'PGK':['K00927'],'GAPDH':['K05298','K00150','K00134'],'TPI':['K01803'],'FBA':['K01623','K01624'],'FBPase':['K03841','K02446','K11532','K01086'],'TKT':['K00615'],'SBPase':['K01100','K11532','K01086'],'RPI':['K01807','K01808'],'RPE':['K01783']}
 for name,ks in cbb.items():m['CBB_'+name+'_'+s]=m.MAG.map(lambda z:bool(set(ks)&b.get(z,set())))
 m['CBB_small_subunit_'+s]=m.MAG.map(lambda z:'K01602' in b.get(z,set()));m['CBB_core_'+s]=m['Rubisco_I_II_'+s]&m['CBB_PRK_'+s];m['CBB_regeneration_missing_'+s]=m.apply(lambda row:';'.join(name for name in cbb if name!='PRK' and not row['CBB_'+name+'_'+s]),axis=1);m['CBB_marker_complete_'+s]=m['CBB_core_'+s]&m['CBB_regeneration_missing_'+s].eq('');m['CBB_regeneration_count_'+s]=sum(m['CBB_'+name+'_'+s].astype(int) for name in cbb if name!='PRK');m['CBB_TAL_alternative_'+s]=m.MAG.map(lambda z:bool({'K00616','K13810'}&b.get(z,set())))
 # Other carbon fixation: coherent diagnostic combinations, not pathway completeness.
 acl=read(pre/f'ACL_pairs_{s}.tsv');m['rTCA_ACL_pair_'+s]=m.MAG.isin(acl.Exact_MAGs);m['rTCA_OFOR_pair_'+s]=m.MAG.map(lambda z:{'K00174','K00175'}<=b.get(z,set()));m['rTCA_PFOR_'+s]=m.MAG.map(lambda z:{'K00169','K00170'}<=b.get(z,set()) or 'K03737' in b.get(z,set()));m['rTCA_core_'+s]=m['rTCA_ACL_pair_'+s]&m['rTCA_OFOR_pair_'+s]&m['rTCA_PFOR_'+s];m['rTCA_alternative_citryl_'+s]=m.MAG.map(lambda z:{'K15232','K15233','K15234'}<=b.get(z,set()));m['WL_CODH_ACS_'+s]=m.MAG.map(lambda z:{'K00198','K14138'}<=b.get(z,set()));m['WL_CODH_ACS_corrinoid_'+s]=m.MAG.map(lambda z:{'K00198','K14138','K00194','K00197'}<=b.get(z,set()));m['WL_methyl_branch_proxy_'+s]=m.MAG.map(lambda z:{'K01938','K01491','K00297','K15023'}<=b.get(z,set()));m['WL_core_and_methyl_proxy_'+s]=m['WL_CODH_ACS_corrinoid_'+s]&m['WL_methyl_branch_proxy_'+s];m['HB_dehydratase_'+s]=m.MAG.map(lambda z:'K14534' in b.get(z,set()));m['HB_core_marker_set_'+s]=m.MAG.map(lambda z:{'K14534','K15016'}<=b.get(z,set()));m['3HP_bicycle_core_'+s]=m.MAG.map(lambda z:{'K14468','K14469','K14449','K14470','K09709'}<=b.get(z,set()));
 # retain evidence per pathway and exact KO IDs, no inference from absence of unscreened marker
 relevant=set().union(*[set(v) for v in cbb.values()])|set(read(pre/'diagnostic_marker_panel.tsv').KO)|{'K01602','K00616','K13810','K01938','K01491','K15230','K15231','K15232','K15233','K15234'}
 m['Carbon_marker_KOs_'+s]=m.MAG.map(lambda z:';'.join(sorted(b.get(z,set())&relevant)))
 save(pd.DataFrame({'Model':sorted(relevant),'Screened':[z in models for z in sorted(relevant)]}),'Carbon_marker_screen_coverage.tsv')
# Carbonyl-branch context: require distinct genes, one per subunit, within 10 ORF indices on one contig.
import itertools
wl=[]
for mag,z in allh[allh.Inclusive & allh.Model.isin(['K00198','K14138','K00194','K00197'])].groupby('Exact_MAGs'):
 for contig,v in z.groupby('Contig'):
  choices=[list(v[v.Model.eq(k)].itertuples()) for k in ['K00198','K14138','K00194','K00197']]
  for combo in itertools.product(*choices):
   genes=[u.Gene for u in combo];span=max(u.ORF for u in combo)-min(u.ORF for u in combo)
   if len(set(genes))==4 and span<=10:wl.append((mag,contig,*genes,span,all(u.Strict for u in combo)))
wl=pd.DataFrame(wl,columns=['MAG','Contig','CODH','ACS','Corrinoid_delta','Corrinoid_gamma','ORF_span','Strict']);save(wl,'WL_distinct_cluster_evidence.tsv');m['WL_distinct_cluster_inclusive']=m.MAG.isin(wl.MAG);m['WL_distinct_cluster_strict']=m.MAG.isin(wl[wl.Strict].MAG)
# Distinguish possible cross-model hits of corrinoid subunits from independent MetF candidates.
metf=allh[allh.Inclusive & allh.Model.eq('K00297')];other=set(allh[allh.Inclusive & allh.Model.isin(['K00194','K00197','K14138','K00198'])].Gene);m['WL_independent_MetF_candidate']=m.MAG.isin(metf[~metf.Gene.isin(other)].Exact_MAGs)
m['WL_distinct_cluster_methyl_proxy']=m.WL_distinct_cluster_inclusive&m.WL_methyl_branch_proxy_inclusive&m.WL_independent_MetF_candidate
# A dedicated table retains only focal non-CBB MAGs for a limited pathway completion screen.
focal=m[m.rTCA_ACL_pair_inclusive|m.WL_CODH_ACS_inclusive|m.order.eq('Nitrososphaerales')][['MAG','order','genus','Ecological_guild','rTCA_ACL_pair_inclusive','WL_CODH_ACS_inclusive','HB_core_marker_set_inclusive']].copy();save(focal,'Alternative_carbon_focal_MAGs.tsv'); panel_path=o/'focal_marker_panel.tsv';
if panel_path.exists():
 panel=set(read(panel_path).KO);save(allh[allh.Exact_MAGs.isin(focal.MAG)&allh.Model.isin(panel)],'Focal_previous_marker_evidence.tsv')
flags=[z for z in m if z.startswith(('Rubisco_I_','Rubisco_II_','CBB_core_','CBB_marker_complete_','rTCA_','WL_','HB_','3HP_')) and m[z].dtype==bool];save(m,'MAG_carbon_validated.tsv');save(m.groupby('Ecological_guild')[flags].sum().reset_index(),'Cohort_summary.tsv');print(tree.groupby(['ML_family','Consensus_family','Family']).size().to_string());print('Ref count',len(ref),'alignment',len(next(iter(aln.values()))),'masked',len(cols) if False else len(next(iter(mask.values()))),'hits',len(h));print('triad',tree.groupby('Family').Triad_intact.agg(['sum','size']));print(m[flags].sum().to_string());print('CBB core strict missing',m[m.CBB_core_strict].CBB_regeneration_missing_strict.value_counts().to_string());print('Additional',h.groupby('Model').size().to_dict());print('Other candidates',m.loc[m.WL_CODH_ACS_corrinoid_inclusive|m.HB_core_marker_set_inclusive|m.rTCA_ACL_pair_inclusive,['MAG','order','genus','Ecological_guild','rTCA_core_inclusive','WL_core_and_methyl_proxy_inclusive','HB_core_marker_set_inclusive']].to_string(index=False))
