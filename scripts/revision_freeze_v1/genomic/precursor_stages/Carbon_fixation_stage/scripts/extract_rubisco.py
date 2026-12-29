#!/usr/bin/env python3
import sys,tarfile,io,hashlib,pathlib
import pandas as pd
from Bio import SeqIO
cat,c1,sulfur,out=map(pathlib.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True)
def rd(t,n):return pd.read_csv(t.extractfile(n),sep='\t',compression='gzip' if n.endswith('.gz') else None,low_memory=False)
with tarfile.open(cat) as t:
 h=rd(t,'catalogue/all_candidate_hits.tsv.gz');g=rd(t,'catalogue/all_candidate_genes.tsv.gz');models=set(rd(t,'hmms/functional_HMM_manifest.tsv').Model)|set(rd(t,'complementary/hmms/functional_HMM_manifest.tsv').Model)
 h=h.merge(g[['Gene','Exact_MAG_count']],on='Gene',validate='many_to_one');h=h[h.Representation.eq('Exact_MAG_contig')&h.Exact_MAG_count.eq(1)&~h.Assignment_conflict];h=h[h.Full_score.where(h.Score_type.eq('full'),h.Domain_score).ge(h.Threshold)]
 r=h[h.Model.isin(['K01601','rubisco_form_I','rubisco_form_II'])].copy();wanted=set(r.Gene);seq={s.id:str(s.seq).rstrip('*') for s in SeqIO.parse(io.TextIOWrapper(t.extractfile('catalogue/all_candidate_proteins.faa')),'fasta') if s.id in wanted};assert set(seq)==wanted
assert all(len(seq[x.Gene])==x.Sequence_length for x in r.itertuples());r['Strict']=r.Complete_ORF&r.HMM_coverage.ge(.7);r['Inclusive']=r.Complete_ORF&(r.HMM_coverage.ge(.7)|((r.Alignment_to-r.Alignment_from+1)/r.Protein_length).ge(.85));r['Sequence_SHA256']=r.Gene.map(lambda g:hashlib.sha256(seq[g].encode()).hexdigest());unique=sorted(set(seq.values()));ids={s:f'RBC_Q{i+1:04d}' for i,s in enumerate(unique)};r['Query']=r.Gene.map(lambda g:ids[seq[g]]);r.to_csv(out/'Rubisco_gene_crosswalk.tsv',sep='\t',index=False)
with open(out/'Rubisco_queries.faa','w') as f:
 for s in unique:f.write(f'>{ids[s]}\n{s}\n')
with tarfile.open(c1) as t:
 p=rd(t,'C1_integrated_checkpoint/results/MAG_pathway_review.tsv');m1=rd(t,'C1_integrated_checkpoint/results/selected_models.tsv');models|=set(m1.Model)
m=p[p.Filter.eq('model70_or_target85')].copy();s=pd.read_csv(sulfur,sep='\t');m=m.merge(s[['MAG','Dsr_or_Sox_strict','SoeABC_cluster_strict']],on='MAG',validate='one_to_one');assert len(m)==565
for k in ['Strict','Inclusive']:
 t=k.lower();q=h[h.Complete_ORF & (h.HMM_coverage.ge(.7) if k=='Strict' else (h.HMM_coverage.ge(.7)|((h.Alignment_to-h.Alignment_from+1)/h.Protein_length).ge(.85)))];m[f'Rubisco_{t}_candidate']=m.MAG.isin(r[r[k]].Exact_MAGs)
 a=q[q.Model.isin(['K15230','acetate_citrate_lyase_aclA'])];b=q[q.Model.isin(['K15231','acetate_citrate_lyase_aclB'])];pairs=a[['Exact_MAGs','Contig','Gene','Gene_number']].drop_duplicates().merge(b[['Exact_MAGs','Contig','Gene','Gene_number']].drop_duplicates(),on=['Exact_MAGs','Contig'],suffixes=('_A','_B'));pairs=pairs[(pairs.Gene_A!=pairs.Gene_B)&((pairs.Gene_number_A-pairs.Gene_number_B).abs()<=3)];pairs.to_csv(out/f'ACL_pairs_{t}.tsv',sep='\t',index=False);m[f'ACL_pair_{t}']=m.MAG.isin(pairs.Exact_MAGs)
m.to_csv(out/'MAG_carbon_preliminary.tsv',sep='\t',index=False)
flags=['Rubisco_strict_candidate','Rubisco_inclusive_candidate','Rubisco_I_II_PRK','ACL_pair_strict','ACL_pair_inclusive'];print('Queries',len(unique),'loci',len(wanted),'MAGs',r.Exact_MAGs.nunique(),'complete unique',r[r.Complete_ORF].Query.nunique());print(m.groupby('Ecological_guild')[flags].sum().to_string());print('total',m[flags].sum().to_dict());print('Dsr/Sox overlap',m[m.Dsr_or_Sox_strict][flags].sum().to_dict())
# Focused diagnostic marker panel, not a complete pathway module. Existing C1 and catalogue models not repeated.
panel={'rTCA':['K15232','K15233','K15234','K00169','K00170','K00174','K00175','K03737','K28726','K28727','K28728','K28729'], 'WL':['K00198','K14138','K00197','K00194','K15023','K00297'], 'HB_cycles':['K14534','K14465','K15017','K15038','K15016'], '3HP_bicycle':['K14468','K14469','K14449','K14470','K09709']}
rows=[(k,x,x in models) for k,v in panel.items() for x in v];pd.DataFrame(rows,columns=['Pathway','KO','Previously_screened']).to_csv(out/'diagnostic_marker_panel.tsv',sep='\t',index=False);(out/'additional_KOs.txt').write_text('\n'.join(sorted({x for k,x,seen in rows if not seen}))+'\n');print('Additional KOs',sum(not seen for k,x,seen in rows))
