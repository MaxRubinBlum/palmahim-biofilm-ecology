import pandas as pd
from pathlib import Path
import sys
r=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
rd=lambda p:pd.read_csv(r/p,sep='\t',low_memory=False)
sul=rd('Sulfur_final_stage/results/gene_evidence.tsv')
cl=rd('Sulfur_final_stage/results/reviewed_clusters.tsv')
carbon=rd('Carbon_validated_checkpoint/results/MAG_carbon_validated.tsv')
rub=rd('Carbon_validated_checkpoint/results/Rubisco_gene_evidence.tsv')
rows=[]
fields=['MAG','assembly_gene','assembly_contig','assembly_contig_length','sequence_length','sequence_sha256','axis','marker','tier','module_id','source','input_ready']
def add(x,axis,marker,tier,module_id,source):
    assert x.Representation=='Exact_MAG_contig' and x.Exact_MAG_count==1 and not x.Assignment_conflict and x.Complete_ORF
    rows.append(dict(MAG=x.Exact_MAGs,assembly_gene=x.Gene,assembly_contig=x.Contig,assembly_contig_length=int(x.Contig_length),sequence_length=int(x.Sequence_length),sequence_sha256=x.Sequence_SHA256,axis=axis,marker=marker,tier=tier,module_id=module_id,source=source,input_ready=True))
for x in cl.itertuples(index=False):
    for marker in ['soxA','soxX','soxY','soxZ','soxB','soxC','soxD','FccA','FccB','aprA','aprB']:
        gene=getattr(x,marker)
        if pd.isna(gene):continue
        q=sul[(sul.Gene==gene)&(sul.Exact_MAGs==x.MAG)&(sul.Role==marker)]
        assert len(q)>0 and q[x.Tier.capitalize()].any()
        # Reviewed Fcc heme pair is not the final orthogonal-domain-validated subset.
        axis={'Sox_core_motif':'Sox_core','Sox_full_motif':'Sox_full','Sox_CD_YZ':'Sox_CD_YZ','Fcc_pair_heme':'Fcc_heme_pair_candidate','AprAB_pair':'AprAB_pair'}[x.System]
        add(next(q.itertuples(index=False)),axis,marker,x.Tier,f'{x.MAG}|{x.Contig}|{x.System}|{x.Tier}','Sulfur_final_stage/reviewed_clusters.tsv')
for x in sul[sul.Role.isin(['Sqr','Sat'])].itertuples(index=False):
    for tier in ['strict','inclusive']:
        if getattr(x,tier.capitalize()):add(x,x.Role,x.Role,tier,f'{x.Exact_MAGs}|{x.Role}|{tier}','Sulfur_final_stage/gene_evidence.tsv')
for x in rub.itertuples(index=False):
    for tier in ['strict','inclusive']:
        if getattr(x,tier.capitalize()+'_I_II'):
            # keep supported Rubisco even where PRK/core is not recovered
            add(x,'RuBisCO','Form_'+x.Family,tier,f'{x.Exact_MAGs}|RuBisCO|{tier}','Carbon_validated_checkpoint/Rubisco_gene_evidence.tsv')
# Dsr locus-pair candidates retained explicitly separately from final pair-level direction labels.
d=rd('DSR_stage/results/DsrAB_pair_candidates.tsv');d=d[d.Both_complete70&~d.Cross_model_ambiguous&d.Unique_partner]
A=rd('DSR_stage/results/DsrA_gene_crosswalk.tsv');B=rd('DSR_stage/results/DsrB_gene_crosswalk.tsv')
for x in d.itertuples(index=False):
    for marker,q,g in [('DsrA',A,x.Gene_A),('DsrB',B,x.Gene_B)]:
        v=q[q.Gene.eq(g)&q.Exact_MAGs.eq(x.Exact_MAGs)&q.Complete_ORF&q.Coverage70];assert len(v)
        add(next(v.itertuples(index=False)),'DsrAB_paired_candidate',marker,'complete70_unique_pair',f'{x.Exact_MAGs}|{x.Gene_A}|{x.Gene_B}','DSR_stage/DsrAB_pair_candidates.tsv')
f=pd.DataFrame(rows,columns=fields).drop_duplicates().sort_values(['axis','tier','MAG','module_id','marker','assembly_gene'])
key=['MAG','assembly_gene']; assert f.groupby(key)[['assembly_contig','assembly_contig_length','sequence_length','sequence_sha256']].nunique().le(1).all().all()
f.to_csv(out/'seed_registry.tsv',sep='\t',index=False)
print(f.groupby(['axis','tier']).agg(loci=('assembly_gene','nunique'),MAGs=('MAG','nunique'),modules=('module_id','nunique')).to_string()); print('Unique loci',len(f[key].drop_duplicates()),'membership rows',len(f))
carbon.to_csv(out/'MAG_traits_reference.tsv',sep='\t',index=False)
