#!/usr/bin/env python3
"""Consolidate existing C1 evidence; no new sequence searches or final guild overwrite.
Usage: close_c1.py EXTRACTED_INPUT_ROOT OUTPUT_DIR
Input paths match the original archives extracted into one directory (see README).
"""
import sys, pathlib, pandas as pd
root, out = map(pathlib.Path, sys.argv[1:]); out.mkdir(parents=True, exist_ok=True)
def read(path): return pd.read_csv(root/path, sep='\t', low_memory=False)
def save(df, name): df.to_csv(out/name, sep='\t', index=False)
def exact(g): return g.Representation.eq('Exact_MAG_contig') & g.Exact_MAG_count.eq(1) & ~g.Assignment_conflict
p = read('C1_integrated_checkpoint/results/MAG_pathway_review.tsv')
m = p[p.Filter.eq('model70_or_target85')].drop(columns='Filter').copy()
s = p[p.Filter.eq('model70')].set_index('MAG')
assert len(m)==565 and m.MAG.is_unique and set(m.MAG)==set(s.index)
g = read('cummo/final_gene_classification.tsv'); g=g[exact(g)].copy()
h = read('catalogue/all_candidate_hits.tsv.gz'); genes=read('catalogue/all_candidate_genes.tsv.gz')
h=h.merge(genes[['Gene','Exact_MAG_count']],on='Gene',validate='many_to_one'); h=h[exact(h)].copy()
h=h[h.Full_score.where(h.Score_type.eq('full'),h.Domain_score).ge(h.Threshold)]
complete=h[h.Complete_ORF]
# A-family from phylogeny, B/C from broad profiles; never infer substrate from B/C.
bc={k:set(complete[complete.Model.isin(v)].Gene) for k,v in {'B':['K10945','pmoB','amoB'],'C':['K10946','pmoC','amoC']}.items()}
rows=[]
for x in g.itertuples(index=False):
    b=sorted(set(str(x.CuMMO_B_within_3_ORFs).split(';')) & bc['B']); c=sorted(set(str(x.CuMMO_C_within_3_ORFs).split(';')) & bc['C'])
    pairs=[(i,j) for i in b for j in c if len({i,j,x.Gene})==3]
    for i,j in pairs:
        assert i.rsplit('_',1)[0]==j.rsplit('_',1)[0]==x.Contig and all(abs(int(k.rsplit('_',1)[1])-x.Gene_number)<=3 for k in [i,j])
    orders=sorted({''.join(k for _,k in sorted([(int(i.rsplit('_',1)[1]),'B'),(int(j.rsplit('_',1)[1]),'C'),(x.Gene_number,'A')])) for i,j in pairs})
    rows.append(dict(MAG=x.Exact_MAGs,Gene=x.Gene,Contig=x.Contig,Family=x.Final_class,A_complete=x.Complete_ORF,Original_ABC_proximity=x.ABC_proximity,B_complete_candidates=';'.join(b),C_complete_candidates=';'.join(c),Three_distinct_complete_ORFs=bool(x.Complete_ORF and pairs),Ascending_ORF_order=';'.join(orders),Classification_basis=x.Classification_basis))
c=pd.DataFrame(rows);save(c,'CuMMO_exact_locus_review.tsv')
# Only evidence archived in original MmoX neighbourhood table is counted.
mx=read('MmoX_interpretation/gene_classification.tsv'); mx=mx[mx.Representation.eq('Exact_MAG_contig') & mx.Exact_MAGs.notna()]
n=read('mmox/MmoX_neighborhood_hits.tsv'); sr=[]
for x in mx.itertuples(index=False):
    q=n[n.Focal_gene.eq(x.Gene)&n.Complete_ORF&n.Full_score.ge(n.Threshold)]
    d={k:sorted(set(q[q.Model.eq(k)].Neighbor_gene)) for k in ['K16157','K16158','K16159','K16160','K16161','K16162']}
    full=all(len(v)==1 for v in d.values()) and len({v[0] for v in d.values()})==6
    sr.append(dict(MAG=x.Exact_MAGs,MmoX_gene=x.Gene,Family=x.Classification,All_six_complete_candidates=full,**{k:';'.join(v) for k,v in d.items()}))
sm=pd.DataFrame(sr);save(sm,'sMMO_exact_locus_review.tsv')
md=read('MDH_classification_checkpoint/results/gene_classification_residues.tsv');md=md[exact(md)]
md=md[md.Crown_family.isin(['MxaF','XoxF1','XoxF2','XoxF3','XoxF4','XoxF5']) & md.Residue_QC.eq('consistent')]
assert md[md.Complete_ORF].Exact_MAGs.nunique()==96
# A complete predicted ORF is not proof of activity; partial proteins are separate.
m['MDH_complete_residue_supported']=m.MAG.isin(md[md.Complete_ORF].Exact_MAGs)
m['MDH_any_residue_supported']=m.MAG.isin(md.Exact_MAGs)
for label,cond in [('PmoA_phylogeny',c.Family.eq('PmoA-like')),('PmoABC_complete_cluster',c.Family.eq('PmoA-like')&c.Three_distinct_complete_ORFs),('PxmA_phylogeny',c.Family.eq('PxmA-like')),('Divergent_CuMMO',c.Family.isin(['Divergent clade near Haliea','Divergent near archaeal AmoA','Nitrosococcus-related, uncertain','Bradyrhizobium-associated, tentative']))]:
    m[label]=m.MAG.isin(c[cond].MAG)
m['MmoX_phylogeny']=m.MAG.isin(sm.MAG)
m['sMMO_six_archived']=m.MAG.isin(sm[sm.All_six_complete_candidates].MAG)
m['Canonical_MMO_cluster']=m.PmoABC_complete_cluster|m.sMMO_six_archived
m['Canonical_MMO_alpha']=m.PmoA_phylogeny|m.MmoX_phylogeny
m['C1_oxidation_markers']=m.MDH_complete_residue_supported&m.H4MPT_core_with_MtdB&m.FDH_any_catalytic_candidate
m['C1_oxidation_markers_strict']=m.MDH_complete_residue_supported&m.MAG.map(s.H4MPT_core_with_MtdB)&m.MAG.map(s.FDH_any_catalytic_candidate)
m['MDH_and_GSH_markers']=m.MDH_complete_residue_supported&m.FrmA_FrmB
m['MDH_and_FDH_candidate']=m.MDH_complete_residue_supported&m.FDH_any_catalytic_candidate
m['PqqA_short_ORF_candidate']=m.MAG.eq('MAG546')
m['MOB_evidence_tier']='No canonical MMO recovered'
m.loc[m.Divergent_CuMMO|m.PxmA_phylogeny,'MOB_evidence_tier']='Divergent/Pxm only; substrate uncertain'
m.loc[m.Canonical_MMO_alpha,'MOB_evidence_tier']='Canonical alpha; cluster incomplete in archive'
m.loc[m.Canonical_MMO_cluster,'MOB_evidence_tier']='Canonical alpha and complete candidate cluster'
for k in ['H4MPT_core_with_MtdB','FDH_any_catalytic_candidate','PQQ_BCDE','FrmA_FrmB','FhcABCD_like','Mch','Fae','MtdB']:
    m[k+'_model70']=m.MAG.map(s[k])
assert m.MDH_validated_complete.equals(m.MDH_complete_residue_supported)
save(m,'MAG_C1_traits.tsv')
focus=['MAG066','MAG295','MAG249','MAG287','MAG439','MAG485','MAG546','MAG054','MAG110','MAG182','MAG075','MAG102','MAG359','MAG564','MAG290','MAG081','MAG558','MAG410','MAG346','MAG356']
cols=['MAG','order','genus','Ecological_guild','Methanotroph','MOB_evidence_tier','Canonical_MMO_cluster','Canonical_MMO_alpha','Original_CuMMO_A_classes','Canonical_families','Complete_canonical_families','MDH_complete_residue_supported','Fae','MtdB','Mch','FhcABCD_like','H4MPT_core_with_MtdB','FrmA_FrmB','FDH_any_catalytic_candidate','FDH_K00123_and_accessory','PQQ_BCDE','PqqA_short_ORF_candidate','Hps_Phi','Serine_marker_count','Rubisco_I_II_PRK','C1_oxidation_markers','C1_oxidation_markers_strict']
save(m.set_index('MAG').loc[focus].reset_index()[cols],'focal_MAG_comparison.tsv')
ev=read('C1_integrated_checkpoint/results/marker_evidence.tsv'); keep=['mxaI','mxaJ_xoxJ','mxaG_xoxG','pqqA','pqqB','pqqC','pqqD','pqqE','fae','mtdA','mtdB','mch','fhcA_like','fhcB_like','fhcC_like','fhcD_ftr','frmA','frmB','gfa','fdhA','FDH_NAD_single','FDH_major','FDH_beta','FDH_N_alpha','FDH_N_beta','FDH_N_gamma','FDH_NADP_alpha','FDH_NADP_beta','FDH_Fd_alpha','FDH_Fd_beta','FDH_Fd_gamma','FDH_Fd_delta','hps','phi','rbcI','rbcII','prk']
save(ev[ev.MAG.isin(focus)&ev.Marker.isin(keep)],'focal_marker_gene_evidence.tsv')
save(md[md.Exact_MAGs.isin(focus)],'focal_MDH_gene_evidence.tsv')
flags=['Canonical_MMO_cluster','Canonical_MMO_alpha','MDH_complete_residue_supported','MDH_any_residue_supported','C1_oxidation_markers','C1_oxidation_markers_strict','MDH_and_GSH_markers','MDH_and_FDH_candidate']
cohorts={'All565':m,'Original_MOB':m[m.Methanotroph.eq(1)],'Original_nonMOB':m[m.Methanotroph.eq(0)],'Canonical_cluster':m[m.Canonical_MMO_cluster],'No_canonical_alpha':m[~m.Canonical_MMO_alpha]}
summary=pd.DataFrame([dict(Cohort=k,N=len(v),**{f:int(v[f].sum()) for f in flags}) for k,v in cohorts.items()]);save(summary,'cohort_summary.tsv');print(summary.to_string(index=False))
print(m.groupby(['Methanotroph','MOB_evidence_tier']).size().to_string());print(m[m.MDH_complete_residue_supported&~m.Canonical_MMO_alpha].groupby('Ecological_guild').size().to_string())
