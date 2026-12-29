from pathlib import Path
import pandas as pd,numpy as np, math,re,json
import argparse
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--report',type=Path,default=Path('extended_numeric_checks.tsv'));args=p.parse_args();S=args.source
def rd(p,**kwargs):return pd.read_csv(S/p,sep='\t',**kwargs)
out=[]
def ck(topic,observed,expected,source,tol=1e-8):
 if isinstance(expected,(int,float,np.number)):
  ok=math.isclose(float(observed),float(expected),rel_tol=tol,abs_tol=tol)
 else:ok=observed==expected
 out.append({'check':topic,'observed':str(observed),'expected':str(expected),'status':'PASS' if ok else 'FAIL','source':source})
 if not ok:print('FAIL',topic,observed,expected)
 return ok
a=rd('Figure_3/MAG_abundance_pct.tsv').set_index('MAG')
t=rd('Figure_3/MAG_trait_matrix.tsv').set_index('MAG').reindex(a.index)
ck('MAG-relative sums across all 19 samples',bool(np.allclose(a.sum(),100)),True,'Figure_3/MAG_abundance_pct.tsv')
# check all 240 link values independently from matrix and taxonomic groups
ln=rd('Figure_3/taxon_trait_links.tsv');top=list(a.mean(axis=1).groupby(t.order).sum().nlargest(15).index);group=t.order.where(t.order.isin(top),'Other taxa')
m=a.mean(axis=1)
ck('Fig3 all 240 calculated links match',bool(all(math.isclose(m.loc[(group==r.taxon)&t[r.trait]].sum(),r.mean_MAG_abundance_pct,rel_tol=1e-8,abs_tol=1e-8) for r in ln.itertuples())),True,'Figure_3/trait and abundance matrices + links')
ck('Fig3 display threshold',bool((ln.displayed==(ln.mean_MAG_abundance_pct>=.1)).all()),True,'Figure_3/taxon_trait_links.tsv')
# independently validate edge threshold and scores and nodes
e=rd('Figure_4/01_edges.tsv');full=rd('Figure_4/complete_non_MMO_recipients.tsv');un=rd('Supporting/C1_network/projected_edges_complete.tsv')
ck('Fig4 focused candidate count',len(full),8611,'Figure_4/complete_non_MMO_recipients.tsv');ck('Fig4 unrestricted count',len(un),13244,'Supporting/C1_network/projected_edges_complete.tsv')
def ids(d):return set(zip(d.source,d.target,d.metabolite))
ck('Fig4 displayed subset inclusion',ids(e)<=ids(full)<=ids(un),True,'Figure_4 & Supporting/C1_network edge lists')
x=a.loc[full.source].to_numpy();y=a.loc[full.target].to_numpy();shared=(x>=.01)&(y>=.01)
ck('Fig4 all 8611 focused edges shared-sample count',bool(np.equal(shared.sum(1),full.shared_samples).all()),True,'Figure_3 abundance and Figure_4 focused edges')
ck('Fig4 all 8611 geometric abundance values',bool(np.allclose((np.sqrt(x*y)*shared).mean(1),full.mean_geometric_abundance_pct_all_samples,rtol=1e-8,atol=1e-9)),True,'Figure_3 abundance and Figure_4 focused edges')
node=rd('Figure_4/02_nodes.tsv');key=rd('Figure_4/C1_numbered_MAG_taxonomy.tsv');print('key',key.columns)
print(key.to_string(index=False))
# final numbering matches figure caption via explicit list
num=['MAG100','MAG054','MAG098','MAG087','MAG477','MAG034','MAG104','MAG103','MAG028','MAG116','MAG049','MAG384','MAG133','MAG373','MAG377','MAG296','MAG012']
ck('Fig4 label vector 1–17',node.dropna(subset=['final_figure_number']).sort_values('final_figure_number').MAG.tolist(),num,'Figure_4/02_nodes.tsv; Fig. 4 legend')
pan=rd('Figure_4/MAG_panel_membership.tsv');expected=[51,53,60,9,2,24,32,20]
ck('Fig4 panels b/c category counts',pan.iloc[:,1:].sum().astype(int).tolist(),expected,'Figure_4/MAG_panel_membership.tsv')
c=rd('Supporting/C1_order_nulls/coverage_summary.tsv');q=c[(c.mapping=='Original')&c.role.str.contains('sulfur oxidation')]
ck('Formate plus sulfur-and-carbon coverage 0.1%',int(q.loc[q.threshold_pct==.1,'samples_with_linked_targets'].iloc[0]),19,'Supporting/C1_order_nulls/coverage_summary.tsv');ck('coverage 1%',int(q.loc[q.threshold_pct==1,'samples_with_linked_targets'].iloc[0]),17,'same')
n=rd('Supporting/C1_order_nulls/conditional_null_summary.tsv');ck('Order-conditioned null deviation <1%',bool((n.observed_expected_ratio <1.01).all()),True,'Supporting/C1_order_nulls/conditional_null_summary.tsv')
# main guild profiles, relative to represented MAG community 
guild=m.groupby(t.guild).sum(); per=a.groupby(t.guild).sum();print('guilds',per.index.tolist());print(per.T.describe().to_string())
# verify pairwise dissimilarities and null p
s=rd('Supplementary_Figure_S3/descriptive_pairwise_data.tsv');print('S3 means',s.groupby('panel').hellinger_bray.mean())
s3=rd('Supplementary_Figure_S3/null_plot_data.tsv');q=s3[(s3.panel=='original_guild')&(s3.null=='global')];ck('S3 unrestricted null P',float(q.p_lower.iloc[0]),.6013,'Supplementary_Figure_S3/null_plot_data.tsv')
turn=rd('Supporting/Ecology_replacement_stage/original_between_habitat_turnover.tsv')
for trait,v,w in [('methane_oxidation',.83803232033,0),('sulfur_oxidation',.822337982292,.669439618692)]:
 q=turn[(turn.trait==trait)&(turn.tier=='core')].iloc[0]
 ck(trait+' eligible pairs',int(q.n_eligible_pairs),113,'Supporting/Ecology_replacement_stage/original_between_habitat_turnover.tsv')
 ck(trait+' MAG turnover',q.median_unmatched_MAG_share,v,'same')
 ck(trait+' order turnover',q.median_between_order_unmatched_share,w,'same')
# producer cohort strict localization
f=rd('Figure_5/validated_genomic_flags.tsv');mmo=f.loc[f.PmoABC_complete_cluster|f.sMMO_six_archived,'MAG']
for f,exp in [('CAZymes',(968,17)),('MEROPS',(2181,5))]:
 d=rd('Supporting/Polymer_interaction/'+f+'_distinct_CDS_per_MAG.tsv').set_index('MAG').loc[mmo]
 ck(f+' canonical complete-MMO eligible CDS',int(d.eligible_distinct_CDS.sum()),exp[0],'Supporting/Polymer_interaction/*_distinct_CDS_per_MAG.tsv')
 ck(f+' canonical complete-MMO extracellular CDS',int(d.strict_extracellular_CDS.sum()),exp[1],'same')
# checked exact number of validated pairs (one MAG can have >1)
d=rd('Supporting/Dsr/DsrAB_paired_phylogenetic_evidence.tsv')
q=d[d.Both_complete70 & ~d.Cross_model_ambiguous & d.Unique_partner & (d.Direction_HMM=='Oxidative') & (d.Tree_family_A=='oxidative') & (d.Tree_family_B=='oxidative') & (d.Occupancy_A>=.7)&(d.Occupancy_B>=.7)]
ck('Oxidative DsrAB validated pair count',len(q),84,'Supporting/Dsr/DsrAB_paired_phylogenetic_evidence.tsv')
# RNA display claims and expression scale
for k in [6,7]:
 d=rd(f'Figure_{k}/Figure_{k}_functional_data.tsv');pop=rd(f'Figure_{k}/Figure_{k}_population_data.tsv')
 nonzero=d.target_CDS>0;q=d[nonzero];expected=100*q.TPM_ge5/q.target_CDS/q.MAG_TPM
 ck(f'Figure {k}: all displayed marker means (fraction of MAG TPM)',bool(np.allclose(q.mean_within_MAG_pct_per_CDS_ge5,expected,rtol=1e-8,atol=1e-8,equal_nan=True)),True,f'Figure_{k}/functional data')
 print(k,'pop',pop[['MAG','sample','RNA_pct','taxon']].head(16).to_string(index=False))
 if k==6:
  for sample,v in [('PT9',72.50315142),('PT10',67.462)]:ck('MAG124 assigned TPM share '+sample,float(pop.loc[(pop.MAG=='MAG124')&(pop['sample']==sample),'RNA_pct'].iloc[0]),v,f'Figure_{k}/population_data.tsv',tol=1e-5)
  q=d[(d.MAG=='MAG124')&d.trait.isin(['SQR','FccAB','DsrAB','SoeABC','PRK','NarG','NorB','NosZ'])];print(q[['MAG','sample','trait','target_CDS','CDS_ge5']].to_string(index=False))
 else:
  print('MAG548 markers',d[(d.MAG=='MAG548')&(d.CDS_ge5>0)].trait.tolist())
  print('MAG517',d[(d.MAG=='MAG517')&(d.CDS_ge5>0)].trait.tolist())
r=rd('Supporting/RNA_competitive/library_CDS_summary.tsv').pivot(index='sample',columns='reference',values='assigned_fragments')
for sm,val in [('PT9',7.3),('PT10',1.0),('PM39',7.0)]:
 ck('RNA sensitivity retention '+sm,round(100*r.loc[sm,'competitive']/r.loc[sm,'baseline'],1),val,'Supporting/RNA_competitive/library_CDS_summary.tsv')
r=rd('Supporting/RNA_competitive/reference_summary.tsv');ck('additional contig count',int(r.loc[r.category.str.startswith('additional:'),'contigs'].sum()),2754388,'Supporting/RNA_competitive/reference_summary.tsv')
pd.DataFrame(out).to_csv(args.report,sep='\t',index=False)
print('PASS',sum(o['status']=='PASS' for o in out),'FAIL',sum(o['status']=='FAIL' for o in out))

if any(o['status']!='PASS' for o in out):
 raise SystemExit('One or more extended numerical checks failed')
