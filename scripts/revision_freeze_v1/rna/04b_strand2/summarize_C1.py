import sys
from pathlib import Path
import pandas as pd
import numpy as np
out=Path(sys.argv[1]); S=['PT9','PT10','PM39']
u=pd.read_csv(out/'C1_curated_gene_expression.tsv',sep='\t')
write=lambda d,n:d.to_csv(out/n,sep='\t',index=False,float_format='%.10g')
rows=[]
def summary(name,g):
    assert g.gene.is_unique
    for s in S:
        hits=g[g[s]>0];v=g[s+'_TPM'].sum();z=g.groupby('MAG')[s+'_TPM'].sum().sort_values(ascending=False)
        rows.append(dict(group=name,sample=s,genes=len(g),MAGs=g.MAG.nunique(),detected_genes=len(hits),detected_MAGs=hits.MAG.nunique(),fragments=g[s].sum(),TPM=v,top_MAG=z.index[0] if v else '',top_MAG_share_pct=100*z.iloc[0]/v if v else np.nan))
for (axis,tier),g in u.groupby(['axis','tier']):summary(axis+' | '+tier,g)
for (axis,tier,m),g in u.groupby(['axis','tier','marker']):summary(axis+' | '+tier+' | '+m,g)
for axis,tier in [('MDH','complete_residue_supported'),('FDH','context_supported')]:
    g=u[u.axis.eq(axis)&u.tier.eq(tier)]
    for mmo in [True,False]:summary(axis+' | '+tier+' | canonical MMO alpha '+str(mmo),g[g.Canonical_MMO_alpha.eq(mmo)])
    for guild,z in g.groupby('Ecological_guild'):summary(axis+' | '+tier+' | original guild '+guild,z)
summary('canonical MMO complete clusters (pMMO+sMMO)',u[(u.axis.eq('pMMO')&u.tier.eq('complete_cluster'))|(u.axis.eq('sMMO')&u.tier.eq('complete_six_component_cluster'))])
res=pd.DataFrame(rows);write(res,'C1_expression_summary.tsv');
# population summaries per tier, marker and original guild
pop=[]
for (axis,tier,m),g in u.groupby(['axis','tier','MAG']):
    for s in S:
        v=g[s+'_TPM'].sum();mt=g[s+'_MAG_TPM'].iloc[0];pop.append(dict(axis=axis,tier=tier,MAG=m,Order=g.Order.iloc[0],Ecological_guild=g.Ecological_guild.iloc[0],canonical_MMO_alpha=g.Canonical_MMO_alpha.iloc[0],sample=s,genes=len(g),detected_genes=g[s].gt(0).sum(),TPM=v,MAG_TPM=mt,within_MAG_pct=100*v/mt if mt else np.nan))
pop=pd.DataFrame(pop);write(pop,'C1_MAG_expression.tsv');
# Sensitivity to detection threshold and co-detection in MAGs without canonical MMO alpha.
sub=u[(~u.Canonical_MMO_alpha)&u.tier.isin(['complete_residue_supported','context_supported'])];detection=[];co=[]
for s in S:
    for threshold in [1,5,10]:
        detected=sub[sub[s]>=threshold]
        for ax in ['MDH','FDH']:
            g=detected[detected.axis.eq(ax)];detection.append(dict(sample=s,min_fragments=threshold,axis=ax,detected_genes=len(g),detected_MAGs=g.MAG.nunique(),TPM=g[s+'_TPM'].sum()))
        for m,g in detected.groupby('MAG'):
            if set(g.axis)=={'MDH','FDH'}:co.append(dict(sample=s,min_fragments=threshold,MAG=m,Order=g.Order.iloc[0],Ecological_guild=g.Ecological_guild.iloc[0],MDH_TPM=g.loc[g.axis.eq('MDH'),s+'_TPM'].sum(),FDH_TPM=g.loc[g.axis.eq('FDH'),s+'_TPM'].sum()))
write(pd.DataFrame(detection),'noncanonical_MMO_absent_detection_sensitivity.tsv');write(pd.DataFrame(co),'noncanonical_MMO_absent_MDH_FDH_codetection.tsv');print(pd.DataFrame(co).to_string(index=False))
