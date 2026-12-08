#!/usr/bin/env python3
import argparse, hashlib
from pathlib import Path
import pandas as pd
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--registry',required=True);p.add_argument('--crosswalk',required=True);p.add_argument('--rna-root',required=True);p.add_argument('--traits',required=True);p.add_argument('--out',required=True);a=p.parse_args()
root=Path(a.rna_root);out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
read=lambda f,**kw:pd.read_csv(f,sep='\t',**kw)
write=lambda d,n:d.to_csv(out/n,sep='\t',index=False,float_format='%.10g')
S=['PT9','PT10','PM39'];keys=['MAG','assembly_gene','assembly_contig_length','sequence_length','sequence_sha256']
r=read(a.registry);x=read(a.crosswalk);assert len(r)==len(x)==670;assert not r.duplicated(keys).any() and not x.duplicated(keys).any()
d=r.merge(x,on=keys,validate='1:1',how='outer',indicator=True);assert d._merge.eq('both').all();d=d.drop(columns='_merge');assert d.match_status.eq('unique_exact_protein_same_MAG_and_contig_length').all() and d.same_length_contig_hits.eq(1).all();assert d.MAG_gene.str.rsplit('_',n=1).str[0].eq(d.MAG_contig).all();assert d.MAG_gene.str.split('_').str[0].eq(d.MAG).all();assert d.MAG_gene.eq(d.same_length_contig_candidates).all()
contigs=read(root/'reference_contigs.tsv',header=None,names=['MAG_contig','length']);assert contigs.MAG_contig.is_unique;d=d.merge(contigs,on='MAG_contig',validate='m:1');assert d.length.eq(d.assembly_contig_length).all();assert (d.Start>=1).all() and (d.End<=d.length).all()
# Multiple identical assembly loci can collapse onto the same final reference gene; require consistent evidence.
fields=['axis','marker','tier','sequence_sha256','MAG','MAG_contig','Start','End','Strand','sequence_length'];assert d.groupby('MAG_gene')[fields].nunique(dropna=False).le(1).all().all();write(d,'assembly_locus_audit.tsv');u=d.sort_values('assembly_gene').drop_duplicates('MAG_gene').copy();u['assembly_loci']=u.MAG_gene.map(d.groupby('MAG_gene').assembly_gene.agg(';'.join));u['n_assembly_loci']=u.MAG_gene.map(d.groupby('MAG_gene').size());u=u[['MAG_gene']+fields+['assembly_loci','n_assembly_loci']].rename(columns={'MAG_gene':'gene','MAG_contig':'Chr'});assert len(u)==628
# Verify against original all-CDS counts, include zero-count targets.
count_file=root/'counts/all_MAGs_RNA_counts.tsv';total={s:0. for s in S};found=[];n=0
for c in read(count_file,comment='#',chunksize=200000):
    c=c.rename(columns={'Geneid':'gene',**{'filtered/'+s+'.bam':s for s in S}});n+=len(c);assert c.Length.eq(c.End-c.Start+1).all()
    for s in S:total[s]+=(c[s]*1000/c.Length).sum()
    found.append(c[c.gene.isin(u.gene)])
assert n==1954679
c=pd.concat(found,ignore_index=True);assert len(c)==628 and c.gene.is_unique
u=u.merge(c,on=['gene','Chr','Start','End','Strand'],how='outer',validate='1:1',indicator=True);assert u._merge.eq('both').all();u=u.drop(columns='_merge');print('All 670 assembly loci matched, 628 distinct count-catalogue genes; no evidence conflicts; exact coordinates verified.')
mag=read(root/'stage1/MAG_expression.tsv');flags=read(a.traits);assert len(flags)==len(mag)==565 and flags.MAG.is_unique and mag.MAG.is_unique
meta=mag[['MAG','Order','Ecological_guild']+[s+'_TPM' for s in S]+[s+'_detected_CDS' for s in S]].rename(columns={s+'_TPM':s+'_MAG_TPM' for s in S});u=u.merge(meta,on='MAG',validate='m:1').merge(flags[['MAG','Canonical_MMO_alpha','Canonical_MMO_cluster','Formate_oxidation_respiratory_candidate','Formate_oxidation_soluble_conservative']],on='MAG',validate='m:1');
e=read(root/'stage1/expressed_genes.tsv.gz');assert e.gene.is_unique
for s in S:
    u[s+'_TPM']=u[s]*1000/u.Length/total[s]*1e6;u[s+'_within_MAG_pct']=100*u[s+'_TPM']/u[s+'_MAG_TPM'].replace(0,np.nan)
    # rank among detected genes, ties minimum, unexpressed NA
    ranks=e.loc[e[s]>0,['gene','MAG',s+'_TPM']].copy();ranks['rank']=ranks.groupby('MAG')[s+'_TPM'].rank(ascending=False,method='min');u[s+'_rank_detected']=u.gene.map(ranks.set_index('gene')['rank']);check=u[u[s]>0].merge(e[['gene',s+'_TPM']],on='gene',suffixes=('_calc','_prior'),validate='1:1');assert len(check)==u[s].gt(0).sum() and np.allclose(check[s+'_TPM_calc'],check[s+'_TPM_prior'],rtol=1e-7)
write(u,'C1_curated_gene_expression.tsv');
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
# checksum all inputs; not claiming contig nucleotide identity from protein crosswalk.
inputs=[Path(a.registry),Path(a.crosswalk),count_file,root/'reference_contigs.tsv',root/'stage1/MAG_expression.tsv',root/'stage1/expressed_genes.tsv.gz',Path(a.traits)];write(pd.DataFrame([{'file':f.name,'sha256':hashlib.file_digest(f.open('rb'),'sha256').hexdigest()} for f in inputs]),'input_SHA256.tsv')
print(u.groupby(['axis','tier']).agg(genes=('gene','size'),MAGs=('MAG','nunique')).to_string());print(res[res.group.str.count(r'\|').le(1)|res.group.str.contains('canonical MMO alpha')].to_string(index=False));print('\nMAG124:');print(u[u.MAG.eq('MAG124')][['gene','axis','tier','marker']+S+[s+'_TPM' for s in S]+[s+'_within_MAG_pct' for s in S]].to_string(index=False));print('\nTop no-canonical-MMO:');print(pop[(~pop.canonical_MMO_alpha)&pop.tier.isin(['complete_residue_supported','context_supported'])].sort_values('TPM',ascending=False).head(25).to_string(index=False))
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
