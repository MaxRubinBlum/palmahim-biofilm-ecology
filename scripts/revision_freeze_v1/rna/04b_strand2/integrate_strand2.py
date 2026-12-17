#!/usr/bin/env python3
"""Count-table integration using original all-CDS denominators; preserve overlapping evidence memberships."""
import argparse, hashlib
from pathlib import Path
import pandas as pd
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--stage',type=Path,required=True);p.add_argument('--rna-root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--countfile',type=Path,required=True);a=p.parse_args();s=a.stage;root=a.rna_root;o=a.out
rd=lambda f,**kw:pd.read_csv(f,sep='\t',low_memory=False,**kw)
wr=lambda d,name:d.to_csv(o/name,sep='\t',index=False,float_format='%.10g')
S=['PT9','PT10','PM39']; keys=['MAG','assembly_gene','assembly_contig_length','sequence_length','sequence_sha256']; unique='unique_exact_protein_same_MAG_and_contig_length'
r=rd(o/'registry.tsv');x=rd(o/'crosswalk.tsv');assert not x.duplicated(keys).any();assert len(x)==len(r[keys].drop_duplicates())
d=r.merge(x,on=keys,how='outer',validate='m:1',indicator=True);assert d._merge.eq('both').all();d=d.drop(columns='_merge');d['resolved']=d.match_status.eq(unique);wr(d,'assembly_locus_audit.tsv');v=d[d.resolved].copy()
assert v.MAG_gene.str.rsplit('_',n=1).str[0].eq(v.MAG_contig).all() and v.MAG_gene.str.split('_').str[0].eq(v.MAG).all() and v.same_length_contig_hits.eq(1).all()
meta=['MAG','MAG_contig','Start','End','Strand','sequence_sha256','sequence_length'];assert v.groupby('MAG_gene')[meta].nunique(dropna=False).le(1).all().all()
contigs=rd(root/'reference_contigs.tsv',header=None,names=['MAG_contig','contig_length']);assert contigs.MAG_contig.is_unique;v=v.merge(contigs,on='MAG_contig',validate='m:1');assert v.contig_length.eq(v.assembly_contig_length).all()
# Count each representative CDS once; evidence membership (possibly multiple modules/tiers) is separate.
u=v[['MAG_gene']+meta].drop_duplicates().rename(columns={'MAG_gene':'gene','MAG_contig':'Chr'});assert u.gene.is_unique
original=root/'counts/all_MAGs_RNA_counts.tsv'; countfile=a.countfile
def sha(f):
    h=hashlib.sha256()
    with f.open('rb') as inp:
        for block in iter(lambda:inp.read(1<<20),b''):h.update(block)
    return h.hexdigest()
expected='d9f859f1bf37a30b01c485e54562688d523d6f37efd311ce5e0103adf0299ee4'
assert sha(original)==expected,'Original RNA count matrix differs from C1 checkpoint; stop rather than mix normalizations.'
assert sha(root/'reference_contigs.tsv')=='edc82572abe6b0c7e83b3154599400674cfefadcd7e2b5733160333084c7b0cb','Reference contig list differs from C1 checkpoint'
c=rd(countfile,comment='#').rename(columns={'Geneid':'gene',**{'filtered/'+t+'.bam':t for t in S}});assert len(c)==1954679 and c.gene.is_unique and c.Length.eq(c.End-c.Start+1).all() and c.Length.gt(0).all();assert c[S].ge(0).all().all();c['MAG']=c.gene.str.split('_').str[0];assert c.MAG.nunique()==565
# Match the previously QC-checked reverse-strand totals and all CDS coordinates.
with countfile.open() as f:
    header=f.readline()
assert 'featureCounts v1.6.2' in header and '"-s" "2"' in header, header
assert c[S].sum().tolist()==[1955119,1586148,783026], 'Strand2 totals differ from QC checkpoint'
coord=['Geneid','Chr','Start','End','Strand','Length']
start=0
for old in rd(original,comment='#',usecols=coord,chunksize=200000):
    old=old.rename(columns={'Geneid':'gene'}).reset_index(drop=True)
    assert old.equals(c.iloc[start:start+len(old)][old.columns].reset_index(drop=True)), 'CDS coordinates differ'
    start+=len(old)
assert start==len(c)
traits=rd(s/'MAG_traits_reference.tsv');assert traits.MAG.is_unique and set(traits.MAG)==set(c.MAG)
for t in S:
    rpk=c[t]*1000/c.Length; c[t+'_TPM']=rpk/rpk.sum()*1e6;c[t+'_detected']=c[t].gt(0);c[t+'_rank_detected']=c[t+'_TPM'].where(c[t].gt(0)).groupby(c.MAG).rank(ascending=False,method='min')
    assert np.isclose(c[t+'_TPM'].sum(),1e6)
mag=c.groupby('MAG').agg(**{**{t+'_MAG_TPM':(t+'_TPM','sum') for t in S},**{t+'_detected_CDS':(t+'_detected','sum') for t in S}}).reset_index();mag=mag.merge(traits[['MAG','order','genus','Ecological_guild']],on='MAG',validate='1:1');wr(mag,'MAG_expression.tsv')
# Refresh all C1 expression fields from reverse-strand counts, preserving genomic evidence.
prior=rd(s/'C1_curated_gene_expression_reference.tsv');assert len(prior)==628 and prior.gene.is_unique
old_prior=prior.copy()
ck=['gene','MAG','Chr','Start','End','Strand','Length']
newcols=S+[t+suffix for t in S for suffix in ['_TPM','_rank_detected']]
prior=prior.drop(columns=newcols+[t+suffix for t in S for suffix in ['_MAG_TPM','_detected_CDS','_within_MAG_pct']])
prior=prior.merge(c[ck+newcols],on=ck,validate='1:1');assert len(prior)==628
prior=prior.merge(mag[['MAG']+[t+suffix for t in S for suffix in ['_MAG_TPM','_detected_CDS']]],on='MAG',validate='m:1')
for t in S:prior[t+'_within_MAG_pct']=100*prior[t+'_TPM']/prior[t+'_MAG_TPM'].replace(0,np.nan)
wr(prior,'C1_curated_gene_expression.tsv')
# Summarize old-to-new counts and TPM for transparent changes.
comparison=old_prior[ck+S+[t+'_TPM' for t in S]].merge(prior[ck+S+[t+'_TPM' for t in S]],on=ck,validate='1:1',suffixes=('_unstranded','_strand2'))
wr(comparison,'C1_strand_comparison.tsv')
u=u.merge(c,on=['gene','MAG','Chr','Start','End','Strand'],how='left',validate='1:1',indicator=True);assert u._merge.eq('both').all();u=u.drop(columns='_merge').merge(mag,on='MAG',validate='m:1');del c
for t in S:u[t+'_within_MAG_pct']=100*u[t+'_TPM']/u[t+'_MAG_TPM'].replace(0,np.nan)
wr(u,'distinct_CDS_expression.tsv')
membership=v[['MAG_gene','MAG','assembly_gene','axis','marker','tier','module_id','source']].drop_duplicates().rename(columns={'MAG_gene':'gene'});wr(membership,'gene_evidence_membership.tsv');e=membership.merge(u,on=['gene','MAG'],validate='m:1');wr(e,'gene_expression_by_membership.tsv')
# Summaries are non-additive across categories and strict/inclusive tiers.
summ=[];pop=[];guild=[];sensitivity=[]
for (ax,tier),allg in d.groupby(['axis','tier']):
    g=e[e.axis.eq(ax)&e.tier.eq(tier)].drop_duplicates('gene');target_mags=allg.MAG.unique()
    for t in S:
        summ.append(dict(axis=ax,tier=tier,sample=t,assembly_loci=allg.assembly_gene.nunique(),unresolved_assembly_loci=allg.loc[~allg.resolved,'assembly_gene'].nunique(),CDS=len(g),MAGs=g.MAG.nunique(),detected_CDS=g[t].gt(0).sum(),detected_MAGs=g.loc[g[t].gt(0),'MAG'].nunique(),TPM=g[t+'_TPM'].sum()))
        for n in [1,5,10]:
            hit=g[g[t]>=n];sensitivity.append(dict(axis=ax,tier=tier,sample=t,min_fragments=n,detected_CDS=len(hit),detected_MAGs=hit.MAG.nunique(),TPM=hit[t+'_TPM'].sum()))
        for m in sorted(target_mags):
            z=g[g.MAG.eq(m)];mt=mag.loc[mag.MAG.eq(m),t+'_MAG_TPM'].iloc[0];q=allg[allg.MAG.eq(m)];n_un=q.loc[~q.resolved,'assembly_gene'].nunique()
            val=z[t+'_TPM'].sum() if len(z) else np.nan;pop.append(dict(axis=ax,tier=tier,sample=t,MAG=m,Ecological_guild=mag.loc[mag.MAG.eq(m),'Ecological_guild'].iloc[0],CDS=len(z),unresolved_assembly_loci=n_un,TPM=val,MAG_TPM=mt,within_MAG_pct=100*val/mt if mt else np.nan))
        for ec,z in g.groupby('Ecological_guild'):
            guild.append(dict(axis=ax,tier=tier,sample=t,Ecological_guild=ec,CDS=len(z),MAGs=z.MAG.nunique(),detected_CDS=z[t].gt(0).sum(),TPM=z[t+'_TPM'].sum()))
wr(pd.DataFrame(summ),'expression_summary.tsv');wr(pd.DataFrame(pop),'MAG_target_expression.tsv');wr(pd.DataFrame(guild),'guild_expression.tsv');wr(pd.DataFrame(sensitivity),'detection_sensitivity.tsv')
# Co-detection for *the reviewed cluster* rather than unrelated paralogs within a MAG.
modules=[]
for (ax,tier,m,mid),part in d.groupby(['axis','tier','MAG','module_id']):
    g=e[e.module_id.eq(mid)&e.axis.eq(ax)&e.tier.eq(tier)&e.MAG.eq(m)].drop_duplicates(['gene','marker']);required=set(part.marker)
    multi=ax in ['Sox_core','Sox_full','Sox_CD_YZ','Fcc_heme_pair_candidate','AprAB_pair','DsrAB_paired_candidate','DsrAB_oxidative','DsrAB_reductive_family','FccAB_domain_pair','SoeABC_cluster','rTCA_ACL_pair','WL_direction_unresolved_cluster']
    # A reviewed cluster requires distinct representative CDS for distinct roles.
    if multi: evaluable=bool(part.resolved.all() and set(g.marker)==required and g.gene.nunique()==len(required))
    else:evaluable=bool(part.resolved.all() and len(g)>0)
    for t in S:
        for n in [1,5,10]:
            seen=set(g.loc[g[t]>=n,'marker']);supported=(required<=seen if multi else bool(seen)) if evaluable else None
            modules.append(dict(axis=ax,tier=tier,MAG=m,module_id=mid,sample=t,min_fragments=n,required_markers=';'.join(sorted(required)),detected_markers=';'.join(sorted(seen)),all_targets_resolved=bool(part.resolved.all()),evaluable=evaluable,module_codetected=supported))
mod=pd.DataFrame(modules);wr(mod,'reviewed_module_detection.tsv')
# CBB core requires distinct RuBisCO and PRK CDS in a genomically supported MAG.
cbb=[]
prk_missing=set(rd(o/'PRK_unresolved.tsv').MAG) if (o/'PRK_unresolved.tsv').exists() else set()
for tier in ['strict','inclusive']:
    for m in traits.loc[traits['CBB_core_'+tier],'MAG']:
        r0=d[d.MAG.eq(m)&d.tier.eq(tier)&d.axis.eq('RuBisCO')];p0=d[d.MAG.eq(m)&d.tier.eq(tier)&d.axis.eq('PRK')]
        rub=e[e.MAG.eq(m)&e.tier.eq(tier)&e.axis.eq('RuBisCO')].drop_duplicates('gene');prk=e[e.MAG.eq(m)&e.tier.eq(tier)&e.axis.eq('PRK')].drop_duplicates('gene')
        ready=bool(m not in prk_missing and len(rub) and len(prk) and r0.resolved.all() and p0.resolved.all() and not set(rub.gene)&set(prk.gene))
        for t in S:
            for n in [1,5,10]:
                cbb.append(dict(MAG=m,tier=tier,sample=t,min_fragments=n,RuBisCO_CDS=len(rub),PRK_CDS=len(prk),RuBisCO_detected=bool(rub[t].ge(n).any()) if len(rub) else None,PRK_detected=bool(prk[t].ge(n).any()) if len(prk) else None,evaluable=ready,CBB_core_codetected=bool(rub[t].ge(n).any() and prk[t].ge(n).any()) if ready else None))
cbb=pd.DataFrame(cbb);wr(cbb,'CBB_core_detection.tsv')
# C1 co-detection: retain only curated complete MDH and context-supported FDH, separate axes.
co=[];q=prior[prior.tier.isin(['complete_residue_supported','context_supported'])]
for m in sorted(set(q.MAG)&set(traits.MAG)):
    z=q[q.MAG.eq(m)];tm=traits.set_index('MAG').loc[m]
    for t in S:
        for n in [1,5,10]:
            md=z[z.axis.eq('MDH')&z[t].ge(n)];fd=z[z.axis.eq('FDH')&z[t].ge(n)]
            if md.empty or fd.empty:continue
            sc=mod[mod.MAG.eq(m)&mod['sample'].eq(t)&mod.min_fragments.eq(n)&mod.tier.isin(['inclusive','complete70_unique_pair','phylogeny_supported'])];cb=cbb[cbb.MAG.eq(m)&cbb['sample'].eq(t)&cbb.min_fragments.eq(n)&cbb.tier.eq('inclusive')]
            detected=sorted(set(sc.loc[sc.module_codetected.eq(True),'axis'])-{'DsrAB_paired_candidate','Fcc_heme_pair_candidate'});co.append(dict(MAG=m,order=tm['order'],Ecological_guild=tm.Ecological_guild,sample=t,min_fragments=n,MDH_TPM=md[t+'_TPM'].sum(),FDH_TPM=fd[t+'_TPM'].sum(),Dsr_MAG_direction_evidence=tm.Dsr_direction_evidence,genomic_CBB_core=tm.CBB_core_inclusive,reviewed_modules_codetected=';'.join(detected),CBB_core_codetected=cb.CBB_core_codetected.iloc[0] if len(cb) else None))
wr(pd.DataFrame(co,columns=['MAG','order','Ecological_guild','sample','min_fragments','MDH_TPM','FDH_TPM','Dsr_MAG_direction_evidence','genomic_CBB_core','reviewed_modules_codetected','CBB_core_codetected']),'C1_sulfur_carbon_codetection.tsv')
inputs=[s/'seed_registry.tsv',s/'MAG_traits_reference.tsv',s/'C1_curated_gene_expression_reference.tsv',o/'registry.tsv',o/'crosswalk.tsv',countfile,original,root/'reference_contigs.tsv'];wr(pd.DataFrame([dict(file=str(f),sha256=sha(f)) for f in inputs]),'input_SHA256.tsv')
print('Original reference and strand2 QC checks passed; C1 recalculated.');print('Original targets:',len(x),'resolved:',x.match_status.eq(unique).sum(),'distinct CDS:',len(u));print(pd.DataFrame(summ).to_string(index=False));print('MAG291:');print(pd.DataFrame(co).loc[lambda f:f.MAG.eq('MAG291')].to_string(index=False) if co else 'No MDH+FDH co-detection')
