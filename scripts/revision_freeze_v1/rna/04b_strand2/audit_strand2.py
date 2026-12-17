#!/usr/bin/env python3
"""Compare previous RNA counts and report bounded, distinct-CDS marker co-detection."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--stage',type=Path,required=True);p.add_argument('--prior',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
o=a.out; rd=lambda f:pd.read_csv(f,sep='\t',low_memory=False)
def wr(x,n):x.to_csv(o/n,sep='\t',index=False,float_format='%.10g')
S=['PT9','PT10','PM39']
u=rd(o/'distinct_CDS_expression.tsv');prev=rd(a.prior/'results/distinct_CDS_expression.tsv')
# Compare all old stage3b CDS against new values; do not require unchanged counts.
keys=['gene','MAG','Chr','Start','End','Strand','Length','sequence_sha256']
cols=keys+S+[t+suffix for t in S for suffix in ['_TPM','_MAG_TPM','_within_MAG_pct']]
v=prev[cols].merge(u[cols],on=keys,validate='1:1',suffixes=('_unstranded','_strand2'))
assert len(v)==len(prev)==len(u)==2999
wr(v,'sulfur_carbon_strand_comparison.tsv')
print('Stage3b CDS coordinates independently rechecked:',len(v))
audit=rd(o/'assembly_locus_audit.tsv')
e=rd(o/'gene_expression_by_membership.tsv')
mods=rd(o/'reviewed_module_detection.tsv')
traits=rd(a.stage/'MAG_traits_reference.tsv').set_index('MAG')
new=rd(a.stage/'additional_membership.tsv')
new_axes=set(new.axis)
# Markers within overlapping axes are separately reported, not summed across rows.
rows=[]
for (ax,tier,marker),allg in audit[audit.axis.isin(new_axes)].groupby(['axis','tier','marker']):
    g=e[e.axis.eq(ax)&e.tier.eq(tier)&e.marker.eq(marker)].drop_duplicates('gene')
    for t in S:
        for n in [1,5,10]:
            hit=g[g[t]>=n]
            rows.append(dict(axis=ax,tier=tier,marker=marker,sample=t,min_fragments=n,
                assembly_loci=allg.assembly_gene.nunique(),unresolved_loci=allg.loc[~allg.resolved,'assembly_gene'].nunique(),
                CDS=g.gene.nunique(),detected_CDS=len(hit),detected_MAGs=hit.MAG.nunique(),TPM=hit[t+'_TPM'].sum()))
wr(pd.DataFrame(rows),'stage3b_marker_detection.tsv')
# For marker combinations with paralogs, find a distinct CDS assignment.
def distinct(choices):
    if not choices:return True
    c=sorted(choices,key=len)
    def go(i,used):
        if i==len(c):return True
        return any(go(i+1,used|{g}) for g in c[i]-used)
    return go(0,set())
def marker_set(z,roles,t,n):
    return distinct([set(z.loc[z.marker.eq(k)&z[t].ge(n),'gene']) for k in roles])
# Dsr accessory markers linked to each verified pair (same assembly contig, <=15 ORFs from a catalytic gene).
b=[]
acc_axes=['Dsr_accessory_oxidative','Dsr_accessory_reductive_family']
for ax,part in audit[audit.axis.isin(acc_axes)].groupby('axis'):
    part=part.copy();part['pair']=part.module_id.str.rsplit('|',n=1).str[0]
    for pair,q in part.groupby('pair'):
        m=q.MAG.iloc[0];g=e[e.axis.eq(ax)&e.module_id.str.startswith(pair+'|')].drop_duplicates(['marker','gene'])
        for block,roles in [('EFH',['dsrE','dsrF','dsrH']),('MKJOP',['dsrM','dsrK','dsrJ','dsrO','dsrP'])]:
            genomic=set(roles)<=set(q.marker)
            if not genomic:continue
            # Unknown if any relevant target was not resolved, unless positive co-detection is established.
            unresolved=not q.loc[q.marker.isin(roles),'resolved'].all()
            for t in S:
                for n in [1,5,10]:
                    detected=marker_set(g,roles,t,n)
                    b.append(dict(MAG=m,pair=pair,axis=ax,block=block,sample=t,min_fragments=n,
                        genomic_marker_set=True,unresolved_targets=unresolved,codetected=detected if detected or not unresolved else None))
wr(pd.DataFrame(b,columns=['MAG','pair','axis','block','sample','min_fragments','genomic_marker_set','unresolved_targets','codetected']),'Dsr_accessory_block_detection.tsv')
# Alternative-carbon proxy co-detection: do not claim complete pathway or direction.
# rTCA retains the original ACL + OGOR + PFOR operational proxy; HP/HB retains lineage marker set.
alt=[]
for ax,flag,alts in [
 ('rTCA_focal_markers','rTCA_multi_enzyme_proxy',[['K00174','K00175','K00169','K00170'],['K00174','K00175','K03737']]),
 ('HP_HB_focal_markers','HP_HB_multimarker_candidate',[['K18602','K14534','K15016']])]:
    for m in traits.index[traits[flag]]:
        q=audit[audit.MAG.eq(m)&audit.axis.eq(ax)&audit.tier.eq('inclusive')]
        g=e[e.MAG.eq(m)&e.axis.eq(ax)&e.tier.eq('inclusive')].drop_duplicates(['marker','gene'])
        # Missing archived model assignments do not masquerade as negative transcription.
        genomic=any(set(roles)<=set(q.marker) for roles in alts)
        all_resolved=bool(len(q) and q.resolved.all())
        for t in S:
            for n in [1,5,10]:
                marker_positive=any(marker_set(g,roles,t,n) for roles in alts)
                acl_positive=True;acl_evaluable=True
                if ax=='rTCA_focal_markers':
                    acl=mods[mods.MAG.eq(m)&mods.axis.eq('rTCA_ACL_pair')&mods.tier.eq('inclusive')&mods['sample'].eq(t)&mods.min_fragments.eq(n)]
                    acl_positive=bool(acl.module_codetected.eq(True).any())
                    acl_evaluable=bool(len(acl) and acl.evaluable.all())
                    # Explicitly require distinct loci across ACL and other marker roles.
                    gg=e[e.MAG.eq(m)&e.axis.eq('rTCA_ACL_pair')&e.tier.eq('inclusive')]
                    combined_positive=False
                    for mid in acl.loc[acl.module_codetected.eq(True),'module_id']:
                        ag=gg[gg.module_id.eq(mid)]
                        for roles in alts:
                            choices=[set(ag.loc[ag.marker.eq(k)&ag[t].ge(n),'gene']) for k in ['AclA','AclB']]
                            choices += [set(g.loc[g.marker.eq(k)&g[t].ge(n),'gene']) for k in roles]
                            if distinct(choices):combined_positive=True
                    positive=combined_positive
                else:positive=marker_positive
                alt.append(dict(MAG=m,proxy=flag,sample=t,min_fragments=n,archived_marker_set_recovered=genomic,
                   all_focal_marker_targets_resolved=all_resolved,ACL_evaluable=acl_evaluable,ACL_codetected=acl_positive if ax=='rTCA_focal_markers' else None,
                   marker_set_codetected=marker_positive,proxy_codetected=positive if positive or (genomic and all_resolved and acl_evaluable) else None))
wr(pd.DataFrame(alt),'Alternative_carbon_proxy_detection.tsv')
# Export all curated membership rows for focal populations and their final independent genomic traits.
focus=['MAG124','MAG291','MAG116']
wr(e[e.MAG.isin(focus)],'Focal_MAG_gene_expression.tsv')
wr(mods[mods.MAG.isin(focus)],'Focal_MAG_module_detection.tsv')
wr(traits.loc[focus].reset_index(),'Focal_MAG_genomic_traits.tsv')
print('Final sulfur and carbon module co-detection at >=5 fragments (evaluable vs supported):')
q=mods[mods.axis.isin(new_axes)&mods.min_fragments.eq(5)].copy()
q['supported']=q.module_codetected.eq(True)
print(q.groupby(['axis','tier','sample']).agg(modules=('module_id','size'),evaluable=('evaluable','sum'),supported=('supported','sum')).to_string())
print('Unresolved loci:',audit.loc[~audit.resolved,'assembly_gene'].nunique())
