#!/usr/bin/env python3
"""Rebuild supplementary expression data from unpacked stage 6/8 and carbon/main figure sources."""
import argparse, hashlib, zipfile, re, io
from pathlib import Path
import pandas as pd
import numpy as np
S=['PT9','PT10','PM39']; OUT=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--stage6',type=Path,required=True);p.add_argument('--stage8',type=Path,required=True);p.add_argument('--carbon',type=Path,required=True);p.add_argument('--main',type=Path,required=True);args=p.parse_args();a=args.stage6;b=args.stage8
rd=lambda f:pd.read_csv(f,sep='\t'); wr=lambda d,n:d.to_csv(OUT/n,sep='\t',index=False,float_format='%.10g');sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest(); audits=[]
def ck(name,v,detail=''):
    assert v,name;audits.append((name,'PASS',detail))
for line in (b/'package_SHA256.txt').read_text().splitlines():
    h,f=line.split(maxsplit=1);ck('stage8 package '+f,sha(b/f)==h)
refs=[rd(i/'results/input_SHA256.tsv').set_index('file') for i in (a,b)]
ck('RNA source hash',refs[0].iloc[0,0]==refs[1].iloc[0,0]=='552e4275c812f30ec9462cba6c0a3a4c63674e5909c0e8dc72c718e84061bf89')
ck('proteome source hash',refs[1].iloc[1,0]=='b0ff37e68dd12652c1ea9aa63cd060b7f62924797a3a951566c75cef9eff2e94')
m=rd(b/'MAG_expression.tsv').set_index('MAG').sort_index();m0=rd(a/'MAG_expression_reference.tsv').set_index('MAG').sort_index();ck('MAG reference exact agreement',m.equals(m0),str(len(m)))
x=rd(b/'results/distinct_CDS_expression.tsv');x6=rd(a/'results/stage6_distinct_CDS_expression.tsv');hits=rd(b/'source/transport_KO_hits.tsv');reg=rd(b/'transporter_gene_registry.tsv');ck('7094 distinct CDS exact IDs',len(x)==7094 and x.gene.is_unique and set(x.gene)==set(hits.gene));ck('role membership exact',reg.equals(rd(b/'results/transporter_role_expression.tsv')[reg.columns]));ck('KO membership exact',hits.equals(rd(b/'results/KO_gene_expression.tsv')[hits.columns]))
lookup=x.set_index('gene');seen=set()
for h,seq in re.findall(r'^>([^\n]+)\n([^>]+)',(b/'results/transporter_proteins.faa').read_text(),re.M):
    g=h.split()[0];r=lookup.loc[g];seq=''.join(seq.split()).rstrip('*');coords=h.split(' # ');assert g not in seen and len(seq)==r.protein_aa and hashlib.sha256(seq.encode()).hexdigest()==r.protein_sha256 and (int(coords[1]),int(coords[2]),'+' if coords[3]=='1' else '-')==(r.Start,r.End,r.Strand) and int(re.search(r'partial=([01]{2})',h)[1])==int(r.partial);seen.add(g)
ck('returned protein IDs lengths hashes coordinates',seen==set(x.gene),str(len(seen)))
cols=['gene','MAG','Chr','Start','End','Strand','Length']+S+[s+'_TPM' for s in S]
z=x[cols].merge(x6[cols],on=cols[:7],suffixes=('','_old'));ck('stage6 overlap coordinates',len(z)==len(set(x.gene)&set(x6.gene)),str(len(z)))
for c in cols[7:]:ck('stage6 overlap '+c,np.allclose(z[c],z[c+'_old'],atol=1e-8,rtol=1e-8))
old=rd(b/'overlap_reference.tsv');z=x[cols].merge(old[cols],on=cols[:7],suffixes=('','_old'));ck('freeze overlap coordinates',len(z)==len(old));ck('freeze overlap expression',all(np.allclose(z[c],z[c+'_old'],atol=1e-8,rtol=1e-8) for c in cols[7:]))
# Reconstruct all stage8 summary metrics independently from returned roles/genes.
mem=rd(b/'results/diagnostic_CDS_membership.tsv');ret=rd(b/'results/all_MAG_transporter_expression.tsv');records=[]
for (tier,dim,k),d in mem.groupby(['tier','dimension','marker']):
    z=d.merge(x,on=['MAG','gene'],validate='m:1');assert not z.gene.duplicated().any()
    for s in S:
        q=z.assign(qual=z[s]>=5,tpm5=z[s+'_TPM'].where(z[s]>=5,0)).groupby('MAG').agg(target_CDS=('gene','size'),CDS_ge5=('qual','sum'),TPM=(s+'_TPM','sum'),TPM_ge5=('tpm5','sum')).reindex(m.index,fill_value=0);q['MAG_TPM']=m[s+'_MAG_TPM'];q['mean_TPM_per_CDS_ge5']=q.TPM_ge5/q.target_CDS.replace(0,np.nan);q['mean_within_MAG_pct_per_CDS_ge5']=100*q.mean_TPM_per_CDS_ge5/q.MAG_TPM.replace(0,np.nan);q['community_function_TPM_pct']=100*q.TPM_ge5/q.TPM_ge5.sum() if q.TPM_ge5.sum()>0 else np.nan;records.append(q.reset_index().assign(tier=tier,dimension=dim,marker=k,sample=s))
recon=pd.concat(records);key=['MAG','sample','tier','dimension','marker'];metrics=['target_CDS','CDS_ge5','TPM','TPM_ge5','MAG_TPM','mean_TPM_per_CDS_ge5','mean_within_MAG_pct_per_CDS_ge5','community_function_TPM_pct'];j=ret.merge(recon,on=key,how='left',suffixes=('','_calc'),validate='1:1');empty=j.target_CDS_calc.isna();ck('all empty membership rows zero',j.loc[empty,['target_CDS','CDS_ge5','TPM','TPM_ge5']].eq(0).all().all(),str(empty.sum()));ck('all nonempty category/system rows reconciled',np.allclose(j.loc[~empty,metrics],j.loc[~empty,[c+'_calc' for c in metrics]],rtol=1e-7,atol=1e-8,equal_nan=True),str((~empty).sum()));ck('returned summary full grid',len(ret)==67800 and not ret.duplicated(key).any())
# Figure3's validated nonexclusive traits establish precedence for disjoint groups.
with zipfile.ZipFile(args.carbon) as z: tr=pd.read_csv(z.open('Figure3/source_data/MAG_trait_matrix.tsv'),sep='\t').set_index('MAG')
ck('565 trait IDs',set(tr.index)==set(m.index));m['group']=np.select([tr['Methane oxidation'].reindex(m.index), (tr['Sulfur oxidation']&tr['Inorganic carbon fixation']).reindex(m.index),tr['Sulfur oxidation'].reindex(m.index)],['Canonical methanotrophs','Sulfur oxidizers + C-fixation potential','Other sulfur oxidizers'],default='Other populations');wr(m.reset_index(),'MAG_reference.tsv')
# Create deduplicated functional membership across four supplementary figures.
sy=rd(a/'results/system_gene_evidence_expression.tsv');sy=sy[sy.tool.isin(['TXSS','TFF']) & sy.hit_status.isin(['mandatory','accessory'])].copy();sy['marker']=sy.system.replace({'T6SSi':'T6SS','T6SSiii':'T6SS','MSH':'MSHA'});syskeys=['Flagellum','T4aP','MSHA','Tad','T1SS','T2SS','T3SS','T5aSS','T5bSS','T6SS','T9SS'];sy=sy[sy.marker.isin(syskeys)][['MAG','gene','marker']].assign(figure='Interaction')
pol=rd(a/'results/polymer_gene_expression.tsv');pol=pol[pol.analysis_eligible];ca=pol[pol.source.eq('CAZy')].copy();pe=pol[pol.source.eq('MEROPS')].copy();ck('eligible GH/PL and MEROPS counts',len(ca)==11917 and len(pe)==24997);ck('strict extracellular CDS counts',ca.strict_extracellular.sum()==181 and pe.strict_extracellular.sum()==40)
catmap={'Marine polysaccharide/beta-glucan':'Marine polysaccharides','Oligosaccharide/glycoconjugate':'Oligosaccharides','Cell-wall glycan':'Cell-wall glycans','Storage alpha-glucan':'Storage glucans','Other GH/PL':'Other GH/PL','Peptide-processing family':'Peptide processing','Envelope-associated family':'Envelope associated','Legacy candidate protein hydrolysis family':'Protein hydrolysis candidates','Other MEROPS family':'Other peptidases'}
def polymer(d,fig):
    t=d.assign(marker=d.family_categories.str.split(';')).explode('marker');t['marker']=t.marker.map(catmap);assert t.marker.notna().all();parts=[t[['MAG','gene','marker']]];ex=d[d.strict_extracellular].copy()
    if fig=='CAZymes':ex['marker']=np.where(ex.families.str.split(';').apply(lambda v:'GH16' in v),'Extracellular GH16','Other extracellular GH/PL')
    else:ex['marker']='Extracellular peptidases'
    parts.append(ex[['MAG','gene','marker']]);return pd.concat(parts).assign(figure=fig)
transport=mem.query('tier=="genome_complete" and dimension=="category"')[['MAG','gene','marker']].assign(figure='Transporters');membership=pd.concat([sy,polymer(ca,'CAZymes'),polymer(pe,'Peptidases'),transport]).drop_duplicates();wr(membership,'functional_membership.tsv.gz')
expr=pd.concat([x6[cols],x[cols]]).drop_duplicates('gene');assert set(membership.gene)<=set(expr.gene);merged=membership.merge(expr,on=['MAG','gene'],validate='m:1');assert len(merged)==len(membership)
res=[]
for (f,k),d in merged.groupby(['figure','marker']):
    for s in S:
        q=d.assign(qual=d[s]>=5,tpm5=d[s+'_TPM'].where(d[s]>=5,0)).groupby('MAG').agg(target_CDS=('gene','size'),CDS_ge5=('qual','sum'),TPM_ge5=('tpm5','sum')).reindex(m.index,fill_value=0);q['MAG_TPM']=m[s+'_MAG_TPM'];q['mean_pct']=100*q.TPM_ge5/q.target_CDS.replace(0,np.nan)/q.MAG_TPM.replace(0,np.nan);q['community_pct']=100*q.TPM_ge5/q.TPM_ge5.sum() if q.TPM_ge5.sum()>0 else np.nan;res.append(q.reset_index().assign(figure=f,marker=k,sample=s))
t=pd.concat(res,ignore_index=True);wr(t,'all_MAG_functional_expression.tsv.gz');g=t.merge(m[['group']],left_on='MAG',right_index=True);gc=g.groupby(['figure','marker','sample','group']).TPM_ge5.sum().reset_index();gc['community_pct']=100*gc.TPM_ge5/gc.groupby(['figure','marker','sample']).TPM_ge5.transform('sum').replace(0,np.nan);wr(gc,'guild_functional_contributions.tsv');tot=t.groupby(['figure','marker','sample']).agg(carriers=('target_CDS',lambda x:(x>0).sum()),transcribing_MAGs=('CDS_ge5',lambda x:(x>0).sum()),TPM_ge5=('TPM_ge5','sum')).reset_index();wr(tot,'community_expression.tsv')
# Selection panel-specific; include original main figure MAGs plus threshold or extracellular criteria.
main={k:rd(args.main/f'Figure_{n}_population_data.tsv').MAG.unique().tolist() for k,n in [('Eggs',6),('Plastic',7)]};foc=[]
for f in t.figure.unique():
 for panel,samples in [('Eggs',S[:2]),('Plastic',S[2:])]:
    d=t[(t.figure==f)&t['sample'].isin(samples)].copy(); d=d[~((d.figure=='Transporters') & d.marker.isin(['Sugar_ABC','LacY','Cellobiose_PTS_EII']))];
    for mag in m.index:
        z=d[d.MAG==mag];ab=max(m.loc[mag,s+'_MAG_TPM']/10000 for s in samples);fun=z.community_pct.max();ext=bool((z.marker.str.contains('extracellular',case=False)&z.CDS_ge5.gt(0)).any());orig=mag in main[panel];include=orig or ab>=.2 or (pd.notna(fun) and fun>=1) or ext
        if include:foc.append(dict(figure=f,panel=panel,MAG=mag,main_MAG=orig,abundance_criterion=ab>=.2,function_criterion=pd.notna(fun) and fun>=1,extracellular_criterion=ext,max_RNA_pct=ab,max_function_pct=fun))
foc=pd.DataFrame(foc);wr(foc,'population_selection.tsv');wr(pd.DataFrame(audits,columns=['check','status','detail']),'integration_audit.tsv');print(foc.groupby(['figure','panel']).size());print(tot.to_string(index=False));print('Audit checks',len(audits))
